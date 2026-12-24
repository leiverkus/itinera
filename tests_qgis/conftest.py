# -*- coding: utf-8 -*-
"""Run the plugin inside a real QGIS: the Processing tools, the map tool and the
settings dialog.

These tests need the Python that comes with QGIS (3.28 or newer, or 4.x) and are
kept apart from ``tests/``, which must run without QGIS. ``scripts/test-qgis.sh``
runs them in the official QGIS containers, as the CI does.

They work with ``QgsApplication`` and a stand-in for ``iface``. The QGIS main
program is never started, and settings and the authentication database go to a
temporary folder. Do not replace this by starting ``qgis`` with an empty profile:
on macOS that overwrites the user's master password in the keychain.

``ITINERA_PLUGIN`` names the folder of the plugin to test, e.g. an unpacked
release zip. The default is this repository.
"""

import importlib.util
import os
import sys
import tempfile
from pathlib import Path

_TMP = tempfile.mkdtemp(prefix="itinera-qgis-")
os.environ["QT_QPA_PLATFORM"] = "offscreen"
for _var in ("QGIS_AUTH_DB_DIR_PATH", "QGIS_CUSTOM_CONFIG_PATH"):
    os.environ[_var] = _TMP                  # before QGIS is imported

import numpy as np                                              # noqa: E402
import pytest                                                   # noqa: E402
from osgeo import gdal, osr                                     # noqa: E402
from qgis.core import (                                         # noqa: E402
    NULL, Qgis, QgsApplication, QgsCoordinateReferenceSystem, QgsFeature,
    QgsGeometry, QgsProcessingFeedback, QgsRasterLayer, QgsVectorLayer,
)
from qgis.gui import QgsMapCanvas, QgsMessageBar                # noqa: E402
from qgis.PyQt.QtWidgets import QMainWindow                     # noqa: E402

PLUGIN_DIR = Path(os.environ.get("ITINERA_PLUGIN")
                  or Path(__file__).resolve().parents[1])
N = 60                                       # cells per side
CELL = 30.0                                  # metres
X0, Y0 = 500000.0, 3500000.0                 # upper left corner, EPSG:32637

_exit_status = 0
_alive = []        # QGIS crashes if pytest frees these after the last test


def pytest_report_header(config):
    return "QGIS %s, Python %s, numpy %s, plugin %s" % (
        Qgis.QGIS_VERSION, sys.version.split()[0], np.__version__, PLUGIN_DIR)


def pytest_sessionfinish(session, exitstatus):
    global _exit_status
    _exit_status = int(exitstatus)


@pytest.hookimpl(trylast=True)
def pytest_unconfigure(config):
    # QGIS can crash while Python tears it down, which would hide the result.
    sys.stdout.flush()
    sys.stderr.flush()
    os._exit(_exit_status)


class Iface:
    """The part of ``QgisInterface`` that the plugin uses."""

    def __init__(self):
        self.window, self.canvas = QMainWindow(), QgsMapCanvas()
        self.bar, self.icons, self.menu, self.layer = QgsMessageBar(), [], [], None

    def mainWindow(self):
        return self.window

    def mapCanvas(self):
        return self.canvas

    def messageBar(self):
        return self.bar

    def activeLayer(self):
        return self.layer

    def addToolBarIcon(self, action):
        self.icons.append(action)

    def removeToolBarIcon(self, action):
        self.icons.remove(action)

    def addPluginToMenu(self, _menu, action):
        self.menu.append(action)

    def removePluginMenu(self, _menu, action):
        self.menu.remove(action)


@pytest.fixture(scope="session")
def app():
    application = QgsApplication([], True)
    application.initQgis()
    from processing.core.Processing import Processing
    Processing.initialize()
    _alive.append(application)
    return application


@pytest.fixture(scope="session")
def iface(app):
    _alive.append(Iface())
    return _alive[-1]


@pytest.fixture(scope="session")
def plugin(app, iface):
    """The running plugin, imported as ``itinera`` whatever its folder is called."""
    spec = importlib.util.spec_from_file_location(
        "itinera", str(PLUGIN_DIR / "__init__.py"),
        submodule_search_locations=[str(PLUGIN_DIR)])
    module = importlib.util.module_from_spec(spec)
    sys.modules["itinera"] = module
    spec.loader.exec_module(module)
    running = module.classFactory(iface)
    running.initGui()
    _alive.append(running)
    return running


class Feedback(QgsProcessingFeedback):
    def __init__(self):
        super().__init__(False)
        self.warnings, self.infos = [], []

    def pushWarning(self, message):
        self.warnings.append(message)

    def pushInfo(self, message):
        self.infos.append(message)

    def warned(self, text):
        return any(text in w for w in self.warnings)


class Result(dict):
    """Outputs of a tool plus its ``log``."""

    def __init__(self, outputs, log):
        super().__init__(outputs)
        self.log = log

    def features(self, key="OUTPUT"):
        return list(self[key].getFeatures())

    def rows(self, key="OUTPUT"):
        """Attributes as dicts, NULL read as None."""
        names = [f.name() for f in self[key].fields()]
        return [{n: None if v == NULL else v for n, v in zip(names, f.attributes())}
                for f in self.features(key)]

    def raster(self, key="OUTPUT"):
        """Raster output with NoData as NaN."""
        dataset = gdal.Open(self[key])       # must outlive its band
        band = dataset.GetRasterBand(1)
        array = band.ReadAsArray().astype(float)
        nodata = band.GetNoDataValue()
        if nodata is not None and np.isfinite(nodata):
            array[array == nodata] = np.nan
        array[np.abs(array) > 1e30] = np.nan
        return array


def xy(x, y):
    """Metres east and south of the upper left corner -> WKT coordinates."""
    return "%f %f" % (X0 + x, Y0 - y)


class World:
    """A small hilly landscape with points and reference legs."""

    corners = [xy(100, 100), xy(1700, 1700), xy(100, 1700), xy(1700, 100)]

    def __init__(self, folder):
        from itinera.core.stochastic import add_dem_error
        self.folder, self._count = folder, 0
        self.crs = QgsCoordinateReferenceSystem("EPSG:32637")
        self.elevation = 500 + add_dem_error(
            np.zeros((N, N)), 40, 600, CELL, np.random.default_rng(0),
            model="gaussian")
        self.dem = self.raster(self.elevation)
        a, b, c, d = self.corners
        self.origin, self.dest = self.points(a), self.points(b)
        self.all_points = self.points(a, b, c, d)
        mid = xy(900, 900)
        self.legs = self.lines(
            [[a, mid], [mid, b]], [[a, c]], [[c, d]],
            [[d, xy(1000, 900)], [mid, a]],          # parts that do not join
            [[b, d]],                                # no value in the set field
            sets=["training", "training", "validation", "training", None])

    def path(self, name="out", suffix="tif"):
        self._count += 1
        return str(self.folder / ("%s%d.%s" % (name, self._count, suffix)))

    def raster(self, array, epsg=32637, transform=None):
        srs = osr.SpatialReference()
        srs.ImportFromEPSG(epsg)
        from itinera.core.raster_io import RasterGrid
        path = self.path("in")
        RasterGrid.write_raster(
            path, np.asarray(array, dtype=float),
            transform or (X0, CELL, 0.0, Y0, 0.0, -CELL), srs.ExportToWkt())
        layer = QgsRasterLayer(path, "raster")
        layer.setCrs(QgsCoordinateReferenceSystem("EPSG:%d" % epsg))
        assert layer.isValid()
        return layer

    def _vector(self, kind, wkts, sets=None):
        layer = QgsVectorLayer(
            kind + "?crs=EPSG:32637" + ("&field=set:string" if sets else ""),
            "vector", "memory")
        features = []
        for i, wkt in enumerate(wkts):
            feature = QgsFeature(layer.fields())
            feature.setGeometry(QgsGeometry.fromWkt(wkt))
            if sets:
                feature.setAttributes([sets[i]])
            features.append(feature)
        layer.dataProvider().addFeatures(features)
        layer.updateExtents()
        return layer

    def points(self, *places):
        return self._vector("Point", ["Point(%s)" % p for p in places])

    def lines(self, *lines, sets=None):
        """Multipart lines: each line is a list of parts, each part of places."""
        return self._vector("MultiLineString", [
            "MultiLineString(%s)" % ",".join(
                "(%s)" % ",".join(part) for part in line) for line in lines], sets)

    def steps(self, feature):
        """Steepness (rise/run) of every step of a path."""
        geometry = feature.geometry()
        line = (geometry.asMultiPolyline()[0] if geometry.isMultipart()
                else geometry.asPolyline())
        at = np.array([[p.x(), p.y()] for p in line])
        cols = ((at[:, 0] - X0) // CELL).astype(int)
        rows = ((Y0 - at[:, 1]) // CELL).astype(int)
        return (np.abs(np.diff(self.elevation[rows, cols]))
                / np.hypot(*np.diff(at, axis=0).T))

    def run(self, tool, **parameters):
        """Run a tool; raster outputs are given as the word ``"tif"``."""
        import processing
        # QGIS ignores unknown parameters, so a typing error would go unnoticed.
        known = {d.name() for d in QgsApplication.processingRegistry()
                 .algorithmById("itinera:" + tool).parameterDefinitions()}
        assert set(parameters) <= known, set(parameters) - known
        parameters = {k: self.path(tool) if isinstance(v, str) and v == "tif" else v
                      for k, v in parameters.items()}
        log = Feedback()
        return Result(processing.run("itinera:" + tool, parameters, feedback=log),
                      log)


@pytest.fixture(scope="session")
def world(plugin, tmp_path_factory):
    _alive.append(World(tmp_path_factory.mktemp("world")))
    return _alive[-1]
