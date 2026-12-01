# -*- coding: utf-8 -*-
"""Shared raster-parameter helpers for the Processing algorithm wrappers."""

from qgis.core import Qgis, QgsUnitTypes

from ..core.raster_io import RasterGrid
from ..core.grid_align import assert_grids_aligned, check_cellsize
from ..core.dem_checks import check_elevation_range
from ..core.memory import (
    estimate_conductance_bytes, format_bytes, RECOMMENDED_MAX_CELLS,
)


def _metre_unit():
    """The 'metres' distance unit for the running QGIS (3.30+ scoped enum)."""
    if hasattr(Qgis, "DistanceUnit"):
        return Qgis.DistanceUnit.Meters
    return QgsUnitTypes.DistanceMeters


def check_metric_crs(layer, warn, what="DEM"):
    """Reject a geographic CRS and warn on non-metre units.

    Itinera reads the pixel size as metres. A raster in a geographic CRS
    (degrees, e.g. EPSG:4326) would be read with a cell size of ~0.0003 and
    every slope inflated by ~1e5, silently producing a meaningless path, so
    this is a hard error. A projected CRS in other units (e.g. US feet) only
    warns, as does a raster without a CRS.

    Parameters
    ----------
    layer : QgsRasterLayer
    warn : callable(str), e.g. ``feedback.pushWarning``
    what : str, a human label for messages

    Raises
    ------
    ValueError if the layer's CRS is geographic.
    """
    crs = layer.crs()
    if not crs.isValid():
        warn("%s has no valid CRS. Itinera assumes a projected CRS in "
             "metres; check that the pixel size is in metres." % what)
        return
    if crs.isGeographic():
        raise ValueError(
            "%s is in a geographic CRS (%s, degrees). Itinera needs a "
            "projected CRS in metres, because slope = height difference / "
            "distance in metres. Reproject the raster first (Raster > "
            "Projections > Warp, e.g. to the local UTM zone)."
            % (what, crs.authid() or crs.description()))
    if crs.mapUnits() != _metre_unit():
        warn("%s CRS %s is not in metres (units: %s). Slopes will be wrong "
             "unless the units are metres; reproject to a metric CRS."
             % (what, crs.authid(), QgsUnitTypes.toString(crs.mapUnits())))


def load_metric_grid(layer, warn, what="DEM", elevation=True):
    """Load a raster that Itinera treats as metric (DEM or friction).

    Runs ``check_metric_crs`` (hard error on a geographic CRS), reads the
    raster, and warns when the cell size is implausible for metres (e.g. a
    metric CRS merely assigned to a degree grid). With ``elevation`` (a DEM,
    not a friction raster) it also warns on elevations outside the terrestrial
    range and on band scale/offset metadata, which Itinera does not apply.

    Returns
    -------
    RasterGrid
    """
    check_metric_crs(layer, warn, what)
    grid = RasterGrid.from_path(layer.source())
    msg = check_cellsize(grid.cellsize)
    if msg:
        warn("%s: %s" % (what, msg))
    if elevation:
        _warn_elevation(grid, warn, what)
    return grid


def _warn_elevation(grid, warn, what):
    msg = check_elevation_range(grid.array)
    if msg:
        warn("%s: %s" % (what, msg))
    scale = grid.scale if grid.scale is not None else 1.0
    offset = grid.offset if grid.offset is not None else 0.0
    if scale != 1.0 or offset != 0.0:
        warn("%s carries a scale factor %g / offset %g in its metadata. "
             "Itinera reads the raw values as metres and does NOT apply it. "
             "Check which is correct for your data (e.g. GEDTM30 v1.2 stores "
             "metres already; applying its 0.1 scale makes heights ten times "
             "too small)." % (what, scale, offset))


def warn_if_large(grid, neighbours, feedback):
    """Warn (non-fatally) when the DEM is large enough to risk running out of
    memory while building the conductance matrix."""
    cells = grid.rows * grid.cols
    if cells > RECOMMENDED_MAX_CELLS:
        feedback.pushWarning(
            "Large DEM: %d cells (> %d recommended). The conductance matrix "
            "needs roughly %s in RAM; if this runs out of memory, clip the DEM "
            "or use 'Resample DEM (block mean)' first."
            % (cells, RECOMMENDED_MAX_CELLS,
               format_bytes(estimate_conductance_bytes(
                   grid.rows, grid.cols, neighbours))))


def load_aligned_raster(layer, reference_grid, reference_crs, what):
    """Load an optional raster that must align with the reference grid.

    Checks the CRS (against ``reference_crs``) and the full geotransform —
    extent, resolution and origin — not merely the pixel count, so a raster
    that happens to have the same shape but a different origin/resolution/CRS is
    rejected instead of being silently mis-overlaid.

    Parameters
    ----------
    layer : QgsRasterLayer or None (an optional Processing raster parameter)
    reference_grid : RasterGrid the raster must align with
    reference_crs : QgsCoordinateReferenceSystem of the reference (the DEM)
    what : str, a human label for error messages

    Returns
    -------
    2D float ndarray, or None if ``layer`` is None.

    Raises
    ------
    ValueError if the raster's CRS or grid differs from the reference.
    """
    if layer is None:
        return None

    layer_crs = layer.crs()
    if (reference_crs is not None and reference_crs.isValid()
            and layer_crs.isValid() and layer_crs != reference_crs):
        raise ValueError(
            "%s has a different CRS (%s) than the DEM (%s). Reproject it to "
            "match the DEM first." % (what, layer_crs.authid(),
                                      reference_crs.authid()))

    grid = RasterGrid.from_path(layer.source())
    assert_grids_aligned(
        reference_grid.gt, (reference_grid.rows, reference_grid.cols),
        grid.gt, (grid.rows, grid.cols), what)
    return grid.array
