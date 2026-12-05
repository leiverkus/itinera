# -*- coding: utf-8 -*-
"""Validate a cost model against many reference legs at once.

For every reference line (a leg of a known route) the least-cost path between
its first and last vertex is computed and compared with the leg: PDI,
normalized deviation area (Manière, Crépy & Redon 2021), buffer overlap and
length difference. An optional field splits the legs into sets (e.g. training /
validation); the log reports median and quartiles per set.
"""

from qgis.core import (
    QgsProcessingAlgorithm, QgsProcessingParameterRasterLayer,
    QgsProcessingParameterFeatureSource, QgsProcessingParameterEnum,
    QgsProcessingParameterFeatureSink, QgsProcessingParameterNumber,
    QgsProcessingParameterField, QgsProcessing, QgsFeature, QgsFields,
    QgsField, QgsGeometry, QgsPointXY, QgsWkbTypes,
)
from qgis.PyQt.QtCore import QT_VERSION

# Field types: QGIS 4 / Qt6 dropped QVariant.Int and uses QMetaType; QGIS 3 /
# Qt5 still expects QVariant. Pick the right one for the running Qt version.
if QT_VERSION >= 0x060000:
    from qgis.PyQt.QtCore import QMetaType
    _FIELD_INT = QMetaType.Type.Int
    _FIELD_DOUBLE = QMetaType.Type.Double
    _FIELD_STRING = QMetaType.Type.QString
else:
    from qgis.PyQt.QtCore import QVariant
    _FIELD_INT, _FIELD_DOUBLE = QVariant.Int, QVariant.Double
    _FIELD_STRING = QVariant.String

from ..core.conductance import build_conductance
from ..core.calibration import evaluate_legs
from ..core.validation import summarise
from ..core import cost_functions as cf
from ._raster_params import (
    load_aligned_raster, load_metric_grid, warn_if_large,
)
from ._points import make_transform, add_snap_params, make_point_resolver
from ._legs import read_legs
from ._cost_params import add_cost_params, read_cost_params

# (output field, leg_metrics key) for the per-leg metrics, in output order.
_METRICS = [("ref_len_m", "reference_length"),
            ("lcp_len_m", "modelled_length"),
            ("len_diff_m", "length_diff"),
            ("pdi", "pdi"),
            ("nda_m", "nda_m"),
            ("nda_km2_km", "nda_km2_per_km"),
            ("overlap_pct", "overlap_pct")]

# Metrics summarised per set in the log.
_SUMMARY = [("nda_km2_per_km", "normalized deviation area [km²/km]"),
            ("pdi", "PDI [m]"),
            ("overlap_pct", "buffer overlap [%]"),
            ("length_diff", "length difference LCP - reference [m]")]


class RouteValidationAlgorithm(QgsProcessingAlgorithm):
    DEM = "DEM"
    LEGS = "LEGS"
    SET_FIELD = "SET_FIELD"
    COST_FN = "COST_FN"
    NEIGHBOURS = "NEIGHBOURS"
    MULTIPLIER = "MULTIPLIER"
    BUFFER = "BUFFER"
    OUTPUT = "OUTPUT"

    _NEIGHBOUR_VALS = [4, 8, 16]

    def initAlgorithm(self, config=None):
        self.addParameter(QgsProcessingParameterRasterLayer(
            self.DEM, "Digital Elevation Model"))
        self.addParameter(QgsProcessingParameterFeatureSource(
            self.LEGS, "Reference legs (lines, digitised start -> end)",
            [QgsProcessing.TypeVectorLine]))
        self.addParameter(QgsProcessingParameterField(
            self.SET_FIELD, "Set field (e.g. training / validation; optional)",
            parentLayerParameterName=self.LEGS, optional=True))
        self.addParameter(QgsProcessingParameterEnum(
            self.COST_FN, "Cost function",
            options=cf.COST_FUNCTION_LABELS, defaultValue=0))
        add_cost_params(self)
        self.addParameter(QgsProcessingParameterEnum(
            self.NEIGHBOURS, "Neighbourhood",
            options=["4", "8", "16"], defaultValue=1))
        self.addParameter(QgsProcessingParameterRasterLayer(
            self.MULTIPLIER, "Barrier / multiplier raster (optional)",
            optional=True))
        add_snap_params(self)
        self.addParameter(QgsProcessingParameterNumber(
            self.BUFFER, "Buffer distance for the overlap [m]",
            type=QgsProcessingParameterNumber.Double,
            defaultValue=100.0, minValue=0.000001))
        self.addParameter(QgsProcessingParameterFeatureSink(
            self.OUTPUT, "Modelled paths with fit metrics",
            QgsProcessing.TypeVectorLine))

    def processAlgorithm(self, parameters, context, feedback):
        dem_layer = self.parameterAsRasterLayer(parameters, self.DEM, context)
        legs_src = self.parameterAsSource(parameters, self.LEGS, context)
        set_fields = self.parameterAsFields(parameters, self.SET_FIELD, context)
        set_field = set_fields[0] if set_fields else None
        fn_idx = self.parameterAsEnum(parameters, self.COST_FN, context)
        nb = self._NEIGHBOUR_VALS[
            self.parameterAsEnum(parameters, self.NEIGHBOURS, context)]
        buffer_m = self.parameterAsDouble(parameters, self.BUFFER, context)

        grid = load_metric_grid(dem_layer, feedback.pushWarning)
        cost_fn = cf.COST_FUNCTIONS[cf.COST_FUNCTION_KEYS[fn_idx]]
        cost_params = read_cost_params(self, parameters, context)
        multiplier = load_aligned_raster(
            self.parameterAsRasterLayer(parameters, self.MULTIPLIER, context),
            grid, dem_layer.crs(), "Barrier/multiplier raster")

        warn_if_large(grid, nb, feedback)
        feedback.pushInfo("Building conductance matrix …")
        matrix, rows, cols = build_conductance(
            grid.array, grid.cellsize, cost_fn, neighbours=nb,
            multiplier=multiplier, cost_params=cost_params)
        resolve = make_point_resolver(
            self, parameters, context, matrix, cols, grid.cellsize)

        fields = QgsFields()
        fields.append(QgsField("leg_fid", _FIELD_INT))
        fields.append(QgsField("set", _FIELD_STRING))
        fields.append(QgsField("cost", _FIELD_DOUBLE))
        for name, _ in _METRICS:
            fields.append(QgsField(name, _FIELD_DOUBLE))
        (sink, dest_id) = self.parameterAsSink(
            parameters, self.OUTPUT, context, fields,
            QgsWkbTypes.LineString, dem_layer.crs())

        xform = make_transform(
            legs_src.sourceCrs(), dem_layer.crs(), context.transformContext())
        legs = read_legs(legs_src, grid, cols, xform, resolve, feedback,
                         set_field=set_field)
        feedback.pushInfo("Computing least-cost paths for %d leg(s) …"
                          % len(legs))
        results = evaluate_legs(matrix, legs, cols, grid.gt, buffer_m)
        by_set = {}
        for leg, res in zip(legs, results):
            if res is None:
                feedback.pushWarning("Leg %d: no path between its ends."
                                     % leg["fid"])
                continue
            m = res["metrics"]
            by_set.setdefault(leg["set_name"], []).append(m)
            out = QgsFeature(fields)
            out.setGeometry(QgsGeometry.fromPolylineXY(
                [QgsPointXY(x, y) for x, y in res["xy"]]))
            out.setAttributes([leg["fid"], leg["set_name"], res["cost"]]
                              + [float(m[key]) for _, key in _METRICS])
            sink.addFeature(out)

        self._log_summary(by_set, feedback)
        return {self.OUTPUT: dest_id}

    @staticmethod
    def _log_summary(by_set, feedback):
        groups = sorted(by_set.items())
        if len(groups) > 1:
            groups.append(("all legs", [m for ms in by_set.values() for m in ms]))
        for name, ms in groups:
            feedback.pushInfo("— %s (%d legs) —" % (name or "all legs", len(ms)))
            for key, label in _SUMMARY:
                s = summarise([m[key] for m in ms])
                feedback.pushInfo("  %s: median %.3f (Q1 %.3f, Q3 %.3f)"
                                  % (label, s["median"], s["q1"], s["q3"]))

    def name(self):
        return "routevalidation"

    def displayName(self):
        return "Validate against reference routes (batch)"

    def group(self):
        return "Validation"

    def groupId(self):
        return "validation"

    def shortHelpString(self):
        return ("Tests a cost model against many reference legs at once (e.g. "
                "stages of historical itineraries or known road sections). For "
                "every line the least-cost path from its first to its last "
                "vertex is computed and compared with the line: PDI (area / "
                "straight O-D distance), normalized deviation area (area / "
                "reference length; Manière, Crépy & Redon 2021 — nda_m in "
                "metres, nda_km2_km in their km²/km), buffer overlap within the "
                "buffer distance, and length difference. An optional set field "
                "(e.g. 'training' / 'validation') groups the legs; the log "
                "gives median and quartiles per set. Legs should be short and "
                "direct (no detours to intermediate places), and digitised in "
                "the direction of travel, since anisotropic cost functions are "
                "direction-dependent.")

    def createInstance(self):
        return RouteValidationAlgorithm()
