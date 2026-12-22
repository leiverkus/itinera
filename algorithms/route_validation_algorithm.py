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
from ..core.dem_variants import legs_over_variants, spread
from ..core.validation import summarise
from ..core import cost_functions as cf
from ._raster_params import (
    load_aligned_raster, load_metric_grid, warn_if_large,
)
from ._points import make_transform, add_snap_params, make_point_resolver
from ._legs import read_legs
from ._cost_params import add_cost_params, read_cost_params
from ._dem_variants import add_dem_variant_params, read_dem_variants

# (output field, leg_metrics key) for the per-leg metrics, in output order.
_METRICS = [("ref_len_m", "reference_length"),
            ("lcp_len_m", "modelled_length"),
            ("len_diff_m", "length_diff"),
            ("pdi", "pdi"),
            ("nda_m", "nda_m"),
            ("nda_km2_km", "nda_km2_per_km"),
            ("overlap_pct", "overlap_pct"),
            ("max_dev_m", "max_dev_m")]

# Metrics summarised per set in the log.
_SUMMARY = [("nda_km2_per_km", "normalized deviation area [km²/km]"),
            ("pdi", "PDI [m]"),
            ("overlap_pct", "buffer overlap [%]"),
            ("max_dev_m", "maximum deviation [m]"),
            ("length_diff", "length difference LCP - reference [m]")]

# Per-leg spread of the NDA [km²/km] over the DEM variants.
_VARIANT_FIELDS = ["nda_dem_mean", "nda_dem_med", "nda_dem_p05",
                   "nda_dem_p95"]


def _set_label(name, names):
    """Log label of a set; ``names`` are all sets (one "" = no set field)."""
    return name or ("no set value" if len(names) > 1 else "all legs")


class RouteValidationAlgorithm(QgsProcessingAlgorithm):
    DEM = "DEM"
    LEGS = "LEGS"
    SET_FIELD = "SET_FIELD"
    COST_FN = "COST_FN"
    NEIGHBOURS = "NEIGHBOURS"
    MULTIPLIER = "MULTIPLIER"
    BUFFER = "BUFFER"
    OUTPUT = "OUTPUT"
    VARIANT_TABLE = "VARIANT_TABLE"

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
        add_dem_variant_params(self)
        self.addParameter(QgsProcessingParameterFeatureSink(
            self.OUTPUT, "Modelled paths with fit metrics",
            QgsProcessing.TypeVectorLine))
        self.addParameter(QgsProcessingParameterFeatureSink(
            self.VARIANT_TABLE, "Fit metrics per leg and DEM variant "
            "(table, optional)",
            QgsProcessing.TypeVector, optional=True, createByDefault=False))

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

        xform = make_transform(
            legs_src.sourceCrs(), dem_layer.crs(), context.transformContext())

        def build(grid_, multiplier_):
            """Matrix and legs of the cost model on one DEM grid."""
            warn_if_large(grid_, nb, feedback)
            matrix_, _, cols_ = build_conductance(
                grid_.array, grid_.cellsize, cost_fn, neighbours=nb,
                multiplier=multiplier_, cost_params=cost_params)
            resolve = make_point_resolver(
                self, parameters, context, matrix_, cols_, grid_.cellsize)
            return matrix_, read_legs(
                legs_src, grid_, cols_, xform, resolve, feedback,
                set_field=set_field)

        def prepare(vgrid):
            mult = load_aligned_raster(
                self.parameterAsRasterLayer(
                    parameters, self.MULTIPLIER, context),
                vgrid, dem_layer.crs(), "Barrier/multiplier raster")
            return {"legs": build(vgrid, mult)[1], "multiplier": mult}

        feedback.pushInfo("Building conductance matrix …")
        matrix, legs = build(grid, multiplier)
        legs, variants, n_var = read_dem_variants(
            self, parameters, context, feedback, grid, dem_layer.crs(), legs,
            prepare)

        fields = QgsFields()
        fields.append(QgsField("leg_fid", _FIELD_INT))
        fields.append(QgsField("set", _FIELD_STRING))
        fields.append(QgsField("cost", _FIELD_DOUBLE))
        for name, _ in _METRICS:
            fields.append(QgsField(name, _FIELD_DOUBLE))
        if variants is not None:
            fields.append(QgsField("dem_n", _FIELD_INT))
            for name in _VARIANT_FIELDS:
                fields.append(QgsField(name, _FIELD_DOUBLE))
        (sink, dest_id) = self.parameterAsSink(
            parameters, self.OUTPUT, context, fields,
            QgsWkbTypes.LineString, dem_layer.crs())

        feedback.pushInfo("Computing least-cost paths for %d leg(s) …"
                          % len(legs))
        results = evaluate_legs(matrix, legs, grid.cols, grid.gt, buffer_m)
        del matrix

        runs = None
        if variants is not None:
            def progress(done):
                feedback.setProgress(100.0 * done / n_var)
                if feedback.isCanceled():
                    raise RuntimeError("Cancelled by user.")

            feedback.pushInfo("Repeating the validation on %d DEM variant(s) …"
                              % n_var)
            runs = legs_over_variants(
                variants, grid.gt, legs, cost_fn, buffer_m,
                cost_params=cost_params, neighbours=nb, multiplier=multiplier,
                progress=progress)

        by_set = {}
        for i, (leg, res) in enumerate(zip(legs, results)):
            if res is None:
                feedback.pushWarning("Leg %d: no path between its ends."
                                     % leg["fid"])
                continue
            m = res["metrics"]
            by_set.setdefault(leg["set_name"], []).append(m)
            out = QgsFeature(fields)
            out.setGeometry(QgsGeometry.fromPolylineXY(
                [QgsPointXY(x, y) for x, y in res["xy"]]))
            attrs = ([leg["fid"], leg["set_name"], res["cost"]]
                     + [float(m[key]) for _, key in _METRICS])
            if runs is not None:
                s = spread([run[i]["nda_km2_per_km"] for run in runs
                            if run[i] is not None])
                attrs += [s["n"]] + [
                    float(s[key]) if s["n"] else None
                    for key in ("mean", "median", "p05", "p95")]
            out.setAttributes(attrs)
            sink.addFeature(out)

        self._log_summary(by_set, feedback)
        outputs = {self.OUTPUT: dest_id}
        if runs is not None:
            self._log_variants(legs, runs, feedback)
        table_id = self._write_variant_table(
            parameters, context, feedback, legs, runs)
        if table_id is not None:
            outputs[self.VARIANT_TABLE] = table_id
        return outputs

    def _write_variant_table(self, parameters, context, feedback, legs, runs):
        if not parameters.get(self.VARIANT_TABLE):
            return None
        if runs is None:
            feedback.pushWarning("The table per DEM variant stays empty: set "
                                 "DEM realisations or alternative DEMs.")
        fields = QgsFields()
        fields.append(QgsField("variant", _FIELD_INT))
        fields.append(QgsField("leg_fid", _FIELD_INT))
        fields.append(QgsField("set", _FIELD_STRING))
        for name, _ in _METRICS:
            fields.append(QgsField(name, _FIELD_DOUBLE))
        (sink, dest_id) = self.parameterAsSink(
            parameters, self.VARIANT_TABLE, context, fields,
            QgsWkbTypes.NoGeometry)
        if sink is None:
            return None
        for k, run in enumerate(runs or [], start=1):
            for leg, m in zip(legs, run):
                feat = QgsFeature(fields)
                feat.setAttributes(
                    [k, leg["fid"], leg["set_name"]]
                    + [None if m is None else float(m[key])
                       for _, key in _METRICS])
                sink.addFeature(feat)
        return dest_id

    @staticmethod
    def _log_variants(legs, runs, feedback):
        """Spread over the DEM variants of each set's median fit."""
        feedback.pushInfo("— over %d DEM variant(s): the set's median, as "
                          "mean [5th–95th percentile] over the variants —"
                          % len(runs))
        sets = sorted({leg["set_name"] for leg in legs})
        groups = [(_set_label(name, sets), {name}) for name in sets]
        if len(sets) > 1:
            groups.append(("all legs", set(sets)))
        for label, names in groups:
            idx = [i for i, leg in enumerate(legs) if leg["set_name"] in names]
            missing = sum(run[i] is None for run in runs for i in idx)
            feedback.pushInfo("  %s (%d legs):" % (label, len(idx)))
            for key, what in _SUMMARY:
                s = spread([summarise([run[i][key] for i in idx
                                       if run[i] is not None])["median"]
                            for run in runs])
                feedback.pushInfo("    %s: %.3f [%.3f–%.3f]"
                                  % (what, s["mean"], s["p05"], s["p95"]))
            if missing:
                feedback.pushWarning("%s: %d leg result(s) without a path."
                                     % (label, missing))

    @staticmethod
    def _log_summary(by_set, feedback):
        groups = [(_set_label(name, by_set), ms)
                  for name, ms in sorted(by_set.items())]
        if len(groups) > 1:
            groups.append(("all legs", [m for ms in by_set.values() for m in ms]))
        for name, ms in groups:
            feedback.pushInfo("— %s (%d legs) —" % (name, len(ms)))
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
                "buffer distance, maximum deviation (max_dev_m, the largest "
                "distance between the two lines in either direction) and "
                "length difference. An optional set field "
                "(e.g. 'training' / 'validation') groups the legs; the log "
                "gives median and quartiles per set. Legs should be short and "
                "direct (no detours to intermediate places), and digitised in "
                "the direction of travel, since anisotropic cost functions are "
                "direction-dependent."
                "\n\nWith few legs the fit can depend on details of the DEM. "
                "The advanced options repeat the validation on stochastic "
                "realisations of the DEM (simulated vertical error) or on "
                "alternative DEMs (e.g. resampled differently); the log then "
                "gives the spread of each set's median and the output the "
                "spread of each leg's NDA (nda_dem_*). Runtime grows with the "
                "number of DEMs.")

    def createInstance(self):
        return RouteValidationAlgorithm()
