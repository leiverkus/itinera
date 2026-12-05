# -*- coding: utf-8 -*-
"""Calibrate a cost model against reference legs (grid search)."""

from qgis.core import (
    QgsProcessingAlgorithm, QgsProcessingParameterRasterLayer,
    QgsProcessingParameterFeatureSource, QgsProcessingParameterEnum,
    QgsProcessingParameterFeatureSink, QgsProcessingParameterNumber,
    QgsProcessingParameterField, QgsProcessingParameterString,
    QgsProcessingParameterMultipleLayers, QgsProcessing, QgsFeature,
    QgsFields, QgsField, QgsGeometry, QgsPointXY, QgsWkbTypes,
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

from ..core.calibration import calibrate, expand_grid, parse_grid_spec
from ..core.conductance import build_conductance
from ..core.multicriteria import composite_friction
from ..core import cost_functions as cf
from ._raster_params import (
    load_aligned_raster, load_metric_grid, warn_if_large,
)
from ._points import make_transform, add_snap_params, make_point_resolver
from ._legs import read_legs
from ._cost_params import add_cost_params, read_cost_params

_OBJECTIVE_KEYS = ["nda", "pdi", "overlap"]
_OBJECTIVE_LABELS = ["Median normalized deviation area (lower is better)",
                     "Median PDI (lower is better)",
                     "Median buffer overlap (higher is better)"]
_OBJECTIVE_UNITS = ["m (/1000 = km²/km)", "m", "%"]

# (output field, summary key) written for the training and validation sets.
_STATS = [("n", "n"), ("missing", "missing"), ("median", "median"),
          ("q1", "q1"), ("q3", "q3"),
          ("nda_km2_km", "median_nda_m"), ("overlap", "median_overlap_pct"),
          ("pdi", "median_pdi")]

# Per-leg fields of the best model's paths.
_LEG_FIELDS = [("ref_len_m", "reference_length"),
               ("lcp_len_m", "modelled_length"),
               ("len_diff_m", "length_diff"),
               ("pdi", "pdi"), ("nda_m", "nda_m"),
               ("nda_km2_km", "nda_km2_per_km"),
               ("overlap_pct", "overlap_pct")]


class CalibrationAlgorithm(QgsProcessingAlgorithm):
    DEM = "DEM"
    LEGS = "LEGS"
    SET_FIELD = "SET_FIELD"
    TRAIN_VALUE = "TRAIN_VALUE"
    COST_FN = "COST_FN"
    NEIGHBOURS = "NEIGHBOURS"
    MULTIPLIER = "MULTIPLIER"
    PENALTY_LAYERS = "PENALTY_LAYERS"
    GRID = "GRID"
    OBJECTIVE = "OBJECTIVE"
    BUFFER = "BUFFER"
    OUTPUT = "OUTPUT"
    BEST_PATHS = "BEST_PATHS"

    _NEIGHBOUR_VALS = [4, 8, 16]

    def initAlgorithm(self, config=None):
        self.addParameter(QgsProcessingParameterRasterLayer(
            self.DEM, "Digital Elevation Model"))
        self.addParameter(QgsProcessingParameterFeatureSource(
            self.LEGS, "Reference legs (lines, digitised start -> end)",
            [QgsProcessing.TypeVectorLine]))
        self.addParameter(QgsProcessingParameterField(
            self.SET_FIELD, "Set field (training / validation; optional)",
            parentLayerParameterName=self.LEGS, optional=True))
        self.addParameter(QgsProcessingParameterString(
            self.TRAIN_VALUE, "Value marking training legs (others validate)",
            defaultValue="training"))
        self.addParameter(QgsProcessingParameterEnum(
            self.COST_FN, "Cost function (unless cost_fn is in the grid)",
            options=cf.COST_FUNCTION_LABELS, defaultValue=0))
        add_cost_params(self)
        self.addParameter(QgsProcessingParameterEnum(
            self.NEIGHBOURS, "Neighbourhood",
            options=["4", "8", "16"], defaultValue=1))
        self.addParameter(QgsProcessingParameterRasterLayer(
            self.MULTIPLIER, "Fixed barrier / multiplier raster (optional)",
            optional=True))
        self.addParameter(QgsProcessingParameterMultipleLayers(
            self.PENALTY_LAYERS,
            "Penalty rasters with calibrated weights w1, w2, … (optional; "
            "combined as 1 + sum w*(r - 1))",
            layerType=QgsProcessing.TypeRaster, optional=True))
        self.addParameter(QgsProcessingParameterString(
            self.GRID,
            "Parameter grid, e.g. critical_slope = 0.06, 0.08, 0.10; "
            "w1 = 1, 2, 3",
            multiLine=True))
        self.addParameter(QgsProcessingParameterEnum(
            self.OBJECTIVE, "Fit measure to rank candidates on training legs",
            options=_OBJECTIVE_LABELS, defaultValue=0))
        self.addParameter(QgsProcessingParameterNumber(
            self.BUFFER, "Buffer distance for the overlap [m]",
            type=QgsProcessingParameterNumber.Double,
            defaultValue=100.0, minValue=0.000001))
        add_snap_params(self)
        self.addParameter(QgsProcessingParameterFeatureSink(
            self.OUTPUT, "Calibration results (ranked)",
            QgsProcessing.TypeVector))
        self.addParameter(QgsProcessingParameterFeatureSink(
            self.BEST_PATHS, "Paths of the best candidate (optional)",
            QgsProcessing.TypeVectorLine, optional=True,
            createByDefault=False))

    def processAlgorithm(self, parameters, context, feedback):
        dem_layer = self.parameterAsRasterLayer(parameters, self.DEM, context)
        legs_src = self.parameterAsSource(parameters, self.LEGS, context)
        set_fields = self.parameterAsFields(parameters, self.SET_FIELD, context)
        set_field = set_fields[0] if set_fields else None
        train_value = self.parameterAsString(
            parameters, self.TRAIN_VALUE, context)
        fn_idx = self.parameterAsEnum(parameters, self.COST_FN, context)
        fn_key = cf.COST_FUNCTION_KEYS[fn_idx]
        nb = self._NEIGHBOUR_VALS[
            self.parameterAsEnum(parameters, self.NEIGHBOURS, context)]
        objective = _OBJECTIVE_KEYS[
            self.parameterAsEnum(parameters, self.OBJECTIVE, context)]
        buffer_m = self.parameterAsDouble(parameters, self.BUFFER, context)

        grid = load_metric_grid(dem_layer, feedback.pushWarning)
        base_params = read_cost_params(self, parameters, context)
        multiplier = load_aligned_raster(
            self.parameterAsRasterLayer(parameters, self.MULTIPLIER, context),
            grid, dem_layer.crs(), "Fixed multiplier raster")
        penalty = [
            load_aligned_raster(layer, grid, dem_layer.crs(),
                                "Penalty raster %d" % (i + 1))
            for i, layer in enumerate(self.parameterAsLayerList(
                parameters, self.PENALTY_LAYERS, context))]

        spec = parse_grid_spec(
            self.parameterAsString(parameters, self.GRID, context),
            n_layers=len(penalty))
        candidates = expand_grid(spec)

        # Passability for moving leg ends: the base model (uncalibrated
        # values, penalty weights 1). Candidates may differ at the margins.
        warn_if_large(grid, nb, feedback)
        base_mult = None
        if penalty:
            base_mult = composite_friction(penalty, method="additive")
        if multiplier is not None:
            base_mult = (multiplier if base_mult is None
                         else base_mult * multiplier)
        base_fn = cf.COST_FUNCTIONS[spec["cost_fn"][0]
                                    if "cost_fn" in spec else fn_key]
        base_matrix, rows, cols = build_conductance(
            grid.array, grid.cellsize, base_fn, neighbours=nb,
            multiplier=base_mult, cost_params=base_params)
        resolve = make_point_resolver(
            self, parameters, context, base_matrix, cols, grid.cellsize)
        del base_matrix

        xform = make_transform(
            legs_src.sourceCrs(), dem_layer.crs(), context.transformContext())
        legs = read_legs(legs_src, grid, cols, xform, resolve, feedback,
                         set_field=set_field,
                         train_value=train_value if set_field else None)
        n_train = sum(1 for leg in legs if leg["set"] == "train")
        n_valid = len(legs) - n_train
        feedback.pushInfo(
            "%d candidate(s) × %d training + %d validation leg(s); ranking by "
            "%s on the training legs …"
            % (len(candidates), n_train, n_valid, objective))
        if not n_valid:
            feedback.pushWarning(
                "No validation legs: the best training fit is optimistic. "
                "Hold back some legs (set field) to test the calibration.")

        def progress(frac):
            feedback.setProgress(100 * frac)
            if feedback.isCanceled():
                raise RuntimeError("Cancelled by user.")

        results = calibrate(
            grid.array, grid.gt, fn_key, legs, candidates,
            base_params=base_params, neighbours=nb, multiplier=multiplier,
            penalty_layers=penalty or None, objective=objective,
            buffer_distance=buffer_m, progress=progress)

        outputs = {self.OUTPUT: self._write_results(
            parameters, context, spec, results)}
        best = results[0]
        k = _OBJECTIVE_KEYS.index(objective)
        metric_name = "%s [%s]" % (_OBJECTIVE_LABELS[k].split(" (")[0],
                                   _OBJECTIVE_UNITS[k])
        feedback.pushInfo("Best: %s" % (best["label"] or "(base model)"))
        feedback.pushInfo("  training:   %s = %.4g (Q1 %.4g, Q3 %.4g), %d leg(s)"
                          ", %d without path"
                          % (metric_name, best["train"]["median"],
                             best["train"]["q1"], best["train"]["q3"],
                             best["train"]["n"], best["train"]["missing"]))
        if n_valid:
            feedback.pushInfo(
                "  validation: %s = %.4g (Q1 %.4g, Q3 %.4g), %d leg(s), %d "
                "without path"
                % (metric_name, best["valid"]["median"], best["valid"]["q1"],
                   best["valid"]["q3"], best["valid"]["n"],
                   best["valid"]["missing"]))

        paths_id = self._write_best_paths(
            parameters, context, dem_layer.crs(), legs, best)
        if paths_id is not None:
            outputs[self.BEST_PATHS] = paths_id
        return outputs

    def _write_results(self, parameters, context, spec, results):
        fields = QgsFields()
        fields.append(QgsField("rank", _FIELD_INT))
        fields.append(QgsField("params", _FIELD_STRING))
        for key, values in spec.items():
            fields.append(QgsField(
                key, _FIELD_STRING if key == "cost_fn" else _FIELD_DOUBLE))
        for prefix in ("train", "valid"):
            for name, _ in _STATS:
                ftype = _FIELD_INT if name in ("n", "missing") else _FIELD_DOUBLE
                fields.append(QgsField("%s_%s" % (prefix, name), ftype))
        (sink, dest_id) = self.parameterAsSink(
            parameters, self.OUTPUT, context, fields, QgsWkbTypes.NoGeometry)
        for r in results:
            attrs = [r["rank"], r["label"]]
            attrs += [r["params"][key] for key in spec]
            for prefix in ("train", "valid"):
                s = r[prefix]
                for name, key in _STATS:
                    value = s[key]
                    if key == "median_nda_m":
                        value = value / 1000.0
                    attrs.append(int(value) if name in ("n", "missing")
                                 else float(value))
            feat = QgsFeature(fields)
            feat.setAttributes(attrs)
            sink.addFeature(feat)
        return dest_id

    def _write_best_paths(self, parameters, context, crs, legs, best):
        fields = QgsFields()
        fields.append(QgsField("leg_fid", _FIELD_INT))
        fields.append(QgsField("set", _FIELD_STRING))
        fields.append(QgsField("cost", _FIELD_DOUBLE))
        for name, _ in _LEG_FIELDS:
            fields.append(QgsField(name, _FIELD_DOUBLE))
        (sink, dest_id) = self.parameterAsSink(
            parameters, self.BEST_PATHS, context, fields,
            QgsWkbTypes.LineString, crs)
        if sink is None:
            return None
        train = [leg for leg in legs if leg["set"] == "train"]
        valid = [leg for leg in legs if leg["set"] == "valid"]
        for group, results in ((train, best["train_legs"]),
                               (valid, best["valid_legs"])):
            for leg, res in zip(group, results or []):
                if res is None:
                    continue
                feat = QgsFeature(fields)
                feat.setGeometry(QgsGeometry.fromPolylineXY(
                    [QgsPointXY(x, y) for x, y in res["xy"]]))
                feat.setAttributes(
                    [leg["fid"], leg["set"], res["cost"]]
                    + [float(res["metrics"][key]) for _, key in _LEG_FIELDS])
                sink.addFeature(feat)
        return dest_id

    def name(self):
        return "calibratecostmodel"

    def displayName(self):
        return "Calibrate cost model against reference routes"

    def group(self):
        return "Validation"

    def groupId(self):
        return "validation"

    def shortHelpString(self):
        return ("Finds the cost-model parameters that best reproduce known "
                "route legs, by trying every combination in a parameter grid "
                "(automating the trial-and-error calibration of Manière, Crépy "
                "& Redon 2021). Each candidate is scored on the TRAINING legs "
                "with the chosen fit measure (median normalized deviation "
                "area, median PDI or median buffer overlap; ties broken by the "
                "mean); the same measure on the VALIDATION legs is reported "
                "but not used for ranking. In the results table, *_median, "
                "*_q1 and *_q3 are in the measure's unit (metres for NDA and "
                "PDI, % for overlap); *_nda_km2_km is in km²/km."
                "\n\nGrid syntax: one 'key = value, value, …' per line or "
                "separated by ';'. Keys: critical_slope, critical_up, "
                "critical_down (rise/run fractions, 0.08 = 8 %), mass, load, "
                "terrain, velocity; w1, w2, … for the weights of the penalty "
                "rasters (combined additively, 1 + sum w*(r - 1)); cost_fn "
                "with registry keys (e.g. herzog_vehicle, wheeled, tobler). "
                "Example: critical_slope = 0.06, 0.08, 0.10, 0.12; w1 = 1, 2."
                "\n\nOutputs: a ranked table of all candidates (training and "
                "validation statistics) and, optionally, the best candidate's "
                "paths with per-leg metrics. Candidates that leave a training "
                "leg without a path rank last. Leg ends in impassable cells "
                "are judged with the base model.\n\nThe best training fit is "
                "optimistic — judge it on the validation legs, keep the grid "
                "small, and treat the calibrated values as relative weights "
                "for the region and legs they were fitted to. Runtime grows "
                "with candidates × legs × DEM size.")

    def createInstance(self):
        return CalibrationAlgorithm()
