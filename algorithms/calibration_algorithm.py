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

from ..core.calibration import (
    MIN_UNITS, calibrate, expand_grid, open_hypotheses, parse_grid_spec,
)
from ..core.snap import passable_by_data
from ..core import cost_functions as cf
from ._raster_params import (
    load_aligned_raster, load_metric_grid, warn_if_large,
)
from ._points import make_transform, add_snap_params, make_point_resolver
from ._legs import read_legs
from ._cost_params import add_cost_params, read_cost_params
from ._penalty import add_neutral_param, read_neutral, report_neutral
from ._dem_variants import add_dem_variant_params, read_dem_variants

_OBJECTIVE_KEYS = ["nda", "pdi", "overlap"]
_OBJECTIVE_LABELS = ["Median normalized deviation area (lower is better)",
                     "Median PDI (lower is better)",
                     "Median buffer overlap (higher is better)"]
_OBJECTIVE_UNITS = ["m (/1000 = km²/km)", "m", "%"]

# (output field, summary key) written for the training and validation sets.
_STATS = [("n", "n"), ("missing", "missing"), ("median", "median"),
          ("q1", "q1"), ("q3", "q3"),
          ("nda_km2_km", "median_nda_m"), ("overlap", "median_overlap_pct"),
          ("pdi", "median_pdi"), ("max_dev_m", "median_max_dev_m")]

# The same over DEM variants (spread of the set's median; share ranked first).
_VARIANT_STATS = [("mean", "mean"), ("p05", "p05"), ("p95", "p95"),
                  ("first_pct", "first"), ("missing", "missing")]

# Per-leg fields of the best model's paths.
_LEG_FIELDS = [("ref_len_m", "reference_length"),
               ("lcp_len_m", "modelled_length"),
               ("len_diff_m", "length_diff"),
               ("pdi", "pdi"), ("nda_m", "nda_m"),
               ("nda_km2_km", "nda_km2_per_km"),
               ("overlap_pct", "overlap_pct"),
               ("max_dev_m", "max_dev_m")]


class CalibrationAlgorithm(QgsProcessingAlgorithm):
    DEM = "DEM"
    LEGS = "LEGS"
    SET_FIELD = "SET_FIELD"
    TRAIN_VALUE = "TRAIN_VALUE"
    UNIT_FIELD = "UNIT_FIELD"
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
        self.addParameter(QgsProcessingParameterField(
            self.UNIT_FIELD, "Road field (legs of one road count as one "
            "observation when candidates are compared; optional)",
            parentLayerParameterName=self.LEGS, optional=True))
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
            "combined as 1 + sum w*(r - zero))",
            layerType=QgsProcessing.TypeRaster, optional=True))
        add_neutral_param(
            self, "Value of the penalty rasters meaning no extra cost (zero; "
            "one number, or one per raster)")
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
        add_dem_variant_params(self)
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
        unit_fields = self.parameterAsFields(
            parameters, self.UNIT_FIELD, context)
        unit_field = unit_fields[0] if unit_fields else None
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

        def read_penalty(grid_):
            return [
                load_aligned_raster(layer, grid_, dem_layer.crs(),
                                    "Penalty raster %d" % (i + 1))
                for i, layer in enumerate(self.parameterAsLayerList(
                    parameters, self.PENALTY_LAYERS, context) or [])]

        penalty = read_penalty(grid)
        neutral = read_neutral(self, parameters, context, len(penalty),
                               feedback)
        report_neutral(penalty, neutral, feedback)

        spec = parse_grid_spec(
            self.parameterAsString(parameters, self.GRID, context),
            n_layers=len(penalty))
        candidates = expand_grid(spec)

        xform = make_transform(
            legs_src.sourceCrs(), dem_layer.crs(), context.transformContext())

        def legs_on(grid_, multiplier_, penalty_):
            """Read the legs on one DEM grid.

            Whether a leg end is usable is read from the rasters, not from
            a cost model, so all candidates get the same legs in whatever
            order they are listed. A candidate that cannot leave a leg end
            has a missing path there.
            """
            warn_if_large(grid_, nb, feedback)
            passable = passable_by_data(
                grid_.array, grid_.cellsize, neighbours=nb,
                multiplier=multiplier_, layers=penalty_)
            resolve = make_point_resolver(
                self, parameters, context, None, grid_.cols, grid_.cellsize,
                passable=passable)
            return read_legs(legs_src, grid_, grid_.cols, xform, resolve,
                             feedback,
                             set_field=set_field,
                             train_value=train_value if set_field else None,
                             unit_field=unit_field)

        def prepare(vgrid):
            mult = load_aligned_raster(
                self.parameterAsRasterLayer(
                    parameters, self.MULTIPLIER, context),
                vgrid, dem_layer.crs(), "Fixed multiplier raster")
            layers = read_penalty(vgrid)
            return {"legs": legs_on(vgrid, mult, layers), "multiplier": mult,
                    "penalty_layers": layers}

        legs = legs_on(grid, multiplier, penalty)
        legs, variants, n_var = read_dem_variants(
            self, parameters, context, feedback, grid, dem_layer.crs(), legs,
            prepare)
        n_train = sum(1 for leg in legs if leg["set"] == "train")
        n_valid = len(legs) - n_train
        feedback.pushInfo(
            "%d candidate(s) × %d training + %d validation leg(s)%s; ranking "
            "by %s on the training legs …"
            % (len(candidates), n_train, n_valid,
               " × (main DEM + %d DEM variants)" % n_var if n_var else "",
               objective))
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
            buffer_distance=buffer_m, progress=progress,
            variants=variants, n_variants=n_var,
            neutral=neutral if penalty else None)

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

        if best["variants"] is not None:
            self._log_variants(results, metric_name, feedback)

        self._log_separability(results, fn_key, unit_field, feedback)

        paths_id = self._write_best_paths(
            parameters, context, dem_layer.crs(), legs, best)
        if paths_id is not None:
            outputs[self.BEST_PATHS] = paths_id
        return outputs

    @staticmethod
    def _log_separability(results, fn_key, unit_field, feedback):
        """Warn where the legs cannot tell the candidates apart."""
        for name, label in (("train", "training"), ("valid", "validation")):
            found = open_hypotheses(results, name=name, cost_fn=fn_key)
            if found is None:
                continue
            if name == "train" and not unit_field:
                feedback.pushInfo(
                    "No road field: every leg counts as an independent "
                    "observation. Stages of one road, or both directions of "
                    "a leg, then make the comparison look too certain.")
            unit = "road(s)" if unit_field else "leg(s)"
            best = found["best"] or "(base model)"
            no_path = found["n_no_path"]
            if found["n_open"] == 1:
                how = []
                tested = found["n_total"] - 1 - no_path
                if tested:
                    how.append("%d by the fit (90 %% interval, %d %s)"
                               % (tested, found["n_units"], unit))
                if no_path:
                    how.append("%d by missing paths (they leave legs without "
                               "a path, it does not; no interval computed)"
                               % no_path)
                feedback.pushInfo(
                    "The %s legs separate %s from all other candidates: %s."
                    % (label, best, ", ".join(how)))
                continue
            # Say it in every case: these were ruled out without an interval.
            ruled_out = (
                " %d further candidate(s) are ruled out by missing paths (they "
                "leave legs without a path, %s does not; no interval computed)."
                % (no_path, best)) if no_path else ""
            if not found["testable"]:
                feedback.pushWarning(
                    "The %s legs are too few to tell %s apart: "
                    "%d independent %s with a path, at least %d are needed.%s"
                    % (label, "the other candidates" if no_path
                       else "the candidates", found["n_units"], unit,
                       MIN_UNITS, ruled_out))
                continue
            what = []
            if any("cost_fn" in r["params"] for r in results):
                what.append("cost functions of the group(s) %s"
                            % ", ".join(found["groups"]))
            what += ["%s from %g to %g" % (key, low, high)
                     for key, (low, high) in found["ranges"].items()]
            feedback.pushWarning(
                "The %s legs cannot tell %d of the %d other candidates from "
                "their best one, %s (90 %% interval, %d %s). Still possible: "
                "%s. The first place alone is no evidence for one of them.%s"
                % (label, found["n_open"] - 1, found["n_total"] - 1, best,
                   found["n_units"], unit, "; ".join(what), ruled_out))

    @staticmethod
    def _log_variants(results, metric_name, feedback):
        n = results[0]["variants"]["n"]
        feedback.pushInfo(
            "Over %d DEM variant(s), %s as mean [5th–95th percentile] and "
            "share of the variants ranked first:" % (n, metric_name))
        for r in results[:10]:
            for name, label in (("train", "training"),
                                ("valid", "validation")):
                v = r["variants"][name]
                if v["n"]:
                    feedback.pushInfo(
                        "  %s — %s: %.4g [%.4g–%.4g], first in %.0f %%"
                        % (r["label"], label, v["mean"], v["p05"], v["p95"],
                           100 * v["first"]))
        if len(results) > 10:
            feedback.pushInfo("  … (%d more in the results table)"
                              % (len(results) - 10))
        if len(results) > 1 and results[0]["variants"]["train"]["first"] < 0.9:
            feedback.pushWarning(
                "The best candidate is first on the training legs in only "
                "%.0f %% of the DEM variants: the ranking depends on the "
                "elevation model."
                % (100 * results[0]["variants"]["train"]["first"]))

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
        with_variants = results[0]["variants"] is not None
        if with_variants:
            fields.append(QgsField("dem_n", _FIELD_INT))
            for prefix in ("train", "valid"):
                for name, _ in _VARIANT_STATS:
                    fields.append(QgsField(
                        "%s_dem_%s" % (prefix, name),
                        _FIELD_INT if name == "missing" else _FIELD_DOUBLE))
        for prefix in ("train", "valid"):
            fields.append(QgsField("%s_separable" % prefix, _FIELD_STRING))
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
            if with_variants:
                attrs.append(r["variants"]["n"])
                for prefix in ("train", "valid"):
                    v = r["variants"][prefix]
                    for name, key in _VARIANT_STATS:
                        if name == "missing":
                            attrs.append(int(v[key]))
                        elif not v["n"]:
                            attrs.append(None)
                        else:
                            attrs.append(float(v[key]) * (
                                100.0 if name == "first_pct" else 1.0))
            for prefix in ("train", "valid"):
                test = r["separability"][prefix]
                if not r[prefix]["n"] and not r[prefix]["missing"]:
                    attrs.append(None)          # no legs in this set
                elif test["best"]:
                    attrs.append("best")
                elif test["separable"] is None:
                    attrs.append("too few legs")
                else:
                    attrs.append("yes" if test["separable"] else "no")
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
                "critical_down, max_slope (rise/run fractions, 0.08 = 8 %), "
                "mass, load, "
                "terrain, velocity; w1, w2, … for the weights of the penalty "
                "rasters (combined additively, 1 + sum w*(r - zero), where "
                "zero is the value meaning no extra cost, 0 unless you change "
                "it; a wrong one gives wrong weights, even if the paths fit "
                "perfectly); cost_fn "
                "with registry keys (e.g. herzog_vehicle, wheeled, tobler). "
                "Example: critical_slope = 0.06, 0.08, 0.10, 0.12; w1 = 1, 2."
                "\n\nOutputs: a ranked table of all candidates (training and "
                "validation statistics) and, optionally, the best candidate's "
                "paths with per-leg metrics. Candidates that leave a training "
                "leg without a path rank last. Whether a leg end lies in an "
                "impassable cell is judged from the rasters (NoData, barrier "
                "<= 0), not from a cost model, so every candidate is scored on "
                "the same legs."
                "\n\nA first place can be a matter of chance. The legs are "
                "therefore resampled 1000 times, and *_separable says whether "
                "a candidate fits worse than the best one of that set over "
                "the whole 90 % interval ('yes'), cannot be told from it "
                "('no'), or whether there are 'too few legs' (fewer than 6). "
                "The log names what remains possible, e.g. both time- and "
                "energy-based cost functions. Set the road field if several "
                "legs belong to one road or both directions of a leg are "
                "included. The ranking is not affected."
                "\n\nWith few legs the ranking can depend on details of the "
                "DEM. The advanced options repeat the calibration on "
                "stochastic realisations of the DEM (simulated vertical "
                "error) or on alternative DEMs; candidates are then ranked by "
                "the mean of the training median over these DEMs, and the "
                "*_dem_* columns give its spread and the share of DEMs in "
                "which a candidate ranks first."
                "\n\nThe best training fit is "
                "optimistic — judge it on the validation legs, keep the grid "
                "small, and treat the calibrated values as relative weights "
                "for the region and legs they were fitted to. Runtime grows "
                "with candidates × legs × DEM size × number of DEMs.")

    def createInstance(self):
        return CalibrationAlgorithm()
