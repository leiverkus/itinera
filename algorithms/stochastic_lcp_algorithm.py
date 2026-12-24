# -*- coding: utf-8 -*-
"""Stochastic least-cost path: probabilistic corridor over N realisations."""

from qgis.core import (
    QgsProcessingAlgorithm, QgsProcessingParameterRasterLayer,
    QgsProcessingParameterFeatureSource, QgsProcessingParameterEnum,
    QgsProcessingParameterNumber, QgsProcessingParameterRasterDestination,
    QgsProcessingParameterString, QgsProcessing,
    QgsProcessingParameterFeatureSink, QgsFeature, QgsFields, QgsField,
    QgsGeometry, QgsPointXY, QgsWkbTypes,
)
from qgis.PyQt.QtCore import QT_VERSION
import numpy as np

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

from ..core.stochastic import stochastic_lcp
from ..core.conductance import build_conductance
from ..core.snap import passable_nodes
from ..core import cost_functions as cf
from ._raster_params import (
    load_aligned_raster, load_metric_grid, warn_if_large,
)
from ._points import (
    make_transform, source_to_nodes, add_snap_params, make_point_resolver,
)
from ._cost_params import add_cost_params, read_cost_params


class StochasticLcpAlgorithm(QgsProcessingAlgorithm):
    DEM = "DEM"
    ORIGIN = "ORIGIN"
    DEST = "DEST"
    COST_FN = "COST_FN"
    COST_WEIGHTS = "COST_WEIGHTS"
    PARAM_JITTER = "PARAM_JITTER"
    NEIGHBOURS = "NEIGHBOURS"
    MULTIPLIER = "MULTIPLIER"
    N_ITER = "N_ITER"
    TOL = "TOL"
    CONV_METHOD = "CONV_METHOD"
    MIN_ITER = "MIN_ITER"
    RMSE = "RMSE"
    AUTOCORR = "AUTOCORR"
    MODEL = "MODEL"
    NUGGET = "NUGGET"
    DROP_FRACTION = "DROP_FRACTION"
    SEED = "SEED"
    OUTPUT = "OUTPUT"
    PATHS = "PATHS"

    _CONV_METHODS = ["stabilisation", "precision"]

    _NEIGHBOUR_VALS = [4, 8, 16]
    _ERROR_MODELS = ["exponential", "spherical", "gaussian", "gaussian_filter"]
    _MODEL_LABELS = ["Exponential (variogram)", "Spherical (variogram)",
                     "Gaussian (variogram)", "Gaussian filter (fast)"]

    def initAlgorithm(self, config=None):
        self.addParameter(QgsProcessingParameterRasterLayer(
            self.DEM, "Digital Elevation Model"))
        self.addParameter(QgsProcessingParameterFeatureSource(
            self.ORIGIN, "Origin point", [QgsProcessing.TypeVectorPoint]))
        self.addParameter(QgsProcessingParameterFeatureSource(
            self.DEST, "Destination point(s)",
            [QgsProcessing.TypeVectorPoint]))
        self.addParameter(QgsProcessingParameterEnum(
            self.COST_FN,
            "Cost function(s) to sample (several = mixed, one per iteration)",
            options=cf.COST_FUNCTION_LABELS, allowMultiple=True,
            defaultValue=[0]))
        self.addParameter(QgsProcessingParameterString(
            self.COST_WEIGHTS,
            "Cost-function weights (comma-separated; blank = uniform)",
            defaultValue="", optional=True))
        self.addParameter(QgsProcessingParameterNumber(
            self.PARAM_JITTER,
            "Cost-parameter jitter (±fraction; Pandolf mass/load/terrain, "
            "critical slopes if set)",
            type=QgsProcessingParameterNumber.Double,
            defaultValue=0.0, minValue=0.0, maxValue=1.0))
        add_cost_params(self)
        self.addParameter(QgsProcessingParameterEnum(
            self.NEIGHBOURS, "Neighbourhood",
            options=["4", "8", "16"], defaultValue=1))
        self.addParameter(QgsProcessingParameterRasterLayer(
            self.MULTIPLIER, "Barrier / multiplier raster (optional)",
            optional=True))
        add_snap_params(self)
        self.addParameter(QgsProcessingParameterNumber(
            self.N_ITER, "Maximum iterations",
            type=QgsProcessingParameterNumber.Integer,
            defaultValue=100, minValue=1))
        self.addParameter(QgsProcessingParameterNumber(
            self.TOL, "Convergence tolerance (0 = run all iterations)",
            type=QgsProcessingParameterNumber.Double,
            defaultValue=0.0, minValue=0.0, maxValue=1.0))
        self.addParameter(QgsProcessingParameterEnum(
            self.CONV_METHOD, "Convergence criterion",
            options=["Stabilisation (max probability change)",
                     "Precision (max standard error)"],
            defaultValue=0))
        self.addParameter(QgsProcessingParameterNumber(
            self.MIN_ITER, "Minimum iterations (before convergence checks)",
            type=QgsProcessingParameterNumber.Integer,
            defaultValue=20, minValue=1))
        self.addParameter(QgsProcessingParameterNumber(
            self.RMSE, "DEM vertical RMSE (m, 0 = no DEM error)",
            type=QgsProcessingParameterNumber.Double,
            defaultValue=0.0, minValue=0.0))
        self.addParameter(QgsProcessingParameterNumber(
            self.AUTOCORR, "DEM error autocorrelation range (m)",
            type=QgsProcessingParameterNumber.Double,
            defaultValue=0.0, minValue=0.0))
        self.addParameter(QgsProcessingParameterEnum(
            self.MODEL, "DEM error model", options=self._MODEL_LABELS,
            defaultValue=0))
        self.addParameter(QgsProcessingParameterNumber(
            self.NUGGET, "Nugget (uncorrelated fraction, 0–1; variogram only)",
            type=QgsProcessingParameterNumber.Double,
            defaultValue=0.0, minValue=0.0, maxValue=0.99))
        self.addParameter(QgsProcessingParameterNumber(
            self.DROP_FRACTION, "Random edge-drop fraction (0–1)",
            type=QgsProcessingParameterNumber.Double,
            defaultValue=0.0, minValue=0.0, maxValue=1.0))
        self.addParameter(QgsProcessingParameterNumber(
            self.SEED, "Random seed (optional, for reproducibility)",
            type=QgsProcessingParameterNumber.Integer, optional=True))
        self.addParameter(QgsProcessingParameterRasterDestination(
            self.OUTPUT, "Traversal probability surface"))
        self.addParameter(QgsProcessingParameterFeatureSink(
            self.PATHS, "Individual paths per realisation (optional)",
            QgsProcessing.TypeVectorLine, optional=True,
            createByDefault=False))

    def processAlgorithm(self, parameters, context, feedback):
        dem_layer = self.parameterAsRasterLayer(parameters, self.DEM, context)
        origin_src = self.parameterAsSource(parameters, self.ORIGIN, context)
        dest_src = self.parameterAsSource(parameters, self.DEST, context)
        fn_idxs = self.parameterAsEnums(parameters, self.COST_FN, context)
        if not fn_idxs:
            raise ValueError("Select at least one cost function.")
        nb = self._NEIGHBOUR_VALS[
            self.parameterAsEnum(parameters, self.NEIGHBOURS, context)]
        n_iter = self.parameterAsInt(parameters, self.N_ITER, context)
        tol_param = self.parameterAsDouble(parameters, self.TOL, context)
        tol = tol_param if tol_param > 0 else None
        convergence = self._CONV_METHODS[
            self.parameterAsEnum(parameters, self.CONV_METHOD, context)]
        min_iter = self.parameterAsInt(parameters, self.MIN_ITER, context)
        rmse = self.parameterAsDouble(parameters, self.RMSE, context)
        autocorr = self.parameterAsDouble(parameters, self.AUTOCORR, context)
        error_model = self._ERROR_MODELS[
            self.parameterAsEnum(parameters, self.MODEL, context)]
        nugget = self.parameterAsDouble(parameters, self.NUGGET, context)
        param_jitter = self.parameterAsDouble(
            parameters, self.PARAM_JITTER, context)
        drop = self.parameterAsDouble(parameters, self.DROP_FRACTION, context)
        out_path = self.parameterAsOutputLayer(parameters, self.OUTPUT, context)

        cost_fns = [cf.COST_FUNCTIONS[cf.COST_FUNCTION_KEYS[i]]
                    for i in fn_idxs]
        raw_weights = self.parameterAsString(
            parameters, self.COST_WEIGHTS, context).strip()
        cost_weights = None
        if raw_weights:
            try:
                cost_weights = [float(tok) for tok
                                in raw_weights.replace(";", ",").split(",")
                                if tok.strip()]
            except ValueError:
                raise ValueError("Cost-function weights must be numbers.")
            if any(not np.isfinite(w) for w in cost_weights):
                raise ValueError(
                    "Cost-function weights must be finite numbers "
                    "(no NaN or infinity).")
            if len(cost_weights) != len(cost_fns):
                raise ValueError(
                    "Provide one weight per selected cost function (%d)."
                    % len(cost_fns))
            if min(cost_weights) < 0 or max(cost_weights) <= 0:
                raise ValueError("Cost-function weights must not be negative, "
                                 "and at least one must be above 0.")
        # Positions of the functions that can be drawn; weight 0 never is.
        drawn = [k for k in range(len(cost_fns))
                 if cost_weights is None or cost_weights[k] > 0]

        raw_seed = parameters.get(self.SEED)
        seed = None if raw_seed is None else self.parameterAsInt(
            parameters, self.SEED, context)

        if len(drawn) > 1:
            feedback.pushWarning(
                "%d cost functions selected (%s): each iteration samples one "
                "of them%s, so the corridor mixes these models. If you meant "
                "a single function, deselect the others (the default, "
                "Tobler, stays selected unless you untick it)."
                % (len(drawn),
                   ", ".join(cf.COST_FUNCTION_LABELS[fn_idxs[k]]
                             for k in drawn),
                   " by the given weights" if raw_weights else " uniformly"))

        if (rmse <= 0 and drop <= 0 and len(drawn) == 1
                and param_jitter <= 0):
            feedback.pushWarning(
                "No stochasticity set (RMSE, edge-drop, parameter jitter are 0 "
                "and a single cost function): the result is the deterministic "
                "least-cost path (probability 1 on it).")

        grid = load_metric_grid(dem_layer, feedback.pushWarning)
        cost_fn = cost_fns[drawn[0]]
        cost_params = read_cost_params(self, parameters, context)
        multiplier = load_aligned_raster(
            self.parameterAsRasterLayer(parameters, self.MULTIPLIER, context),
            grid, dem_layer.crs(), "Barrier/multiplier raster")

        tc = context.transformContext()
        dem_crs = dem_layer.crs()
        origin = source_to_nodes(
            origin_src, grid, grid.cols,
            make_transform(origin_src.sourceCrs(), dem_crs, tc),
            first_only=True)
        if origin is None:
            raise ValueError("Origin point is outside the DEM extent.")
        dests = source_to_nodes(
            dest_src, grid, grid.cols,
            make_transform(dest_src.sourceCrs(), dem_crs, tc))
        if not dests:
            raise ValueError("No destination point falls within the DEM extent.")

        # Passability from the unperturbed DEM + barriers (NoData and barrier
        # cells are the same in every realisation; DEM error does not add
        # NoData). A point is usable if any function that can be drawn can use
        # it. Realisations with another function, random edge-dropping, or DEM
        # error with a maximum slope can still cut it off; they then contribute
        # no path, and a warning below counts them.
        passable = np.zeros(grid.array.size, dtype=bool)
        for k in drawn:
            passable |= passable_nodes(build_conductance(
                grid.array, grid.cellsize, cost_fns[k], neighbours=nb,
                multiplier=multiplier, cost_params=cost_params)[0])
        resolve = make_point_resolver(
            self, parameters, context, None, grid.cols, grid.cellsize,
            passable=passable)
        origin, _ = resolve.require(origin, "Origin point", feedback)
        dests, dest_ids = resolve.resolve_many(dests, "Destination %d", feedback)
        if not dests:
            raise ValueError("No usable destination point (all lie in "
                             "impassable cells).")

        rng = np.random.default_rng(seed)
        warn_if_large(grid, nb, feedback)

        path_fields = QgsFields()
        path_fields.append(QgsField("iteration", _FIELD_INT))
        path_fields.append(QgsField("dest_id", _FIELD_INT))
        path_fields.append(QgsField("cost", _FIELD_DOUBLE))
        path_fields.append(QgsField("cost_fn", _FIELD_STRING))
        (paths_sink, paths_id) = self.parameterAsSink(
            parameters, self.PATHS, context, path_fields,
            QgsWkbTypes.LineString, dem_crs)
        fn_labels = [cf.COST_FUNCTION_LABELS[i] for i in fn_idxs]

        def write_path(iteration, dest_pos, nodes, cost, fn_index):
            if not nodes:
                return
            points = [QgsPointXY(*grid.rowcol_to_xy(*divmod(n, grid.cols)))
                      for n in nodes]
            feat = QgsFeature(path_fields)
            feat.setGeometry(QgsGeometry.fromPolylineXY(points))
            feat.setAttributes([iteration, dest_ids[dest_pos], float(cost),
                                fn_labels[fn_index]])
            paths_sink.addFeature(feat)

        def progress(frac):
            feedback.setProgress(100 * frac)
            if feedback.isCanceled():
                raise RuntimeError("Cancelled by user.")

        metric_label = ("max std error" if convergence == "precision"
                        else "max probability change")

        def on_check(iterations, metric, ok):
            feedback.pushInfo("  iter %d: %s = %.4f%s"
                              % (iterations, metric_label, metric,
                                 " (converged)" if ok else ""))

        feedback.pushInfo(
            "Running up to %d stochastic realisations%s …"
            % (n_iter, "" if tol is None
               else " (stop at %s tolerance %g)" % (convergence, tol)))
        prob, _, diag = stochastic_lcp(
            grid.array, grid.cellsize, cost_fn, origin, dests, n_iter, rng,
            rmse=rmse, autocorr_range=autocorr, drop_fraction=drop,
            neighbours=nb, multiplier=multiplier, progress=progress,
            cost_params=cost_params, error_model=error_model, nugget=nugget,
            cost_fns=cost_fns, cost_weights=cost_weights,
            param_jitter=param_jitter, tol=tol, convergence=convergence,
            min_iter=min_iter, on_check=(on_check if tol else None),
            return_diagnostics=True,
            path_callback=write_path if paths_sink is not None else None)

        if diag["converged"]:
            feedback.pushInfo(
                "Converged after %d iterations (%s = %.4f < %g)."
                % (diag["iterations"], metric_label, diag["metric"], tol))
        elif tol is not None:
            feedback.pushWarning(
                "Did not converge within %d iterations (last %s = %.4f)."
                % (n_iter, metric_label, diag["metric"]))
        if diag["n_no_path"]:
            feedback.pushWarning(
                "%d of %d path searches found no path, because the random "
                "errors, a barrier or the slope limit of a cost function "
                "closed every way. They "
                "count as realisations without traversal and lower the "
                "probabilities." % (diag["n_no_path"], diag["n_paths"]))
        feedback.setProgress(100)

        grid.write_like(out_path, prob.reshape(grid.rows, grid.cols))
        outputs = {self.OUTPUT: out_path}
        if paths_sink is not None:
            outputs[self.PATHS] = paths_id
        return outputs

    def name(self):
        return "stochasticlcp"

    def displayName(self):
        return "Stochastic least-cost path (probabilistic corridor)"

    def group(self):
        return "Paths"

    def groupId(self):
        return "paths"

    def shortHelpString(self):
        return ("Monte-Carlo least-cost paths under uncertainty (Lewis 2021). "
                "Each iteration optionally adds a spatially-correlated DEM error "
                "(set RMSE > 0, plus an autocorrelation range) and/or randomly "
                "drops a fraction of edges, then computes the LCP from the "
                "origin to the destination(s). The output is the fraction of "
                "iterations in which each cell lies on a least-cost path — a "
                "probabilistic corridor in [0, 1]. Set a seed for reproducible "
                "runs. Cost scales with the iteration count. Optionally also "
                "outputs every realisation's path as a line layer (iteration, "
                "dest_id, cost, cost_fn) for per-realisation statistics. If "
                "several cost functions are selected, each iteration samples "
                "one, so the corridor mixes them — Tobler is preselected and "
                "stays in the mix unless deselected. "
                "Anisotropic cost functions make the result direction-dependent: "
                "the path from A to B can differ from the path from B to A "
                "(most strongly with the Wheeled and Pack animal presets, whose "
                "uphill and downhill thresholds differ). Swap origin and "
                "destination to check.")

    def createInstance(self):
        return StochasticLcpAlgorithm()
