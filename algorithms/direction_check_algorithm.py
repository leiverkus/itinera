# -*- coding: utf-8 -*-
"""Direction check: least-cost path A→B versus B→A, with divergence metrics."""

from qgis.core import (
    QgsProcessingAlgorithm, QgsProcessingParameterRasterLayer,
    QgsProcessingParameterFeatureSource, QgsProcessingParameterEnum,
    QgsProcessingParameterFeatureSink, QgsProcessingParameterNumber,
    QgsProcessing, QgsFeatureRequest, QgsFeature, QgsFields, QgsField,
    QgsGeometry, QgsPointXY, QgsWkbTypes,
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
from ..core.direction import direction_check
from ..core.expression import parse_cost_formula, is_symmetric_formula
from ..core.slope_table import make_slope_table_cost
from ..core import cost_functions as cf
from ._raster_params import (
    load_aligned_raster, load_metric_grid, warn_if_large,
)
from ._points import (
    make_transform, feature_xy, source_to_nodes, add_snap_params,
    make_point_resolver,
)
from ._cost_params import add_cost_params, read_cost_params

# Per-pair metrics written to both features of a pair, in this order.
_METRICS = [("cost_ratio", "cost_ratio"),
            ("shared_pct", "shared_cells_pct"),
            ("overlap_pct", "overlap_pct"),
            ("max_sep_m", "max_separation_m"),
            ("pdi", "pdi")]


class DirectionCheckAlgorithm(QgsProcessingAlgorithm):
    DEM = "DEM"
    ORIGIN = "ORIGIN"
    DEST = "DEST"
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
            self.ORIGIN, "Point A (origin)", [QgsProcessing.TypeVectorPoint]))
        self.addParameter(QgsProcessingParameterFeatureSource(
            self.DEST, "Point(s) B (destinations)",
            [QgsProcessing.TypeVectorPoint]))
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
            self.OUTPUT, "Forward and reverse paths",
            QgsProcessing.TypeVectorLine))

    def processAlgorithm(self, parameters, context, feedback):
        dem_layer = self.parameterAsRasterLayer(parameters, self.DEM, context)
        origin_src = self.parameterAsSource(parameters, self.ORIGIN, context)
        dest_src = self.parameterAsSource(parameters, self.DEST, context)
        fn_idx = self.parameterAsEnum(parameters, self.COST_FN, context)
        nb = self._NEIGHBOUR_VALS[
            self.parameterAsEnum(parameters, self.NEIGHBOURS, context)]
        buffer_m = self.parameterAsDouble(parameters, self.BUFFER, context)

        grid = load_metric_grid(dem_layer, feedback.pushWarning)
        fn_key = cf.COST_FUNCTION_KEYS[fn_idx]
        cost_fn = cf.COST_FUNCTIONS[fn_key]
        if fn_key in cf.SYMMETRIC_COST_FUNCTIONS:
            feedback.pushInfo(
                "%s is symmetric: both directions give the same cost and, "
                "barring ties, the same path." % cf.COST_FUNCTION_LABELS[fn_idx])
        cost_params = read_cost_params(self, parameters, context)
        if fn_key == "custom_formula" and cost_params.get("formula"):
            if is_symmetric_formula(parse_cost_formula(cost_params["formula"])):
                feedback.pushInfo("The custom formula is symmetric in s: both "
                                  "directions give the same cost.")
        if fn_key == "slope_table" and cost_params.get("table"):
            if make_slope_table_cost(cost_params["table"],
                                     unit=cost_params["table_unit"]).symmetric:
                feedback.pushInfo("The slope-cost table is symmetric: both "
                                  "directions give the same cost.")
        multiplier = load_aligned_raster(
            self.parameterAsRasterLayer(parameters, self.MULTIPLIER, context),
            grid, dem_layer.crs(), "Barrier/multiplier raster")

        warn_if_large(grid, nb, feedback)
        feedback.pushInfo("Building conductance matrix …")
        matrix, rows, cols = build_conductance(
            grid.array, grid.cellsize, cost_fn, neighbours=nb,
            multiplier=multiplier, cost_params=cost_params)

        tc = context.transformContext()
        dem_crs = dem_layer.crs()
        origin = source_to_nodes(
            origin_src, grid, cols,
            make_transform(origin_src.sourceCrs(), dem_crs, tc),
            first_only=True)
        if origin is None:
            raise ValueError("Point A is outside the DEM extent.")
        resolve = make_point_resolver(
            self, parameters, context, matrix, cols, grid.cellsize)
        origin, _ = resolve.require(origin, "Point A", feedback)

        fields = QgsFields()
        fields.append(QgsField("dest_id", _FIELD_INT))
        fields.append(QgsField("direction", _FIELD_STRING))
        fields.append(QgsField("cost", _FIELD_DOUBLE))
        for name, _ in _METRICS:
            fields.append(QgsField(name, _FIELD_DOUBLE))
        (sink, dest_id) = self.parameterAsSink(
            parameters, self.OUTPUT, context, fields,
            QgsWkbTypes.LineString, dem_crs)

        dest_xform = make_transform(dest_src.sourceCrs(), dem_crs, tc)
        dests = list(dest_src.getFeatures(QgsFeatureRequest()))
        for i, feat in enumerate(dests):
            if feedback.isCanceled():
                break
            x, y = feature_xy(feat, dest_xform)
            r, c = grid.xy_to_rowcol(x, y)
            if not grid.in_bounds(r, c):
                feedback.pushWarning("Point B %d outside DEM – skipped." % i)
                continue
            node, _ = resolve(r * cols + c, "Point B %d" % i, feedback)
            if node is None:
                feedback.pushWarning(resolve.last_error + " Skipped.")
                continue

            res = direction_check(matrix, origin, node, cols, grid.cellsize,
                                  buffer_distance=buffer_m)
            if not res["forward_nodes"] or not res["reverse_nodes"]:
                feedback.pushWarning(
                    "No path between A and B %d in at least one direction."
                    % i)
                continue

            feedback.pushInfo(
                "B %d: cost A→B %.1f, B→A %.1f (ratio %.3f); shared cells "
                "%.1f %%, within %g m of each other %.1f %%, max separation "
                "%.0f m, PDI %.1f%s"
                % (i, res["forward_cost"], res["reverse_cost"],
                   res["cost_ratio"], res["shared_cells_pct"], buffer_m,
                   res["overlap_pct"], res["max_separation_m"], res["pdi"],
                   " — identical paths" if res["identical"] else ""))

            metrics = [float(res[key]) for _, key in _METRICS]
            for label, nodes, cost in (
                    ("A->B", res["forward_nodes"], res["forward_cost"]),
                    ("B->A", res["reverse_nodes"], res["reverse_cost"])):
                points = [QgsPointXY(*grid.rowcol_to_xy(*divmod(n, cols)))
                          for n in nodes]
                out = QgsFeature(fields)
                out.setGeometry(QgsGeometry.fromPolylineXY(points))
                out.setAttributes([i, label, float(cost)] + metrics)
                sink.addFeature(out)
            feedback.setProgress(100 * (i + 1) / max(len(dests), 1))

        return {self.OUTPUT: dest_id}

    def name(self):
        return "directioncheck"

    def displayName(self):
        return "Direction check (A→B vs B→A)"

    def group(self):
        return "Paths"

    def groupId(self):
        return "paths"

    def shortHelpString(self):
        return ("Computes the least-cost path from A to each B and the path "
                "back from B to A, and reports how far they diverge. With "
                "anisotropic cost functions the two can differ in cost and in "
                "course — most strongly with the Wheeled and Pack animal "
                "presets — so a single-direction path can mislead for routes "
                "used both ways. Output: both paths per B (direction 'A->B' / "
                "'B->A', cost) with the pair's metrics: cost_ratio (B→A / "
                "A→B), shared_pct (cells on both paths / cells on either), "
                "overlap_pct (share of path length within the buffer distance "
                "of the other path, averaged over both), max_sep_m (largest "
                "distance between the paths) and pdi (Path Deviation Index). "
                "A summary per B is written to the log.")

    def createInstance(self):
        return DirectionCheckAlgorithm()
