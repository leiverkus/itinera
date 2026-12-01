# -*- coding: utf-8 -*-
"""Least-cost path between an origin and one or more destinations."""

from qgis.core import (
    QgsProcessingAlgorithm, QgsProcessingParameterRasterLayer,
    QgsProcessingParameterFeatureSource, QgsProcessingParameterEnum,
    QgsProcessingParameterFeatureSink, QgsProcessing, QgsFeatureRequest,
    QgsProcessingParameterBoolean, QgsProcessingParameterNumber,
    QgsFeature, QgsFields, QgsField, QgsGeometry, QgsPointXY, QgsWkbTypes,
)
from qgis.PyQt.QtCore import QT_VERSION

# Field types: QGIS 4 / Qt6 dropped QVariant.Int and uses QMetaType; QGIS 3 /
# Qt5 still expects QVariant. Pick the right one for the running Qt version.
if QT_VERSION >= 0x060000:
    from qgis.PyQt.QtCore import QMetaType
    _FIELD_INT, _FIELD_DOUBLE = QMetaType.Type.Int, QMetaType.Type.Double
else:
    from qgis.PyQt.QtCore import QVariant
    _FIELD_INT, _FIELD_DOUBLE = QVariant.Int, QVariant.Double

from ..core.conductance import build_conductance
from ..core.lcp import least_cost_path
from ..core.snap import passable_nodes, snap_to_passable
from ..core import cost_functions as cf
from ._raster_params import (
    load_aligned_raster, load_metric_grid, warn_if_large,
)
from ._points import make_transform, feature_xy, source_to_nodes
from ._cost_params import add_cost_params, read_cost_params


class LcpAlgorithm(QgsProcessingAlgorithm):
    DEM = "DEM"
    ORIGIN = "ORIGIN"
    DEST = "DEST"
    COST_FN = "COST_FN"
    NEIGHBOURS = "NEIGHBOURS"
    MULTIPLIER = "MULTIPLIER"
    SNAP = "SNAP"
    MAX_SNAP = "MAX_SNAP"
    OUTPUT = "OUTPUT"

    _NEIGHBOUR_VALS = [4, 8, 16]

    def initAlgorithm(self, config=None):
        self.addParameter(QgsProcessingParameterRasterLayer(
            self.DEM, "Digital Elevation Model"))
        self.addParameter(QgsProcessingParameterFeatureSource(
            self.ORIGIN, "Origin point", [QgsProcessing.TypeVectorPoint]))
        self.addParameter(QgsProcessingParameterFeatureSource(
            self.DEST, "Destination point(s)",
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
        self.addParameter(QgsProcessingParameterBoolean(
            self.SNAP,
            "Move points in impassable cells to the nearest passable cell",
            defaultValue=False))
        max_snap = QgsProcessingParameterNumber(
            self.MAX_SNAP,
            "Maximum move distance [m] (0 = unlimited)",
            type=QgsProcessingParameterNumber.Double,
            defaultValue=0.0, minValue=0.0)
        max_snap.setFlags(
            max_snap.flags() | QgsProcessingParameterNumber.FlagAdvanced)
        self.addParameter(max_snap)
        self.addParameter(QgsProcessingParameterFeatureSink(
            self.OUTPUT, "Least-cost path(s)",
            QgsProcessing.TypeVectorLine))

    def processAlgorithm(self, parameters, context, feedback):
        dem_layer = self.parameterAsRasterLayer(parameters, self.DEM, context)
        origin_src = self.parameterAsSource(parameters, self.ORIGIN, context)
        dest_src = self.parameterAsSource(parameters, self.DEST, context)
        fn_idx = self.parameterAsEnum(parameters, self.COST_FN, context)
        nb = self._NEIGHBOUR_VALS[
            self.parameterAsEnum(parameters, self.NEIGHBOURS, context)]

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

        tc = context.transformContext()
        dem_crs = dem_layer.crs()
        origin_node = source_to_nodes(
            origin_src, grid, cols,
            make_transform(origin_src.sourceCrs(), dem_crs, tc),
            first_only=True)
        if origin_node is None:
            raise ValueError("Origin point is outside the DEM extent.")

        snap = self.parameterAsBoolean(parameters, self.SNAP, context)
        max_snap_m = self.parameterAsDouble(parameters, self.MAX_SNAP, context)
        passable = passable_nodes(matrix)
        resolve = _Resolver(passable, cols, grid.cellsize, snap, max_snap_m)

        origin_node, origin_shift = resolve(origin_node, "Origin point",
                                            feedback)
        if origin_node is None:
            raise ValueError(resolve.last_error)

        fields = QgsFields()
        fields.append(QgsField("dest_id", _FIELD_INT))
        fields.append(QgsField("cost", _FIELD_DOUBLE))
        fields.append(QgsField("origin_shift_m", _FIELD_DOUBLE))
        fields.append(QgsField("dest_shift_m", _FIELD_DOUBLE))
        (sink, dest_id) = self.parameterAsSink(
            parameters, self.OUTPUT, context, fields,
            QgsWkbTypes.LineString, grid_crs(dem_layer))

        dest_xform = make_transform(dest_src.sourceCrs(), dem_crs, tc)
        dests = list(dest_src.getFeatures(QgsFeatureRequest()))
        for i, feat in enumerate(dests):
            x, y = feature_xy(feat, dest_xform)
            r, c = grid.xy_to_rowcol(x, y)
            if not grid.in_bounds(r, c):
                feedback.pushWarning("Destination %d outside DEM – skipped." % i)
                continue
            dest_node, dest_shift = resolve(
                r * cols + c, "Destination %d" % i, feedback)
            if dest_node is None:
                feedback.pushWarning(resolve.last_error + " Skipped.")
                continue

            path_nodes, total = least_cost_path(matrix, origin_node, dest_node)
            if not path_nodes:
                feedback.pushWarning("No path to destination %d." % i)
                continue

            points = []
            for node in path_nodes:
                pr, pc = divmod(node, cols)
                x, y = grid.rowcol_to_xy(pr, pc)
                points.append(QgsPointXY(x, y))

            out_feat = QgsFeature(fields)
            out_feat.setGeometry(QgsGeometry.fromPolylineXY(points))
            out_feat.setAttributes(
                [i, float(total), origin_shift, dest_shift])
            sink.addFeature(out_feat)
            feedback.setProgress(100 * (i + 1) / max(len(dests), 1))

        return {self.OUTPUT: dest_id}

    def name(self):
        return "leastcostpath"

    def displayName(self):
        return "Least-cost path"

    def group(self):
        return "Paths"

    def groupId(self):
        return "paths"

    def shortHelpString(self):
        return ("Computes anisotropic least-cost path(s) from one origin to "
                "one or more destinations. Output is a line layer with the "
                "accumulated cost per path. Points in impassable cells "
                "(NoData, barrier <= 0) are named in the log; optionally they "
                "are moved to the nearest passable cell, and the move is "
                "stored per path (origin_shift_m, dest_shift_m). "
                "Anisotropic cost functions make the result direction-dependent: "
                "the path from A to B can differ from the path from B to A "
                "(most strongly with the Wheeled and Pack animal presets, whose "
                "uphill and downhill thresholds differ). Swap origin and "
                "destination to check.")

    def createInstance(self):
        return LcpAlgorithm()


class _Resolver:
    """Check a point's cell is passable; optionally snap it, logging the move.

    Calling it returns ``(node, shift_m)``; ``node`` is None when the point
    cannot be used, with the reason in ``last_error``.
    """

    def __init__(self, passable, cols, cellsize, snap, max_snap_m):
        self.passable = passable
        self.cols = cols
        self.cellsize = cellsize
        self.snap = snap
        self.max_cells = max_snap_m / cellsize if max_snap_m > 0 else None
        self.last_error = ""

    def __call__(self, node, label, feedback):
        if self.passable[node]:
            return node, 0.0
        r, c = divmod(node, self.cols)
        if not self.snap:
            self.last_error = (
                "%s lies in an impassable cell (row %d, col %d: NoData or "
                "barrier). Move it, or enable 'Move points in impassable "
                "cells to the nearest passable cell'." % (label, r, c))
            return None, 0.0
        [(new, shift)] = snap_to_passable(
            self.passable, self.cols, [node], self.max_cells)
        shift_m = float(shift) * self.cellsize
        if new is None:
            self.last_error = (
                "%s lies in an impassable cell (row %d, col %d) and no "
                "passable cell is within the maximum move distance."
                % (label, r, c))
            return None, 0.0
        feedback.pushInfo("%s moved %.1f m to the nearest passable cell."
                          % (label, shift_m))
        return new, shift_m


def grid_crs(layer):
    return layer.crs()
