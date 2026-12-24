# -*- coding: utf-8 -*-
"""Point-layer helpers: CRS-correct mapping of point features to grid nodes.

Point layers, the project and the DEM may sit in different CRSs. These helpers
transform point coordinates into the DEM (raster) CRS before converting them to
row/col indices, so points are not silently mis-placed or reported as "outside
the DEM".
"""

from qgis.core import (
    QgsCoordinateTransform, QgsFeatureRequest, QgsProcessingParameterBoolean,
    QgsPointXY, QgsProcessingParameterNumber,
)
import numpy as np

from ..core.snap import passable_nodes, snap_to_passable
from ..core.validation import join_line_parts

SNAP = "SNAP"
MAX_SNAP = "MAX_SNAP"


class DisjointLineError(ValueError):
    """A multipart line whose parts do not join end to start."""

    def __init__(self):
        super().__init__(
            "the line has several parts that do not join end to start. Merge "
            "them into one line, or split them into separate features")


def feature_line_coords(feature, xform=None):
    """(x, y) vertices of a line feature as an Nx2 array, or None without a line.

    The parts of a multipart line are joined where each starts at the end of the
    one before; otherwise :class:`DisjointLineError` is raised. Coordinates are
    transformed via ``xform`` when given.
    """
    geom = feature.geometry()
    if geom is None or geom.isEmpty():
        return None
    parts = (geom.asMultiPolyline() if geom.isMultipart()
             else [geom.asPolyline()])
    coords = join_line_parts([[(p.x(), p.y()) for p in part]
                              for part in parts])
    if coords is None:
        raise DisjointLineError()
    if len(coords) < 2:
        return None
    if xform is not None:
        points = [xform.transform(QgsPointXY(x, y)) for x, y in coords]
        coords = np.array([[p.x(), p.y()] for p in points], dtype=float)
    return coords


def first_line_coords(source, xform=None):
    """Vertices of the first feature of a vector source that has a line, as
    :func:`feature_line_coords` returns them, or None if there is none."""
    for feat in source.getFeatures(QgsFeatureRequest()):
        coords = feature_line_coords(feat, xform)
        if coords is not None:
            return coords
    return None


def make_transform(source_crs, raster_crs, transform_context):
    """Return a QgsCoordinateTransform source_crs -> raster_crs, or None.

    None is returned when no transform is needed (same/invalid CRS), so callers
    can skip transforming.
    """
    if (source_crs is not None and raster_crs is not None
            and source_crs.isValid() and raster_crs.isValid()
            and source_crs != raster_crs):
        return QgsCoordinateTransform(source_crs, raster_crs, transform_context)
    return None


def feature_xy(feature, xform):
    """(x, y) of a point feature, transformed into the raster CRS if needed."""
    pt = feature.geometry().asPoint()
    if xform is not None:
        pt = xform.transform(pt)
    return pt.x(), pt.y()


def source_to_nodes(source, grid, n_cols, xform, first_only=False):
    """Map a point feature source to grid node indices (row * n_cols + col).

    Points are transformed into the raster CRS via ``xform`` (or used as-is when
    ``xform`` is None) and kept only if they fall inside ``grid``.

    Returns a list of node indices, or — when ``first_only`` is True — the first
    in-bounds node index (or None if there is none).
    """
    nodes = []
    for feat in source.getFeatures(QgsFeatureRequest()):
        x, y = feature_xy(feat, xform)
        r, c = grid.xy_to_rowcol(x, y)
        if grid.in_bounds(r, c):
            node = r * n_cols + c
            if first_only:
                return node
            nodes.append(node)
    return None if first_only else nodes


# --- points in impassable cells (NoData / barrier) ---------------------------

def add_snap_params(alg):
    """Add the 'move points to the nearest passable cell' option to ``alg``."""
    alg.addParameter(QgsProcessingParameterBoolean(
        SNAP, "Move points in impassable cells to the nearest passable cell",
        defaultValue=False))
    max_snap = QgsProcessingParameterNumber(
        MAX_SNAP, "Maximum move distance [m] (0 = unlimited)",
        type=QgsProcessingParameterNumber.Double,
        defaultValue=0.0, minValue=0.0)
    max_snap.setFlags(
        max_snap.flags() | QgsProcessingParameterNumber.FlagAdvanced)
    alg.addParameter(max_snap)


def make_point_resolver(alg, parameters, context, matrix, cols, cellsize,
                        passable=None):
    """Build a ``PointResolver`` from the snap parameters and a conductance
    matrix (passability = a node with edges in both directions), or from a
    ready ``passable`` array (then ``matrix`` may be None)."""
    if passable is None:
        passable = passable_nodes(matrix)
    return PointResolver(
        passable, cols, cellsize,
        alg.parameterAsBoolean(parameters, SNAP, context),
        alg.parameterAsDouble(parameters, MAX_SNAP, context))


class PointResolver:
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
                "%s lies in an impassable cell (row %d, col %d: NoData, "
                "barrier, or all slopes around it too steep for the cost "
                "model). Move it, or enable 'Move points in impassable "
                "cells to the nearest passable cell'." % (label, r, c))
            return None, 0.0
        [(new, shift)] = snap_to_passable(
            self.passable, self.cols, [node], max_distance=self.max_cells)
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

    def resolve_many(self, nodes, label, feedback):
        """Resolve a list of nodes; unusable ones are skipped with a warning.

        ``label`` is a format string with one ``%d`` (the point's position).
        Returns ``(usable_nodes, ids)`` where ``ids[k]`` is the original
        position of ``usable_nodes[k]``, so outputs can keep stable ids.
        """
        usable, ids = [], []
        for i, node in enumerate(nodes):
            new, _ = self(node, label % i, feedback)
            if new is None:
                feedback.pushWarning(self.last_error + " Skipped.")
            else:
                usable.append(new)
                ids.append(i)
        return usable, ids

    def require(self, node, label, feedback):
        """Like calling the resolver, but raise ValueError if unusable."""
        new, shift_m = self(node, label, feedback)
        if new is None:
            raise ValueError(self.last_error)
        return new, shift_m
