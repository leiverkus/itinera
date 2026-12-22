# -*- coding: utf-8 -*-
"""Build a sparse anisotropic conductance (cost) matrix from a DEM.

The graph has one node per raster cell. Edges connect each cell to its
neighbours (4, 8, 16 or 32 connectivity). Edge weight = cost of moving from
cell A to cell B, evaluated with a directional cost function, so the matrix is
asymmetric (true anisotropy).

NoData cells are excluded: any edge touching a masked cell is dropped, so they
become unreachable rather than infinitely cheap. The same holds for the cells a
knight-style move (16 neighbours) passes over: it crosses two intermediate cells,
and if either is impassable the edge is dropped, so long edges cannot jump a
barrier.
"""

import warnings

import numpy as np
from scipy.sparse import csr_matrix

from .grid_align import check_cellsize


# Neighbour offset sets. 16/32 use knight-style moves to reduce the
# "metric distortion" of grid-restricted paths (Llobera-style).
_OFFSETS = {
    4: [(-1, 0), (1, 0), (0, -1), (0, 1)],
    8: [(-1, 0), (1, 0), (0, -1), (0, 1),
        (-1, -1), (-1, 1), (1, -1), (1, 1)],
    16: [(-1, 0), (1, 0), (0, -1), (0, 1),
         (-1, -1), (-1, 1), (1, -1), (1, 1),
         (-2, -1), (-2, 1), (2, -1), (2, 1),
         (-1, -2), (-1, 2), (1, -2), (1, 2)],
}


def _validate_cellsize(cellsize):
    """Raise on a non-positive cell size; warn when it looks like degrees.

    Emits a ``UserWarning`` (see ``grid_align.check_cellsize``) rather than
    failing, because sub-metre survey DEMs are legitimate.
    """
    msg = check_cellsize(cellsize)
    if msg:
        warnings.warn(msg, UserWarning, stacklevel=3)


def _crossed_cells(dr, dc):
    """Offsets of the cells the straight line (0, 0) -> (dr, dc) runs through,
    without its two end cells.

    A knight move (2, 1) runs through (1, 0) and (1, 1). Rook and bishop moves
    cross no other cell (a diagonal only touches corners).
    """
    if abs(dr) == 2:
        return [(dr // 2, 0), (dr // 2, dc)]
    if abs(dc) == 2:
        return [(0, dc // 2), (dr, dc // 2)]
    return []


def _edge_blocks(rows, cols, cellsize, neighbours, blocked):
    """Yield (a_idx, b_idx, sl_a, sl_b, dist, open_) for each neighbour offset.

    Shared scaffolding for the conductance builders. ``a_idx``/``b_idx`` are the
    flat node-index arrays for the two ends of every edge in the block; ``sl_a``
    /``sl_b`` are the matching ``(slice, slice)`` tuples so callers can slice
    their own rasters (DEM, friction, NoData mask); ``dist`` is the edge length
    in metres. ``open_`` is True where neither end nor any cell the edge crosses
    is impassable in the bool raster ``blocked``.
    """
    if neighbours not in _OFFSETS:
        raise ValueError("neighbours must be one of 4, 8, 16")

    idx = np.arange(rows * cols).reshape(rows, cols)

    for dr, dc in _OFFSETS[neighbours]:
        r0, r1 = max(0, -dr), rows - max(0, dr)
        c0, c1 = max(0, -dc), cols - max(0, dc)

        sl_a = (slice(r0, r1), slice(c0, c1))
        sl_b = (slice(r0 + dr, r1 + dr), slice(c0 + dc, c1 + dc))

        open_ = ~(blocked[sl_a] | blocked[sl_b])
        for mr, mc in _crossed_cells(dr, dc):
            open_ &= ~blocked[r0 + mr:r1 + mr, c0 + mc:c1 + mc]

        dist = cellsize * np.hypot(dr, dc)
        yield idx[sl_a], idx[sl_b], sl_a, sl_b, dist, open_


def build_conductance(dem, cellsize, cost_fn, neighbours=8, nodata_mask=None,
                      multiplier=None, cost_params=None):
    """Return (matrix, n_rows, n_cols).

    Parameters
    ----------
    dem : 2D float ndarray (elevations, metres)
    cellsize : float (metres per pixel; assumes square pixels)
    cost_fn : callable(slope, distance, **cost_params) -> cost
    neighbours : 4, 8 or 16
    nodata_mask : optional bool 2D ndarray, True where data is invalid
    multiplier : optional 2D float ndarray (same shape as dem). A per-cell
        barrier / conductance multiplier applied to the slope cost:
        edge cost *= mean(multiplier_A, multiplier_B). Values > 1 discourage,
        values < 1 prefer (e.g. known roads). Cells that are NoData or <= 0 are
        impassable — every edge touching or crossing them is dropped (e.g.
        cliffs, deep wadis).
    cost_params : optional dict of extra keyword arguments forwarded to
        ``cost_fn`` (e.g. Pandolf's ``mass``/``load``/``terrain``). Functions
        that do not use them ignore the dict (they accept ``**_``).
    """
    _validate_cellsize(cellsize)
    rows, cols = dem.shape
    n = rows * cols
    cost_kwargs = cost_params or {}

    if nodata_mask is None:
        nodata_mask = ~np.isfinite(dem)

    blocked = nodata_mask
    if multiplier is not None:
        if multiplier.shape != dem.shape:
            raise ValueError("multiplier and dem must have the same shape")
        blocked = blocked | ~np.isfinite(multiplier) | (multiplier <= 0)

    src_all, dst_all, w_all = [], [], []

    for a_idx, b_idx, sl_a, sl_b, dist, open_ in _edge_blocks(
            rows, cols, cellsize, neighbours, blocked):
        slope = (dem[sl_b] - dem[sl_a]) / dist   # directional slope A -> B
        slope[~open_] = np.nan       # cost_fn must not judge dropped edges
        cost = cost_fn(slope, dist, **cost_kwargs)

        if multiplier is not None:
            cost = cost * (0.5 * (multiplier[sl_a] + multiplier[sl_b]))

        valid = open_ & np.isfinite(cost)

        src_all.append(a_idx[valid])
        dst_all.append(b_idx[valid])
        w_all.append(cost[valid])

    src = np.concatenate(src_all)
    dst = np.concatenate(dst_all)
    w = np.concatenate(w_all)

    matrix = csr_matrix((w, (src, dst)), shape=(n, n))
    return matrix, rows, cols


def build_conductance_friction(friction, cellsize, neighbours=8,
                               dem=None, cost_fn=None,
                               friction_nodata_mask=None, cost_params=None):
    """Build a cost matrix from a friction raster (cost per metre).

    Two modes:

    * **Isotropic** (``dem is None``): edge cost =
      ``mean(friction_A, friction_B) * distance``. Friction is read as a
      cost-per-metre, so the matrix is symmetric — correct for a genuinely
      isotropic surface (this is *not* a forbidden symmetrisation of a slope
      matrix; see CLAUDE.md constraint 3).
    * **Combined** (``dem`` and ``cost_fn`` supplied): edge cost =
      ``mean(friction_A, friction_B) * cost_fn(slope, distance)``. Friction
      acts as a dimensionless multiplier (1.0 = neutral, >1 harder, <1
      preferred) on the anisotropic slope cost, so the matrix stays asymmetric.

    Parameters
    ----------
    friction : 2D float ndarray (cost per metre, or a multiplier with a DEM)
    cellsize : float (metres per pixel; assumes square pixels)
    neighbours : 4, 8 or 16
    dem : optional 2D float ndarray (elevations, metres), same shape as friction
    cost_fn : callable(slope, distance, **cost_params) -> cost; required when
        dem is given
    friction_nodata_mask : optional bool 2D ndarray, True where invalid
    cost_params : optional dict of extra keyword arguments forwarded to
        ``cost_fn`` (e.g. Pandolf's ``mass``/``load``/``terrain``).

    Returns
    -------
    (matrix, n_rows, n_cols)
    """
    _validate_cellsize(cellsize)
    rows, cols = friction.shape
    n = rows * cols
    cost_kwargs = cost_params or {}

    if dem is not None:
        if dem.shape != friction.shape:
            raise ValueError("dem and friction must have the same shape")
        if cost_fn is None:
            raise ValueError("cost_fn is required when a dem is supplied")

    # Non-positive or non-finite friction is impassable (edge dropped).
    if friction_nodata_mask is None:
        friction_nodata_mask = ~np.isfinite(friction) | (friction <= 0)
    blocked = friction_nodata_mask
    if dem is not None:
        blocked = blocked | ~np.isfinite(dem)

    src_all, dst_all, w_all = [], [], []

    for a_idx, b_idx, sl_a, sl_b, dist, open_ in _edge_blocks(
            rows, cols, cellsize, neighbours, blocked):
        fric = 0.5 * (friction[sl_a] + friction[sl_b])

        if dem is None:
            cost = fric * dist
        else:
            slope = (dem[sl_b] - dem[sl_a]) / dist
            slope[~open_] = np.nan   # cost_fn must not judge dropped edges
            cost = fric * cost_fn(slope, dist, **cost_kwargs)

        valid = open_ & np.isfinite(cost)

        src_all.append(a_idx[valid])
        dst_all.append(b_idx[valid])
        w_all.append(cost[valid])

    src = np.concatenate(src_all)
    dst = np.concatenate(dst_all)
    w = np.concatenate(w_all)

    matrix = csr_matrix((w, (src, dst)), shape=(n, n))
    return matrix, rows, cols


def rowcol_to_node(row, col, n_cols):
    return row * n_cols + col


def node_to_rowcol(node, n_cols):
    return divmod(node, n_cols)
