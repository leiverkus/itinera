# -*- coding: utf-8 -*-
"""Move points that fall in impassable cells to the nearest passable cell.

A station digitised on a lake shore, in a masked river band or on a NoData
pixel lands in a cell with no edges, and Dijkstra then reports "no path". The
helpers here decide passability from the conductance matrix itself — so NoData,
barrier cells (multiplier <= 0) and any other dropped edges are all covered —
and snap such points to the nearest passable cell (Euclidean distance on the
grid, via ``scipy.ndimage.distance_transform_edt``).

Note that the nearest passable cell can lie in a component that is cut off from
the rest of the network (an island); the path search then still fails, which is
reported as before.
"""

import numpy as np
from scipy.ndimage import distance_transform_edt


def passable_nodes(matrix):
    """Boolean 1D array: True where a node has both an outgoing and an incoming
    edge in the (CSR) conductance ``matrix``.

    Both directions are required so that a passable cell works as an origin
    and as a destination on an anisotropic (asymmetric) matrix.
    """
    csr = matrix.tocsr()
    out_deg = np.diff(csr.indptr) > 0
    in_deg = np.bincount(csr.indices, minlength=csr.shape[0]) > 0
    return out_deg & in_deg


def snap_to_passable(passable, n_cols, nodes, max_distance=None):
    """Snap each node to the nearest passable node.

    Parameters
    ----------
    passable : bool 1D array (length = n nodes), e.g. from ``passable_nodes``
    n_cols : int, grid columns (row-major node index = row * n_cols + col)
    nodes : iterable of int node indices
    max_distance : optional float, maximum shift in **cells**; points further
        than this from any passable cell are not moved (returned as None).
        None or <= 0 means unlimited.

    Returns
    -------
    list of ``(node, shift_cells)``: the snapped node (unchanged, with shift
    0.0, if it already was passable) or ``(None, distance)`` when no passable
    cell lies within ``max_distance`` (distance is ``inf`` if the grid has no
    passable cell at all).
    """
    passable = np.asarray(passable, dtype=bool)
    nodes = [int(n) for n in nodes]
    if n_cols <= 0 or passable.size % n_cols:
        raise ValueError("passable length must be a multiple of n_cols")
    if not nodes:
        return []

    if passable.all():
        return [(n, 0.0) for n in nodes]
    if not passable.any():
        return [(None, np.inf) for _ in nodes]

    grid = passable.reshape(-1, n_cols)
    # EDT of the impassable cells: distance to, and index of, the nearest
    # passable (zero-valued) cell for every cell.
    dist, (ri, ci) = distance_transform_edt(~grid, return_indices=True)

    out = []
    for node in nodes:
        if passable[node]:
            out.append((node, 0.0))
            continue
        r, c = divmod(node, n_cols)
        d = float(dist[r, c])
        if max_distance is not None and max_distance > 0 and d > max_distance:
            out.append((None, d))
            continue
        out.append((int(ri[r, c]) * n_cols + int(ci[r, c]), d))
    return out
