# -*- coding: utf-8 -*-
"""Direction check: compare the least-cost path A→B with the path B→A.

On an anisotropic (asymmetric) conductance matrix the cheapest route from A to
B need not be the reverse of the cheapest route from B to A — they can differ
in cost *and* in course. For routes that were used in both directions (most
roads) a single-direction path can therefore mislead; in a Via Egnatia model
the share of the path within 1 km of the reference route was 68 % east→west
but 59 % west→east. ``direction_check`` computes both and quantifies how far
they diverge, reusing the existing path and validation numerics.
"""

import numpy as np

from .lcp import least_cost_path
from .validation import pdi, mean_pairwise_overlap, _point_to_polyline_dist


def nodes_to_xy(nodes, n_cols, cellsize):
    """Node indices -> (N, 2) cell-centre coordinates in a local metric frame.

    x grows with the column, y with the row index (a mirrored image of the map,
    which leaves every distance and area unchanged).
    """
    rows, cols = np.divmod(np.asarray(nodes, dtype=np.int64), n_cols)
    return np.column_stack([(cols + 0.5) * cellsize,
                            (rows + 0.5) * cellsize]).astype(float)


def direction_check(matrix, origin, destination, n_cols, cellsize,
                    *, buffer_distance=None):
    """Compute the forward (origin→destination) and reverse
    (destination→origin) least-cost paths and how much they differ.

    Parameters
    ----------
    matrix : CSR conductance matrix (anisotropic, as built by
        ``build_conductance``; not transposed)
    origin, destination : int node indices
    n_cols : int, grid columns (node = row * n_cols + col)
    cellsize : float, metres per cell
    buffer_distance : float (metres) for the buffer overlap; defaults to one
        cell.

    Returns
    -------
    dict with
        ``forward_nodes`` / ``reverse_nodes`` — node lists in travel order
        (empty if no path), ``forward_cost`` / ``reverse_cost``,
        ``cost_ratio`` — reverse / forward cost,
        ``shared_cells_pct`` — cells on both paths / cells on either (Jaccard,
        %), ``overlap_pct`` — mean buffer overlap of the two paths (%, both
        ways, Goodchild & Hunter 1997), ``max_separation_m`` — the largest
        distance of either path from the other (symmetric Hausdorff, metres),
        ``pdi`` — Path Deviation Index of the reverse path against the forward
        one, ``identical`` — True if both paths use the same cells.
        Metrics are NaN when either path does not exist.
    """
    if buffer_distance is None:
        buffer_distance = cellsize
    if not np.isfinite(buffer_distance) or buffer_distance <= 0:
        raise ValueError("buffer_distance must be finite and > 0")

    fwd, fwd_cost = least_cost_path(matrix, origin, destination)
    rev, rev_cost = least_cost_path(matrix, destination, origin)
    out = {
        "forward_nodes": fwd, "reverse_nodes": rev,
        "forward_cost": float(fwd_cost), "reverse_cost": float(rev_cost),
        "cost_ratio": np.nan, "shared_cells_pct": np.nan,
        "overlap_pct": np.nan, "max_separation_m": np.nan, "pdi": np.nan,
        "identical": False,
    }
    if not fwd or not rev:
        return out

    f_set, r_set = set(fwd), set(rev)
    out["identical"] = f_set == r_set
    out["shared_cells_pct"] = 100.0 * len(f_set & r_set) / len(f_set | r_set)
    out["cost_ratio"] = (float(rev_cost) / float(fwd_cost)
                         if fwd_cost > 0 else np.nan)

    if origin == destination:
        out.update(overlap_pct=100.0, max_separation_m=0.0, pdi=0.0)
        return out

    f_xy = nodes_to_xy(fwd, n_cols, cellsize)
    # Reverse path in forward order, so both share origin and destination.
    r_xy = nodes_to_xy(rev[::-1], n_cols, cellsize)
    out["overlap_pct"] = float(
        mean_pairwise_overlap([f_xy, r_xy], buffer_distance))
    out["max_separation_m"] = float(max(
        _point_to_polyline_dist(f_xy, r_xy).max(),
        _point_to_polyline_dist(r_xy, f_xy).max()))
    out["pdi"] = float(pdi(r_xy, f_xy)["pdi"])
    return out
