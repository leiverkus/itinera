# -*- coding: utf-8 -*-
"""Circuit-theory connectivity: current density, pinch points and barriers.

Circuit theory models movement as electrical *current flow* over a resistance
surface — the random-walk extreme opposite the least-cost path (McRae 2006,
2008). Outputs:

* **current density** — where movement concentrates (Kirchhoff/Ohm on the graph
  Laplacian);
* **pinch points** — high current *within the least-cost corridor* (the
  Circuitscape "pinchpoint mapper" definition);
* **barriers / restoration** — McRae (2012)'s moving-window improvement score
  (no Laplacian; built on accumulated-cost corridor surfaces), for barriers that
  impede movement and for complete ones that cut source and target apart.

Classic circuit theory is an *undirected* resistor network, so the anisotropic
conductance matrix is **symmetrised** here (``G = ½(G + Gᵀ)``). For
direction-preserving movement, use the net passages of the RSP tool instead
(``core.rsp``); on anisotropic costs they do not tend to this current. Which
cells carry current is likewise decided on the symmetrised network: an edge
passable one way only conducts, and swapping source and target gives the same
map. The least-cost corridor stays directed. Pure numpy/scipy.
"""

import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu
from scipy.ndimage import minimum_filter

from .lcp import accumulated_cost
from .linear_algebra import BROKEN_BLAS, blas_is_broken

# Largest accepted error of the current balance at a node; the total current is 1.
_BALANCED = 1e-6


class CircuitNumericalError(ArithmeticError):
    """The system cannot be solved, or the currents found do not add up."""

    def __init__(self):
        super().__init__("Circuit current density: " + (
            BROKEN_BLAS if blas_is_broken() else
            "the currents cannot be computed reliably. Reduce extreme cost "
            "contrasts between neighbouring cells") + ".")


def _symmetric_conductance(matrix):
    """Symmetric conductance ``G = ½(g + gᵀ)`` with ``g_ij = 1/cost_ij`` (CSR)."""
    g = csr_matrix((1.0 / matrix.data, matrix.indices, matrix.indptr),
                   shape=matrix.shape)
    return (g + g.transpose()).tocsr() * 0.5


def current_density(matrix, sources, targets, *, corridor_tolerance=None,
                    progress=None):
    """Symmetric circuit current density from ``sources`` to ``targets``.

    Parameters
    ----------
    matrix : scipy.sparse matrix of edge *costs* (from ``build_conductance``).
    sources, targets : node index or iterable of node indices.
    corridor_tolerance : if given, also return the *pinch-point* surface — the
        current density masked to the least-cost corridor band (cells whose
        origin->cell->target cost, in the direction of travel, is within
        ``corridor_tolerance`` of the optimum). All zero if no directed path
        leads from ``sources`` to ``targets``.
    progress : optional callable(fraction_0_to_1).

    Returns
    -------
    ``(current, n_cells)`` — ``current[i]`` normalised to [0, 1] — or
    ``(current, n_cells, pinch)`` when ``corridor_tolerance`` is given.

    Raises
    ------
    CircuitNumericalError
        If the currents cannot be computed, or those flowing into and out of a
        cell do not balance.
    """
    n = matrix.shape[0]
    sources = ([int(sources)] if np.isscalar(sources)
               else [int(s) for s in sources])
    targets = ([int(targets)] if np.isscalar(targets)
               else [int(t) for t in targets])

    # Current flows in the components of the undirected network that hold both
    # a source and a target.
    g_sym = _symmetric_conductance(matrix)
    _, component = connected_components(g_sym, directed=False)
    active = np.isin(component, np.intersect1d(component[sources],
                                               component[targets]))

    current = np.zeros(n, dtype=np.float64)
    src = [s for s in sources if active[s]]
    tgt = [t for t in targets if active[t]]
    if not src or not tgt:
        if corridor_tolerance is not None:
            return current, n, current.copy()
        return current, n

    idx = np.flatnonzero(active)
    pos = np.full(n, -1, dtype=np.int64)
    pos[idx] = np.arange(idx.size)

    gs = g_sym[idx][:, idx].tocsr()
    deg = np.asarray(gs.sum(axis=1)).ravel()
    lap = diags(deg) - gs

    tgt_local = np.unique([pos[t] for t in tgt])
    free_mask = np.ones(idx.size, dtype=bool)
    free_mask[tgt_local] = False
    free = np.flatnonzero(free_mask)
    free_pos = np.full(idx.size, -1, dtype=np.int64)
    free_pos[free] = np.arange(free.size)

    # A source that is also a (grounded) target has free_pos == -1: it is held
    # at 0 V and can inject nowhere. Drop such sources before building the
    # injection vector — otherwise free_pos[pos[s]] == -1 would misdirect the
    # current onto the last free node (phantom current). If every source is a
    # target there is no potential difference, so the current map is zero.
    inject = [s for s in src if free_pos[pos[s]] >= 0]
    if not inject:
        if corridor_tolerance is not None:
            return current, n, current.copy()
        return current, n

    b = np.zeros(free.size)
    for s in inject:
        b[free_pos[pos[s]]] += 1.0 / len(inject)

    lap_free = lap[free][:, free].tocsc()
    if progress is not None:
        progress(0.5)
    try:
        v_free = splu(lap_free).solve(b)         # grounded Laplacian is SPD
    except RuntimeError as exc:                  # singular after rounding
        raise CircuitNumericalError() from exc

    v = np.zeros(idx.size)                        # targets stay at 0 V
    v[free] = v_free

    coo = gs.tocoo()
    edge_current = coo.data * (v[coo.row] - v[coo.col])
    # Kirchhoff: apart from what is injected, as much flows out as in.
    balance = np.bincount(coo.row, edge_current, minlength=idx.size)[free] - b
    if not np.max(np.abs(balance)) <= _BALANCED:
        raise CircuitNumericalError()
    edge_current = np.abs(edge_current)
    cur_local = np.zeros(idx.size)
    np.add.at(cur_local, coo.row, edge_current)
    cur_local *= 0.5                              # McRae node current = 1/2 sum|I|

    current[idx] = cur_local
    peak = current.max()
    if peak > 0:
        current /= peak
    if progress is not None:
        progress(1.0)

    if corridor_tolerance is None:
        return current, n

    corridor = (accumulated_cost(matrix, sources)
                + accumulated_cost(matrix.transpose().tocsr(), targets))
    finite = corridor[np.isfinite(corridor)]
    pinch = np.zeros(n, dtype=np.float64)
    if finite.size:
        band = np.isfinite(corridor) & (corridor <= finite.min()
                                        + corridor_tolerance)
        pinch[band] = current[band]
    return current, n, pinch


def restoration_score(matrix, rows, cols, sources, targets, cellsize,
                      window, *, improved_resistance=1.0, progress=None,
                      return_restored=False):
    """McRae (2012) barrier / restoration improvement map.

    For each cell, how much the least-cost corridor between ``sources`` and
    ``targets`` would improve if a strip of land across a ``window``-cell
    neighbourhood were restored to ``improved_resistance`` (cost per metre).
    High scores mark the strongest barriers. Returns a flat array (length
    ``rows*cols``) of non-negative improvement ``LCD - LCD'`` (cost units); 0
    where there is no improvement.

    **Complete barriers.** If no path joins ``sources`` and ``targets`` at all,
    LCD is infinite, and so is the improvement wherever one restored window
    reconnects them: the score is ``inf`` there and 0 elsewhere. These windows
    are ranked by the cost ``LCD'`` of the route they open, not by the score. The
    window must reach passable cells on both sides, i.e. be wider than the
    barrier.

    With ``return_restored`` the result is ``(score, restored)``, where
    ``restored`` is the flat array of ``LCD'`` (cost units; lower is better):
    the cheaper of the route through the restored window and the existing one,
    which stays available. It is ``inf`` where the window links nothing and no
    route exists either.
    """
    sources = ([int(sources)] if np.isscalar(sources)
               else [int(s) for s in sources])
    targets = ([int(targets)] if np.isscalar(targets)
               else [int(t) for t in targets])

    from_s = accumulated_cost(matrix, sources).reshape(rows, cols)
    to_t = accumulated_cost(
        matrix.transpose().tocsr(), targets).reshape(rows, cols)

    corridor = from_s + to_t
    baseline = float(corridor.min())         # inf if nothing joins them

    w = max(1, int(window))
    if progress is not None:
        progress(0.3)
    min_from = minimum_filter(from_s, size=w, mode="nearest")
    min_to = minimum_filter(to_t, size=w, mode="nearest")
    crossing = improved_resistance * w * cellsize
    improved = np.minimum(min_from + min_to + crossing, baseline)

    improvement = np.zeros((rows, cols), dtype=np.float64)
    linked = np.isfinite(improved)
    improvement[linked] = baseline - improved[linked]
    if progress is not None:
        progress(1.0)
    if return_restored:
        return improvement.ravel(), improved.ravel()
    return improvement.ravel()
