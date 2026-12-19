# -*- coding: utf-8 -*-
"""Randomized Shortest Paths (RSP).

A single inverse-temperature parameter ``theta`` continuously interpolates
between the two movement paradigms:

* ``theta -> inf`` — the deterministic least-cost path ([[core.lcp]]);
* ``theta -> 0``   — the random walk / circuit current density.

RSP is built directly on the existing asymmetric conductance (cost) matrix, so
it keeps Itinera's anisotropy throughout (the theta->0 limit is the *directed*
random-walk current, not the symmetric resistor network). Pure numpy/scipy.

Method (Saerens et al.; Kivimaki et al.; Panzacchi et al. 2015; van Etten 2017):

* reference random walk ``P_ref`` = conductance-weighted (1/cost), row-normalised;
* ``W = P_ref .* exp(-theta * c~)`` with ``c~ = c / mean(c)`` when normalised;
* the **target ``t`` is made absorbing** — its outgoing row in ``W`` is zeroed so
  a random walk terminates on reaching ``t`` (Saerens et al.; gdistance's
  ``PASSAGE``, McRae 2008's constrained walk). ``exp(-theta*c~) < 1`` already
  makes ``W`` substochastic; the zeroed target row keeps ``(I - W)`` invertible,
  and ``Z = (I - W)^-1`` is the fundamental matrix of the absorbed walk;
* expected passages through node ``i`` for source ``s`` and absorbing target
  ``t`` are ``n_i = z_si * z_it / z_st`` (RSP node betweenness);
* free-energy distance ``phi(s, t) = -(cbar/theta) * ln z_st`` (``z_tt = 1`` by
  absorption).

Because the absorbing row makes ``W`` (and so ``Z``) **target-specific**, one
sparse LU factorisation of ``(I - W_t)`` is taken per destination, each followed
by a column solve (``z_.t``) and a transposed solve for the source row
(``z_s.``). An earlier version shared a single non-absorbing factorisation across
destinations; that did not match the cited absorbing process and could reorder
the passage values.

**Numerical scaling.** ``z_it`` decays exponentially with the cost of getting
from ``i`` to ``t`` and leaves the floating-point range on long paths (a flat
row of some 500 cells at ``theta = 1`` is enough). The system is therefore
solved after a diagonal similarity transform with a node potential ``u``:
``W~_ij = W_ij * exp(u_i - u_j)``, whose fundamental matrix is
``Z~_ij = Z_ij * exp(u_i - u_j)``. This changes no result — the passages
``z_si * z_it / z_st`` are invariant and ``ln z_st = ln z~_st - u_s`` — only the
range of the numbers. The first potential is the least cost to the target in
units of ``cbar / theta``, so that ``z~_it`` stays in (0, 1]; see
:func:`_solve_to_target`.
"""

import numpy as np
from scipy.sparse import csr_matrix, identity
from scipy.sparse.linalg import splu

from .lcp import accumulated_cost

# Scaled values below this count as unresolved and trigger another rescaling.
# Far above the underflow limit (~1e-308), so products of two solves are safe.
_RESOLVED = 1e-150


class RspNumericalError(ArithmeticError):
    """The RSP system could not be solved in floating point.

    Raised instead of reporting a reachable destination as unreachable.
    """


def _reference_walk(matrix, normalize):
    """Return ``(P_ref, cbar)`` as ``(CSR matrix, float)``.

    ``P_ref`` is the conductance-weighted (1/cost), row-normalised random walk
    over the existing edge structure; ``cbar`` is the mean edge cost (1.0 when
    ``normalize`` is False).
    """
    n = matrix.shape[0]
    cost = matrix.data
    cbar = float(cost.mean()) if normalize and cost.size else 1.0

    conductance = 1.0 / cost
    g = csr_matrix((conductance, matrix.indices, matrix.indptr),
                   shape=matrix.shape)
    row_sum = np.asarray(g.sum(axis=1)).ravel()
    row_of_nz = np.repeat(np.arange(n), np.diff(matrix.indptr))
    denom = row_sum[row_of_nz]
    p_ref = np.where(denom > 0.0, conductance / denom, 0.0)

    p = csr_matrix((p_ref, matrix.indices.copy(), matrix.indptr.copy()),
                   shape=matrix.shape)
    return p, cbar


def _extend_potential(costs, values, resolved):
    """Potential of every node from those already ``resolved``.

    Keeps ``values`` where resolved; elsewhere the minimum over the resolved
    nodes ``m`` a walk can meet first of ``cost(i -> m) + values[m]``
    (``costs`` in units of cbar / theta). This never exceeds the true
    ``-ln z_it``, so scaled values stay <= 1.
    """
    n = costs.shape[0]
    src = np.flatnonzero(resolved)
    # Reversed graph without the edges that leave a resolved node (the first
    # one met counts), plus one extra node n feeding the resolved nodes. The
    # offset of 1 keeps those edge weights positive; it is subtracted again.
    coo = costs.tocoo()
    keep = ~resolved[coo.row]
    graph = csr_matrix(
        (np.concatenate([coo.data[keep], values[src] + 1.0]),
         (np.concatenate([coo.col[keep], np.full(src.size, n)]),
          np.concatenate([coo.row[keep], src]))), shape=(n + 1, n + 1))
    out = accumulated_cost(graph, [n])[:n] - 1.0
    out[resolved] = values[resolved]
    return out


def _solve_to_target(p_ref, costs, potential, s, t):
    """Scaled solves for one source ``s`` and absorbing target ``t``.

    ``costs`` are the edge costs times ``theta / cbar``; ``potential`` is the
    least cost to ``t`` on them. Returns ``(passages, -ln z_st)``.

    With the least-cost potential ``z~_it`` is the probability that the
    reference walk, killed in proportion to its detour, reaches ``t``: in
    (0, 1], but still tiny if ``theta`` is large and the path long. If it
    underflows at ``s``, the nodes that did resolve get their exact potential
    ``-ln z_it``, the rest are extended from them, and the system is solved
    again. Each round moves the resolved region further from ``t``.
    """
    n = p_ref.shape[0]
    u = potential
    row = np.repeat(np.arange(n), np.diff(p_ref.indptr))
    col = p_ref.indices
    e_t = np.zeros(n)
    e_t[t] = 1.0
    n_resolved = 0
    while True:
        w = p_ref.data * np.exp(u[row] - u[col] - costs.data)
        w[p_ref.indptr[t]:p_ref.indptr[t + 1]] = 0.0    # t is absorbing
        w_t = csr_matrix((w, col.copy(), p_ref.indptr.copy()), shape=(n, n))
        w_t.eliminate_zeros()
        lu = splu((identity(n, format="csr") - w_t).tocsc())
        x = lu.solve(e_t)                               # x[i] = z~_it
        if not np.all(np.isfinite(x)):
            break
        if x[s] > _RESOLVED:
            e_s = np.zeros(n)
            e_s[s] = 1.0
            y = lu.solve(e_s, trans="T")                # y[i] = z~_si
            passages = y * (x / x[s])
            if not np.all(np.isfinite(passages)):
                break
            # Round-off can leave values a few ulp below zero.
            return np.maximum(passages, 0.0), float(u[s] - np.log(x[s]))
        resolved = x > _RESOLVED
        if np.count_nonzero(resolved) <= n_resolved:
            break
        n_resolved = np.count_nonzero(resolved)
        values = u.copy()
        values[resolved] -= np.log(x[resolved])
        u = _extend_potential(costs, values, resolved)
    raise RspNumericalError(
        "RSP: the destination is reachable, but the path weights cannot be "
        "represented numerically at this theta. Use a different theta "
        "(or 'normalise costs'), a coarser or smaller DEM, or the least-cost "
        "path tool for the deterministic limit.")


def rsp_passages(matrix, origin, destinations, theta, normalize=True,
                 return_distance=False, progress=None):
    """Theta-tunable expected-passage (movement-density) surface.

    Parameters
    ----------
    matrix : scipy.sparse matrix of edge *costs* (from ``build_conductance``).
    origin : node index of the source.
    destinations : node index or iterable of node indices.
    theta : inverse-temperature > 0 (theta->inf approaches the LCP; small theta
        approaches the random-walk / circuit current).
    normalize : divide costs by their mean before ``exp(-theta*c)`` so that
        ``theta ~ 1`` is meaningful across cost functions (default True). With
        ``normalize=False`` theta is applied to raw costs (gdistance-style).
    return_distance : also return the free-energy distance per destination.
    progress : optional callable(fraction_0_to_1).

    Returns
    -------
    ``(passages, n_cells)`` — ``passages[i]`` is the expected number of passages
    through cell ``i`` accumulated over destinations, normalised to [0, 1] by its
    maximum. When ``return_distance`` is True, also returns ``distances``: the
    free-energy distance (raw cost units) per destination, ``inf`` if — and only
    if — the destination is unreachable.

    Raises
    ------
    RspNumericalError
        If a reachable destination cannot be resolved in floating point.
    """
    if theta <= 0:
        raise ValueError(
            "theta must be > 0 (the theta -> 0 random-walk limit is singular)")

    n = matrix.shape[0]
    origin = int(origin)
    if np.isscalar(destinations):
        destinations = [destinations]
    destinations = [int(d) for d in destinations]

    passages = np.zeros(n, dtype=np.float64)
    distances = [np.inf] * len(destinations)

    p_ref, cbar = _reference_walk(matrix, normalize)
    scaled = csr_matrix((matrix.data * (theta / cbar), matrix.indices,
                         matrix.indptr), shape=matrix.shape)
    reverse = scaled.transpose().tocsr()

    total = len(destinations)
    for k, t in enumerate(destinations):
        # Active set = nodes that can reach t. All s->t walks stay within it,
        # so restricting the linear system to it is exact. Reachability is
        # decided here, on the graph, never from the size of z_st.
        potential = accumulated_cost(reverse, [t])
        active = np.isfinite(potential)
        if active[origin]:
            idx = np.flatnonzero(active)
            passed, log_z = _solve_to_target(
                p_ref[idx][:, idx].tocsr(), scaled[idx][:, idx].tocsr(),
                potential[idx], int(np.searchsorted(idx, origin)),
                int(np.searchsorted(idx, t)))
            passages[idx] += passed
            # z_tt = 1 by absorption: phi = -(cbar/theta) * ln z_st.
            distances[k] = float(cbar / theta * log_z)
        if progress is not None:
            progress((k + 1) / total)

    peak = passages.max()
    if peak > 0:
        passages /= peak

    return (passages, n, distances) if return_distance else (passages, n)
