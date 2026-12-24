# -*- coding: utf-8 -*-
"""Randomized Shortest Paths (RSP).

A single inverse-temperature parameter ``theta`` continuously interpolates
between the two movement paradigms:

* ``theta -> inf`` — the deterministic least-cost path ([[core.lcp]]);
* ``theta -> 0``   — the random walk.

RSP is built directly on the existing asymmetric conductance (cost) matrix, so
it keeps Itinera's anisotropy throughout. Pure numpy/scipy.

**Total and net passages.** By default every passage through a cell counts, so a
walk that goes back and forth scores high where it dithers. With ``net=True``
opposite steps between the same two cells cancel (van Etten 2017, p. 11). Only the
net passages are comparable with the circuit current density of
``core.circuit``, and they tend to it for ``theta -> 0`` only

* for one origin and one destination. With several destinations RSP adds up one
  walk per destination, each passing the others by, while the circuit grounds all
  of them at once and splits one current between them;
* in the cells between the two, up to a constant factor (each surface is scaled by
  its own maximum). The end cells differ: every walk passes them once, but
  McRae's node current counts half of it there;
* where costs do not depend on direction. On anisotropic costs neither version
  does: the circuit is an undirected network, the walk is directed and lingers in
  valleys.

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
range of the numbers. On short paths ``u = 0`` will do; otherwise the first
potential is the least cost to the target in units of ``cbar / theta``, so that
``z~_it`` stays in (0, 1]; see
:func:`_solve_to_target`.

**Accuracy at small theta.** The walk then loses almost no probability per step,
``I - W`` is nearly singular, and where cheap and dear edges meet the walk shuttles
between cheap cells so often that the loss drowns in the rounding of ``1 - W``.
The loss is therefore computed on its own (``expm1``), the solutions are refined
against residuals formed from differences, and ``1 - z~`` is solved for directly
when ``z~`` is close to 1. What cannot be resolved this way raises
:class:`RspNumericalError`; see :class:`_AbsorbedWalk`.
"""

import numpy as np
from scipy.sparse import csr_matrix, identity
from scipy.sparse.linalg import splu

from .lcp import accumulated_cost
from .linear_algebra import BROKEN_BLAS, blas_is_broken

# Scaled values below this count as unresolved and trigger another rescaling.
# Far above the underflow limit (~1e-308), so products of two solves are safe.
_RESOLVED = 1e-150

# Iterative refinement: stop once a correction is below _REFINED (relative),
# fail if it is not after _MAX_REFINE rounds.
_REFINED = 1e-10
_MAX_REFINE = 20

# Least cost (in units of cbar / theta) up to which no rescaling is tried first.
_UNSCALED = 100.0

# Largest accepted relative error of the checks in _solve_to_target.
_CONSISTENT = 1e-6


class RspNumericalError(ArithmeticError):
    """The RSP system could not be solved in floating point.

    Raised instead of reporting a reachable destination as unreachable, or a
    distance or passage surface that rounding has made meaningless.
    """

    def __init__(self, detail="the path weights cannot be represented"):
        super().__init__("RSP: " + (
            BROKEN_BLAS + "." if blas_is_broken() else
            "the destination is reachable, but the result cannot be "
            "computed reliably at this theta (%s). Use a different theta, "
            "reduce extreme cost contrasts between neighbouring cells, or use "
            "the least-cost path tool for the deterministic limit." % detail))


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


def _split(a):
    """Dekker split of doubles into high and low halves."""
    c = 134217729.0 * a                      # 2**27 + 1
    high = c - (c - a)
    return high, a - high


def _product(a, b):
    """``a * b`` as rounded product and its exact rounding error."""
    p = a * b
    ah, al = _split(a)
    bh, bl = _split(b)
    return p, ((ah * bh - p) + ah * bl + al * bh) + al * bl


class _AbsorbedWalk:
    """The system ``A = I - W~`` of a walk absorbed at ``t``, solved accurately.

    ``loss`` is ``1 - sum_j W~_ij`` per node, computed without forming the
    difference: the probability ``leak`` of stepping to a node outside the
    system, from which ``t`` cannot be reached, plus what the edge costs take.
    With it ``(A x)_i = loss_i x_i + sum_j W~_ij (x_i - x_j)``
    needs no cancelling ``1 - W``. Residuals in this form let iterative
    refinement repair the digits the LU factors lose.
    """

    def __init__(self, p_ref, leak, costs, u, t):
        n = p_ref.shape[0]
        row = np.repeat(np.arange(n), np.diff(p_ref.indptr))
        reduced = costs.data + u[p_ref.indices] - u[row]
        keep = row != t                                  # t is absorbing
        row, col = row[keep], p_ref.indices[keep]
        p, reduced = p_ref.data[keep], reduced[keep]
        self.n, self.row, self.col = n, row, col
        self.w = p * np.exp(-reduced)
        self.loss = leak + np.bincount(row, -p * np.expm1(-reduced),
                                       minlength=n)
        self.loss[t] = 1.0
        self.w_t = csr_matrix((self.w, (row, col)), shape=(n, n))
        self.w_t.eliminate_zeros()
        try:
            # Pivots stay on the diagonal: on an M-matrix this is stable, and
            # it keeps every entry of z~ accurate however small it is. Row
            # exchanges introduce cancellation that drowns the small ones.
            self.lu = splu((identity(n, format="csr") - self.w_t).tocsc(),
                           diag_pivot_thresh=0.0)
        except RuntimeError:                             # exactly singular
            raise RspNumericalError("cost contrasts too strong for this theta")

    def _residual(self, b, x):
        step = self.w * (x[self.row] - x[self.col])
        return b - (self.loss * x
                    + np.bincount(self.row, step, minlength=self.n))

    def _residual_transposed(self, b, v):
        # Net flow out of every node; opposite flows on an edge pair nearly
        # cancel, so their rounding errors are carried along.
        high, low = _product(v[self.row], self.w)
        shape = (self.n, self.n)
        net = np.zeros(self.n)
        for part in (high, low):
            flow = csr_matrix((part, (self.row, self.col)), shape=shape)
            net += np.asarray((flow - flow.transpose()).sum(axis=1)).ravel()
        return b - (self.loss * v + net)

    def solve(self, b, weight, transposed=False):
        """Solve ``A x = b`` (or ``A^T x = b``), refined until the correction
        is negligible in ``weight * x`` (an array; its maximum counts)."""
        trans = "T" if transposed else "N"
        residual = self._residual_transposed if transposed else self._residual
        x = self.lu.solve(b, trans=trans)
        for _ in range(_MAX_REFINE):
            if not np.all(np.isfinite(x)):
                break
            d = self.lu.solve(residual(b, x), trans=trans)
            x = x + d
            if (np.max(np.abs(weight * d))
                    <= _REFINED * np.max(np.abs(weight * x))):
                return x
        raise RspNumericalError("cost contrasts too strong for this theta")


def _net_passages(walk, starts, weight, s, t):
    """Net passages per node from the solutions of :func:`_solve_to_target`.

    ``starts[i] * W~_ij * weight[j]`` is the expected number of steps
    ``i -> j``. Per node half the absolute net flow on its edges is summed; ``s``
    and ``t`` get the half unit that enters or leaves there, so that a forced
    route has 1 throughout.
    """
    shape = (walk.n, walk.n)
    high, low = _product(starts[walk.row], walk.w)
    net = csr_matrix(shape)
    for part in (high, low):
        steps = csr_matrix((part * weight[walk.col], (walk.row, walk.col)),
                           shape=shape)
        net = net + (steps - steps.transpose())
    # One walk leaves s, one arrives at t, and nothing is lost in between.
    surplus = np.asarray(net.sum(axis=1)).ravel()
    surplus[s] -= 1.0
    surplus[t] += 1.0
    if not np.max(np.abs(surplus)) <= _CONSISTENT:
        raise RspNumericalError("net passages drown in back-and-forth steps")
    out = np.asarray(abs(net).sum(axis=1)).ravel() / 2.0
    out[[s, t]] += 0.5
    return out


def _solve_to_target(p_ref, leak, costs, potential, s, t, net=False):
    """Scaled solves for one source ``s`` and absorbing target ``t``.

    ``p_ref`` and ``costs`` are restricted to the nodes that can reach ``t``;
    ``leak`` is each node's probability of leaving them. ``costs`` are the edge
    costs times ``theta / cbar``; ``potential`` is the least cost to ``t`` on
    them. Returns ``(passages, -ln z_st)``, the passages total or ``net``.

    With the least-cost potential ``z~_it`` is the probability that the
    reference walk, killed in proportion to its detour, reaches ``t``: in
    (0, 1], but still tiny if ``theta`` is large and the path long. If it
    underflows at ``s``, the nodes that did resolve get their exact potential
    ``-ln z_it``, the rest are extended from them, and the system is solved
    again. Each round moves the resolved region further from ``t``.

    Near the target no potential is used at all, because adding one rounds away
    edge costs that are tiny compared with it.
    """
    n = p_ref.shape[0]
    if s == t:
        passages = np.zeros(n)
        passages[s] = 1.0
        return passages, 0.0
    u = np.zeros(n) if potential[s] <= _UNSCALED else potential
    unit = np.eye(1, n, t).ravel()
    at_s = np.eye(1, n, s).ravel()
    n_resolved = 0
    while True:
        walk = _AbsorbedWalk(p_ref, leak, costs, u, t)
        x = walk.lu.solve(unit)                         # x[i] = z~_it
        if not np.all(np.isfinite(x)):
            raise RspNumericalError()
        if x[s] > _RESOLVED:
            break
        if not u.any():
            u = potential
            continue
        resolved = x > _RESOLVED
        if np.count_nonzero(resolved) <= n_resolved:
            raise RspNumericalError()
        n_resolved = np.count_nonzero(resolved)
        values = u.copy()
        values[resolved] -= np.log(x[resolved])
        u = _extend_potential(costs, values, resolved)

    x = walk.solve(unit, at_s)
    if not x[s] > 0.0:
        raise RspNumericalError()
    if x[s] > 0.5:
        # Solve for 1 - z~ itself: ln z~ would lose it to rounding.
        b = walk.loss.copy()
        b[t] = 0.0
        missing = walk.solve(b, at_s) if b.any() else b
        log_z = float(u[s] - np.log1p(-missing[s]))
    else:
        log_z = float(u[s] - np.log(x[s]))

    weight = np.maximum(x, 0.0) / x[s]
    starts = walk.solve(at_s, weight, transposed=True)
    passages = starts * weight
    # Checks that do not depend on how the numbers were obtained: every walk
    # ends in t exactly once, and no walk is cheaper than the shortest path.
    # Rounding of cost + u_j - u_i shifts every edge cost by up to ~eps * max|u|,
    # and ln z_st by that times the expected number of steps.
    rounding = np.finfo(float).eps * np.max(np.abs(u)) * passages.sum()
    if (not np.all(np.isfinite(passages))
            or abs(passages[t] - 1.0) > _CONSISTENT
            or not log_z >= potential[s] * (1.0 - _CONSISTENT)
            or rounding > _CONSISTENT * log_z):
        raise RspNumericalError("cost contrasts too strong for this theta")
    if net:
        return _net_passages(walk, starts, weight, s, t), log_z
    # Round-off can leave values a few ulp below zero.
    return np.maximum(passages, 0.0), log_z


def rsp_passages(matrix, origin, destinations, theta, *, normalize=True,
                 return_distance=False, progress=None, net=False):
    """Theta-tunable expected-passage (movement-density) surface.

    Parameters
    ----------
    matrix : scipy.sparse matrix of edge *costs* (from ``build_conductance``).
    origin : node index of the source.
    destinations : node index or iterable of node indices.
    theta : inverse-temperature > 0 (theta->inf approaches the LCP; small theta
        approaches the random walk).
    normalize : divide costs by their mean before ``exp(-theta*c)`` so that
        ``theta ~ 1`` is meaningful across cost functions (default True). With
        ``normalize=False`` theta is applied to raw costs (gdistance-style).
    return_distance : also return the free-energy distance per destination.
    progress : optional callable(fraction_0_to_1).
    net : count net passages: steps back and forth between two cells cancel.
        Use this to compare with :func:`core.circuit.current_density`, for a
        single destination and apart from the two end cells (see the module
        docstring). The distance is the same either way.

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
        If the result for a reachable destination cannot be computed reliably
        in floating point.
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
        # so restricting the linear system to it is exact, provided the steps
        # into one-way dead ends outside it count as lost. Reachability is
        # decided here, on the graph, never from the size of z_st.
        potential = accumulated_cost(reverse, [t])
        active = np.isfinite(potential)
        if active[origin]:
            idx = np.flatnonzero(active)
            outside = p_ref.copy()
            outside.data[active[outside.indices]] = 0.0
            leak = np.asarray(outside.sum(axis=1)).ravel()[idx]
            passed, log_z = _solve_to_target(
                p_ref[idx][:, idx].tocsr(), leak, scaled[idx][:, idx].tocsr(),
                potential[idx], int(np.searchsorted(idx, origin)),
                int(np.searchsorted(idx, t)), net)
            passages[idx] += passed
            # z_tt = 1 by absorption: phi = -(cbar/theta) * ln z_st.
            distances[k] = float(cbar / theta * log_z)
        if progress is not None:
            progress((k + 1) / total)

    peak = passages.max()
    if peak > 0:
        passages /= peak

    return (passages, n, distances) if return_distance else (passages, n)
