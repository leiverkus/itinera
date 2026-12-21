# -*- coding: utf-8 -*-
"""Randomized Shortest Paths: the theta-axis between LCP and random walk."""

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from core import cost_functions as cf
from core.conductance import build_conductance, rowcol_to_node
from core.lcp import least_cost_path
from core.rsp import rsp_passages


def test_absorbing_target_forced_chain_passages_are_one():
    """With the target absorbing, on a forced chain s->a->t every node lies on
    the single path exactly once, so each carries expected passage 1 (exact and
    theta-independent). Directly exercises the absorbing fundamental matrix:
    z_00 = 1, n_1 = z_01·z_12/z_02 = 1, n_2 = z_22 = 1."""
    # Directed chain 0 -> 1 -> 2, unit costs; node 2 has no outgoing edge.
    m = csr_matrix(([1.0, 1.0], ([0, 1], [1, 2])), shape=(3, 3))
    for theta in (0.3, 1.0, 5.0):
        passages, n = rsp_passages(m, 0, [2], theta=theta)
        assert n == 3
        assert np.allclose(passages, [1.0, 1.0, 1.0]), theta


def test_absorbing_free_energy_unit_chain_equals_cost():
    """On the same forced chain the free-energy distance equals the path cost:
    z_st = exp(-theta*c~) for the single path, so -(cbar/theta) ln z_st = cost,
    for any theta."""
    m = csr_matrix(([1.0, 1.0], ([0, 1], [1, 2])), shape=(3, 3))
    for theta in (0.3, 1.0, 5.0):
        _, _, d = rsp_passages(m, 0, [2], theta=theta, normalize=False,
                               return_distance=True)
        assert d[0] == pytest.approx(2.0, rel=1e-9)   # two unit-cost edges


def _carrying(passages, frac=0.01):
    """Number of cells carrying at least ``frac`` of the peak passage."""
    return int(np.count_nonzero(passages >= frac))


def test_output_shape_and_range(slope_dem, cellsize):
    m, rows, cols = build_conductance(slope_dem, cellsize, cf.tobler)
    s = rowcol_to_node(0, 0, cols)
    t = rowcol_to_node(rows - 1, cols - 1, cols)
    passages, n = rsp_passages(m, s, [t], theta=1.0)
    assert n == rows * cols
    assert passages.shape == (n,)
    assert np.all(np.isfinite(passages))
    assert passages.min() >= 0.0 and passages.max() == pytest.approx(1.0)
    assert passages[s] > 0.0 and passages[t] > 0.0


def test_theta_zero_rejected(slope_dem, cellsize):
    m, _, cols = build_conductance(slope_dem, cellsize, cf.tobler)
    with pytest.raises(ValueError):
        rsp_passages(m, 0, [10], theta=0.0)
    with pytest.raises(ValueError):
        rsp_passages(m, 0, [10], theta=-1.0)


def test_high_theta_concentrates_on_lcp(slope_dem, cellsize):
    """Large theta: passage mass collapses onto the least-cost path."""
    m, rows, cols = build_conductance(slope_dem, cellsize, cf.tobler)
    s = rowcol_to_node(0, 0, cols)
    t = rowcol_to_node(rows - 1, cols - 1, cols)
    passages, _ = rsp_passages(m, s, [t], theta=50.0)
    lcp_nodes, _ = least_cost_path(m, s, t)
    # Every LCP cell carries passage; the high-passage set is essentially the LCP.
    assert all(passages[node] > 0.0 for node in lcp_nodes)
    assert _carrying(passages, 0.05) <= len(lcp_nodes) + 2


def test_low_theta_spreads_more_than_high_theta(slope_dem, cellsize):
    """Small theta explores (circuit-like) — many more cells carry passage."""
    m, rows, cols = build_conductance(slope_dem, cellsize, cf.tobler)
    s = rowcol_to_node(0, 0, cols)
    t = rowcol_to_node(rows - 1, cols - 1, cols)
    lo, _ = rsp_passages(m, s, [t], theta=0.05)
    hi, _ = rsp_passages(m, s, [t], theta=50.0)
    assert _carrying(lo, 0.01) > _carrying(hi, 0.01)


def test_concentration_is_monotone_in_theta(slope_dem, cellsize):
    m, rows, cols = build_conductance(slope_dem, cellsize, cf.tobler)
    s = rowcol_to_node(0, 0, cols)
    t = rowcol_to_node(rows - 1, cols - 1, cols)
    counts = [_carrying(rsp_passages(m, s, [t], theta=th)[0], 0.1)
              for th in (0.05, 0.5, 5.0, 50.0)]
    # Rising theta concentrates the surface -> fewer carrying cells.
    assert counts == sorted(counts, reverse=True)


def test_free_energy_distance(slope_dem, cellsize):
    m, rows, cols = build_conductance(slope_dem, cellsize, cf.tobler)
    s = rowcol_to_node(0, 0, cols)
    t = rowcol_to_node(rows - 1, cols - 1, cols)
    _, lcp_cost = least_cost_path(m, s, t)
    _, _, d_lo = rsp_passages(m, s, [t], theta=0.1, return_distance=True)
    _, _, d_hi = rsp_passages(m, s, [t], theta=50.0, return_distance=True)
    assert np.isfinite(d_lo[0]) and np.isfinite(d_hi[0])
    # The free-energy distance is >= the shortest-path cost and shrinks toward
    # it as theta grows (entropy-regularised distance, LCP in the limit).
    assert d_hi[0] >= lcp_cost - 1e-6
    assert d_lo[0] > d_hi[0]
    assert d_hi[0] == pytest.approx(lcp_cost, rel=0.10)


def test_unreachable_destination_is_inf(slope_dem, cellsize):
    """A NoData-isolated destination is unreachable -> inf distance, skipped."""
    dem = slope_dem.copy()
    rows, cols = dem.shape
    # Ring-fence the destination cell with NoData so no edge reaches it.
    dem[rows - 2:, cols - 2:] = np.nan
    m, _, cols = build_conductance(dem, cellsize, cf.tobler)
    s = rowcol_to_node(0, 0, cols)
    t = rowcol_to_node(rows - 1, cols - 1, cols)
    passages, _, dist = rsp_passages(m, s, [t], theta=1.0, return_distance=True)
    assert not np.isfinite(dist[0])
    assert np.all(passages == 0.0)


def test_multiple_destinations_accumulate(slope_dem, cellsize):
    m, rows, cols = build_conductance(slope_dem, cellsize, cf.tobler)
    s = rowcol_to_node(0, 0, cols)
    t1 = rowcol_to_node(rows - 1, cols - 1, cols)
    t2 = rowcol_to_node(rows - 1, 0, cols)
    passages, _, dists = rsp_passages(
        m, s, [t1, t2], theta=1.0, return_distance=True)
    assert len(dists) == 2 and all(np.isfinite(d) for d in dists)
    assert passages[t1] > 0.0 and passages[t2] > 0.0


@pytest.mark.parametrize("normalize", [True, False])
def test_normalize_on_and_off_run(slope_dem, cellsize, normalize):
    m, rows, cols = build_conductance(slope_dem, cellsize, cf.tobler)
    s = rowcol_to_node(0, 0, cols)
    t = rowcol_to_node(rows - 1, cols - 1, cols)
    theta = 1.0 if normalize else 1e-3
    passages, _ = rsp_passages(m, s, [t], theta=theta, normalize=normalize)
    assert np.all(np.isfinite(passages)) and passages.max() == pytest.approx(1.0)


# --- numerical range ------------------------------------

def _chain_free_energy(matrix, theta):
    """-(cbar/theta) ln z_0,n-1 on a one-row grid, summed in the log domain:
    h_i = r_i * h_{i+1} with r_i = w_fwd / (1 - w_back * r_{i-1})."""
    cbar = matrix.data.mean()
    log_z, r = 0.0, 0.0
    for i in range(matrix.shape[0] - 1):
        fwd = matrix[i, i + 1]
        back = matrix[i, i - 1] if i else np.inf
        total = 1.0 / fwd + 1.0 / back
        w_f = np.exp(-theta * fwd / cbar) / fwd / total
        w_b = np.exp(-theta * back / cbar) / back / total
        r = w_f / (1.0 - w_b * r)
        log_z += np.log(r)
    return -cbar / theta * log_z


@pytest.mark.parametrize("n, theta", [(500, 1.0), (2500, 1.0), (1500, 40.0)])
def test_long_path_does_not_underflow(n, theta):
    """A reachable target on a long flat row must not come out as
    unreachable: z_st is far below the smallest double here."""
    m, _, _ = build_conductance(np.zeros((1, n)), 30.0, cf.tobler)
    _, lcp_cost = least_cost_path(m, 0, n - 1)
    passages, _, dist = rsp_passages(
        m, 0, [n - 1], theta=theta, return_distance=True)
    assert dist[0] == pytest.approx(_chain_free_energy(m, theta), rel=1e-9)
    assert dist[0] > lcp_cost
    # The only route uses every cell.
    assert passages.min() > 0.5 and passages.max() == pytest.approx(1.0)


def test_long_path_on_uneven_ground_stays_directional():
    z = np.cumsum(np.random.default_rng(0).normal(0.5, 3.0, 900))[None, :]
    up, _, _ = build_conductance(z, 30.0, cf.tobler)
    down, _, _ = build_conductance(z[:, ::-1], 30.0, cf.tobler)
    d_up = rsp_passages(up, 0, [899], 1.0, return_distance=True)[2][0]
    d_back = rsp_passages(up, 899, [0], 1.0, return_distance=True)[2][0]
    assert d_up == pytest.approx(_chain_free_energy(up, 1.0), rel=1e-9)
    assert d_back == pytest.approx(_chain_free_energy(down, 1.0), rel=1e-9)
    assert d_up != pytest.approx(d_back, rel=1e-3)


def test_scaled_solution_matches_dense_fundamental_matrix(slope_dem, cellsize):
    """The rescaling must not change the result: compare with the textbook
    formula n_i = z_si z_it / z_st on a grid small enough for it."""
    m, rows, cols = build_conductance(slope_dem, cellsize, cf.tobler)
    s, t, theta = 3, rows * cols - 2, 0.7
    cost = m.toarray()
    cbar = m.data.mean()
    p = np.divide(1.0, cost, out=np.zeros_like(cost), where=cost > 0)
    w = p / p.sum(axis=1, keepdims=True) * np.exp(-theta * cost / cbar)
    w[t] = 0.0
    z = np.linalg.inv(np.eye(len(w)) - w)
    expected = z[s] * z[:, t] / z[s, t]
    passages, _, dist = rsp_passages(m, s, [t], theta, return_distance=True)
    assert np.allclose(passages, expected / expected.max(), rtol=1e-9)
    assert dist[0] == pytest.approx(-cbar / theta * np.log(z[s, t]))


def test_numerical_failure_is_not_reported_as_unreachable(
        slope_dem, cellsize, monkeypatch):
    from core import rsp

    class Broken:
        def solve(self, b, trans="N"):
            return np.full_like(b, np.nan)

    monkeypatch.setattr(rsp, "splu", lambda a, **kwargs: Broken())
    m, _, _ = build_conductance(slope_dem, cellsize, cf.tobler)
    with pytest.raises(rsp.RspNumericalError, match="reachable"):
        rsp_passages(m, 0, [10], theta=1.0)


# --- small theta and strong cost contrasts ------------------------------------

def _three_chain(out, back, ahead):
    return csr_matrix(([out, back, ahead], ([0, 1, 1], [1, 0, 2])),
                      shape=(3, 3))


def _exact_three_chain(out, back, ahead, theta):
    """-(cbar/theta) ln z_02 of the chain in 60-digit arithmetic."""
    from decimal import Decimal, localcontext
    with localcontext() as ctx:
        ctx.prec = 60
        out, back, ahead = Decimal(out), Decimal(back), Decimal(ahead)
        scale = Decimal(theta) * 3 / (out + back + ahead)
        p = back / (back + ahead)                    # 1 -> 2, by conductance
        z = ((-scale * (out + ahead)).exp() * p
             / (1 - (1 - p) * (-scale * (out + back)).exp()))
        return float(-z.ln() / scale)


@pytest.mark.parametrize("theta", [1e-6, 1.0])
@pytest.mark.parametrize("cheap", [1.0, 1e-6, 1e-10, 1e-12, 1e-14])
def test_cost_contrast_at_small_theta(cheap, theta):
    """The walk shuttles ~1/cheap times between nodes 0 and 1. Rounding of
    I - W gave -6.4 and -265 instead of ~3 here, below the shortest path."""
    m = _three_chain(cheap, cheap, 1.0)
    passages, _, dist = rsp_passages(m, 0, [2], theta, return_distance=True)
    assert dist[0] == pytest.approx(
        _exact_three_chain(cheap, cheap, 1.0, theta), rel=1e-9)
    assert dist[0] >= cheap + 1.0
    assert passages.min() >= 0.0


@pytest.mark.parametrize("cheap", [1e-17, 1e-20])
def test_unresolvable_contrast_raises_its_own_error(cheap):
    """Beyond double precision: no RuntimeError, no made-up distance."""
    from core.rsp import RspNumericalError
    with pytest.raises(RspNumericalError, match="contrast"):
        rsp_passages(_three_chain(cheap, cheap, 1.0), 0, [2], 1e-6)


@pytest.mark.parametrize("theta", [1e-6, 1e-2, 1.0, 30.0])
def test_never_below_the_shortest_path_on_contrasting_friction(theta):
    from core.conductance import build_conductance_friction
    rng = np.random.default_rng(4)
    fr = 10.0 ** rng.uniform(-8, 0, (12, 12))
    m, _, _ = build_conductance_friction(fr, 10.0)
    _, lcp_cost = least_cost_path(m, 0, 143)
    _, _, dist = rsp_passages(m, 0, [143], theta, return_distance=True)
    assert np.isfinite(dist[0]) and dist[0] >= lcp_cost * (1 - 1e-9)


def test_origin_is_destination(slope_dem, cellsize):
    m, _, _ = build_conductance(slope_dem, cellsize, cf.tobler)
    passages, _, dist = rsp_passages(m, 5, [5], 1.0, return_distance=True)
    assert dist == [0.0]
    assert np.flatnonzero(passages).tolist() == [5]


def test_tiny_path_weights_on_hilly_terrain():
    """Small theta on real-looking relief: z_st is ~1e-150 although no cost is
    extreme. Row exchanges in the LU drowned it in rounding (99.2 instead of
    109.5 times the least cost). Reference: x <- W x + e_t, which only adds
    positive numbers and cannot cancel."""
    from scipy.ndimage import gaussian_filter
    from core.rsp import _reference_walk
    n, theta = 200, 0.01
    dem = gaussian_filter(np.random.default_rng(0).normal(0, 1, (n, n)), 12)
    dem *= 150.0 / dem.std()
    m, _, _ = build_conductance(dem, 30.0, cf.minetti)
    t = n * n - 1
    p_ref, cbar = _reference_walk(m, True)
    w = csr_matrix((p_ref.data * np.exp(-theta * m.data / cbar),
                    p_ref.indices, p_ref.indptr), shape=m.shape)
    w.data[w.indptr[t]:w.indptr[t + 1]] = 0.0
    x = np.zeros(n * n)
    x[t] = 1.0
    for _ in range(7000):
        x = w @ x
        x[t] = 1.0
    _, _, dist = rsp_passages(m, 0, [t], theta, return_distance=True)
    assert dist[0] == pytest.approx(-cbar / theta * np.log(x[0]), rel=1e-9)


# --- one-way dead ends ---------------------------------------------------------

@pytest.mark.parametrize("theta", [1e-3, 0.1, 1.0])
def test_dead_end_counts_as_lost_walks(theta):
    """0 -> 1 -> 2 with a one-way exit 0 -> 3 taken by a quarter of the walks:
    z_02 = 0.75 exp(-theta * 10), whatever happens to node 3."""
    m = csr_matrix(([1.0, 9.0, 3.0], ([0, 1, 0], [1, 2, 3])), shape=(4, 4))
    passages, _, dist = rsp_passages(
        m, 0, [2], theta, normalize=False, return_distance=True)
    assert dist[0] == pytest.approx(10.0 - np.log(0.75) / theta, rel=1e-12)
    assert np.allclose(passages, [1.0, 1.0, 1.0, 0.0])


def test_random_directed_graphs_match_the_textbook_formula():
    """Directed graphs, many with dead ends, against n_i = z_si z_it / z_st
    from a dense solve of the whole graph."""
    from core.lcp import accumulated_cost
    rng = np.random.default_rng(8)
    n, s, t = 15, 0, 14
    checked = dead_ends = 0
    for _ in range(60):
        edge = rng.random((n, n)) < rng.choice([0.12, 0.2, 0.35])
        np.fill_diagonal(edge, False)
        cost = np.where(edge, 10.0 ** rng.uniform(-1.0, 0.5, (n, n)), 0.0)
        m = csr_matrix(cost)
        reach = np.isfinite(accumulated_cost(m.transpose().tocsr(), [t]))
        if not reach[s]:
            continue
        dead_ends += not reach.all()
        for theta in (0.01, 1.0):
            p = np.divide(1.0, cost, out=np.zeros_like(cost), where=cost > 0)
            p /= np.maximum(p.sum(axis=1, keepdims=True), 1e-300)
            w = p * np.exp(-theta * cost / m.data.mean())
            w[t] = 0.0
            # Walks in a closed dead-end cycle never return; leave them out.
            w = w[np.ix_(reach, reach)]
            z = np.linalg.inv(np.eye(len(w)) - w)
            i, k = np.searchsorted(np.flatnonzero(reach), [s, t])
            expected = np.zeros(n)
            expected[reach] = z[i] * z[:, k] / z[i, k]
            passages, _, dist = rsp_passages(
                m, s, [t], theta, return_distance=True)
            assert dist[0] == pytest.approx(
                -m.data.mean() / theta * np.log(z[i, k]), rel=1e-8)
            assert np.allclose(passages, expected / expected.max(), atol=1e-9)
            checked += 1
    assert checked >= 40 and dead_ends >= 10


def test_dead_end_in_a_slope_table_model():
    """The same through build_conductance: a drop that can be descended but not
    climbed back is a dead end beside the route."""
    dem = np.array([[0.0, 0.0, 0.0], [-50.0, np.nan, np.nan]])
    m, _, _ = build_conductance(
        dem, 10.0, cf.slope_table, neighbours=4,
        cost_params={"table": "-80,1\n0,1\n10,1", "table_unit": "degrees"})
    assert m[0, 3] > 0.0 and m[3, 0] == 0.0
    _, _, dist = rsp_passages(m, 0, [2], 1.0, normalize=False,
                              return_distance=True)
    # All costs are 10: 0 -> 1 with p = 1/2, 1 -> 2 or back to 0 with 1/2 each.
    e = np.exp(-10.0)
    assert dist[0] == pytest.approx(-np.log(0.25 * e**2 / (1 - 0.25 * e**2)))


# --- net passages --------------------------------------------------------------

def _flows_by_inverse(m, s, t, theta):
    """Total and net passages from the dense fundamental matrix."""
    cost = m.toarray()
    p = np.divide(1.0, cost, out=np.zeros_like(cost), where=cost > 0)
    w = p / p.sum(axis=1, keepdims=True) * np.exp(-theta * cost / m.data.mean())
    w[t] = 0.0
    z = np.linalg.inv(np.eye(len(w)) - w)
    steps = z[s][:, None] * w * z[:, t][None, :] / z[s, t]
    net = np.abs(steps - steps.T).sum(axis=1) / 2.0
    net[[s, t]] += 0.5
    return z[s] * z[:, t] / z[s, t], net


@pytest.mark.parametrize("theta", [0.01, 1.0, 20.0])
def test_net_passages_match_the_dense_formula(slope_dem, cellsize, theta):
    m, rows, cols = build_conductance(slope_dem, cellsize, cf.tobler)
    s, t = 3, rows * cols - 2
    total, net = _flows_by_inverse(m, s, t, theta)
    got, _, d_net = rsp_passages(m, s, [t], theta, net=True,
                                 return_distance=True)
    all_, _, d_total = rsp_passages(m, s, [t], theta, return_distance=True)
    assert np.allclose(got, net / net.max(), atol=1e-10)
    assert np.allclose(all_, total / total.max(), atol=1e-10)
    assert d_net == d_total


def test_net_passages_tend_to_the_circuit_current_on_symmetric_costs():
    """The limit the documentation names: net yes, total no."""
    from core.circuit import current_density
    from core.conductance import build_conductance_friction
    fr = np.random.default_rng(0).uniform(1, 4, (20, 30))
    m, _, _ = build_conductance_friction(fr, 10.0)
    s, t = 10 * 30 + 5, 9 * 30 + 25
    current, _ = current_density(m, s, t)
    inner = np.ones(current.size, bool)
    inner[[s, t]] = False
    net, _ = rsp_passages(m, s, [t], 1e-7, net=True)
    ratio = net[inner] / current[inner]
    assert np.allclose(ratio, ratio.mean(), rtol=1e-3)
    total, _ = rsp_passages(m, s, [t], 1e-7)
    assert np.corrcoef(total[inner], current[inner])[0, 1] < 0.6


def test_net_passages_on_a_forced_route_are_one():
    m, _, _ = build_conductance(np.zeros((1, 900)), 30.0, cf.tobler)
    for theta in (0.01, 1.0, 40.0):
        net, _ = rsp_passages(m, 0, [899], theta, net=True)
        assert np.allclose(net, 1.0, atol=1e-6)


def test_net_passages_with_dead_ends_and_several_destinations():
    m = csr_matrix(([1.0, 9.0, 3.0], ([0, 1, 0], [1, 2, 3])), shape=(4, 4))
    net, _ = rsp_passages(m, 0, [2], 0.1, normalize=False, net=True)
    assert np.allclose(net, [1.0, 1.0, 1.0, 0.0])
    net, _ = rsp_passages(m, 0, [2, 3], 0.1, normalize=False, net=True)
    assert np.allclose(net, [1.0, 0.5, 0.5, 0.5])
    net, _ = rsp_passages(m, 0, [0], 0.1, net=True)
    assert net.tolist() == [1.0, 0.0, 0.0, 0.0]


def test_several_destinations_do_not_tend_to_the_circuit_current():
    """The documented limit is for one destination: RSP adds up one walk per
    destination, the circuit splits one current between them."""
    from core.circuit import current_density
    chain = csr_matrix(np.eye(5, k=1) + np.eye(5, k=-1))
    net, _ = rsp_passages(chain, 0, [3, 4], 1e-6, net=True)
    assert np.allclose(net, [1.0, 1.0, 1.0, 1.0, 0.5], atol=1e-4)
    current, _ = current_density(chain, 0, [3, 4])
    assert np.allclose(current, [0.5, 1.0, 1.0, 0.5, 0.0])
    # one destination: equal between the ends, half the current at the ends
    net, _ = rsp_passages(chain, 0, [4], 1e-6, net=True)
    current, _ = current_density(chain, 0, 4)
    assert np.allclose(net, 1.0, atol=1e-4)
    assert np.allclose(current, [0.5, 1.0, 1.0, 1.0, 0.5])
