# -*- coding: utf-8 -*-
"""Invariants for the slope-driven conductance builder."""

import numpy as np
import pytest

from core import cost_functions as cf
from core.conductance import (
    build_conductance, build_conductance_friction, node_to_rowcol,
    rowcol_to_node,
)
from core.lcp import least_cost_path


def test_matrix_is_asymmetric(slope_dem, cellsize):
    """The central invariant: directional slope => asymmetric matrix."""
    m, rows, cols = build_conductance(slope_dem, cellsize, cf.tobler)
    assert (rows, cols) == slope_dem.shape
    assert (m != m.T).nnz > 0


def test_weights_finite_and_positive(slope_dem, cellsize):
    m, _, _ = build_conductance(slope_dem, cellsize, cf.tobler)
    assert m.nnz > 0
    assert np.all(np.isfinite(m.data))
    assert np.all(m.data > 0.0)


@pytest.mark.parametrize("neighbours", [4, 8, 16])
def test_neighbour_counts(slope_dem, cellsize, neighbours):
    m, _, _ = build_conductance(slope_dem, cellsize, cf.tobler,
                                neighbours=neighbours)
    assert m.nnz > 0


def test_invalid_neighbours_raises(slope_dem, cellsize):
    with pytest.raises(ValueError):
        build_conductance(slope_dem, cellsize, cf.tobler, neighbours=5)


def test_nodata_cell_is_isolated(slope_dem, cellsize):
    """A NaN cell must have no incident edges (unreachable, not free)."""
    dem = slope_dem.copy()
    dem[3, 3] = np.nan
    m, _, cols = build_conductance(dem, cellsize, cf.tobler)
    node = rowcol_to_node(3, 3, cols)
    assert m[node].nnz == 0          # no outgoing edges
    assert m[:, node].nnz == 0       # no incoming edges
    assert np.all(np.isfinite(m.data))


def test_node_helpers_roundtrip():
    cols = 8
    for row in range(8):
        for col in range(cols):
            node = rowcol_to_node(row, col, cols)
            assert node_to_rowcol(node, cols) == (row, col)


# --- barrier / multiplier raster -------------------------------------------

def test_unit_multiplier_is_a_noop(slope_dem, cellsize):
    """A multiplier of all ones must reproduce the un-multiplied matrix."""
    base, _, _ = build_conductance(slope_dem, cellsize, cf.tobler)
    ones = np.ones_like(slope_dem)
    m, _, _ = build_conductance(slope_dem, cellsize, cf.tobler, multiplier=ones)
    assert m.nnz == base.nnz
    assert np.allclose(m.data, base.data)


def test_constant_multiplier_scales_costs(slope_dem, cellsize):
    base, _, _ = build_conductance(slope_dem, cellsize, cf.tobler)
    twos = np.full_like(slope_dem, 2.0)
    m, _, _ = build_conductance(slope_dem, cellsize, cf.tobler, multiplier=twos)
    assert np.allclose(m.data, 2.0 * base.data)


def test_multiplier_preserves_asymmetry(slope_dem, cellsize):
    twos = np.full_like(slope_dem, 2.0)
    m, _, _ = build_conductance(slope_dem, cellsize, cf.tobler, multiplier=twos)
    assert (m != m.T).nnz > 0


def test_impassable_multiplier_cell_is_isolated(slope_dem, cellsize):
    """NoData / non-positive multiplier marks an impassable barrier."""
    mult = np.ones_like(slope_dem)
    mult[3, 3] = np.nan          # e.g. a cliff
    mult[5, 2] = 0.0             # zero is also impassable
    m, _, cols = build_conductance(
        slope_dem, cellsize, cf.tobler, multiplier=mult)
    for r, c in [(3, 3), (5, 2)]:
        node = rowcol_to_node(r, c, cols)
        assert m[node].nnz == 0
        assert m[:, node].nnz == 0


def test_multiplier_shape_mismatch_raises(slope_dem, cellsize):
    with pytest.raises(ValueError):
        build_conductance(slope_dem, cellsize, cf.tobler,
                          multiplier=np.ones((4, 4)))


# --- cost_params passthrough -----------------------------------------------

def test_cost_params_are_forwarded(slope_dem, cellsize):
    """Pandolf params threaded via cost_params must reach the cost function."""
    light, _, _ = build_conductance(
        slope_dem, cellsize, cf.pandolf, cost_params={"load": 0.0})
    heavy, _, _ = build_conductance(
        slope_dem, cellsize, cf.pandolf, cost_params={"load": 40.0})
    assert light.nnz == heavy.nnz
    assert not np.allclose(light.data, heavy.data)
    assert np.all(heavy.data > light.data)


def test_cost_params_default_is_noop(slope_dem, cellsize):
    """Omitting cost_params must equal passing an empty dict."""
    a, _, _ = build_conductance(slope_dem, cellsize, cf.tobler)
    b, _, _ = build_conductance(slope_dem, cellsize, cf.tobler, cost_params={})
    assert np.allclose(a.data, b.data)


# --- long edges must not jump barriers --------------------

@pytest.mark.parametrize("neighbours", [4, 8, 16])
@pytest.mark.parametrize("barrier", ["nodata", "multiplier"])
def test_full_barrier_column_separates(neighbours, barrier):
    dem, mult = np.zeros((2, 3)), None
    if barrier == "nodata":
        dem[:, 1] = np.nan
    else:
        mult = np.ones((2, 3))
        mult[:, 1] = 0.0
    m, _, _ = build_conductance(dem, 10.0, cf.tobler, neighbours=neighbours,
                                multiplier=mult)
    for a, b in ((0, 5), (5, 0), (2, 3), (3, 2)):
        assert least_cost_path(m, a, b)[0] == []
    m, _, _ = build_conductance(dem.T, 10.0, cf.tobler, neighbours=neighbours,
                                multiplier=None if mult is None else mult.T)
    assert least_cost_path(m, 0, 5)[0] == []


def test_knight_move_needs_both_crossed_cells():
    """(0,0) -> (1,2) runs through (0,1) and (1,1); one blocked cell is
    enough to close it, cells beside the line are not."""
    for blocked, is_open in (((0, 1), False), ((1, 1), False),
                             ((1, 0), True), ((0, 2), True)):
        dem = np.zeros((2, 3))
        dem[blocked] = np.nan
        m, _, _ = build_conductance(dem, 10.0, cf.tobler, neighbours=16)
        assert (m[0, 5] > 0) == is_open


@pytest.mark.parametrize("neighbours", [4, 8, 16])
@pytest.mark.parametrize("builder", ["multiplier", "nodata", "friction"])
def test_dropped_edges_do_not_reach_the_cost_function(
        cellsize, neighbours, builder):
    """Regression: an implausible Pandolf rate on an edge that a barrier removes
    stopped the run. Here only the edges at the closed cell are sloped."""
    dem = np.full((7, 7), 100.0)
    dem[3, 3] = 100.0 + 0.06 * cellsize
    closed = np.zeros(dem.shape, dtype=bool)
    closed[3, 3] = True
    params = {"velocity": 0.1, "terrain": 50.0}

    def build(shut):
        layer = np.where(shut, 0.0, 1.0)
        if builder == "friction":
            return build_conductance_friction(
                layer, cellsize, neighbours=neighbours, dem=dem, cost_fn=cf.pandolf,
                cost_params=params)[0]
        kwargs = ({"multiplier": layer} if builder == "multiplier"
                  else {"nodata_mask": shut})
        return build_conductance(dem, cellsize, cf.pandolf, neighbours=neighbours,
                                 cost_params=params, **kwargs)[0]

    m = build(closed)
    node = 3 * 7 + 3
    assert m[node].nnz == 0 and m[:, node].nnz == 0
    assert m.nnz > 0 and np.all(m.data > 0)
    with pytest.raises(ValueError, match="standing still"):
        build(np.zeros_like(closed))


# --- maximum slope -----------------------------------------------------------

def _build(dem, cellsize, neighbours=8, **params):
    return build_conductance(dem, cellsize, cf.tobler, neighbours=neighbours,
                             cost_params=params or None)[0]


@pytest.mark.parametrize("neighbours", [4, 8, 16])
def test_max_slope_drops_exactly_the_steeper_edges(neighbours, cellsize):
    """On a plane every half of an edge has the edge's own slope, so the limit
    must select by that slope alone, uphill and downhill alike."""
    dem = np.add.outer(np.arange(8) * 5.0, np.arange(8) * 1.0)
    full = _build(dem, cellsize, neighbours).tocoo()
    r0, c0 = np.divmod(full.row, 8)
    r1, c1 = np.divmod(full.col, 8)
    slope = ((dem[r1, c1] - dem[r0, c0])
             / (cellsize * np.hypot(r1 - r0, c1 - c0)))
    keep = np.abs(slope) <= 0.4
    assert 0 < keep.sum() < keep.size
    limited = _build(dem, cellsize, neighbours, max_slope=0.4).tocoo()
    want = sorted(zip(full.row[keep], full.col[keep], full.data[keep]))
    assert sorted(zip(limited.row, limited.col, limited.data)) == want


def test_max_slope_includes_the_limit_itself(slope_dem, cellsize):
    """The plane rises exactly 50 % per row; 50 % is allowed, 49 % is not."""
    cols = slope_dem.shape[1]
    for nb in (4, 8, 16):
        m = _build(slope_dem, cellsize, nb, max_slope=0.5)
        assert (m != _build(slope_dem, cellsize, nb)).nnz == 0
        m = _build(slope_dem, cellsize, nb, max_slope=0.49)
        assert m[0, cols] == 0 and m[cols, 0] == 0
        assert m[0, 1] > 0                   # along the contour


def test_max_slope_keeps_the_matrix_asymmetric(slope_dem, cellsize):
    m = _build(slope_dem, cellsize, max_slope=0.4)
    assert abs(m - m.T).max() > 0            # diagonals: 35 %


@pytest.mark.parametrize("depth", [-20.0, 20.0])
def test_knight_move_cannot_jump_a_ditch_or_bank(depth, cellsize):
    """A one-cell ditch or bank separates the two sides for every
    neighbourhood, although a knight move over it starts and ends level."""
    dem = np.zeros((7, 7))
    dem[3, :] = depth
    for nb in (4, 8, 16):
        assert least_cost_path(_build(dem, cellsize, nb), 3, 45)[0]
        m = _build(dem, cellsize, nb, max_slope=0.5)
        assert least_cost_path(m, 3, 45) == ([], np.inf)


def test_max_slope_is_not_passed_to_the_cost_function(slope_dem, cellsize):
    """The builder applies it, so a callable without ``**_`` works too, and
    never sees a slope beyond the limit."""
    seen = []

    def cost(slope, distance):
        seen.append(slope[np.isfinite(slope)])
        return np.full(slope.shape, distance)

    params = {"max_slope": 0.4}
    build_conductance(slope_dem, cellsize, cost, cost_params=params)
    assert np.abs(np.concatenate(seen)).max() <= 0.4
    assert params == {"max_slope": 0.4}      # the caller's dict is untouched


@pytest.mark.parametrize("bad", [0, -0.1, float("nan")])
def test_unusable_max_slope_is_rejected(bad, slope_dem, cellsize):
    with pytest.raises(ValueError, match="max_slope"):
        _build(slope_dem, cellsize, max_slope=bad)
