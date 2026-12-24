# -*- coding: utf-8 -*-
"""Invariants for the friction-driven conductance builder."""

import numpy as np
import pytest

from core import cost_functions as cf
from core.conductance import (
    build_conductance, build_conductance_friction, rowcol_to_node,
)
from core.lcp import least_cost_path


def test_friction_only_is_symmetric(friction, cellsize):
    """Pure friction is isotropic, so the matrix is symmetric (correct, not a
    forbidden symmetrisation of a slope matrix)."""
    m, _, _ = build_conductance_friction(friction, cellsize)
    assert m.nnz > 0
    assert (m != m.T).nnz == 0
    assert np.all(np.isfinite(m.data))
    assert np.all(m.data > 0.0)


def test_combined_with_dem_is_asymmetric(friction, slope_dem, cellsize):
    m, _, _ = build_conductance_friction(
        friction, cellsize, dem=slope_dem, cost_fn=cf.tobler)
    assert (m != m.T).nnz > 0
    assert np.all(np.isfinite(m.data))
    assert np.all(m.data > 0.0)


def test_nonpositive_friction_is_impassable(friction, cellsize):
    fric = friction.copy()
    fric[4, 4] = -1.0
    m, _, cols = build_conductance_friction(fric, cellsize)
    node = rowcol_to_node(4, 4, cols)
    assert m[node].nnz == 0
    assert m[:, node].nnz == 0


def test_shape_mismatch_raises(friction, cellsize):
    with pytest.raises(ValueError):
        build_conductance_friction(
            friction, cellsize, dem=friction[:4, :4], cost_fn=cf.tobler)


def test_dem_without_cost_fn_raises(friction, slope_dem, cellsize):
    with pytest.raises(ValueError):
        build_conductance_friction(friction, cellsize, dem=slope_dem)


def test_invalid_neighbours_raises(friction, cellsize):
    with pytest.raises(ValueError):
        build_conductance_friction(friction, cellsize, neighbours=5)


@pytest.mark.parametrize("with_dem", [False, True])
def test_long_edges_do_not_jump_barriers(with_dem):
    """Regression: 16-neighbour edges crossed an impassable column."""
    fr = np.ones((2, 3))
    fr[:, 1] = 0.0
    kw = {"dem": np.zeros((2, 3)), "cost_fn": cf.tobler} if with_dem else {}
    m, _, _ = build_conductance_friction(fr, 10.0, neighbours=16, **kw)
    assert least_cost_path(m, 0, 5)[0] == []
    if with_dem:                       # the same with the hole in the DEM
        kw["dem"][:, 1] = np.nan
        m, _, _ = build_conductance_friction(
            np.ones((2, 3)), 10.0, neighbours=16, **kw)
        assert least_cost_path(m, 0, 5)[0] == []


def test_max_slope_applies_with_a_dem_and_needs_one(slope_dem, cellsize):
    ones = np.ones_like(slope_dem)
    params = {"max_slope": 0.4}
    m = build_conductance_friction(
        ones, cellsize, neighbours=16, dem=slope_dem, cost_fn=cf.tobler,
        cost_params=params)[0]
    want = build_conductance(slope_dem, cellsize, cf.tobler, neighbours=16,
                             cost_params=params)[0]
    assert abs(m - want).max() < 1e-12 and m.nnz == want.nnz
    with pytest.raises(ValueError, match="needs a dem"):
        build_conductance_friction(ones, cellsize, cost_params=params)
