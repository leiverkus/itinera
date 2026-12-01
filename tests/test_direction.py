# -*- coding: utf-8 -*-
"""Direction check: forward vs reverse least-cost path."""

import numpy as np
import pytest
from scipy.ndimage import gaussian_filter

from core import cost_functions as cf
from core.conductance import build_conductance
from core.direction import direction_check, nodes_to_xy


def _hills(seed=4, n=25):
    rng = np.random.default_rng(seed)
    return gaussian_filter(rng.random((n, n)), 3) * 400.0


def test_wheeled_paths_differ_by_direction():
    dem = _hills()
    m, rows, cols = build_conductance(dem, 10.0, cf.wheeled)
    o, d = 0, rows * cols - 1
    res = direction_check(m, o, d, cols, 10.0, buffer_distance=10.0)
    fwd, rev = res["forward_nodes"], res["reverse_nodes"]
    assert fwd[0] == o and fwd[-1] == d
    assert rev[0] == d and rev[-1] == o
    assert not res["identical"]
    assert res["shared_cells_pct"] < 100.0
    assert res["max_separation_m"] > 10.0
    assert 0.0 <= res["overlap_pct"] < 100.0
    assert res["pdi"] > 0.0
    assert res["cost_ratio"] != pytest.approx(1.0)


def test_reverse_cost_matches_reverse_dijkstra():
    """The reverse leg is a genuine B->A search on the untransposed matrix."""
    from core.lcp import least_cost_path
    dem = _hills()
    m, rows, cols = build_conductance(dem, 10.0, cf.tobler)
    o, d = 3, rows * cols - 5
    res = direction_check(m, o, d, cols, 10.0)
    assert res["reverse_cost"] == pytest.approx(least_cost_path(m, d, o)[1])
    assert res["forward_cost"] == pytest.approx(least_cost_path(m, o, d)[1])


def test_symmetric_function_gives_identical_paths():
    dem = _hills()
    m, rows, cols = build_conductance(dem, 10.0, cf.herzog_vehicle)
    res = direction_check(m, 0, rows * cols - 1, cols, 10.0)
    assert res["identical"]
    assert res["cost_ratio"] == pytest.approx(1.0)
    assert res["shared_cells_pct"] == pytest.approx(100.0)
    assert res["overlap_pct"] == pytest.approx(100.0)
    assert res["max_separation_m"] == pytest.approx(0.0, abs=1e-9)
    assert res["pdi"] == pytest.approx(0.0, abs=1e-9)


def test_no_path_gives_nan_metrics(slope_dem, cellsize):
    dem = slope_dem.copy()
    dem[:, 4] = np.nan                       # wall splits the grid
    m, rows, cols = build_conductance(dem, cellsize, cf.tobler)
    res = direction_check(m, 0, cols - 1, cols, cellsize)
    assert res["forward_nodes"] == [] and np.isinf(res["forward_cost"])
    assert np.isnan(res["cost_ratio"]) and np.isnan(res["overlap_pct"])


def test_same_point_and_bad_buffer(slope_dem, cellsize):
    m, rows, cols = build_conductance(slope_dem, cellsize, cf.tobler)
    res = direction_check(m, 9, 9, cols, cellsize)
    assert res["identical"] and res["max_separation_m"] == 0.0
    with pytest.raises(ValueError):
        direction_check(m, 0, 5, cols, cellsize, buffer_distance=0.0)


def test_nodes_to_xy_cell_centres():
    xy = nodes_to_xy([0, 5, 7], n_cols=4, cellsize=10.0)
    assert np.allclose(xy, [[5.0, 5.0], [15.0, 15.0], [35.0, 15.0]])
