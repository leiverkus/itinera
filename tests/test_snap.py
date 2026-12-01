# -*- coding: utf-8 -*-
"""Snapping points out of impassable cells (NoData / barriers)."""

import numpy as np
import pytest

from core.conductance import build_conductance
from core.cost_functions import tobler
from core.lcp import least_cost_path
from core.snap import passable_nodes, snap_to_passable


def _matrix(dem, cellsize, multiplier=None):
    return build_conductance(dem, cellsize, tobler, neighbours=8,
                             multiplier=multiplier)


def test_passable_follows_nodata_and_barriers(slope_dem, cellsize):
    dem = slope_dem.copy()
    dem[2, 2] = np.nan
    mult = np.ones_like(dem)
    mult[5, 5] = 0.0                       # impassable barrier cell
    m, rows, cols = _matrix(dem, cellsize, mult)
    p = passable_nodes(m)
    assert p.shape == (rows * cols,)
    assert not p[2 * cols + 2] and not p[5 * cols + 5]
    assert p.sum() == rows * cols - 2


def test_passable_needs_both_directions():
    """A node with only an outgoing edge cannot serve as a destination."""
    from scipy.sparse import csr_matrix
    m = csr_matrix(([1.0, 1.0], ([0, 1], [1, 0])), shape=(3, 3))
    m2 = csr_matrix(([1.0, 1.0, 1.0], ([0, 1, 2], [1, 0, 0])), shape=(3, 3))
    assert list(passable_nodes(m)) == [True, True, False]
    assert list(passable_nodes(m2)) == [True, True, False]   # 2: out only


def test_snap_moves_to_nearest_and_path_exists(slope_dem, cellsize):
    dem = slope_dem.copy()
    dem[0:3, 0:3] = np.nan                 # a "lake" in the corner
    m, rows, cols = _matrix(dem, cellsize)
    p = passable_nodes(m)
    origin = 1 * cols + 1                   # centre of the lake
    dest = rows * cols - 1

    assert least_cost_path(m, origin, dest)[0] == []      # fails unsnapped

    [(snapped, shift)] = snap_to_passable(p, cols, [origin])
    assert p[snapped]
    sr, sc = divmod(snapped, cols)
    assert shift == pytest.approx(np.hypot(sr - 1, sc - 1))
    assert shift == pytest.approx(2.0)                     # (1,3) or (3,1)
    nodes, cost = least_cost_path(m, snapped, dest)
    assert nodes and np.isfinite(cost) and cost > 0


def test_snap_leaves_passable_points_alone(slope_dem, cellsize):
    m, rows, cols = _matrix(slope_dem, cellsize)
    p = passable_nodes(m)
    assert snap_to_passable(p, cols, [0, 17]) == [(0, 0.0), (17, 0.0)]


def test_snap_respects_max_distance(slope_dem, cellsize):
    dem = slope_dem.copy()
    dem[0:5, 0:5] = np.nan
    m, rows, cols = _matrix(dem, cellsize)
    p = passable_nodes(m)
    [(node, d)] = snap_to_passable(p, cols, [0], max_distance=2.0)
    assert node is None and d > 2.0
    [(node, d)] = snap_to_passable(p, cols, [0], max_distance=0)   # unlimited
    assert node is not None and p[node]


def test_snap_all_impassable_and_empty():
    p = np.zeros(16, dtype=bool)
    assert snap_to_passable(p, 4, [3]) == [(None, np.inf)]
    assert snap_to_passable(p, 4, []) == []
    with pytest.raises(ValueError):
        snap_to_passable(np.ones(10, dtype=bool), 4, [0])
