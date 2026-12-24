# -*- coding: utf-8 -*-
"""Circuit theory: current density, pinch points, barriers."""

import numpy as np
import pytest

from core.conductance import build_conductance_friction, rowcol_to_node
from core import circuit, linear_algebra, rsp
from core.circuit import (
    CircuitNumericalError, current_density, restoration_score,
)


def _wall_with_gap(size=21, gap_row=None):
    """Friction raster: a high-cost vertical wall at the mid column with a
    single low-cost gap cell. Current from the left must funnel through the gap.
    """
    gap_row = size // 2 if gap_row is None else gap_row
    mid = size // 2
    fr = np.ones((size, size), dtype=np.float64)
    fr[:, mid] = 1.0e4
    fr[gap_row, mid] = 1.0          # the one-cell gap
    return fr, mid, gap_row


def test_current_density_shape_and_range():
    fr, mid, gap = _wall_with_gap()
    m, rows, cols = build_conductance_friction(fr, 10.0, neighbours=8)
    s = rowcol_to_node(gap, 0, cols)
    t = rowcol_to_node(gap, cols - 1, cols)
    current, n = current_density(m, [s], [t])
    assert n == rows * cols
    assert current.shape == (n,)
    assert np.all(np.isfinite(current))
    assert current.min() >= 0.0 and current.max() == pytest.approx(1.0)
    assert current[s] > 0.0 and current[t] > 0.0


def test_gap_is_the_pinch_point():
    """The current density must peak at the single gap cell (a pinch point)."""
    fr, mid, gap = _wall_with_gap()
    m, rows, cols = build_conductance_friction(fr, 10.0, neighbours=8)
    s = rowcol_to_node(gap, 0, cols)
    t = rowcol_to_node(gap, cols - 1, cols)
    current, _ = current_density(m, [s], [t])
    gap_node = rowcol_to_node(gap, mid, cols)
    assert int(current.argmax()) == gap_node


def test_pinch_points_restricted_to_corridor():
    fr, mid, gap = _wall_with_gap()
    m, rows, cols = build_conductance_friction(fr, 10.0, neighbours=8)
    s = rowcol_to_node(gap, 0, cols)
    t = rowcol_to_node(gap, cols - 1, cols)
    current, _, pinch = current_density(
        m, [s], [t], corridor_tolerance=50.0)
    assert pinch.shape == current.shape
    # The pinch surface is a masked subset of the current density.
    assert np.all(pinch <= current + 1e-12)
    assert np.all((pinch == 0.0) | (pinch == current))
    # The gap cell lies in the corridor and carries the peak.
    assert pinch[rowcol_to_node(gap, mid, cols)] > 0.0


def test_current_is_symmetric_on_uniform_friction():
    """Uniform friction: current map is symmetric about the source-target row."""
    fr = np.ones((21, 21), dtype=np.float64)
    m, rows, cols = build_conductance_friction(fr, 10.0, neighbours=8)
    s = rowcol_to_node(10, 0, cols)
    t = rowcol_to_node(10, 20, cols)
    current, _ = current_density(m, [s], [t])
    grid = current.reshape(rows, cols)
    assert np.allclose(grid, grid[::-1, :], atol=1e-9)


def test_unreachable_target_is_graceful():
    """Target ring-fenced by NoData -> zeros, no crash."""
    fr = np.ones((15, 15), dtype=np.float64)
    fr[10:, 10:] = np.nan          # NoData island around the target corner
    m, rows, cols = build_conductance_friction(fr, 10.0, neighbours=8)
    s = rowcol_to_node(0, 0, cols)
    t = rowcol_to_node(14, 14, cols)
    current, _, pinch = current_density(m, [s], [t], corridor_tolerance=10.0)
    assert np.all(current == 0.0) and np.all(pinch == 0.0)


def test_source_equal_to_target_is_null_map():
    """Regression (P2): a source that is also a grounded target must inject
    nowhere. Source == target therefore yields a zero current map, not the
    near-uniform phantom current produced when the injection was misdirected to
    the last free node."""
    fr = np.ones((15, 15), dtype=np.float64)
    m, rows, cols = build_conductance_friction(fr, 10.0, neighbours=8)
    node = rowcol_to_node(7, 7, cols)
    current, _, pinch = current_density(
        m, [node], [node], corridor_tolerance=10.0)
    assert np.all(current == 0.0) and np.all(pinch == 0.0)


def test_overlapping_source_keeps_the_distinct_pair():
    """When sources/targets only partly overlap, the shared node drops out of
    the injection but the genuine source->target current still flows."""
    fr = np.ones((15, 15), dtype=np.float64)
    m, rows, cols = build_conductance_friction(fr, 10.0, neighbours=8)
    shared = rowcol_to_node(7, 7, cols)
    real_s = rowcol_to_node(7, 0, cols)
    t = rowcol_to_node(7, 14, cols)
    current, _ = current_density(m, [real_s, shared], [t, shared])
    assert np.all(np.isfinite(current))
    assert current.max() == pytest.approx(1.0)
    assert current[real_s] > 0.0 and current[t] > 0.0


def test_restoration_peaks_on_the_barrier():
    """A solid high-cost wall between S and T: the improvement score should peak
    on the wall (restoring it helps the corridor most)."""
    size = 21
    mid = size // 2
    fr = np.ones((size, size), dtype=np.float64)
    fr[:, mid] = 1.0e3             # solid barrier, no gap
    m, rows, cols = build_conductance_friction(fr, 10.0, neighbours=8)
    s = rowcol_to_node(mid, 0, cols)
    t = rowcol_to_node(mid, size - 1, cols)
    score = restoration_score(
        m, rows, cols, [s], [t], cellsize=10.0, window=3,
        improved_resistance=1.0)
    assert score.shape == (rows * cols,)
    assert np.all(np.isfinite(score)) and np.all(score >= 0.0)
    grid = score.reshape(rows, cols)
    # The strongest improvement is on the barrier column.
    best_col = int(np.argmax(grid.max(axis=0)))
    assert abs(best_col - mid) <= 1
    assert grid.max() > 0.0


# --- complete barriers ------------------------------------

def _split(width=1, size=21):
    fr = np.ones((size, size))
    mid = size // 2
    fr[:, mid:mid + width] = np.nan
    m, rows, cols = build_conductance_friction(fr, 10.0, neighbours=8)
    s = rowcol_to_node(mid, 0, cols)
    t = rowcol_to_node(mid, size - 1, cols)
    return m, rows, cols, s, t, mid


def test_restoration_finds_a_complete_barrier():
    m, rows, cols, s, t, mid = _split()
    score, restored = restoration_score(
        m, rows, cols, [s], [t], cellsize=10.0, window=3,
        return_restored=True)
    grid = score.reshape(rows, cols)
    assert np.all(np.isinf(grid[:, mid]))        # LCD infinite, LCD' finite
    assert np.all(np.delete(grid, mid, axis=1) == 0.0)
    assert np.array_equal(np.isinf(score), np.isfinite(restored))
    # Straight across: 9 steps + window of 3 cells + 9 steps, 10 each.
    assert restored[rowcol_to_node(mid, mid, cols)] == restored.min()
    assert restored.min() == pytest.approx(90.0 + 30.0 + 90.0)


def test_restoration_window_narrower_than_the_barrier():
    m, rows, cols, s, t, _ = _split(width=5)
    score, restored = restoration_score(
        m, rows, cols, [s], [t], cellsize=10.0, window=3,
        return_restored=True)
    assert np.all(score == 0.0) and not np.isfinite(restored).any()


def test_restored_distance_never_exceeds_the_existing_route():
    """No window can make the existing route disappear: LCD' <= LCD, and the
    score is exactly the difference."""
    fr = np.ones((5, 5))
    m, rows, cols = build_conductance_friction(fr, 10.0, neighbours=8)
    for resistance in (0.2, 1.0, 5.0):
        for window in (1, 3):
            score, restored = restoration_score(
                m, rows, cols, [10], [14], cellsize=10.0, window=window,
                improved_resistance=resistance, return_restored=True)
            assert restored.max() <= 40.0                  # 4 steps of 10
            assert np.allclose(score, 40.0 - restored)


# --- symmetric current on one-way edges --------------------------------------

def test_current_does_not_depend_on_the_direction_of_travel():
    """A slope table that allows the climb but not the descent: the network is
    symmetrised, so swapping source and target must not change the current.
    The pinch points keep the directed corridor."""
    from core import cost_functions as cf
    from core.conductance import build_conductance
    m, _, _ = build_conductance(
        np.array([[0.0, 5.0, 10.0]]), 10.0, cf.slope_table,
        cost_params={"table": "-5,1\n0,1\n45,3", "table_unit": "degrees"})
    assert m[1, 0] == 0.0 and m[0, 1] > 0.0                # climb only
    up, _, pinch_up = current_density(m, 0, 2, corridor_tolerance=1.0)
    down, _, pinch_down = current_density(m, 2, 0, corridor_tolerance=1.0)
    assert np.allclose(up, [0.5, 1.0, 0.5])
    assert np.allclose(down, up)
    assert np.allclose(pinch_up, up) and np.all(pinch_down == 0.0)


def test_current_stays_in_components_with_source_and_target():
    fr = np.ones((5, 7))
    fr[:, 3] = np.nan
    m, _, _ = build_conductance_friction(fr, 10.0)
    # One source without a target on its side: only the right half conducts.
    current, _ = current_density(m, [0, 4], [34])
    grid = current.reshape(5, 7)
    assert np.all(grid[:, :4] == 0.0) and grid[:, 4:].max() == 1.0


class _WrongSolver:
    """Stands for splu on a computer whose BLAS solves triangular systems wrongly."""

    def __init__(self, a, **_):
        self.lu = _splu(a)

    def solve(self, b, **_):
        x = self.lu.solve(b)
        x[::7] *= 1.01
        return x


_splu = circuit.splu


def test_wrong_currents_are_not_returned(monkeypatch):
    m, _, _ = build_conductance_friction(np.ones((9, 9)), 10.0)
    monkeypatch.setattr(circuit, "splu", _WrongSolver)
    with pytest.raises(CircuitNumericalError, match="contrasts"):
        current_density(m, 0, 80)


def test_a_broken_blas_is_named(monkeypatch):
    assert not linear_algebra.blas_is_broken()
    monkeypatch.setattr(linear_algebra, "dtrsm", lambda alpha, a, b, **_: b)
    assert linear_algebra.blas_is_broken()
    for error in (CircuitNumericalError, rsp.RspNumericalError):
        assert "OPENBLAS_CORETYPE" in str(error())


def test_strong_contrasts_still_work():
    friction = np.ones((40, 40))
    friction[:, 20] = 1e9
    m, _, _ = build_conductance_friction(friction, 10.0)
    assert current_density(m, 0, 1599)[0].max() == 1.0


def test_contrasts_beyond_floating_point_are_reported():
    # Rounding makes the first two of three cells look cut off from the target.
    m, _, _ = build_conductance_friction(np.array([[1e-18, 1e-18, 2.0]]), 10.0)
    with pytest.raises(CircuitNumericalError, match="contrasts"):
        current_density(m, 0, 2)
