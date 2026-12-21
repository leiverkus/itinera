# -*- coding: utf-8 -*-
"""Multi-criteria composite friction."""

import numpy as np
import pytest

from core.multicriteria import composite_friction, describe_layer

A = np.array([[0.0, 1.0], [0.0, 1.0]])
B = np.array([[0.0, 0.0], [1.0, 1.0]])


def test_weighted_sum_exact():
    out = composite_friction([A, B], method="sum", out_range=(1.0, 10.0))
    # P = (A + B) / 2 -> friction = 1 + 9*P
    assert np.allclose(out, [[1.0, 5.5], [5.5, 10.0]])


def test_product_is_geometric_mean():
    out = composite_friction([A, B], method="product", out_range=(1.0, 10.0))
    r = np.sqrt(10.0)
    assert out == pytest.approx(np.array([[1.0, r], [r, 10.0]]))


def test_all_best_is_lo_all_worst_is_hi():
    out = composite_friction([A, B], out_range=(1.0, 10.0))
    assert out[0, 0] == pytest.approx(1.0)      # both layers minimal
    assert out[1, 1] == pytest.approx(10.0)     # both layers maximal


def test_invert_flips_a_layer():
    base = composite_friction([A, B], out_range=(1.0, 10.0))
    inv = composite_friction([A, B], invert=[False, True], out_range=(1.0, 10.0))
    # Cell (1,1): A=1, B=1 -> inverted B becomes 0, so friction drops.
    assert inv[1, 1] < base[1, 1]
    assert inv[0, 0] > base[0, 0]               # A=0,B=0 -> inverted B=1, rises


def test_weights_shift_toward_heavier_layer():
    # Heavier weight on B pulls cell (1,0) (A=0, B=1) toward B's high penalty.
    light = composite_friction([A, B], weights=[1.0, 1.0])[1, 0]
    heavy = composite_friction([A, B], weights=[1.0, 9.0])[1, 0]
    assert heavy > light


def test_constant_layer_is_neutral():
    const = np.full((2, 2), 5.0)
    out = composite_friction([const], out_range=(1.0, 10.0))
    assert np.allclose(out, 1.0)                # no variation -> lo


def test_nodata_propagates_to_impassable():
    a = A.copy()
    a[0, 0] = np.nan
    out = composite_friction([a, B])
    assert np.isnan(out[0, 0])
    assert np.all(np.isfinite(out[[0, 1, 1], [1, 0, 1]]))


def test_validation_errors():
    with pytest.raises(ValueError):
        composite_friction([])
    with pytest.raises(ValueError):
        composite_friction([A, np.zeros((3, 3))])         # shape mismatch
    with pytest.raises(ValueError):
        composite_friction([A, B], weights=[1.0])          # wrong length
    with pytest.raises(ValueError):
        composite_friction([A, B], weights=[1.0, 0.0])     # non-positive
    with pytest.raises(ValueError):
        composite_friction([A, B], method="median")        # bad method
    with pytest.raises(ValueError):
        composite_friction([A, B], invert=[True])          # wrong length
    # P2: the output range must be finite with 0 < lo < hi. A non-positive lo
    # would make cells impassable (lo == 0) or break the geometric mean
    # (lo < 0 -> log of a non-positive multiplier -> NaN/-inf).
    for bad in [(-1.0, 10.0), (0.0, 10.0), (5.0, 5.0), (5.0, 1.0),
                (np.nan, 10.0), (1.0, np.inf)]:
        with pytest.raises(ValueError):
            composite_friction([A, B], out_range=bad)


# --- additive penalties on raw values (Manière et al. 2021) ----------------

def test_additive_reproduces_navigation_plus_terrain_minus_one():
    nav = np.array([[1.0, 2.0], [1.0, 2.0]])        # 1 easy wadi, 2 outside
    terrain = np.array([[1.0, 1.0], [3.0, 3.0]])    # 1 sandy-gravel, 3 rough
    out = composite_friction([nav, terrain], method="additive", neutral=1)
    assert np.allclose(out, nav + terrain - 1.0)
    assert np.allclose(out, [[1.0, 2.0], [3.0, 4.0]])


def test_additive_weights_and_neutral_layer():
    nav = np.array([[1.0, 2.0]])
    terrain = np.array([[3.0, 1.0]])
    out = composite_friction([nav, terrain], weights=[2.0, 0.5],
                             method="additive", neutral=1)
    assert np.allclose(out, [[1.0 + 0.5 * 2.0, 1.0 + 2.0 * 1.0]])
    zeros = np.zeros((2, 2))
    assert np.allclose(
        composite_friction([zeros, zeros], method="additive"), 1.0)


def test_additive_is_extent_independent():
    """Unlike min-max methods, clipping the extent does not change a cell."""
    big = np.array([[1.0, 2.0, 5.0]])
    other = np.array([[3.0, 1.0, 1.0]])
    full = composite_friction([big, other], method="additive")
    clip = composite_friction([big[:, :2], other[:, :2]], method="additive")
    assert np.allclose(full[:, :2], clip)
    s_full = composite_friction([big, other], method="sum")
    s_clip = composite_friction([big[:, :2], other[:, :2]], method="sum")
    assert not np.allclose(s_full[:, :2], s_clip)


def test_additive_nodata_and_preference_and_invert_rejected():
    a = np.array([[np.nan, 0.5]])
    b = np.array([[2.0, 1.0]])
    out = composite_friction([a, b], method="additive", neutral=1)
    assert np.isnan(out[0, 0]) and out[0, 1] == pytest.approx(0.5)
    with pytest.raises(ValueError, match="invert"):
        composite_friction([a, b], method="additive", invert=[True, False])


def test_additive_feeds_conductance_as_multiplier(slope_dem, cellsize):
    """The composite is a valid multiplier: costs scale, <= 0 is impassable."""
    from core.conductance import build_conductance
    from core.cost_functions import tobler
    nav = np.ones_like(slope_dem)
    terrain = np.ones_like(slope_dem)
    terrain[:, 4:] = 3.0
    mult = composite_friction([nav, terrain], method="additive", neutral=1)
    base, _, cols = build_conductance(slope_dem, cellsize, tobler)
    m, _, _ = build_conductance(slope_dem, cellsize, tobler, multiplier=mult)
    # an edge inside the rough block costs 3x the plain edge
    a, b = 5, 6                                  # row 0, cols 5 -> 6
    assert m[a, b] == pytest.approx(3.0 * base[a, b])
    neg = mult.copy()
    neg[0, 0] = 0.0
    m2, _, _ = build_conductance(slope_dem, cellsize, tobler, multiplier=neg)
    assert m2[0].nnz == 0


# --- the value that means "no extra cost" ----------------------------------

def test_neutral_default_is_zero():
    layer = np.array([[0.0, 2.0], [-0.5, 1.0]])
    plain = composite_friction([layer], weights=[0.5], method="additive")
    assert np.array_equal(plain, composite_friction(
        [layer], weights=[0.5], method="additive", neutral=0.0))
    assert np.allclose(plain, 1 + 0.5 * layer)


def test_zero_coded_layer_equals_one_coded_layer():
    ones = np.array([[1.0, 3.0], [1.0, np.nan]])
    for w in (0.5, 1.0, 2.0):
        a = composite_friction([ones], weights=[w], method="additive",
                               neutral=1)
        b = composite_friction([ones - 1], weights=[w], method="additive")
        assert np.allclose(a, b, equal_nan=True)
        assert a[0, 0] == 1.0          # normal ground keeps its cost


def test_one_neutral_value_per_layer():
    a, b = np.array([[0.0, 2.0]]), np.array([[1.0, 4.0]])
    out = composite_friction([a, b], method="additive", neutral=[0, 1])
    assert np.allclose(out, [[1.0, 6.0]])


def test_neutral_is_checked():
    layer = np.ones((2, 2))
    for bad in ([0, 1], np.nan, [[0.0]], []):
        with pytest.raises(ValueError, match="neutral"):
            composite_friction([layer], method="additive", neutral=bad)
    with pytest.raises(ValueError, match="additive method only"):
        composite_friction([layer], method="sum", neutral=0)


def test_describe_layer():
    d = describe_layer([[0.0, 0.0], [2.0, np.nan]], neutral=1)
    assert d["min"] == 0 and d["max"] == 2 and d["has_neutral"]
    assert d["below"] == pytest.approx(2 / 3)
    assert describe_layer([[0.0, 2.0]])["below"] == 0
    assert not describe_layer([[1.0, 3.0]])["has_neutral"]
    assert describe_layer([[np.nan]]) is None
    stored = np.array([[0.1, 0.3]], dtype=np.float32)
    d = describe_layer(stored, neutral=0.1)
    assert d["below"] == 0 and d["has_neutral"]
