# -*- coding: utf-8 -*-
"""Empirical slope-cost tables: parsing, interpolation, cut-off, symmetry."""

import os

import numpy as np
import pytest

from core import cost_functions as cf
from core.conductance import build_conductance
from core.corridor import corridor
from core.lcp import least_cost_path
from core.slope_table import (
    SlopeTableError, make_slope_table_cost, parse_slope_table,
)
from core.stochastic import _jitter_params

EXAMPLE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(
    __file__))), "docs", "examples", "slope_table_maniere2021_camel.csv")


def _deg(d):
    """Slope in degrees -> rise/run."""
    return np.tan(np.radians(d))


def test_parse_header_comments_separators():
    text = "# comment\nslope in degrees, cost\n10; 3\n0\t1   # flat\n-10 2\n"
    s, c = parse_slope_table(text)
    assert list(s) == [-10, 0, 10] and list(c) == [2, 1, 3]


@pytest.mark.parametrize("bad, msg", [
    ("", "empty"),
    ("0,1\n", "two rows"),
    ("0,1\n5\n", "expected exactly two"),
    ("0,1\n5,1,2\n", "expected exactly two"),
    ("0,1\n5,abc\n", "not two numbers"),
    ("0,1\n0,2\n", "more than once"),
    ("0,1\n5,0\n", "> 0"),
    ("0,1\n5,-2\n", "> 0"),
    ("0,1\n5,nan\n", "non-finite"),
    ("0,1\n5,inf\n", "non-finite"),
])
def test_parse_rejects(bad, msg):
    with pytest.raises(SlopeTableError, match=msg):
        parse_slope_table(bad)


def test_decimal_comma_is_rejected_not_misread():
    with pytest.raises(SlopeTableError):
        parse_slope_table("slope;cost\n0;1,5\n10;2,5\n")


def test_table_must_cover_flat_ground_and_known_unit():
    with pytest.raises(SlopeTableError, match="flat ground"):
        make_slope_table_cost("5,1\n10,2\n")
    with pytest.raises(SlopeTableError, match="unit"):
        make_slope_table_cost("0,1\n10,2\n", unit="radians")


def test_interpolation_cutoff_and_distance():
    fn = make_slope_table_cost("-10,4\n0,1\n10,2\n", unit="degrees")
    c = fn(_deg(np.array([0.0, 5.0, -5.0, 10.0, 10.5, -11.0])), 10.0)
    assert np.allclose(c[:4], [10.0, 15.0, 25.0, 20.0])
    assert np.isnan(c[4]) and np.isnan(c[5])          # outside: impassable
    assert not fn.symmetric


def test_percent_unit():
    fn = make_slope_table_cost("0,1\n20,3\n", unit="percent")
    assert np.allclose(fn(np.array([0.10, -0.10]), 1.0), [2.0, 2.0])
    assert np.isnan(fn(np.array([0.25]), 1.0)[0])


def test_non_negative_table_is_symmetric_and_explicit_mirror_detected():
    half = make_slope_table_cost("0,1\n10,2\n")
    full = make_slope_table_cost("-10,2\n0,1\n10,2\n")
    s = _deg(np.array([3.0, 7.0]))
    assert half.symmetric and full.symmetric
    assert np.allclose(half(s, 5.0), half(-s, 5.0))
    assert np.allclose(half(s, 5.0), full(s, 5.0))


def test_maniere_example_reproduces_appendix_a():
    text = open(EXAMPLE, encoding="utf-8").read()
    fn = make_slope_table_cost(text, unit="degrees")
    assert fn.symmetric and fn.slope_range == (-25.0, 25.0)
    got = fn(_deg(np.array([0.0, 1.0, -10.0, 20.0, -25.0])), 1.0)
    assert np.allclose(got, [1.0, 1.8, 10.8, 20.3, 24.8])
    assert np.isnan(fn(_deg(np.array([26.0])), 1.0)[0])


def test_registry_entry_and_invariants(slope_dem, cellsize):
    params = {"table": "-30,3\n0,1\n30,2\n", "table_unit": "degrees"}
    m, rows, cols = build_conductance(slope_dem, cellsize, cf.slope_table,
                                      cost_params=params)
    assert np.all(m.data > 0) and np.all(np.isfinite(m.data))
    assert abs(m - m.T).max() > 0                       # directional table
    a, b = 0, rows * cols - 1
    _, cost = least_cost_path(m, a, b)
    assert corridor(m, a, b)[1] == pytest.approx(cost)
    with pytest.raises(ValueError, match="needs a table"):
        cf.slope_table(np.array([0.1]), 10.0)


def test_steep_edges_are_dropped(slope_dem, cellsize):
    # slope_dem rises 5 m per 10 m row = 26.6 degrees: steeper than the table.
    params = {"table": "0,1\n25,5\n", "table_unit": "degrees"}
    m, rows, cols = build_conductance(slope_dem, cellsize, cf.slope_table,
                                      cost_params=params)
    assert m[0, cols] == 0 and m[0, 1] > 0               # vertical dropped


def test_jitter_leaves_table_alone():
    p = {"table": "0,1\n10,2\n", "table_unit": "degrees", "mass": 70.0}
    out = _jitter_params(p, 0.1, np.random.default_rng(1))
    assert out["table"] == p["table"] and out["table_unit"] == "degrees"
