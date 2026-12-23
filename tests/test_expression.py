# -*- coding: utf-8 -*-
"""User cost formulas: safe parsing (no eval), validation, registry use."""

import re
from pathlib import Path

import numpy as np
import pytest

from core import cost_functions as cf
from core.conductance import build_conductance
from core.corridor import corridor
from core.expression import (
    FormulaError, MAX_FORMULA_LENGTH, is_symmetric_formula,
    parse_cost_formula,
)
from core.lcp import least_cost_path
from core.stochastic import _jitter_params

HERZOG = "(1 + (abs(s) / 0.08)**2) * d"
S = np.linspace(-0.4, 0.4, 17)


def test_formula_matches_builtin():
    fn = parse_cost_formula(HERZOG)
    assert np.allclose(fn(S, 10.0), cf.herzog_vehicle(S, 10.0))
    assert fn.formula == HERZOG


def test_directional_formula_and_functions():
    fn = parse_cost_formula(
        "where(s > 0, 1 + (s/0.08)**2, 1 + (s/0.15)**2) * d")
    assert np.allclose(fn(S, 10.0), cf.wheeled(S, 10.0))
    assert not is_symmetric_formula(fn)
    assert is_symmetric_formula(parse_cost_formula(HERZOG))
    tob = parse_cost_formula("d / (6 * exp(-3.5 * abs(s + 0.05)))")
    assert np.all(np.isfinite(tob(S, 10.0)))
    assert parse_cost_formula("maximum(1, sqrt(1 + s**2)) * d * pi / pi")


def test_registry_entry_via_cost_params(slope_dem, cellsize):
    """custom_formula is threaded like any cost function, and the matrix
    keeps the invariants (finite positive costs, asymmetric if directional,
    corridor minimum == LCP cost)."""
    params = {"formula": "where(s > 0, 1 + (s/0.08)**2, 1) * d"}
    m, rows, cols = build_conductance(
        slope_dem, cellsize, cf.custom_formula, cost_params=params)
    assert np.all(m.data > 0) and np.all(np.isfinite(m.data))
    assert abs(m - m.T).max() > 0
    a, b = 0, rows * cols - 1
    _, cost = least_cost_path(m, a, b)
    assert corridor(m, a, b)[1] == pytest.approx(cost)
    with pytest.raises(ValueError, match="needs a formula"):
        cf.custom_formula(S, 10.0)


@pytest.mark.parametrize("text, limits, symmetric", [
    ("where(abs(s) < 0.2, 1 + 10*s**2, -1) * d", (-0.2, 0.2), True),  # manual
    ("where(abs(s) > 0.2, 1/0, 1) * d", (-0.2, 0.2), True),
    ("where(s > 0.12, -1, where(s < -0.3, -1, 1)) * d", (-0.3, 0.12), False),
    ("d / (0.2 - abs(s))", (-0.2, 0.2), True),
])
def test_cut_off_within_the_checked_range(text, limits, symmetric):
    fn = parse_cost_formula(text)
    low, high = limits
    inside = np.array([low + 0.01, 0.0, high - 0.01])
    outside = np.array([low - 0.01, high + 0.01, -0.9, 0.9])
    assert np.all(fn(inside, 10.0) > 0)
    assert np.all(np.isnan(fn(outside, 10.0)))
    assert is_symmetric_formula(fn) is symmetric


@pytest.mark.parametrize("bad, message", [
    ("where(abs(s) < 0.02, -1, 1) * d", "level ground"),
    ("where(abs(s - 0.1) < 0.02, -1, 1) * d", "but again at 13 %"),
    ("where(abs(s + 0.1) < 0.02, -1, 1) * d", "but again at -13 %"),
    ("(1 + 10*s) * d", "falls to zero at a slope of -10 %"),
    ("(0.3 - s) * d", "falls to zero at a slope of 30 %"),
    ("where(abs(s) < 0.2, 100/d, -1)", "edge length"),
])
def test_mistakes_are_not_taken_for_a_cut_off(bad, message):
    with pytest.raises(FormulaError, match=message):
        parse_cost_formula(bad)


def test_manual_examples_are_accepted():
    """Every formula the manual gives as an example must work."""
    manual = Path(__file__).parents[1] / "docs" / "MANUAL.md"
    text = manual.read_text(encoding="utf-8")
    part = text.split("**Custom formula** lets you", 1)[1]
    part = part.split("Allowed: numbers", 1)[0]
    examples = re.findall(r"^\s*- `([^`]+)`", part, flags=re.M)
    assert len(examples) >= 3
    for example in examples:
        parse_cost_formula(example)


def test_steep_slopes_may_be_impassable(slope_dem, cellsize):
    """A cut-off beyond the checked +-50 % works too; those edges are dropped."""
    fn = parse_cost_formula("where(abs(s) < 0.6, 1, -1) * d")
    assert np.isnan(fn(np.array([0.7]), 10.0)[0])
    dem = slope_dem * 20.0                     # 100 m per 10 m row: too steep
    m, rows, cols = build_conductance(dem, cellsize, fn)
    # vertical moves dropped, horizontal (flat) ones kept
    assert m[0, cols].sum() == 0 and m[0, 1] > 0


@pytest.mark.parametrize("bad", [
    "__import__('os').system('echo pwned')",
    "().__class__.__bases__[0].__subclasses__()",
    "open('/etc/passwd')",
    "eval('1')",
    "exec('x=1')",
    "s.__class__",
    "np.abs(s)",
    "[x for x in (1, 2)]",
    "(lambda x: x)(s)",
    "'abc'",
    "d if s else d",
    "abs",
    "pi(s)",
    "abs(s, key=1)",
    "where(*[s, d, d])",
    "s @ d",
    "s // 1 * d",
    "s % 2 * d",
    "1 < s < 2",
    "s == 0",
    "True * d",
    "x * d",
    "d[0]",
])
def test_unsafe_or_unsupported_is_rejected(bad):
    with pytest.raises(FormulaError):
        parse_cost_formula(bad)


def test_size_limits_and_syntax():
    with pytest.raises(FormulaError, match="longer"):
        parse_cost_formula("d" + " + d" * MAX_FORMULA_LENGTH)
    with pytest.raises(FormulaError, match="complex"):
        parse_cost_formula("+".join(["d"] * 150))
    with pytest.raises(FormulaError):
        parse_cost_formula("(" * 400 + "d" + ")" * 400)
    with pytest.raises(FormulaError, match="syntax"):
        parse_cost_formula("(d")
    with pytest.raises(FormulaError, match="empty"):
        parse_cost_formula("   ")


def test_huge_power_overflows_instead_of_hanging():
    with pytest.raises(FormulaError):          # inf -> not a finite cost
        parse_cost_formula("9**9**9 * d")


@pytest.mark.parametrize("bad", [
    "s * d",                # negative downhill
    "d / s",                # infinite at s = 0
    "-d",                   # negative everywhere
    "log(s) * d",           # undefined downhill
])
def test_validation_rejects_unusable_costs(bad):
    with pytest.raises(FormulaError):
        parse_cost_formula(bad)


def test_cost_falling_with_distance_is_rejected():
    with pytest.raises(FormulaError, match="edge length"):
        parse_cost_formula("100 / d")


def test_jitter_leaves_formula_alone():
    rng = np.random.default_rng(0)
    out = _jitter_params({"critical_slope": 0.08, "formula": HERZOG}, 0.1, rng)
    assert out["formula"] == HERZOG
    assert 0.072 <= out["critical_slope"] <= 0.088
    # the formula string draws no random numbers
    a = _jitter_params({"mass": 70.0}, 0.1, np.random.default_rng(5))
    b = _jitter_params({"mass": 70.0, "formula": HERZOG}, 0.1,
                       np.random.default_rng(5))
    assert a["mass"] == b["mass"]
