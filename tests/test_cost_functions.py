# -*- coding: utf-8 -*-
"""Invariants for the anisotropic cost functions."""

import numpy as np
import pytest

from core import cost_functions as cf

DIST = 10.0
# Built-in models. The custom-formula entry needs a user formula and is tested
# in tests/test_expression.py instead.
ALL_FUNCS = [(k, f) for k, f in cf.COST_FUNCTIONS.items()
             if k not in cf.NEEDS_USER_INPUT]


def test_registry_is_aligned():
    """COST_FUNCTIONS, labels and keys must stay positionally aligned."""
    assert len(cf.COST_FUNCTIONS) == len(cf.COST_FUNCTION_LABELS)
    assert cf.COST_FUNCTION_KEYS == list(cf.COST_FUNCTIONS.keys())


@pytest.mark.parametrize("key,fn", ALL_FUNCS)
def test_costs_finite_and_positive(key, fn):
    slopes = np.linspace(-0.5, 0.5, 21)
    cost = fn(slopes, DIST)
    assert np.all(np.isfinite(cost)), key
    assert np.all(cost > 0.0), key


# Registered functions that are symmetric by design (cost depends on |slope|
# only) — the explicit, documented exception to the anisotropy invariant.
SYMMETRIC = set(cf.SYMMETRIC_COST_FUNCTIONS)
DIRECTIONAL_FUNCS = [(k, f) for k, f in ALL_FUNCS if k not in SYMMETRIC]
SYMMETRIC_FUNCS = [(k, f) for k, f in ALL_FUNCS if k in SYMMETRIC]


def test_symmetric_exception_list_is_small_and_registered():
    """Guard against the exception list silently growing or going stale."""
    assert SYMMETRIC == {"herzog_vehicle"}
    assert SYMMETRIC <= set(cf.COST_FUNCTIONS)


@pytest.mark.parametrize("key,fn", DIRECTIONAL_FUNCS)
def test_is_directional(key, fn):
    """Anisotropy: traversing a slope up vs down must differ."""
    up = float(fn(np.array([0.3]), DIST)[0])
    down = float(fn(np.array([-0.3]), DIST)[0])
    assert up != pytest.approx(down), key


@pytest.mark.parametrize("key,fn", SYMMETRIC_FUNCS)
def test_symmetric_functions_are_symmetric(key, fn):
    s = np.linspace(0.0, 0.5, 11)
    assert np.allclose(fn(s, DIST), fn(-s, DIST)), key


@pytest.mark.parametrize("key,fn", DIRECTIONAL_FUNCS)
def test_uphill_vs_downhill(key, fn):
    up = float(fn(np.array([0.3]), DIST)[0])
    down = float(fn(np.array([-0.3]), DIST)[0])
    assert up > down, key


@pytest.mark.parametrize("key,fn", ALL_FUNCS)
def test_cost_scales_with_distance(key, fn):
    """Doubling the edge length must not decrease its cost."""
    short = float(fn(np.array([0.1]), DIST)[0])
    long = float(fn(np.array([0.1]), 2 * DIST)[0])
    assert long >= short, key


def test_registry_accepts_cost_params():
    """Every function must tolerate the threaded cost_params kwargs."""
    extra = {"mass": 80.0, "load": 15.0, "terrain": 1.2, "velocity": 1.1}
    for _, fn in ALL_FUNCS:
        cost = fn(np.array([0.1, -0.1]), DIST, **extra)
        assert np.all(np.isfinite(cost))


def test_irmischer_clarke_flat_reference():
    """Flat-ground speed = 0.11 + exp(-25/1800) m/s => time = dist / speed."""
    speed = 0.11 + np.exp(-(5.0 ** 2) / 1800.0)
    expected = DIST / speed
    assert cf.irmischer_clarke(np.array([0.0]), DIST)[0] == pytest.approx(
        expected, rel=1e-9)


def test_minetti_downhill_optimum():
    """Minetti's cost of transport bottoms out on a gentle downhill (~ -10%)."""
    grades = np.linspace(-0.30, 0.0, 61)
    costs = cf.minetti(grades, 1.0)
    g_min = grades[int(np.argmin(costs))]
    assert -0.25 < g_min < -0.05
    # and the flat cost must exceed that minimum
    assert cf.minetti(np.array([0.0]), 1.0)[0] > costs.min()


def test_llobera_sluckin_downhill_optimum():
    """L&S (2007) Eq. 16: the *signed* linear term (+17.37 s) puts the cost
    minimum on a gentle downhill (~ -0.175), so descent is cheaper than flat.
    Regression against the abs(s) bug, which forced the minimum to flat ground
    and over-priced descent ~7x."""
    grades = np.linspace(-0.45, 0.45, 181)
    costs = cf.llobera_sluckin(grades, 1.0)
    g_min = float(grades[int(np.argmin(costs))])
    assert -0.25 < g_min < -0.10                       # minimum on gentle downhill
    flat = float(cf.llobera_sluckin(np.array([0.0]), 1.0)[0])
    down = float(cf.llobera_sluckin(np.array([-0.175]), 1.0)[0])
    up = float(cf.llobera_sluckin(np.array([0.30]), 1.0)[0])
    assert down < flat < up                            # downhill cheaper, uphill dearer
    # the coefficients match the published quartic exactly (no abs)
    assert float(cf.llobera_sluckin(np.array([-0.20]), 1.0)[0]) == pytest.approx(
        2.635 + 17.37*-0.20 + 42.37*0.04 - 21.43*-0.008 + 14.93*0.0016, rel=1e-9)


def test_pandolf_monotonic_in_load():
    """More carried load can only raise the metabolic cost."""
    slopes = np.array([0.2, -0.2, 0.0])
    light = cf.pandolf(slopes, DIST, load=0.0)
    heavy = cf.pandolf(slopes, DIST, load=30.0)
    assert np.all(heavy > light)


def test_pandolf_downhill_reference_values():
    """Looney et al. (2018, Table I), computed by hand for W = 70, V = 1.34:
    signed grade and 25 V^2 (not 25 - V^2), in watts."""
    v = 1.34
    level = 1.5 * 70 + 70 * 1.5 * v ** 2
    for grade in (-5.0, -10.0, -20.0):
        expected = (level + 70 * 0.35 * v * grade
                    - (grade * 70 * v / 3.5 - (grade + 6.0) ** 2
                       + 25.0 * v ** 2))
        watts = cf.pandolf(np.array([grade / 100.0]), 1.0, velocity=v)[0] * v
        assert watts == pytest.approx(expected)


@pytest.mark.parametrize("load", [0.0, 9.1, 18.1])
def test_pandolf_downhill_agrees_with_santee_2001(load):
    """Independent check of the sign of the grade: the treadmill model of Santee
    et al. (2001, pp. 563-564, Eq. 2, 6 and 7), over the grades, loads and speed
    it was measured at. Compared relative to flat
    ground, since the two models differ slightly in the level cost. The largest
    gap is 0.057 (18.1 kg, -12 %); with |grade| it was 0.3 at -2 % and growing."""
    v, mass = 1.34, 70.0
    grade = np.array([0.0, -0.02, -0.04, -0.08, -0.10, -0.12])
    total = mass + load
    level = 3.28 * total + 71.1
    angle = np.arctan(grade)
    climb = v * np.sin(angle)                    # m/s, negative downhill
    alpha = np.degrees(np.abs(angle))
    santee = level + 2.4 * total * 9.8 * climb * 0.3 ** (alpha / 7.65)
    ours = cf.pandolf(grade, DIST, mass=mass, load=load, velocity=v)
    assert ours / ours[0] == pytest.approx(santee / santee[0], abs=0.06)


@pytest.mark.parametrize("load", [0.0, 30.0])
def test_pandolf_gentle_descent_is_cheaper_than_flat(load):
    """Regression: |grade| in the correction made every descent dearer than
    flat ground. The minimum lies on a moderate descent, and braking makes
    steep ones dear again."""
    s = np.linspace(-0.5, 0.0, 501)
    cost = cf.pandolf(s, DIST, load=load)
    assert -0.15 < s[np.argmin(cost)] < -0.05
    flat = cost[-1]
    assert np.all(cost[(s >= -0.10) & (s <= -0.02)] < flat)
    assert cost[0] > flat


def test_pandolf_rejects_too_light_bodies():
    """Regression: at 10 kg a descent of 8 % came out negative and was raised to
    almost zero, so it was free."""
    for mass in (10.0, 0.0, -70.0, cf.PANDOLF_MIN_MASS - 0.1, float("nan")):
        with pytest.raises(ValueError, match="at least 25 kg"):
            cf.pandolf(np.array([-0.08]), DIST, mass=mass)


@pytest.mark.parametrize("mass", [cf.PANDOLF_MIN_MASS, 40.0, 70.0, 120.0])
def test_pandolf_walking_never_costs_less_than_standing(mass):
    """At Tobler's speed this holds for every accepted mass, whatever the load
    and terrain, so no edge is nearly free."""
    s = np.linspace(-1.0, 1.0, 2001)
    time = cf.tobler(s, DIST)
    for load in (0.0, 5.0, 15.0, 40.0, 100.0):
        standing = 1.5 * mass + 2 * (mass + load) * (load / mass) ** 2
        for terrain in (0.1, 1.0, 2.1, 5.0):
            cost = cf.pandolf(s, DIST, mass=mass, load=load, terrain=terrain)
            assert np.all(cost >= 0.999 * standing * time)


def test_pandolf_rejects_implausible_rates():
    """A fixed speed or an extreme terrain factor can do the same as a low
    mass; NoData slopes must not trigger the check."""
    s = np.array([-0.06, np.nan])
    assert np.isfinite(cf.pandolf(s, DIST, velocity=0.1)[0])
    with pytest.raises(ValueError, match="standing still"):
        cf.pandolf(s, DIST, velocity=0.1, terrain=50.0)


def test_pandolf_params_flow_through():
    """mass, terrain and velocity must all change the result."""
    s = np.array([0.15])
    base = cf.pandolf(s, DIST)
    assert cf.pandolf(s, DIST, mass=90.0)[0] != pytest.approx(float(base[0]))
    assert cf.pandolf(s, DIST, terrain=1.5)[0] != pytest.approx(float(base[0]))
    # fixed velocity overrides the Tobler-derived default
    assert cf.pandolf(s, DIST, velocity=1.2)[0] != pytest.approx(float(base[0]))


def test_critical_slope_flat_is_unit_cost():
    for fn in (cf.wheeled, cf.pack_animal):
        assert fn(np.array([0.0]), DIST)[0] == pytest.approx(DIST)


def test_cart_is_more_slope_averse_than_pack_animal():
    """On a 30 % climb a cart costs far more per metre than a pack animal."""
    s = np.array([0.3])
    assert cf.wheeled(s, DIST)[0] > cf.pack_animal(s, DIST)[0]


def test_critical_slope_param_flows_through():
    s = np.array([0.2])
    base = cf.wheeled(s, DIST)
    # A tighter critical slope makes the same climb costlier.
    assert cf.wheeled(s, DIST, critical_up=0.04)[0] > base[0]


# --- critical-slope thresholds threaded via cost_params (plugin fields) -----

@pytest.mark.parametrize("key", ["wheeled", "pack_animal"])
def test_critical_slopes_threaded_through_conductance(key, slope_dem, cellsize):
    """cost_params critical_up/critical_down reach the preset via the builder;
    an empty dict reproduces the preset exactly (the plugin's 0 = preset)."""
    from core.conductance import build_conductance

    fn = cf.COST_FUNCTIONS[key]
    preset, _, _ = build_conductance(slope_dem, cellsize, fn)
    same, _, _ = build_conductance(slope_dem, cellsize, fn, cost_params={})
    tight, _, _ = build_conductance(
        slope_dem, cellsize, fn,
        cost_params={"critical_up": 0.02, "critical_down": 0.02})
    assert (preset != same).nnz == 0
    assert tight.sum() > preset.sum()
    assert np.all(tight.data > 0) and np.all(np.isfinite(tight.data))


@pytest.mark.parametrize("key", ["wheeled", "pack_animal"])
def test_equal_critical_slopes_give_symmetric_cost(key):
    """critical_down == critical_up is Herzog's symmetric vehicle form."""
    fn = cf.COST_FUNCTIONS[key]
    s = np.linspace(0.0, 0.3, 7)
    up = fn(s, DIST, critical_up=0.08, critical_down=0.08)
    down = fn(-s, DIST, critical_up=0.08, critical_down=0.08)
    assert np.allclose(up, down)
    # ...and the presets themselves stay unchanged (asymmetric).
    assert not np.allclose(fn(s, DIST), fn(-s, DIST))


# --- Herzog's symmetric vehicle function -------------------------------------

def test_herzog_vehicle_formula():
    """1 + (|s|/s_crit)^2 per metre (Herzog 2014); flat ground costs distance."""
    assert cf.herzog_vehicle(np.array([0.0]), DIST)[0] == pytest.approx(DIST)
    # at the critical slope the cost per metre doubles
    assert cf.herzog_vehicle(np.array([0.08]), DIST)[0] == pytest.approx(2 * DIST)
    assert cf.herzog_vehicle(
        np.array([-0.15]), DIST, critical_slope=0.15)[0] == pytest.approx(2 * DIST)


def test_herzog_vehicle_steeper_is_costlier_and_threshold_matters():
    s = np.array([0.0, 0.05, 0.1, 0.2])
    c = cf.herzog_vehicle(s, DIST)
    assert np.all(np.diff(c) > 0)
    # a laxer threshold makes the same slope cheaper
    assert np.all(cf.herzog_vehicle(s[1:], DIST, critical_slope=0.15)
                  < c[1:])


def test_herzog_vehicle_equals_wheeled_with_equal_thresholds():
    s = np.linspace(-0.3, 0.3, 13)
    assert np.allclose(
        cf.herzog_vehicle(s, DIST, critical_slope=0.08),
        cf.wheeled(s, DIST, critical_up=0.08, critical_down=0.08))


def test_herzog_vehicle_matrix_symmetric_but_slope_still_matters(
        slope_dem, flat_dem, cellsize):
    """Symmetric function -> symmetric matrix (built edge by edge, not
    symmetrised); costs stay finite/positive, NoData stays isolated, and the
    corridor transpose contract still holds."""
    from core.conductance import build_conductance
    from core.corridor import corridor
    from core.lcp import least_cost_path

    m, rows, cols = build_conductance(
        slope_dem, cellsize, cf.herzog_vehicle, neighbours=8)
    assert abs(m - m.T).max() == pytest.approx(0.0)
    assert np.all(m.data > 0) and np.all(np.isfinite(m.data))
    flat, _, _ = build_conductance(
        flat_dem, cellsize, cf.herzog_vehicle, neighbours=8)
    assert m.sum() > flat.sum()

    dem = slope_dem.copy()
    dem[3, 3] = np.nan
    mn, _, _ = build_conductance(dem, cellsize, cf.herzog_vehicle)
    node = 3 * cols + 3
    assert mn[node].nnz == 0 and mn[:, node].nnz == 0

    a, b = 0, rows * cols - 1
    _, cost = least_cost_path(m, a, b)
    _, minimum = corridor(m, a, b)
    assert minimum == pytest.approx(cost)


def test_minetti_beyond_measured_range():
    """Regression: the polynomial turns negative on steep descents and
    was clipped to ~0, so cliffs became the cheapest route."""
    def poly(i):
        return (280.5 * i**5 - 58.7 * i**4 - 76.8 * i**3 + 51.9 * i**2
                + 19.6 * i + 2.5)
    inside = np.linspace(-0.45, 0.45, 91)
    assert np.allclose(cf.minetti(inside, 1.0), poly(inside))
    # Proportional to the gradient beyond it, hence dearer the steeper.
    for edge in (-0.45, 0.45):
        assert cf.minetti(2 * edge, 1.0) == pytest.approx(2 * poly(edge))
    assert cf.minetti(-0.6, 1.0) > cf.minetti(0.0, 1.0)


@pytest.mark.parametrize(
    "key", [k for k in cf.COST_FUNCTIONS if k not in cf.NEEDS_USER_INPUT])
def test_no_cost_minimum_at_extreme_slopes(key):
    down = cf.COST_FUNCTIONS[key](np.linspace(-0.45, -3.0, 500), 1.0)
    up = cf.COST_FUNCTIONS[key](np.linspace(0.45, 3.0, 500), 1.0)
    assert np.all(np.diff(down) >= 0) and np.all(np.diff(up) >= 0)


def test_every_function_has_a_group():
    assert list(cf.COST_FUNCTION_GROUPS) and (
        set(cf.COST_FUNCTION_GROUPS) == set(cf.COST_FUNCTIONS))
    assert {k for k, g in cf.COST_FUNCTION_GROUPS.items()
            if g == "user-defined"} == cf.NEEDS_USER_INPUT
