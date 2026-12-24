# -*- coding: utf-8 -*-
"""Can a set of legs tell the candidates of a calibration apart?"""

import numpy as np
import pytest

from core import calibration as cal
from core import cost_functions as cf
from core.calibration import calibrate, open_hypotheses, separability

from test_calibration import GT, _hills, _legs_from
from core.conductance import build_conductance


def _one_dem(*candidates):
    return [[c] for c in candidates]


def _noise(n=30, seed=0):
    return np.random.default_rng(seed).lognormal(5, 0.6, n)


def test_equal_models_are_not_separable():
    fit = _noise()
    best, same = separability(_one_dem(fit, fit.copy()), 0)
    assert best["best"] and best["separable"] is None
    assert same["separable"] is False
    assert same["low"] == same["high"] == same["diff"] == 0.0


def test_round_off_is_no_difference():
    fit = _noise()
    test = separability(_one_dem(fit, fit * (1 + 1e-13)), 0)[1]
    assert test["separable"] is False


def test_clear_difference_is_separable_small_one_is_not():
    fit, rng = _noise(), np.random.default_rng(1)
    noisy = fit * rng.lognormal(0.02, 0.5, len(fit))
    tests = separability(_one_dem(fit, fit * 3, noisy), 0)
    assert tests[1]["separable"] is True and tests[1]["low"] > 0
    assert tests[2]["separable"] is False


def test_matches_a_plain_bootstrap():
    """Counting how often a leg is drawn equals drawing and stacking legs,
    also when units hold different numbers of legs."""
    rng = np.random.default_rng(5)
    values = rng.lognormal(0, 1, (2, 3, 17))
    units = np.repeat(np.arange(8), [1, 3, 2, 2, 4, 1, 2, 2])
    counts = cal._draw_units(units)
    for v in values:
        plain = [np.mean([np.median(np.repeat(dem, c)) for dem in v])
                 for c in counts]
        assert np.allclose(cal._resampled_median(v, counts), plain)
    for u in np.unique(units):      # a unit is drawn as a whole
        part = counts[:, units == u]
        assert np.all(part == part[:, :1])


def test_units_keep_dependent_legs_together():
    """Ten copies of six roads are six observations, not sixty."""
    best = np.array([10.0, 11, 12, 13, 14, 15])
    other = np.array([15.0, 16, 17, 18, 9, 10])
    values = _one_dem(np.repeat(best, 10), np.repeat(other, 10))
    roads = np.repeat(list("abcdef"), 10)
    alone = separability(values, 0)[1]
    together = separability(values, 0, units=roads)[1]
    assert (alone["n_units"], together["n_units"]) == (60, 6)
    assert alone["separable"] is True and together["separable"] is False


def test_unlabelled_legs_are_units_of_their_own():
    fit = _noise(8)
    units = ["a", "a", None, "", None, "", "0:2", "2"]
    assert separability(_one_dem(fit, fit), 0, units=units)[1]["n_units"] == 7


def test_too_few_units_give_no_verdict():
    fit = _noise(5)
    test = separability(_one_dem(fit, fit * 100), 0)[1]
    assert test["separable"] is None and np.isnan(test["low"])
    assert test["n_units"] == 5 and test["diff"] > 0


def test_missing_paths_follow_the_ranking():
    """Incomplete candidates rank behind a complete best one, whatever the fit
    on their other legs; otherwise only shared legs are compared."""
    fit = _noise(12)
    gap = fit.copy()
    gap[3] = np.nan
    values = _one_dem(fit, gap)
    assert separability(values, 0,
                        incomplete=[False, True])[1]["separable"] is True
    both = separability(_one_dem(gap, fit), 0, incomplete=[True, False])[1]
    assert both["separable"] is False and both["n_units"] == 11


def test_no_legs():
    tests = separability(np.zeros((2, 1, 0)), 0)
    assert [t["separable"] for t in tests] == [None, None]


def test_larger_better_flips_the_direction():
    fit = np.linspace(80, 95, 20)
    test = separability(_one_dem(fit, fit - 40), 0, larger_better=True)[1]
    assert test["separable"] is True and test["diff"] == pytest.approx(40)


def test_several_dems_compare_the_mean_of_the_medians():
    fit = _noise(20)
    # the second model is worse on one DEM and better on the other by as much
    values = [[fit, fit], [fit + 50, fit - 50]]
    test = separability(values, 0)[1]
    assert test["diff"] == pytest.approx(0) and test["separable"] is False
    assert separability([v[:1] for v in values], 0)[1]["separable"] is True


# --- through calibrate -----------------------------------------------------

@pytest.mark.parametrize("objective", ["nda", "pdi", "overlap"])
def test_calibrate_reports_separability(objective):
    dem = _hills()
    legs = _legs_from(build_conductance(
        dem, 10.0, cf.herzog_vehicle,
        cost_params={"critical_slope": 0.06})[0])
    grid = [{"critical_slope": v} for v in (0.03, 0.06, 0.0600001, 0.25)]
    res = calibrate(dem, GT, "herzog_vehicle", legs, grid,
                    objective=objective, buffer_distance=5.0)
    by = {r["params"]["critical_slope"]: r["separability"]["train"]
          for r in res}
    assert res[0]["separability"]["train"]["best"]
    assert {by[0.06]["separable"], by[0.0600001]["separable"]} == {None, False}
    assert by[0.25]["n_units"] == 6
    found = open_hypotheses(res, name="train", cost_fn="herzog_vehicle")
    assert found["testable"] and found["groups"] == ["critical slope"]
    assert found["n_no_path"] == 0
    low, high = found["ranges"]["critical_slope"]
    assert low <= 0.06 < high
    assert open_hypotheses(res, name="valid", cost_fn="herzog_vehicle") is None


def test_validation_set_has_its_own_best():
    """The training winner can be separably worse on the validation legs."""
    dem = _hills()
    flat = build_conductance(dem, 10.0, cf.herzog_vehicle,
                             cost_params={"critical_slope": 0.02})[0]
    steep = build_conductance(dem, 10.0, cf.herzog_vehicle,
                              cost_params={"critical_slope": 5.0})[0]
    legs = (_legs_from(flat)
            + [dict(leg, set="valid") for leg in _legs_from(steep)])
    res = calibrate(dem, GT, "herzog_vehicle", legs,
                    [{"critical_slope": 0.02}, {"critical_slope": 5.0}])
    assert res[0]["params"]["critical_slope"] == 0.02
    assert res[0]["separability"]["train"]["best"]
    assert not res[0]["separability"]["valid"]["best"]
    assert res[1]["separability"]["valid"]["best"]


@pytest.mark.parametrize("with_variants", [False, True])
def test_validation_is_compared_although_the_winner_misses_it(with_variants):
    """The training winner has no path on any validation leg, Tobler on all."""
    dem = np.full((30, 40), 100.0)
    dem[15:] += 60.0 * np.arange(15)[:, None]          # 600 %: no way up
    legs = [{"start": r * 40, "end": r * 40 + 39, "set": "train",
             "ref": np.array([[5.0, -5.0 - 10 * r], [395.0, -5.0 - 10 * r]])}
            for r in range(1, 7)]
    legs += [{"start": 40 * 10 + c, "end": 40 * 25 + c, "set": "valid",
              "ref": np.array([[5.0 + 10 * c, -105.0], [5.0 + 10 * c, -255.0]])}
             for c in range(1, 7)]
    grid = [{"cost_fn": "slope_table"}, {"cost_fn": "tobler"}]
    res = calibrate(dem, (0.0, 10.0, 0.0, 0.0, 0.0, -10.0), "tobler", legs,
                    grid, base_params={"table": "0,1\n30,3",
                                       "table_unit": "degrees"},
                    variants=[{"dem": dem}] * 2 if with_variants else None)
    assert res[0]["params"]["cost_fn"] == "slope_table"
    assert (res[0]["valid"]["n"], res[0]["valid"]["missing"]) == (0, 6)
    assert res[1]["valid"]["missing"] == 0
    found = open_hypotheses(res, name="valid")
    assert found["best"] == "cost_fn=tobler" and found["testable"]
    # decided by the missing paths, not by an interval
    assert found["n_open"] == 1 and found["n_no_path"] == 1


def test_missing_paths_are_counted_beside_open_candidates():
    """One rival stays open, the other is out by missing paths alone."""
    fit = _noise(20)
    results = [
        {"params": {"cost_fn": k}, "label": k, "variants": None,
         "train": {"n": n}, "separability": {"train": test}}
        for k, n, test in zip(
            ("tobler", "naismith", "slope_table"), (20, 20, 0),
            separability(_one_dem(fit, fit[::-1], np.full(20, np.nan)), 0,
                         incomplete=[False, False, True]))]
    found = open_hypotheses(results)
    assert found["n_open"] == 2 and found["n_no_path"] == 1
    assert found["groups"] == ["time"]


def test_no_path_for_any_candidate_leaves_nothing_to_compare():
    dem = np.full((8, 8), 100.0)
    dem[4] = np.nan
    row = {"start": 0, "end": 7, "set": "train",
           "ref": np.array([[5.0, -5.0], [75.0, -5.0]])}
    across = {"start": 0, "end": 56, "set": "valid",
              "ref": np.array([[5.0, -5.0], [5.0, -75.0]])}
    res = calibrate(dem, (0.0, 10.0, 0.0, 0.0, 0.0, -10.0), "tobler",
                    [row, across], [{"cost_fn": "tobler"},
                                    {"cost_fn": "herzog"}])
    assert res[0]["valid"]["missing"] == 1
    assert open_hypotheses(res, name="valid") is None


def test_calibrate_passes_units_and_variants():
    dem = _hills()
    legs = _legs_from(build_conductance(dem, 10.0, cf.tobler)[0])
    for leg, road in zip(legs, "aabbcc"):
        leg["unit"] = road
    grid = [{"cost_fn": k} for k in ("tobler", "herzog", "wheeled")]
    plain = calibrate(dem, GT, "tobler", legs, grid)
    same = calibrate(dem, GT, "tobler", legs, grid,
                     variants=[{"dem": dem}] * 2)
    found = open_hypotheses(plain)
    assert not found["testable"] and found["n_units"] == 3
    assert found["n_open"] == 3
    assert found["groups"] == ["critical slope", "energy", "time"]
    for a, b in zip(plain, same):
        assert a["label"] == b["label"]
        assert (a["separability"]["train"]["diff"]
                == pytest.approx(b["separability"]["train"]["diff"]))


def test_single_candidate_has_nothing_to_compare():
    dem = _hills()
    legs = _legs_from(build_conductance(dem, 10.0, cf.tobler)[0])
    assert open_hypotheses(calibrate(dem, GT, "tobler", legs, [{}])) is None
