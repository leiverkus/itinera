# -*- coding: utf-8 -*-
"""Validation and calibration over variants of the elevation model."""

import numpy as np
import pytest
from scipy.ndimage import gaussian_filter

from core import cost_functions as cf
from core.calibration import (
    CalibrationError, calibrate, evaluate_legs, expand_grid, nodes_to_xy,
)
from core.conductance import build_conductance
from core.dem_variants import (
    first_shares, legs_over_variants, mean_slope, spread, stochastic_variants,
)
from core.lcp import least_cost_path
from core.stochastic import add_dem_error

GT = (500000.0, 10.0, 0.0, 4500000.0, 0.0, -10.0)
N = 30
PAIRS = [(0, N * N - 1), (N - 1, (N - 1) * N), (5 * N, 6 * N - 1),
         (2, (N - 1) * N + 20)]


def _hills(seed=4):
    rng = np.random.default_rng(seed)
    return gaussian_filter(rng.random((N, N)), 3) * 300.0


def _legs(dem, fn=cf.tobler, sets=("train", "train", "valid", "valid")):
    matrix = build_conductance(dem, 10.0, fn)[0]
    legs = []
    for (a, b), st in zip(PAIRS, sets):
        nodes, _ = least_cost_path(matrix, a, b)
        legs.append({"start": a, "end": b, "set": st,
                     "ref": nodes_to_xy(nodes, N, GT)})
    return legs


def _noise(dem, n=4, seed=1, rmse=2.0):
    return stochastic_variants(dem, n, rmse, 50.0, 10.0,
                               np.random.default_rng(seed))


GRID = expand_grid({"cost_fn": ["tobler", "herzog", "wheeled"]})


def test_stochastic_variants_reproducible_and_equal_to_add_dem_error():
    dem = _hills()
    dem[3, 4] = np.nan
    a = [v["dem"] for v in _noise(dem)]
    b = [v["dem"] for v in _noise(dem)]
    rng = np.random.default_rng(1)
    c = [add_dem_error(dem, 2.0, 50.0, 10.0, rng) for _ in range(4)]
    for x, y, z in zip(a, b, c):
        np.testing.assert_array_equal(x, y)
        np.testing.assert_array_equal(x, z)
        assert np.isnan(x[3, 4]) and np.isnan(x).sum() == 1
    assert not np.allclose(a[0], a[1], equal_nan=True)


@pytest.mark.parametrize("n, rmse, msg", [(0, 1.0, "realisations"),
                                          (3, 0.0, "RMSE")])
def test_stochastic_variants_rejects(n, rmse, msg):
    with pytest.raises(ValueError, match=msg):
        list(stochastic_variants(_hills(), n, rmse, 50.0, 10.0,
                                 np.random.default_rng(0)))


def test_unchanged_variants_reproduce_the_main_dem():
    dem = _hills()
    legs = _legs(dem)
    plain = calibrate(dem, GT, "tobler", legs, GRID)
    res = calibrate(dem, GT, "tobler", legs, GRID,
                    variants=[{"dem": dem}] * 3, n_variants=3)
    assert [r["params"] for r in res] == [r["params"] for r in plain]
    for r, p in zip(res, plain):
        assert p["variants"] is None
        assert r["train"] == p["train"] and r["valid"] == p["valid"]
        assert r["variants"]["n"] == 3
        for st in ("train", "valid"):
            v = r["variants"][st]
            for key in ("mean", "median", "p05", "p95"):
                assert v[key] == pytest.approx(p[st]["median"])
    assert res[0]["variants"]["train"]["first"] == 1.0


def test_variant_stats_match_separate_runs():
    """The spread must be that of independent single-DEM calibrations."""
    dem = _hills()
    legs = _legs(dem)
    res = calibrate(dem, GT, "tobler", legs, GRID, variants=_noise(dem),
                    n_variants=4)
    singles = [calibrate(v["dem"], GT, "tobler", legs, GRID)
               for v in _noise(dem)]
    for r in res:
        meds = [next(x for x in s if x["params"] == r["params"])
                ["train"]["median"] for s in singles]
        assert r["variants"]["train"]["mean"] == pytest.approx(np.mean(meds))
        won = np.mean([s[0]["params"] == r["params"] for s in singles])
        assert r["variants"]["train"]["first"] == pytest.approx(won)
    means = [r["variants"]["train"]["mean"] for r in res]
    assert means == sorted(means)                 # ranked by the mean
    assert sum(r["variants"]["train"]["first"]
               for r in res) == pytest.approx(1.0)
    assert sum(r["variants"]["valid"]["first"]
               for r in res) == pytest.approx(1.0)


def test_ranking_follows_the_variants_not_the_main_dem():
    """Legs made with Tobler on another terrain: on the main DEM alone
    another function may win, over variants equal to that terrain Tobler does.
    """
    dem, other = _hills(4), _hills(11)
    legs = _legs(other, sets=["train"] * 4)
    res = calibrate(dem, GT, "tobler", legs, GRID,
                    variants=[{"dem": other}], n_variants=1)
    assert res[0]["params"] == {"cost_fn": "tobler"}
    assert res[0]["variants"]["train"]["mean"] == pytest.approx(0, abs=1e-9)
    assert res[0]["train"]["median"] > 0           # still the main DEM's fit
    assert np.isnan(res[0]["variants"]["valid"]["first"])


def test_overlap_objective_ranks_larger_first():
    dem = _hills()
    res = calibrate(dem, GT, "tobler", _legs(dem), GRID, objective="overlap",
                    buffer_distance=8.0, variants=_noise(dem, rmse=0.2),
                    n_variants=4)
    means = [r["variants"]["train"]["mean"] for r in res]
    assert means == sorted(means, reverse=True)
    assert res[0]["params"]["cost_fn"] == "tobler"


def test_missing_path_in_one_variant_ranks_last():
    """A model that fails on one variant must not win on the others."""
    dem = _hills()
    wall = dem.copy()
    wall[:, 15:] += 500.0                        # a step only a table refuses
    legs = _legs(dem, sets=["train"] * 4)
    params = {"table": "0,1\n80,2", "table_unit": "degrees"}
    grid = expand_grid({"cost_fn": ["slope_table", "herzog_vehicle"]})
    res = calibrate(dem, GT, "tobler", legs, grid, base_params=params,
                    variants=[{"dem": dem}, {"dem": wall}], n_variants=2)
    assert res[-1]["params"]["cost_fn"] == "slope_table"
    assert res[-1]["train"]["missing"] == 0
    assert res[-1]["variants"]["train"]["missing"] > 0


def test_variant_with_its_own_grid_and_layers():
    """A coarser grid brings its own geotransform, node indices and rasters."""
    dem = _hills()
    coarse = dem.reshape(15, 2, 15, 2).mean(axis=(1, 3))
    gt2 = (GT[0], 20.0, 0.0, GT[3], 0.0, -20.0)
    legs = _legs(dem)

    def node(i):
        r, c = divmod(i, N)
        return (r // 2) * 15 + c // 2

    legs2 = [dict(leg, start=node(leg["start"]), end=node(leg["end"]))
             for leg in legs]
    variant = {"dem": coarse, "gt": gt2, "legs": legs2,
               "penalty_layers": [np.ones_like(coarse)]}
    grid = expand_grid({"w1": [1.0, 2.0]})
    res = calibrate(dem, GT, "tobler", legs, grid,
                    penalty_layers=[np.ones_like(dem)],
                    variants=[variant], n_variants=1)
    expected = calibrate(coarse, gt2, "tobler", legs2, grid,
                         penalty_layers=[np.ones_like(coarse)])
    assert res[0]["variants"]["train"]["mean"] == pytest.approx(
        expected[0]["train"]["median"])
    assert res[0]["variants"]["train"]["first"] == pytest.approx(0.5)  # tie


def test_legs_over_variants_matches_evaluate_legs():
    dem = _hills()
    legs = _legs(dem)
    seen = []
    out = legs_over_variants(_noise(dem, 2), GT, legs, cf.herzog, 20.0,
                             progress=seen.append)
    assert seen == [1, 2] and len(out) == 2
    for variant, got in zip(_noise(dem, 2), out):
        m = build_conductance(variant["dem"], 10.0, cf.herzog)[0]
        want = evaluate_legs(m, legs, N, GT, 20.0)
        for g, w in zip(got, want):
            assert g["nda_m"] == pytest.approx(w["metrics"]["nda_m"])


def test_bad_variants_are_refused():
    dem = _hills()
    legs = _legs(dem)
    with pytest.raises(CalibrationError, match="no DEM variants"):
        calibrate(dem, GT, "tobler", legs, GRID, variants=[])
    with pytest.raises(ValueError, match="leg"):
        calibrate(dem, GT, "tobler", legs, GRID,
                  variants=[{"dem": dem, "legs": legs[:2]}])


def test_progress_covers_candidates_times_dems():
    dem = _hills()
    seen = []
    calibrate(dem, GT, "tobler", _legs(dem), GRID, progress=seen.append,
              variants=_noise(dem, 2), n_variants=2)
    assert len(seen) == 9 and seen == sorted(seen)
    assert seen[-1] == pytest.approx(1.0)


def test_small_helpers():
    assert first_shares([3, 1, 2]) == [0.0, 1.0, 0.0]
    assert first_shares([1, 1, 2]) == [0.5, 0.5, 0.0]
    s = spread([1.0, None, float("nan"), 3.0])
    assert s["n"] == 2 and s["mean"] == s["median"] == 2.0
    assert spread([])["n"] == 0
    ramp = np.tile(np.arange(5.0), (5, 1))       # 10 % east-west, 0 north-south
    assert mean_slope(ramp, 10.0) == pytest.approx(0.05)
    dem = _hills()
    rough = next(_noise(dem, 1, rmse=5.0))["dem"]
    assert mean_slope(rough, 10.0) > mean_slope(dem, 10.0)
