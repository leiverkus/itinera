# -*- coding: utf-8 -*-
"""Grid-search calibration of cost models against known legs."""

import numpy as np
import pytest
from scipy.ndimage import gaussian_filter

from core import cost_functions as cf
from core.calibration import (
    CalibrationError, calibrate, describe, evaluate_legs, expand_grid,
    nodes_to_xy, parse_grid_spec,
)
from core.conductance import build_conductance
from core.lcp import least_cost_path
from core.multicriteria import composite_friction

GT = (500000.0, 10.0, 0.0, 4500000.0, 0.0, -10.0)
N = 30


def _hills(seed=4):
    rng = np.random.default_rng(seed)
    return gaussian_filter(rng.random((N, N)), 3) * 300.0


PAIRS = [(0, N * N - 1), (N - 1, (N - 1) * N), (5 * N, 6 * N - 1),
         (2, (N - 1) * N + 20), (N * 10 + 3, N * 25 + 27), (N * 28, 12)]


def _legs_from(matrix, sets=None):
    legs = []
    for i, (a, b) in enumerate(PAIRS):
        nodes, _ = least_cost_path(matrix, a, b)
        legs.append({"start": a, "end": b, "ref": nodes_to_xy(nodes, N, GT),
                     "set": (sets or ["train"] * len(PAIRS))[i]})
    return legs


def test_nodes_to_xy_uses_geotransform():
    xy = nodes_to_xy([0, N + 2], N, GT)
    assert np.allclose(xy, [[500005.0, 4499995.0], [500025.0, 4499985.0]])


def test_parse_grid_spec_and_expand():
    spec = parse_grid_spec("critical_slope = 0.06, 0.08\n w1 = 1, 2 ; "
                           "cost_fn = herzog_vehicle, wheeled  # comment",
                           n_layers=1)
    assert spec == {"critical_slope": [0.06, 0.08], "w1": [1.0, 2.0],
                    "cost_fn": ["herzog_vehicle", "wheeled"]}
    grid = expand_grid(spec)
    assert len(grid) == 8
    assert describe(grid[0]) == ("critical_slope=0.06, w1=1, "
                                 "cost_fn=herzog_vehicle")


@pytest.mark.parametrize("text, n, msg", [
    ("", 0, "empty"),
    ("critical_slop = 0.1", 0, "unknown parameter"),
    ("w2 = 1", 1, "penalty layer 2"),
    ("critical_slope = 0.1, abc", 0, "numbers"),
    ("critical_slope = 0, 0.1", 0, "> 0"),
    ("critical_slope = 0.1; critical_slope = 0.2", 0, "twice"),
    ("cost_fn = walking", 0, "unknown cost function"),
    ("critical_slope 0.1", 0, "expected"),
    ("critical_slope =", 0, "no values"),
])
def test_parse_grid_spec_rejects(text, n, msg):
    with pytest.raises(CalibrationError, match=msg):
        parse_grid_spec(text, n_layers=n)


def test_expand_grid_cap():
    spec = {"mass": list(np.arange(1.0, 41.0)),
            "load": list(np.arange(1.0, 41.0))}
    with pytest.raises(CalibrationError, match="combinations"):
        expand_grid(spec)


def test_pandolf_mass_is_checked_before_the_search():
    dem = _hills()
    legs = _legs_from(build_conductance(dem, 10.0, cf.tobler)[0])
    calls = []
    grid = expand_grid({"cost_fn": ["tobler", "pandolf"], "mass": [70.0, 10.0]})
    with pytest.raises(CalibrationError, match="mass=10.*at least 25 kg"):
        calibrate(dem, GT, "tobler", legs, grid, progress=calls.append)
    assert calls == []
    assert calibrate(dem, GT, "tobler", legs, [{"mass": 10.0}])


def test_recovers_critical_slope():
    dem = _hills()
    true = build_conductance(dem, 10.0, cf.herzog_vehicle,
                             cost_params={"critical_slope": 0.06})[0]
    legs = _legs_from(true)
    grid = expand_grid({"critical_slope": [0.03, 0.06, 0.12, 0.25]})
    res = calibrate(dem, GT, "herzog_vehicle", legs, grid)
    best = res[0]
    assert best["params"] == {"critical_slope": 0.06}
    assert best["rank"] == 1 and best["train"]["median"] == pytest.approx(0.0)
    assert best["train"]["missing"] == 0
    assert res[-1]["train"]["median"] > 0


def test_recovers_penalty_weight_and_cost_function():
    dem = _hills(7)
    rough = np.zeros_like(dem)
    rough[8:22, 8:22] = 2.0
    true_mult = composite_friction([rough], weights=[2.0], method="additive")
    true = build_conductance(dem, 10.0, cf.tobler, multiplier=true_mult)[0]
    legs = _legs_from(true)
    grid = expand_grid({"w1": [0.25, 2.0, 8.0],
                        "cost_fn": ["herzog_vehicle", "tobler"]})
    res = calibrate(dem, GT, "tobler", legs, grid, penalty_layers=[rough])
    assert res[0]["params"] == {"w1": 2.0, "cost_fn": "tobler"}
    assert res[0]["train"]["mean"] == pytest.approx(0.0, abs=1e-9)


def test_validation_legs_do_not_rank():
    dem = _hills()
    true = build_conductance(dem, 10.0, cf.herzog_vehicle,
                             cost_params={"critical_slope": 0.06})[0]
    sets = ["train", "train", "train", "valid", "valid", "valid"]
    legs = _legs_from(true, sets)
    res = calibrate(dem, GT, "herzog_vehicle", legs,
                    expand_grid({"critical_slope": [0.06, 0.2]}))
    best = res[0]
    assert best["train"]["n"] == 3 and best["valid"]["n"] == 3
    assert best["params"]["critical_slope"] == 0.06
    assert best["valid"]["median"] == pytest.approx(0.0)
    # same split with only validation legs is refused
    with pytest.raises(CalibrationError, match="training"):
        calibrate(dem, GT, "herzog_vehicle",
                  [dict(leg, set="valid") for leg in legs],
                  expand_grid({"critical_slope": [0.06]}))


def test_overlap_objective_prefers_larger():
    dem = _hills()
    true = build_conductance(dem, 10.0, cf.tobler)[0]
    legs = _legs_from(true)
    res = calibrate(dem, GT, "tobler", legs,
                    expand_grid({"cost_fn": ["herzog_vehicle", "tobler"]}),
                    objective="overlap", buffer_distance=5.0)
    assert res[0]["params"]["cost_fn"] == "tobler"
    assert res[0]["train"]["median"] == pytest.approx(100.0)
    with pytest.raises(CalibrationError, match="objective"):
        calibrate(dem, GT, "tobler", legs, [{}], objective="time")


def test_candidate_without_paths_ranks_last():
    """A model that leaves legs unreachable must not win on the legs it
    does reach: a slope table cut off at 0.5 degrees blocks most of the
    hills, so its few surviving legs cannot outrank a complete model."""
    dem = _hills()
    legs = _legs_from(build_conductance(dem, 10.0, cf.tobler)[0])
    res = calibrate(dem, GT, "tobler", legs,
                    expand_grid({"cost_fn": ["slope_table", "tobler"]}),
                    base_params={"table": "0,1\n0.5,1.01",
                                 "table_unit": "degrees"})
    assert res[0]["params"]["cost_fn"] == "tobler"
    assert res[0]["train"]["missing"] == 0
    assert res[-1]["train"]["missing"] > 0


def test_evaluate_legs_matches_lcp():
    dem = _hills()
    m = build_conductance(dem, 10.0, cf.tobler)[0]
    legs = _legs_from(m)
    out = evaluate_legs(m, legs, N, GT, 10.0)
    for leg, r in zip(legs, out):
        assert r["metrics"]["nda_m"] == pytest.approx(0.0, abs=1e-9)
        assert r["cost"] == pytest.approx(
            least_cost_path(m, leg["start"], leg["end"])[1])


def test_legs_sharing_a_start_keep_their_order():
    m = build_conductance(_hills(), 10.0, cf.tobler)[0]
    ref = np.array([[500000.0, 4500000.0], [500300.0, 4499700.0]])
    legs = [{"start": s, "end": e, "ref": ref}
            for s, e in ((0, 899), (29, 870), (0, 450), (29, 0))]
    out = evaluate_legs(m, legs, N, GT, 10.0)
    for leg, r in zip(legs, out):
        assert (r["nodes"], r["cost"]) == least_cost_path(
            m, leg["start"], leg["end"])


def test_mean_breaks_median_ties():
    """Several weights reproduce most legs (median 0); the mean must pick
    the one that reproduces all of them."""
    dem = _hills(7)
    rough = np.zeros_like(dem)
    rough[8:22, 8:22] = 2.0
    true = build_conductance(
        dem, 10.0, cf.herzog_vehicle,
        multiplier=composite_friction([rough], weights=[2.0],
                                      method="additive"),
        cost_params={"critical_slope": 0.06})[0]
    legs = _legs_from(true)
    res = calibrate(dem, GT, "herzog_vehicle", legs,
                    expand_grid({"w1": [1.0, 2.0, 4.0]}),
                    base_params={"critical_slope": 0.06},
                    penalty_layers=[rough])
    assert res[0]["params"] == {"w1": 2.0}
    assert res[0]["train"]["mean"] == pytest.approx(0.0, abs=1e-9)


# --- legs do not depend on the candidates -----------------

def test_leg_ends_are_judged_independently_of_the_cost_model():
    """A 30-degree slope table cannot leave the start cell of this profile,
    Tobler can. The end cells must be usable either way, the leg must count as
    missing for the table only, and the order of cost_fn must not matter."""
    from core.snap import passable_by_data, passable_nodes
    dem = np.array([[100.0] + [0.0] * 5])
    params = {"table": "0,1\n30,3", "table_unit": "degrees"}
    table = build_conductance(dem, 10.0, cf.slope_table, cost_params=params)[0]
    assert not passable_nodes(table)[0]              # the old rule's verdict
    assert passable_by_data(dem, 10.0).all()

    gt = (0.0, 10.0, 0.0, 10.0, 0.0, -10.0)
    ref = np.array([[5.0, 5.0], [55.0, 5.0]])
    legs = [{"start": 0, "end": 5, "ref": ref, "set": "train"}]
    runs = []
    for order in ("slope_table, tobler", "tobler, slope_table"):
        grid = expand_grid(parse_grid_spec("cost_fn = " + order))
        res = calibrate(dem, gt, "tobler", legs, grid, base_params=params)
        runs.append([(r["params"]["cost_fn"], r["train"]["n"],
                      r["train"]["missing"]) for r in res])
    assert runs[0] == runs[1] == [("tobler", 1, 0), ("slope_table", 0, 1)]


def test_passable_by_data_reads_every_raster():
    from core.snap import passable_by_data
    dem = np.zeros((5, 5))
    dem[0, 0] = np.nan
    mult = np.ones((5, 5))
    mult[1, 1] = 0.0
    layer = np.ones((5, 5))
    layer[2, 2] = np.nan
    ok = passable_by_data(dem, 10.0, multiplier=mult, layers=[layer])
    assert sorted(np.flatnonzero(~ok)) == [0, 6, 12]


def test_neutral_value_of_penalty_layers():
    """0 means "no extra cost" by default. With a wrong zero the calibration
    fits perfectly with a wrong weight."""
    dem = _hills(7)
    rough = np.zeros_like(dem)
    rough[8:22, 8:22] = 2.0
    true = build_conductance(dem, 10.0, cf.tobler, multiplier=1 + 0.5 * rough)[0]
    legs = _legs_from(true)
    grid = expand_grid({"w1": [1 / 3, 0.5, 1.0]})
    right = calibrate(dem, GT, "tobler", legs, grid, penalty_layers=[rough])
    wrong = calibrate(dem, GT, "tobler", legs, grid, penalty_layers=[rough],
                      neutral=1)
    assert right[0]["params"] == {"w1": 0.5}
    assert wrong[0]["params"] == {"w1": 1 / 3}
    for res in (right, wrong):
        assert res[0]["train"]["mean"] == pytest.approx(0.0, abs=1e-9)
    assert right[-1]["train"]["missing"] == 0 < wrong[-1]["train"]["missing"]


def test_max_slope_can_be_calibrated_for_any_cost_function(slope_dem):
    spec = parse_grid_spec("max_slope = 0.4, 0.6; cost_fn = tobler, minetti")
    assert spec["max_slope"] == [0.4, 0.6]
    gt = (0.0, 10.0, 0.0, 80.0, 0.0, -10.0)
    ref = np.array([[5.0, 75.0], [5.0, 5.0]])     # straight up, 50 %
    legs = [{"start": 0, "end": 56, "ref": ref, "set": "train"}]
    results = calibrate(slope_dem, gt, "tobler", legs, expand_grid(spec),
                        neighbours=4)
    # with 4 neighbours the only way up is the 50 % slope
    missing = {(r["params"]["cost_fn"], r["params"]["max_slope"]):
               r["train"]["missing"] for r in results}
    assert missing == {("tobler", 0.4): 1, ("minetti", 0.4): 1,
                       ("tobler", 0.6): 0, ("minetti", 0.6): 0}
