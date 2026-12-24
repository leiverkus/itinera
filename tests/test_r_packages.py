# -*- coding: utf-8 -*-
"""Itinera against the R packages leastcostpath and movecost.

``tests/reference/`` holds the elevation model, the R script and its results, so R is
not needed here. Its README explains where the programs differ on purpose.
"""

import csv
from pathlib import Path

import numpy as np
import pytest

import core
from core import cost_functions as cf

HERE = Path(__file__).with_name("reference")
CELL = 25.0
A, B = 3 * 40 + 2, 26 * 40 + 37                       # start and end, as in compare.R

# Function in the R package -> cost function, its parameters, our unit in theirs.
SAME = {
    "leastcostpath/tobler": ("tobler", {}, 1),
    "leastcostpath/tobler offpath": ("tobler_offpath", {}, 1),
    "leastcostpath/herzog": ("herzog", {}, 1),
    "leastcostpath/llobera-sluckin": ("llobera_sluckin", {}, 1),
    "leastcostpath/wheeled transport": (
        "herzog_vehicle", {"critical_slope": 0.12}, 1),
    "leastcostpath/tobler max_slope 19.9": ("tobler", {"max_slope": 0.199}, 1),
    "movecost/t": ("tobler", {}, 60),                      # minutes there
    "movecost/tofp": ("tobler_offpath", {}, 60),
    "movecost/icmonp": ("irmischer_clarke", {}, 60),
    "movecost/m": ("minetti", {}, 1),
    "movecost/hrz": ("herzog", {}, 1),
    "movecost/ls": ("llobera_sluckin", {}, 1),
    "movecost/wcs": ("herzog_vehicle", {"critical_slope": 0.12}, 1),
}


def _yokota(slope, distance, **params):
    """Pandolf with the last term of the downhill correction as in movecost,
    25 - V^2 (Yokota et al. 2004) instead of 25 V^2 (Looney et al. 2018)."""
    v = params["velocity"]
    difference = np.where(slope < 0, 25.0 - v**2 - 25.0 * v**2, 0.0)
    return cf.pandolf(slope, distance, **params) - difference * distance / v


# Formulas that differ on purpose. With the other formula the results are the same,
# so nothing else differs.
OTHER_FORMULA = {
    "leastcostpath/irmischer-clarke male": (
        lambda s, d, **_: cf.irmischer_clarke(np.abs(s), d), {}, 1),
    "leastcostpath/minetti": (lambda s, d, **_: cf.minetti(np.abs(s), d), {}, 1),
    "movecost/pcf": (
        _yokota, {"mass": 70.0, "load": 10.0, "velocity": 1.2}, 1000),   # kJ there
}
OURS = {"leastcostpath/irmischer-clarke male": "irmischer_clarke",
        "leastcostpath/minetti": "minetti", "movecost/pcf": "pandolf"}


def _read(name):
    with open(HERE / name, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


COSTS = _read("costs.csv")
PATHS = {r["run"]: [int(n) for n in r["nodes"].split()] for r in _read("paths.csv")}
RUNS = [c for c in COSTS[0] if c not in ("node", "movecost/corridor through/8")]


@pytest.fixture(scope="module")
def dem():
    return np.loadtxt(HERE / "dem.csv", delimiter=",")


def _column(run):
    return np.array([float(r[run]) for r in COSTS])


def _at_nodes(surface):
    return surface[[int(r["node"]) for r in COSTS]]


def test_every_result_is_compared():
    assert {r.rsplit("/", 1)[0] for r in RUNS} == set(SAME) | set(OTHER_FORMULA)
    assert len(RUNS) == 40 and len(PATHS) == 2 * len(RUNS)


@pytest.mark.parametrize("run", RUNS)
def test_costs_and_paths(dem, run):
    name, neighbours = run.rsplit("/", 1)
    cost_fn, params, unit = {**SAME, **OTHER_FORMULA}[name]
    matrix = core.build_conductance(
        dem, CELL, cost_fn, neighbours=int(neighbours), cost_params=params)[0]
    cost = _at_nodes(core.accumulated_cost(matrix, [A])) / unit
    assert cost == pytest.approx(_column(run), rel=1e-8)
    assert core.least_cost_path(matrix, A, B)[0] == PATHS[run + "/AB"]
    assert core.least_cost_path(matrix, B, A)[0] == PATHS[run + "/BA"]


@pytest.mark.parametrize("name", OTHER_FORMULA)
def test_documented_differences_are_still_there(dem, name):
    # Fails if we change the formula, or if the R package does and the reference
    # results are renewed. Then the README and the manual need an update.
    _, params, unit = OTHER_FORMULA[name]
    matrix = core.build_conductance(dem, CELL, OURS[name], cost_params=params)[0]
    cost = _at_nodes(core.accumulated_cost(matrix, [A])) / unit
    assert np.max(np.abs(cost - _column(name + "/8")) / cost.max()) > 0.005


def test_corridor(dem):
    matrix = core.build_conductance(dem, CELL, "tobler")[0]
    surface = _at_nodes(core.corridor(matrix, A, B)[0]) / 60
    assert surface == pytest.approx(
        _column("movecost/corridor through/8"), rel=1e-8)


def test_line_measures():
    want = {(r["metric"], r["distance"]): float(r["value"])
            for r in _read("metrics.csv")}
    ours = core.pdi([(0, 0), (500, 100), (1000, 0)],
                    [(0, 0), (500, -300), (1000, 0)])
    assert ours["pdi"] == pytest.approx(want["pdi", "NA"])
    model = [(0, 0), (300, 160), (700, 120), (1000, 0)]
    known = [(0, 0), (400, -60), (1000, 0)]
    # Both approximate: we sample the line, sf draws the round buffer ends as polygons.
    for row in core.buffer_overlap(model, known, [50, 100, 150]):
        assert row["similarity"] == pytest.approx(
            want["buffer", "%g" % row["distance"]], abs=0.25)
    # Here leastcostpath 2.0.13 gives 72 (see compare.R). The area between the lines is
    # 98,000 + 30,000 square metres over a distance of 1,000 m.
    assert core.pdi(model, known)["pdi"] == pytest.approx(128)
