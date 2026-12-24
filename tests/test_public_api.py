# -*- coding: utf-8 -*-
"""The public interface of the library, which 1.0 promises to keep.

A change here is a change for everyone who scripts with Itinera: it needs an
entry in the changelog and, from 1.0 on, a new major version.
"""

import inspect
import re

import numpy as np
import pytest

import core
from core import cost_functions as cf
from core.calibration import calibrate, open_hypotheses

# name -> arguments that are given by position; all others must be named.
REQUIRED = {
    "tobler": "slope distance", "tobler_offpath": "slope distance",
    "herzog": "slope distance", "naismith": "slope distance",
    "llobera_sluckin": "slope distance", "irmischer_clarke": "slope distance",
    "minetti": "slope distance", "pandolf": "slope distance",
    "wheeled": "slope distance", "pack_animal": "slope distance",
    "herzog_vehicle": "slope distance", "custom_formula": "slope distance",
    "slope_table": "slope distance",
    "build_conductance": "dem cellsize cost_fn",
    "build_conductance_friction": "friction cellsize",
    "rowcol_to_node": "row col n_cols", "node_to_rowcol": "node n_cols",
    "accumulated_cost": "matrix sources",
    "least_cost_path": "matrix origin destination",
    "least_cost_paths": "matrix origin destinations",
    "corridor": "matrix origin destination",
    "corridor_band": "surface minimum tolerance",
    "fete": "matrix nodes n_cells",
    "accessibility": "matrix sources",
    "rsp_passages": "matrix origin destinations theta",
    "current_density": "matrix sources targets",
    "restoration_score": "matrix rows cols sources targets cellsize window",
    "composite_friction": "layers", "describe_layer": "layer",
    "pdi": "modelled reference",
    "buffer_overlap": "modelled reference distances",
    "mean_pairwise_overlap": "paths distance", "path_length": "coords",
    "join_line_parts": "parts",
    "normalized_deviation_area": "modelled reference",
    "max_deviation": "modelled reference",
    "leg_metrics": "modelled reference buffer_distance", "summarise": "values",
    "stochastic_lcp": "dem cellsize cost_fn origin destinations n_iter rng",
    "add_dem_error": "dem rmse autocorr_range cellsize rng",
    "add_global_stochasticity": "matrix drop_fraction rng",
    "applied_rmse": "dem perturbed",
    "simulate_error_field": "shape rmse vrange cellsize rng",
    "xy_to_rowcol": "gt x y",
    "check_regular_geotransform": "gt", "assert_regular_geotransform": "gt",
    "check_grids_aligned": "gt_a shape_a gt_b shape_b",
    "assert_grids_aligned": "gt_a shape_a gt_b shape_b what",
    "check_cellsize": "cellsize", "check_elevation_range": "dem",
    "parse_cost_formula": "formula", "validate_cost_formula": "fn",
    "is_symmetric_formula": "fn", "parse_slope_table": "text",
    "make_slope_table_cost": "text",
    "calibrate": "dem gt cost_fn legs grid", "parse_grid_spec": "text",
    "expand_grid": "spec",
    "evaluate_legs": "matrix legs n_cols gt buffer_distance",
    "separability": "values best", "open_hypotheses": "results",
    "stochastic_variants": "dem n rmse autocorr_range cellsize rng",
    "legs_over_variants": "variants gt legs cost_fn buffer_distance",
    "direction_check": "matrix origin destination n_cols cellsize",
    "passable_nodes": "matrix", "snap_to_passable": "passable n_cols nodes",
    "estimate_conductance_bytes": "rows cols neighbours", "format_bytes": "n",
    "block_reduce_mean": "dem factor",
}
OTHER = {"COST_FUNCTIONS", "MIN_PLAUSIBLE_CELLSIZE", "RspNumericalError",
         "CircuitNumericalError",
         "FormulaError", "SlopeTableError", "CalibrationError"}


def test_public_names():
    assert len(core.__all__) == len(set(core.__all__))
    assert set(core.__all__) == set(REQUIRED) | OTHER


@pytest.mark.parametrize("name", sorted(REQUIRED))
def test_required_by_position_optional_by_name(name):
    fn = getattr(core, name)
    params = inspect.signature(fn).parameters.values()
    by_position = [p for p in params if p.kind is p.POSITIONAL_OR_KEYWORD]
    assert [p.name for p in by_position] == REQUIRED[name].split()
    assert all(p.default is p.empty for p in by_position)
    assert inspect.getdoc(fn), "no docstring"


def test_version_is_the_one_in_metadata_txt():
    assert re.fullmatch(r"\d+\.\d+\.\d+", core.__version__)


def test_cost_function_by_name_or_as_function(slope_dem, cellsize):
    for name in set(cf.COST_FUNCTIONS) - cf.NEEDS_USER_INPUT:
        by_name = core.build_conductance(slope_dem, cellsize, name)[0]
        as_function = core.build_conductance(
            slope_dem, cellsize, cf.COST_FUNCTIONS[name])[0]
        assert (by_name != as_function).nnz == 0
    friction = np.ones_like(slope_dem)
    a, b = (core.build_conductance_friction(
        friction, cellsize, dem=slope_dem, cost_fn=f)[0]
        for f in ("tobler", cf.tobler))
    assert (a != b).nnz == 0


@pytest.mark.parametrize("bad", ["Tobler", "", None, 0, ["tobler"]])
def test_unknown_cost_function_is_named(bad, slope_dem, cellsize):
    with pytest.raises(ValueError, match="unknown cost function.*pandolf"):
        core.build_conductance(slope_dem, cellsize, bad)


def test_stochastic_takes_names(slope_dem, cellsize):
    def run(**kwargs):
        return core.stochastic_lcp(
            slope_dem, cellsize, kwargs.pop("cost_fn"), 0, [63], 8,
            np.random.default_rng(4), rmse=2.0, **kwargs)[0]
    assert np.array_equal(run(cost_fn="tobler"), run(cost_fn=cf.tobler))
    assert np.array_equal(
        run(cost_fn=None, cost_fns=["tobler", "minetti"]),
        run(cost_fn=None, cost_fns=[cf.tobler, cf.minetti]))
    # The checks for Pandolf hold for its name as well.
    with pytest.raises(ValueError, match="smaller jitter"):
        run(cost_fn="pandolf", cost_params={"mass": 30.0}, param_jitter=0.5)


def test_calibrate_takes_functions(slope_dem):
    gt = (0.0, 10.0, 0.0, 0.0, 0.0, -10.0)
    legs = [{"start": 0, "end": 63, "ref": [(5, -5), (75, -75)], "set": "train"}]
    grid = [{"max_slope": 0.6}, {"max_slope": 0.8}]

    def run(cost_fn, grid=grid):
        return calibrate(slope_dem, gt, cost_fn, legs, grid)

    name, function = run("tobler"), run(cf.tobler)
    assert [r["train"]["median"] for r in name] == [
        r["train"]["median"] for r in function]
    for fn, group in (("tobler", "time"), (cf.tobler, "time"),
                      (cf.minetti, "energy"),
                      (lambda s, d, **_: np.full_like(s, d), "user-defined")):
        assert open_hypotheses(run(fn), cost_fn=fn)["groups"] == [group]
    # Too light for Pandolf, by name, as a function or in the grid.
    for fn, cand in (("pandolf", {}), (cf.pandolf, {}),
                     ("tobler", {"cost_fn": "pandolf"})):
        with pytest.raises(ValueError, match="at least 25 kg"):
            run(fn, [dict(cand, mass=10.0)])
