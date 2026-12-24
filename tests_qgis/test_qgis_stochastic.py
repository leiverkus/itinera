# -*- coding: utf-8 -*-
"""The stochastic least-cost path tool in QGIS."""

import numpy as np
import pytest
from conftest import CELL, N, X0, Y0, Feedback, xy
from qgis.core import QgsProcessingException

MEMORY = "memory:"


@pytest.fixture
def base(world):
    return dict(DEM=world.dem, ORIGIN=world.origin, DEST=world.dest, RMSE=3,
                AUTOCORR=300, N_ITER=25, SEED=42)


def test_raster_paths_and_library_agree(world, base):
    from itinera.core import stochastic_lcp
    r = world.run("stochasticlcp", OUTPUT="tif", PATHS=MEMORY, **base)
    prob, paths = r.raster(), r.features("PATHS")
    assert prob.min() == 0 and prob.max() == pytest.approx(1)
    assert len(paths) == 25
    assert [f.name() for f in r["PATHS"].fields()] == [
        "iteration", "dest_id", "cost", "cost_fn"]
    count = np.zeros((N, N))
    for feature in paths:
        g = feature.geometry()
        for p in g.asMultiPolyline()[0] if g.isMultipart() else g.asPolyline():
            count[int((Y0 - p.y()) // CELL), int((p.x() - X0) // CELL)] += 1
    assert count / 25 == pytest.approx(prob, abs=1e-6)
    want = stochastic_lcp(
        world.elevation, CELL, "tobler", 3 * N + 3, [56 * N + 56], 25,
        np.random.default_rng(42), rmse=3, autocorr_range=300)[0]
    # The DEM file holds 32-bit numbers, so a path may differ by a cell or two.
    assert np.abs(want.reshape(N, N) - prob).mean() < 1e-3


def test_seed(world, base):
    a, b, c = (world.run("stochasticlcp", OUTPUT="tif", **dict(base, SEED=s))
               .raster() for s in (42, 42, 43))
    assert np.array_equal(a, b) and not np.array_equal(a, c)


def test_without_any_noise_there_is_a_warning(world, base):
    r = world.run("stochasticlcp", OUTPUT="tif", **dict(base, RMSE=0, N_ITER=5))
    assert r.log.warned("No stochasticity") and set(np.unique(r.raster())) == {0, 1}


def test_mixed_cost_functions(world, base):
    wall = np.ones((N, N))
    wall[30, :50] = 0
    r = world.run("stochasticlcp", OUTPUT="tif", PATHS=MEMORY, COST_FN=[0, 7],
                  COST_WEIGHTS="1,3", PARAM_JITTER=0.2, LOAD=20, DROP_FRACTION=0.1,
                  MULTIPLIER=world.raster(wall), **base)
    assert len({row["cost_fn"] for row in r.rows("PATHS")}) == 2
    assert r.raster()[30, :50].max() == 0
    assert r.log.warned("cost functions selected")


@pytest.mark.parametrize("functions, weights", [([0, 7], "1,0"), ([7, 0], "0,1")])
def test_function_with_weight_0_is_left_out(world, base, functions, weights):
    base.update(COST_FN=functions, BODY_MASS=10, N_ITER=6)
    r = world.run("stochasticlcp", COST_WEIGHTS=weights, OUTPUT="tif",
                  PATHS=MEMORY, **base)
    assert all("Tobler" in row["cost_fn"] for row in r.rows("PATHS"))
    assert not r.log.warned("cost functions selected")
    with pytest.raises(QgsProcessingException, match="at least 25 kg"):
        world.run("stochasticlcp", COST_WEIGHTS="1,1", OUTPUT="tif", **base)


@pytest.mark.parametrize("weights, functions, message", [
    ("1", [0, 7], "one weight per"), ("a", [0], "must be numbers"),
    ("nan", [0], "finite"), ("0,0", [0, 7], "at least one must be above 0"),
    ("-1,2", [0, 7], "at least one must be above 0")])
def test_bad_weights(world, base, weights, functions, message):
    with pytest.raises(QgsProcessingException, match=message):
        world.run("stochasticlcp", COST_WEIGHTS=weights, COST_FN=functions,
                  OUTPUT="tif", **base)


@pytest.mark.parametrize("model", range(4))
def test_error_models(world, base, model):
    r = world.run("stochasticlcp", OUTPUT="tif",
                  **dict(base, MODEL=model, N_ITER=8, NUGGET=0.1))
    assert r.raster().max() == pytest.approx(1)


@pytest.mark.parametrize("method", [0, 1])
def test_convergence(world, base, method):
    r = world.run("stochasticlcp", OUTPUT="tif", TOL=0.08, CONV_METHOD=method,
                  MIN_ITER=10, **dict(base, N_ITER=200))
    assert any("Converged after" in i for i in r.log.infos)


def test_noise_that_closes_all_ways_is_reported(world, base):
    r = world.run("stochasticlcp", OUTPUT="tif", MAX_SLOPE=12,
                  **dict(base, AUTOCORR=0))
    assert r.log.warned("found no path")


def test_cancel(world, base):
    import processing
    log = Feedback()
    log.cancel()
    with pytest.raises(QgsProcessingException, match="ancel"):
        processing.run("itinera:stochasticlcp", dict(base, OUTPUT=world.path()),
                       feedback=log)


@pytest.fixture
def steep_start(world):
    """Between the first two cells the slope is 100 %: open to Tobler (0), closed to
    the formula (11)."""
    return dict(
        DEM=world.raster(np.array([[0, CELL, CELL, CELL, CELL]])),
        ORIGIN=world.points(xy(CELL / 2, CELL / 2)),
        DEST=world.points(xy(4.5 * CELL, CELL / 2)),
        COST_FORMULA="where(abs(s) < 0.2, 1, -1) * d", N_ITER=20, SEED=1,
        OUTPUT="tif", PATHS=MEMORY)


@pytest.mark.parametrize("functions", [[0, 11], [11, 0]])
@pytest.mark.parametrize("back", [False, True])
def test_order_of_cost_functions_does_not_matter(
        world, steep_start, functions, back):
    if back:
        steep_start.update(ORIGIN=steep_start["DEST"], DEST=steep_start["ORIGIN"])
    r = world.run("stochasticlcp", COST_FN=functions, **steep_start)
    found = len(r.rows("PATHS"))
    assert 0 < found < 20 and r.raster().max() == pytest.approx(found / 20)
    assert r.log.warned("%d of 20 path searches" % (20 - found))


@pytest.mark.parametrize("functions, weights", [([0, 11], "0,1"), ([11, 0], "1,0")])
def test_point_that_no_drawn_function_can_use(world, steep_start, functions, weights):
    with pytest.raises(QgsProcessingException, match="impassable"):
        world.run("stochasticlcp", COST_FN=functions, COST_WEIGHTS=weights,
                  **steep_start)
