# -*- coding: utf-8 -*-
"""Every Processing tool runs in QGIS and gives what the library gives."""

import numpy as np
import pytest
from conftest import CELL, N, xy
from qgis.core import (
    QgsApplication, QgsProcessingException, QgsProcessingParameterDefinition,
)

TOOLS = {
    "slopecostsurface", "frictioncostsurface", "multicriteriafriction",
    "accessibility", "leastcostpath", "stochasticlcp", "directioncheck",
    "corridor", "fete", "randomizedshortestpaths", "circuitcurrentdensity",
    "connectivitybarriers", "sensitivityanalysis", "pdivalidation",
    "buffervalidation", "routevalidation", "calibratecostmodel", "resampledem",
    "demerrorrealisation",
}
MEMORY = "memory:"
PANDOLF, HERZOG_VEHICLE, FORMULA = 7, 10, 11


@pytest.fixture
def route(world):
    return dict(DEM=world.dem, ORIGIN=world.origin, DEST=world.dest)


def _start(world):
    return 3 * N + 3, 56 * N + 56            # nodes of the first two corners


def test_all_tools_are_there_and_documented(plugin):
    provider = QgsApplication.processingRegistry().providerById("itinera")
    assert {a.name() for a in provider.algorithms()} == TOOLS
    for algorithm in provider.algorithms():
        assert algorithm.displayName() and algorithm.shortHelpString()
        assert algorithm.group()


# --- cost surfaces ----------------------------------------------------------

def test_slope_cost_surface_equals_the_library(world):
    from itinera.core import accumulated_cost, build_conductance
    got = world.run("slopecostsurface", DEM=world.dem, SOURCE=world.origin,
                    COST_FN=0, OUTPUT="tif").raster()
    matrix = build_conductance(world.elevation, CELL, "tobler")[0]
    want = accumulated_cost(matrix, [_start(world)[0]]).reshape(N, N)
    assert got == pytest.approx(want, rel=1e-4)


def test_friction_surface(world):
    friction = 1 + (np.mgrid[:N, :N][1] % 7) / 7.0
    friction[10, 10], friction[20, 20] = -1.0, np.nan
    layer = world.raster(friction)
    alone = world.run("frictioncostsurface", FRICTION=layer, SOURCE=world.origin,
                      OUTPUT="tif").raster()
    with_dem = world.run("frictioncostsurface", FRICTION=layer, DEM=world.dem,
                         SOURCE=world.origin, OUTPUT="tif").raster()
    for surface in (alone, with_dem):
        assert surface[3, 3] == 0 and np.nanmin(surface) == 0
        # Impassable cells are unreachable, not free.
        assert np.isnan(surface[10, 10]) and np.isnan(surface[20, 20])
        assert np.isfinite(surface).sum() == N * N - 2
    assert not np.allclose(alone, with_dem, equal_nan=True)
    coarse, _, fine = (world.run(
        "frictioncostsurface", FRICTION=layer, NEIGHBOURS=n, SOURCE=world.origin,
        OUTPUT="tif").raster() for n in range(3))         # 4, 8 and 16
    assert np.nanmean(coarse) > np.nanmean(alone) > np.nanmean(fine)


def test_friction_needs_the_grid_of_the_dem(world):
    other = world.raster(np.ones((N // 2, N // 2)))
    with pytest.raises(QgsProcessingException, match="grid"):
        world.run("frictioncostsurface", FRICTION=other, DEM=world.dem,
                  SOURCE=world.origin, OUTPUT="tif")


def test_source_outside_the_raster_stops(world):
    with pytest.raises(QgsProcessingException):
        world.run("slopecostsurface", DEM=world.dem, OUTPUT="tif",
                  SOURCE=world.points(xy(-900, 0)))


def test_geographic_dem_stops(world):
    layer = world.raster(np.full((20, 20), 5.0), epsg=4326,
                         transform=(36.0, 0.001, 0.0, 32.0, 0.0, -0.001))
    with pytest.raises(QgsProcessingException, match="(?i)geographic|degree"):
        world.run("slopecostsurface", DEM=layer, SOURCE=world.origin,
                  OUTPUT="tif")


def test_accessibility(world):
    r = world.run("accessibility", DEM=world.dem, SOURCE=world.origin, BUDGET=1000,
                  BAND_INTERVAL=300, OUTPUT="tif", CATCHMENT="tif", BANDS="tif")
    cost, catchment = r.raster(), r.raster("CATCHMENT")
    assert np.array_equal(np.nan_to_num(catchment) > 0, cost <= 1000)
    assert np.nanmax(r.raster("BANDS")) > 1


def test_composite_friction(world):
    rows, cols = np.mgrid[:N, :N]
    layers = [world.raster(rows % 5), world.raster(cols % 7)]
    out = world.run("multicriteriafriction", LAYERS=layers, OUTPUT="tif").raster()
    assert np.nanmin(out) >= 1 and np.nanmax(out) <= 10 and np.ptp(out) > 1


def test_resample_and_dem_error(world):
    half = world.run("resampledem", DEM=world.dem, FACTOR=2, OUTPUT="tif").raster()
    assert half.shape == (N // 2, N // 2)
    assert half[0, 0] == pytest.approx(world.elevation[:2, :2].mean(), rel=1e-5)
    a, b = (world.run("demerrorrealisation", DEM=world.dem, SEED=3,
                      OUTPUT="tif").raster() for _ in range(2))
    assert np.array_equal(a, b) and not np.allclose(a, world.elevation)


# --- paths ------------------------------------------------------------------

def test_least_cost_path_equals_the_library(world, route):
    from itinera.core import build_conductance, least_cost_path
    [row] = world.run("leastcostpath", COST_FN=PANDOLF, LOAD=20,
                      OUTPUT=MEMORY, **route).rows()
    matrix = build_conductance(world.elevation, CELL, "pandolf",
                               cost_params={"load": 20.0})[0]
    assert row["cost"] == pytest.approx(
        least_cost_path(matrix, *_start(world))[1], rel=1e-4)


def test_several_destinations_one_outside(world, route):
    route["DEST"] = world.points(*world.corners[1:], xy(-900, 0))
    r = world.run("leastcostpath", OUTPUT=MEMORY, **route)
    assert len(r.features()) == 3
    assert all(f.geometry().length() > 1000 for f in r.features())


def test_barrier_is_never_crossed(world, route):
    wall = np.ones((N, N))
    wall[30, :50] = 0
    out = world.run("corridor", MULTIPLIER=world.raster(wall), OUTPUT="tif",
                    **route).raster()
    assert np.isnan(out[30, :50]).all() and np.isfinite(out[30, 50:]).all()


def test_point_on_a_barrier(world, route):
    hole = np.ones((N, N))
    hole[1:6, 1:6] = 0                       # around the origin, cell (3, 3)
    route["MULTIPLIER"] = world.raster(hole)
    with pytest.raises(QgsProcessingException, match="impassable"):
        world.run("leastcostpath", OUTPUT=MEMORY, **route)
    [f] = world.run("leastcostpath", SNAP=True, OUTPUT=MEMORY, **route).features()
    assert f.geometry().length() > 1000
    with pytest.raises(QgsProcessingException):          # 3 cells away
        world.run("leastcostpath", SNAP=True, MAX_SNAP=60, OUTPUT=MEMORY, **route)


def test_fete(world, route):
    r = world.run("fete", DEM=world.dem, POINTS=world.all_points, OUTPUT="tif",
                  PATHS=MEMORY)
    rows = r.rows("PATHS")
    assert len(rows) == 12 and np.nanmax(r.raster()) >= 2
    [alone] = world.run("leastcostpath", OUTPUT=MEMORY, **route).rows()
    [same] = [p for p in rows if (p["from_id"], p["to_id"]) == (0, 1)]
    assert same["cost"] == pytest.approx(alone["cost"], rel=1e-9)


def test_rsp_and_circuit(world, route):
    passages = world.run("randomizedshortestpaths", OUTPUT="tif", **route).raster()
    assert 0 <= np.nanmin(passages) and np.nanmax(passages) == pytest.approx(1)
    r = world.run("circuitcurrentdensity", DEM=world.dem, SOURCE=world.origin,
                  TARGET=world.dest, PINCH_TOLERANCE=5, OUTPUT="tif",
                  PINCH_OUTPUT="tif")
    assert np.nanmax(r.raster()) > 0 and np.nanmax(r.raster("PINCH_OUTPUT")) > 0
    r = world.run("connectivitybarriers", DEM=world.dem, SOURCE=world.origin,
                  TARGET=world.dest, OUTPUT="tif", RESTORED="tif")
    assert np.isfinite(r.raster()).any() and np.isfinite(r.raster("RESTORED")).any()


def test_direction_check_and_sensitivity(world, route):
    assert len(world.run("directioncheck", OUTPUT=MEMORY, **route).features()) >= 2
    r = world.run("sensitivityanalysis", AGREEMENT="tif", SUMMARY=MEMORY,
                  PATHS=MEMORY, **route)
    assert len(r.features("SUMMARY")) == 33  # 11 functions x 3 neighbourhoods
    assert r.raster("AGREEMENT")[3, 3] == 33  # all paths leave the origin


def test_direction_check_with_a_slope_table(world, route):
    table = world.folder / "table.csv"
    table.write_text("0,1\n10,2\n45,9\n")
    r = world.run("directioncheck", COST_FN=12, SLOPE_TABLE=str(table),
                  OUTPUT=MEMORY, **route)
    assert any("symmetric" in i for i in r.log.infos)


# --- cost-function parameters -----------------------------------------------

def test_pandolf_mass_limit(world, route):
    with pytest.raises(QgsProcessingException, match="at least 25 kg"):
        world.run("leastcostpath", COST_FN=PANDOLF, BODY_MASS=10, OUTPUT=MEMORY,
                  **route)
    for function, mass in ((PANDOLF, 25), (0, 10)):
        assert world.run("leastcostpath", COST_FN=function, BODY_MASS=mass,
                         OUTPUT=MEMORY, **route).features()


def test_custom_formula(world, route):
    [f] = world.run("leastcostpath", COST_FN=FORMULA, OUTPUT=MEMORY,
                    COST_FORMULA="where(abs(s) < 0.12, 1 + 10*s**2, -1) * d",
                    **route).features()
    assert world.steps(f).max() <= 0.12
    with pytest.raises(QgsProcessingException, match="falls to zero"):
        world.run("leastcostpath", COST_FN=FORMULA, OUTPUT=MEMORY,
                  COST_FORMULA="(1 + 10*s) * d", **route)


def test_maximum_slope_field_is_in_every_tool_with_a_cost_function(plugin):
    provider = QgsApplication.processingRegistry().providerById("itinera")
    for algorithm in provider.algorithms():
        names = [d.name() for d in algorithm.parameterDefinitions()]
        if any(n.startswith("COST_FN") for n in names):
            field = algorithm.parameterDefinition("MAX_SLOPE")
            assert field.defaultValue() == 0
            assert field.flags() & QgsProcessingParameterDefinition.FlagAdvanced


@pytest.mark.parametrize("neighbours, limit", [(0, 18.0), (1, 12.0), (2, 12.0)])
def test_maximum_slope_holds_along_the_path(world, route, neighbours, limit):
    [free] = world.run("leastcostpath", NEIGHBOURS=neighbours, OUTPUT=MEMORY,
                       **route).features()
    [limited] = world.run("leastcostpath", NEIGHBOURS=neighbours, MAX_SLOPE=limit,
                          OUTPUT=MEMORY, **route).features()
    assert world.steps(limited).max() <= limit / 100 < world.steps(free).max()
    assert limited["cost"] >= free["cost"]


FROM_TO = ("leastcostpath", "directioncheck", "corridor", "stochasticlcp",
           "randomizedshortestpaths", "sensitivityanalysis")
SOURCE_TARGET = ("circuitcurrentdensity", "connectivitybarriers")
SOURCE = ("slopecostsurface", "accessibility")


@pytest.fixture(scope="module")
def outcome(world):
    """Run a tool on the test landscape; its rasters and tables as one list."""
    def run(tool, **options):
        if tool in FROM_TO:
            options.update(ORIGIN=world.origin, DEST=world.dest)
        elif tool in SOURCE + SOURCE_TARGET:
            options.update(SOURCE=world.origin)
        if tool in SOURCE_TARGET:
            options.update(TARGET=world.dest)
        elif tool == "fete":
            options.update(POINTS=world.all_points)
        elif tool in ("routevalidation", "calibratecostmodel"):
            options.update(LEGS=world.legs, SET_FIELD="set")
        if tool == "calibratecostmodel":
            options.update(GRID="cost_fn = tobler, minetti")
        if tool == "sensitivityanalysis":
            options.update(AGREEMENT="tif", SUMMARY=MEMORY, COST_FNS=[0])
        elif tool in FROM_TO[:2] + ("routevalidation", "calibratecostmodel"):
            options.update(OUTPUT=MEMORY)
        else:
            options.update(OUTPUT="tif")
        if tool == "stochasticlcp":
            options.update(N_ITER=5, RMSE=1, AUTOCORR=300, SEED=1)
        r = world.run(tool, DEM=world.dem, **options)
        return ([r.rows()] if options.get("OUTPUT") == MEMORY else
                [r.raster("AGREEMENT" if "AGREEMENT" in r else "OUTPUT").tolist()])
    return run


@pytest.mark.parametrize("option", ["MAX_SLOPE", "MULTIPLIER", "NEIGHBOURS"])
@pytest.mark.parametrize("tool", FROM_TO + SOURCE_TARGET + SOURCE + (
    "fete", "routevalidation", "calibratecostmodel"))
def test_options_reach_the_tool(world, outcome, tool, option):
    if tool == "sensitivityanalysis" and option == "NEIGHBOURS":
        value = [0]
    elif option == "MULTIPLIER":
        wall = np.ones((N, N))
        wall[30, :50] = 0
        value = world.raster(wall)
    else:
        value = {"MAX_SLOPE": 12, "NEIGHBOURS": 0}[option]
    assert repr(outcome(tool, **{option: value})) != repr(outcome(tool))


def test_maximum_slope_without_a_dem_is_reported(world):
    r = world.run("frictioncostsurface", FRICTION=world.raster(np.ones((N, N))),
                  SOURCE=world.origin, MAX_SLOPE=12, OUTPUT="tif")
    assert r.log.warned("maximum slope is ignored")


# --- known routes -----------------------------------------------------------

def test_pdi_and_buffer_join_multipart_lines(world):
    a, b = world.corners[:2]
    mid = xy(900, 900)
    model = world.lines([[a, b]])
    joined, broken = world.lines([[a, mid], [mid, b]]), world.lines(
        [[a, xy(1000, 900)], [mid, b]])
    assert world.run("pdivalidation", MODELLED=model, REFERENCE=joined)["PDI"] == 0
    assert len(world.run("buffervalidation", MODELLED=model, REFERENCE=joined,
                         OUTPUT=MEMORY).features()) == 5
    for tool, output in (("pdivalidation", {}),
                         ("buffervalidation", {"OUTPUT": MEMORY})):
        with pytest.raises(QgsProcessingException, match="do not join"):
            world.run(tool, MODELLED=model, REFERENCE=broken, **output)


def test_batch_validation(world):
    r = world.run("routevalidation", DEM=world.dem, LEGS=world.legs,
                  SET_FIELD="set", N_DEM=3, DEM_RMSE=1, DEM_AUTOCORR=200,
                  DEM_SEED=1, OUTPUT=MEMORY, VARIANT_TABLE=MEMORY)
    assert len(r.features()) == 4 and r.log.warned("do not join")
    assert r.features("VARIANT_TABLE")
    assert not any("NULL" in i for i in r.log.infos)


def test_calibration(world):
    legs = dict(DEM=world.dem, LEGS=world.legs, OUTPUT=MEMORY)
    r = world.run("calibratecostmodel", SET_FIELD="set", BEST_PATHS=MEMORY,
                  GRID="cost_fn = tobler, pandolf, minetti", **legs)
    assert len(r.rows()) == 3 and r.features("BEST_PATHS")
    assert r.log.warned("no value in the set field")
    r = world.run("calibratecostmodel", SET_FIELD="set", OBJECTIVE=0,
                  GRID="max_slope = 0.02, 0.12, 0.5", **legs)
    assert {row["max_slope"] for row in r.rows()} == {0.02, 0.12, 0.5}
    with pytest.raises(QgsProcessingException, match="at least 25 kg"):
        world.run("calibratecostmodel", COST_FN=PANDOLF, GRID="mass = 70, 10",
                  **legs)
    with pytest.raises(QgsProcessingException, match="marking training legs"):
        world.run("calibratecostmodel", SET_FIELD="set", TRAIN_VALUE=" ",
                  GRID="cost_fn = tobler, minetti", **legs)


def test_wrong_currents_stop_the_tool(world, monkeypatch):
    from itinera.core import circuit
    monkeypatch.setattr(circuit, "_BALANCED", -1.0)
    with pytest.raises(QgsProcessingException, match="Circuit current density"):
        world.run("circuitcurrentdensity", DEM=world.dem, SOURCE=world.origin,
                  TARGET=world.dest, OUTPUT="tif")


def test_contrasts_beyond_floating_point_stop_the_circuit_tool(world):
    with pytest.raises(QgsProcessingException, match="extreme cost contrasts"):
        world.run("circuitcurrentdensity", DEM=world.raster(np.zeros((1, 3))),
                  MULTIPLIER=world.raster([[1e-18, 1e-18, 2]]),
                  SOURCE=world.points(xy(CELL / 2, CELL / 2)),
                  TARGET=world.points(xy(2.5 * CELL, CELL / 2)), OUTPUT="tif")
