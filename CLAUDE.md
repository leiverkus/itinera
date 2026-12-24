# CLAUDE.md

Guidance for Claude Code when working in this repository.

## What this is

**Itinera – Least-Cost Pathways** (plugin id `itinera`) is a QGIS plugin for
**anisotropic movement modelling** in archaeology:
least-cost paths (LCP, deterministic and stochastic), least-cost corridors
(LCC), From-Everywhere-To-Everywhere (FETE), randomized shortest paths (RSP),
circuit theory, accessibility surfaces, multi-criteria friction, sensitivity
analysis and a direction check. Models are validated against known routes (Path
Deviation Index, buffer overlap, normalized deviation area) and calibrated
against them, optionally over several DEMs. It is a from-scratch
reimplementation of the core ideas of the R package `leastcostpath` (Joseph
Lewis), built on the Python geostack that ships with QGIS.

Target users are field archaeologists reconstructing past route networks
(here: Southern Levant — projected CRS EPSG:32637 UTM 37N and EPSG:28191
Palestine 1923).

## Dual distribution: QGIS plugin + `itinera` PyPI library

The same `core/` is shipped two ways from this one repo (single source, no file
moves):
- **QGIS plugin** — the repo root; bundles `core/` and imports it relatively
  (`from ..core…`). Keeps constraint 1 (no pip deps). Packaged as a zip.
- **`itinera` PyPI library** — `pyproject.toml` (hatchling) maps the on-disk
  `core/` directory to the import package `itinera` (`wheel.sources`), excludes
  `core/raster_io.py` (GDAL → not shipped; pure array library), and reads the
  version from `metadata.txt`. Built/published by `.github/workflows/publish.yml`
  (Trusted Publishing on GitHub release). Public API is re-exported from
  `core/__init__.py`.

**Import-name clash:** the library and the plugin both use the top-level name
`itinera`. Harmless across separate environments; never `pip install itinera`
into the Python that runs QGIS (they would shadow each other on `sys.path`).
When changing `core/`, remember it feeds **both** artifacts.

## Non-negotiable constraints

These are the rules that define the project. Do not break them without an
explicit instruction to do so.

1. **No external pip dependencies.** Only `numpy`, `scipy`, `osgeo.gdal`, and
   `qgis.*` / `qgis.PyQt.*` may be imported. QGIS brings them along on Windows and
   macOS. The Debian/Ubuntu packages lack scipy; `__init__.py` explains that.
   `scikit-image`, `rasterio`, `networkx`, `igraph`, `geopandas` etc. are
   forbidden — they create installation friction in the QGIS Python
   environment. If a feature seems to need one, find a numpy/scipy/GDAL
   equivalent or raise it with the user first.

2. **`core/` is GUI-free.** Nothing under `core/` may import `qgis`,
   `osgeo`, or PyQt. It is pure numpy/scipy so it can be unit-tested outside
   QGIS (see "Testing"). Raster/vector I/O and Qt live in `algorithms/`,
   `gui/`, and `core/raster_io.py` (the one GDAL exception, kept separate).
   New numerics go in `core/`; new QGIS wrappers call into `core/`.

3. **Anisotropy is the point.** The conductance matrix is intentionally
   **asymmetric**: cost(A→B) ≠ cost(B→A) because slope is directional
   (rise/run signed by travel direction). Never "symmetrise" the matrix for
   convenience. When growing a surface *towards* a destination (corridors),
   use the **transposed** matrix (`matrix.transpose().tocsr()`), not the
   original — see `core/corridor.py`.
   **One deliberate exception:** `herzog_vehicle` (Herzog 2014) depends on
   |slope| only, so the matrix it yields comes out symmetric. That is not a
   symmetrisation — the matrix is still built edge by edge in both
   directions; the vehicle model simply has no preferred direction. Such
   functions must be listed in `cost_functions.SYMMETRIC_COST_FUNCTIONS`,
   which the tests exempt from `test_is_directional` and check for symmetry
   instead. Do not add to that set without an explicit, cited reason.

4. **No duplicated path logic.** Processing algorithms and the interactive map
   tool both call the same `core/` functions. If you add a computation, add it
   once in `core/` and wrap it; do not inline numerics into an algorithm or
   the map tool. Reference legs are always scored by
   `core/calibration.py::evaluate_legs`, which batch validation, calibration
   and the runs over several DEMs (`core/dem_variants.py`) share.

## Architecture

```
itinera/
├── metadata.txt              # plugin manifest (version lives here)
├── __init__.py               # classFactory -> plugin.py
├── plugin.py                 # QGIS plugin: registers provider + map tool
├── provider.py               # QgsProcessingProvider, lists all algorithms
├── core/                     # PURE numpy/scipy — no qgis/PyQt imports
│   ├── cost_functions.py     # all cost functions + registry (enum order!)
│   ├── expression.py         # safe parser for user formulas (no eval)
│   ├── slope_table.py        # empirical slope-cost tables
│   ├── conductance.py        # DEM / friction -> sparse asymmetric cost matrix
│   ├── lcp.py                # dijkstra: accumulated_cost, least_cost_path(s)
│   ├── corridor.py           # LCC = sum of two accumulations (one reversed)
│   ├── fete.py               # all-pairs LCP traversal frequency
│   ├── stochastic.py         # DEM error fields, stochastic LCP
│   ├── rsp.py                # randomized shortest paths
│   ├── circuit.py            # current density, pinch points, barriers
│   ├── accessibility.py      # cost-catchment surfaces
│   ├── multicriteria.py      # penalty rasters -> composite friction
│   ├── direction.py          # A→B vs B→A
│   ├── validation.py         # PDI, buffer overlap, NDA, leg metrics
│   ├── calibration.py        # evaluate_legs, grid search on known legs
│   ├── dem_variants.py       # repeat leg evaluation over several DEMs
│   ├── snap.py               # move points off impassable cells
│   ├── dem_checks.py         # elevation plausibility
│   ├── grid_align.py         # grid regularity, alignment, cell-size checks
│   ├── memory.py             # matrix RAM estimate
│   ├── resample.py           # block-mean downsampling
│   └── raster_io.py          # RasterGrid: GDAL read/write + coord transforms
├── algorithms/               # QgsProcessingAlgorithm wrappers (thin)
│   ├── *_algorithm.py        # the algorithms; provider.py lists them all
│   ├── _raster_params.py     # load_metric_grid, load_aligned_raster, RAM warning
│   ├── _cost_params.py       # GUI fields for cost-function parameters
│   ├── _points.py            # points -> grid nodes, CRS transform, snapping
│   ├── _legs.py              # read reference legs
│   └── _dem_variants.py      # GUI fields for runs over several DEMs
└── gui/
    ├── point_pick_tool.py    # QgsMapToolEmitPoint, two-click interactive LCP
    └── settings_dialog.py    # cost function + neighbourhood for the map tool
```

### Data flow

DEM raster → `load_metric_grid` (CRS and cell-size checks, then
`RasterGrid.from_path`: GDAL, NoData→nan) → `build_conductance`
(one node per cell, sparse CSR edge weights) → `scipy.sparse.csgraph.dijkstra`
→ reshape back to grid → `RasterGrid.write_like` (GeoTIFF) **or** node→xy →
`QgsGeometry` line.

Node indexing is **row-major**: `node = row * n_cols + col`. Helpers:
`rowcol_to_node` / `node_to_rowcol` in `conductance.py`, and
`RasterGrid.xy_to_rowcol` / `rowcol_to_xy` for map coordinates (cell centre).

## Conventions

- **CRS**: a projected CRS in metres is required. Slope = Δz /
  horizontal_distance and Tobler speed are only meaningful in metric units.
  Load every DEM or friction raster through
  `algorithms/_raster_params.py::load_metric_grid`: it stops on a geographic
  CRS and warns on other units or an implausible cell size. Do not add
  geographic (degree) support without reprojection.
- **Square, unrotated pixels** are required: `RasterGrid.from_path` raises on
  anything else (`grid_align.assert_regular_geotransform`). If you add
  rectangular-pixel support, fix distance calc in `conductance.build_conductance`.
- **NoData** becomes `nan`; edges touching NoData are dropped so those cells
  are unreachable (`inf` cost), never free.
- **English** for code, identifiers, comments, and UI strings (`displayName`,
  `shortHelpString`). The user converses in German but the codebase is English.
- **Style**: PEP 8, lines ≤88 chars (flake8-enforced via `setup.cfg`; W503/W504
  ignored), double-quoted strings (matches existing
  files). Keep algorithm classes thin — parse params, call `core/`, write output.
- A new cost function = one function `(slope, distance, **_) -> cost` in
  `cost_functions.py`, added to **both** `COST_FUNCTIONS` (key) and
  `COST_FUNCTION_LABELS` (display). Order must stay aligned — the enum index
  maps positionally (append, never reorder). It also needs an entry in
  `COST_FUNCTION_GROUPS` (time, energy, critical slope, user-defined), which the
  calibration's separability warning names. The trailing `**_` lets every
  function ignore the extra keyword parameters that load-aware models need.
- Extra parameters (e.g. Pandolf's `mass`/`load`/`terrain`) are keyword-only
  with defaults and are threaded from the GUI through the `cost_params` dict
  argument of `build_conductance` / `build_conductance_friction` /
  `stochastic_lcp`. The shared `algorithms/_cost_params.py` helper adds the GUI
  fields (`add_cost_params`) and reads them back (`read_cost_params`). A new
  numeric parameter that should be calibratable also goes into
  `calibration.NUMERIC_PARAMS`. One key, `max_slope`, is not for the cost
  function: the two builders take it out of the dict and drop steeper edges.
- **User formulas** (`custom_formula`, last registry entry) are parsed by
  `core/expression.py` with `ast` against a whitelist and evaluated by its own
  tree interpreter. **Never `eval`/`exec`/`compile` user text** — formulas
  travel inside shared models and batch files. Extend the whitelist only with
  pure numpy element-wise functions, and add a rejection test for anything
  risky. **Slope-cost tables** (`slope_table`, `core/slope_table.py`) are read
  as numbers only. `custom_formula` and `slope_table` are in
  `NEEDS_USER_INPUT` (alias `NEEDS_FORMULA`), so they are left out of
  "all functions" defaults and the map tool.

## Testing

There is a packaged pytest suite under `tests/` covering the GUI-free `core/`
layer. It runs standalone, outside QGIS (no qgis/GDAL needed) — `tests/
conftest.py` puts the plugin root on `sys.path` and imports `core.*` directly
(never the `itinera` package, which would pull in QGIS).

```bash
python3 -m venv .venv && source .venv/bin/activate   # NOT the QGIS python
pip install -r requirements-dev.txt                  # numpy, scipy, pytest
pytest
```

The suite gates on the project invariants: the conductance matrix stays
asymmetric (slope) and symmetric (friction-only), edge/path costs are finite
and positive, the corridor's transpose contract holds (its minimum == the LCP
cost), NoData cells are isolated, and each cost function is directional. Note
that at a slope of ±0.3 the climb is the costlier direction for every
directional function. `llobera_sluckin`, `minetti` and `pandolf` have their
minimum on a gentle downhill, not on flat ground — see `tests/test_cost_functions.py`.

When adding a `core/` feature, add matching tests asserting these invariants.
Do **not** `import qgis` in `tests/` — it won't resolve outside QGIS. CI runs the
suite via `.github/workflows/tests.yml`.

`tests/test_public_api.py` lists the public interface of the library: optional
arguments are keyword-only, a `cost_fn` is a function or a registry name. A change
there breaks users' scripts and needs a changelog entry. `tests/reference/` holds
results of the R packages `leastcostpath` and `movecost`; see the README there.

`tests_qgis/` runs all tools, the map tool and the settings dialog inside QGIS, in the
CI in three official containers and locally with `scripts/test-qgis.sh <tag>` (Docker).
Run it after any change under `algorithms/`, `gui/`, `plugin.py` or `provider.py`. It
uses `QgsApplication`, never the QGIS main program. **Never start QGIS with an empty
profile for a test**: on macOS that overwrites the user's master password.

Before declaring done, also lint (CI runs the same) and syntax-check the
QGIS-side files the tests do not import, from the repo root:

```bash
flake8 .
python3 -m py_compile *.py core/*.py algorithms/*.py gui/*.py
```

## How to run inside QGIS during development

1. Symlink or copy the `itinera` folder into the QGIS plugin dir:
   - Linux: `~/.local/share/QGIS/QGIS3/profiles/default/python/plugins/`
   - macOS: `~/Library/Application Support/QGIS/QGIS3/...`
2. Use the **Plugin Reloader** plugin to reload after edits (faster than
   restarting QGIS).
3. Processing algorithms also run headless via the QGIS Python console or
   `qgis_process`, which is the quickest way to iterate on `core/` + algorithm
   wiring without the GUI.

## Roadmap (with implementation notes)

Ordered roughly by value/effort. Each stays within the constraints above.

### 1. Arbitrary friction raster (not only slope) — DONE
Implemented as `core/conductance.py::build_conductance_friction(friction,
cellsize, neighbours, dem=None, cost_fn=None)`: edge cost =
mean(friction_A, friction_B) * distance (isotropic, friction = cost/m) or, with
an optional DEM, mean(friction) * cost_fn(slope, distance) (friction as an
anisotropic multiplier). Both builders share the `_edge_blocks` iterator.
Exposed via `algorithms/friction_cs_algorithm.py`. Lets users encode
vegetation, wadis, geology as cost.

### 2. Barrier / conductance-multiplier layers — DONE
`build_conductance(..., multiplier=...)` takes an optional per-cell raster:
edge cost *= mean(multiplier_A, multiplier_B) (>1 discourages, <1 prefers);
NoData or <=0 cells are impassable (edge dropped — cliffs, deep wadis). Wired
as an optional parameter into every algorithm that builds its cost matrix from
a DEM's slope, via the shared `algorithms/_raster_params.py::load_aligned_raster`
helper (enforces same-grid alignment with the DEM).

### 3. Stochastic LCP (Lewis 2021) — DONE
`core/stochastic.py`: `add_dem_error` (spatially autocorrelated Gaussian field,
rescaled to a target RMSE; default is a variogram model — exponential, spherical
or gaussian, optional nugget — simulated by FFT in `simulate_error_field`; the
older white noise + `gaussian_filter` approximation remains as the
`"gaussian_filter"` option),
`add_global_stochasticity` (independently drop a random fraction of edges), and
`stochastic_lcp` (N realisations, accumulate traversal → probability in [0,1],
reusing `build_conductance` + `least_cost_path`). Exposed as
`algorithms/stochastic_lcp_algorithm.py` (seed for reproducibility). Single
origin → destination(s); a FETE-style stochastic network would be the next
extension.

### 4. Map-tool parity — DONE
`gui/settings_dialog.py::LcpSettingsDialog` exposes cost function +
neighbourhood (from `cost_functions.COST_FUNCTION_LABELS`), opened via the
"Interactive LCP settings…" toolbar/menu action in `plugin.py`. The map tool
stores `cost_key`/`neighbours`; the `_ensure_graph` cache key now includes them,
so changing settings rebuilds the matrix while an unchanged second click still
reuses it.

### 5. Packaged tests — DONE
`tests/` holds a pytest suite (synthetic slope/flat DEM + friction fixtures in
`tests/conftest.py`) gating on the "Testing" invariants, with a CI workflow
(`.github/workflows/tests.yml`). `tests_qgis/` adds the QGIS side.

### 6. Memory: windowed/tiled conductance — DONE (pragmatic path)
Took the documented "resample + warn" route rather than a true tiled builder
(cross-tile Dijkstra stitching is complex and out of scope). `core/memory.py`
estimates the matrix RAM and defines `RECOMMENDED_MAX_CELLS`; the conductance
wrappers call `algorithms/_raster_params.py::warn_if_large` before building.
`core/resample.py::block_reduce_mean` (NoData-aware) backs the new
`algorithms/resample_dem_algorithm.py` ("Resample DEM (block mean)", cuts cells
by factor²). A genuine tiled builder remains a future option.

### 7. Reference routes: validation, calibration, DEM variants — DONE (0.16.0)
Batch validation over many reference legs (`route_validation_algorithm.py`),
grid-search calibration (`core/calibration.py::calibrate`) and repeating either
over stochastic or alternative DEMs (`core/dem_variants.py`). Invariants:
validation legs are scored but never used for ranking, unknown grid keys are
rejected, and results without the DEM option stay unchanged. Also in 0.16.0:
slope-cost tables and additive penalties in the composite friction.

### 8. Switchback / turn costs — OPEN
The one methods item still open (tracked as the single open roadmap entry in the
paper, `paper/output/article/article.qmd`). Realistic
hairpin curves above the critical slope require a **turn-aware graph**: a node
per *(cell, incoming direction)* rather than per cell, with a penalty added when
the outgoing direction differs from the incoming one. This cannot reuse the
current cell-to-cell `build_conductance` as-is — the node count grows by the
neighbour count and Dijkstra then runs on the line graph — so it is a genuine
**architectural extension in `core/`, not a new `cost_functions.py` entry**.
Until built, linear cost functions ascend steep slopes head-on without
switchbacks (Llobera & Sluckin 2007; Herzog 2014). Must still honour the
no-pip-deps and GUI-free-`core/` constraints. Demand-driven, like the other
post-roadmap directions in the README.

## Gotchas discovered during the build

- `scipy.sparse.csgraph.dijkstra` with `min_only=True` gives the multi-source
  accumulated surface in one call — used for FETE/LCC seeding. With
  `return_predecessors=True` (and `min_only=False`) you get the predecessor
  array for path traceback. Don't mix the two modes up.
- Paths from one origin to several destinations go through `least_cost_paths`
  (one Dijkstra run), not through repeated `least_cost_path` calls.
- The corridor's second surface must run on the **transposed** matrix, or the
  anisotropic cost "into" the destination is wrong. This is subtle and easy to
  regress — guard it if you refactor.
- GDAL must have `gdal.UseExceptions()` set (done in `raster_io.py`) or errors
  pass silently.
- `metadata.txt` `version=` is the single source of truth for the version;
  bump it there on release.
- **Qt5/Qt6 (QGIS 3 & 4):** import Qt only via `qgis.PyQt.*`; use `dialog.exec()`
  not `exec_()` (gone in PyQt6). Crucial distinction:
  - **Qt-native** unscoped enums are REMOVED in PyQt6 — must be scoped, and the
    scoped form also works on Qt5, so switch unconditionally:
    `QDialogButtonBox.Ok` → `QDialogButtonBox.StandardButton.Ok`. **`QVariant`
    is worse**: PyQt6 exposes neither `QVariant.Int` nor `QVariant.Type`, so for
    `QgsField` types branch on `QT_VERSION` — `QMetaType.Type.Int/Double` on Qt6
    (QGIS 4), `QVariant.Int/Double` on Qt5 (QGIS 3); see `lcp_algorithm.py`.
  - **QGIS-native** unscoped enums (`QgsWkbTypes.LineString`,
    `QgsProcessing.TypeVectorPoint`, `QgsProcessingParameterNumber.Integer`, …)
    are retained on QGIS 4.0 (deprecated) — leave them until 3.x is dropped.
  These are RUNTIME-path bugs: the plugin imports/loads fine and only fails on
  first use (open a dialog, run an algorithm), so always click through the GUI
  on real QGIS 4 when testing, not just "does it load".
