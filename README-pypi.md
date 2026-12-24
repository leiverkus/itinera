# Itinera

Anisotropic **least-cost path** (LCP), **corridor** (LCC),
**From-Everywhere-To-Everywhere** (FETE), **stochastic / probabilistic** paths,
**randomized shortest paths** (RSP) and **circuit theory** for movement
modelling, with route **validation** against known routes and cost-model
**calibration** — a pure **numpy / scipy** library extracted from the
[Itinera QGIS plugin](https://github.com/leiverkus/itinera).

Cost is **directional** (uphill ≠ downhill): each DEM cell becomes a graph node,
edge weights come from a directional cost function of the signed slope, so the
conductance matrix is **asymmetric** — true anisotropy. Paths are solved with
`scipy.sparse.csgraph.dijkstra`.

```bash
pip install itinera
```

Only `numpy` and `scipy` are required.

## Quick start

```python
import numpy as np
from itinera import build_conductance, least_cost_path, tobler, rowcol_to_node

# A small DEM on a 10 m grid: a 40 m high hill in the middle of a plain.
y, x = np.mgrid[0:50, 0:50]
dem = 40.0 * np.exp(-((x - 25) ** 2 + (y - 25) ** 2) / 150.0)

matrix, rows, cols = build_conductance(
    dem, cellsize=10.0, cost_fn=tobler, neighbours=8)

origin = rowcol_to_node(0, 0, cols)
dest = rowcol_to_node(49, 49, cols)
path, total_cost = least_cost_path(matrix, origin, dest)  # path = node indices
print(round(total_cost))  # 586 (seconds); the path goes round the hill
```

The cost unit depends on the cost function: `tobler` gives travel time in
seconds, others energy or a relative cost. Turn node indices back into
(row, col) with `node_to_rowcol(node, cols)`.

Two conventions hold for all functions. Optional arguments must be named, for example
`neighbours=16`. A cost function can be given as a function or by its name, so
`cost_fn="tobler"` works too; `COST_FUNCTIONS` lists the names.

With the same cost function, Itinera gives the same costs and paths as the R packages
`leastcostpath` and `movecost`. The test suite
[checks this](https://github.com/leiverkus/itinera/blob/main/tests/reference/README.md).

## What's included

- **Cost functions** (eleven): `tobler`, `tobler_offpath`, `herzog`, `naismith`,
  `llobera_sluckin`, `irmischer_clarke`, `minetti`, `pandolf`, `wheeled`,
  `pack_animal`, `herzog_vehicle` (Herzog 2014, symmetric) — each
  `(slope, distance, **params) -> cost`. `pandolf` reads
  `mass` (at least 25 kg) / `load` / `terrain`; `wheeled` / `pack_animal` are **experimental
  heuristics** — anisotropic critical-slope presets with illustrative default
  thresholds, not calibrated published functions. Plus your own:
  `parse_cost_formula` (formula in `s` and `d`, never run as code) and
  `make_slope_table_cost` (empirical slope-cost table).
- **Conductance**: `build_conductance` (slope, optional barrier/multiplier,
  `cost_params`), `build_conductance_friction` (friction raster, optional DEM).
  `cost_params={"max_slope": 0.2}` makes moves steeper than 20 % impassable with
  every cost function.
- **Paths**: `accumulated_cost`, `least_cost_path`, `corridor` / `corridor_band`,
  `fete`.
- **Accessibility**: `accessibility` — cost-distance surface + catchment mask +
  isochrone bands from source(s).
- **Randomized shortest paths**: `rsp_passages` — a θ-tunable movement-density
  surface between the least-cost path (θ→∞) and a random walk (θ→0), as total or
  net passages, plus the RSP free-energy distance.
- **Circuit theory**: `current_density` (graph-Laplacian current + pinch points)
  and `restoration_score` (McRae 2012 barrier / restoration improvement map).
- **Multi-criteria**: `composite_friction` — a generic heuristic combiner (not a
  Litvine 2024 reproduction) merging several penalty rasters into one friction
  multiplier (NoData masks). `method="sum"` / `"product"` (per-layer invert)
  normalise each layer by min-max, which makes them extent-dependent;
  `method="additive"` adds up raw penalties, `1 + Σ wᵢ·rᵢ` (0 = no extra cost; set
  `neutral=1` for rasters that start at 1, always the case up to 0.18.0), and so keeps
  calibrated values (Manière et al. 2021).
- **Stochastic**: `stochastic_lcp` (DEM-error + edge-drop + cost-model
  randomisation via `cost_fns` / `cost_weights` / `param_jitter`, with an
  early-stop convergence criterion via `tol` / `convergence` /
  `return_diagnostics`), `add_dem_error`, `simulate_error_field`
  (variogram-based DEM error field), `add_global_stochasticity`.
- **Validation**: `pdi` (Jan et al. 2000: area / straight-line O–D distance,
  endpoints snapped to the reference O/D), `buffer_overlap` (Goodchild & Hunter
  buffer method), `mean_pairwise_overlap` (route-stability across a set of paths),
  `leg_metrics`, `normalized_deviation_area`, `max_deviation`, `direction_check` (A→B vs B→A).
- **Calibration**: `calibrate` — grid search of cost parameters against known
  route legs (`evaluate_legs`, `expand_grid`, and `parse_grid_spec` for a grid
  written as text); with `variants=` (e.g. from `stochastic_variants`) it
  repeats the search over several DEMs and reports how far the ranking depends
  on the elevation model. `legs_over_variants` scores one fixed model
  on each of them. `separability` (bootstrap over the legs, part of every
  `calibrate` result) and `open_hypotheses` report which candidates the legs cannot
  tell from the best one.
- **Snapping**: `passable_nodes`, `snap_to_passable` — move points that fall on
  impassable cells to the nearest passable one.
- **Plausibility checks**: `check_cellsize` (e.g. a cell size in degrees) and
  `check_elevation_range` (e.g. wrong vertical units) return a warning text, or
  an empty string if all is well.
- **Grid helpers**: `xy_to_rowcol`, `check_/assert_regular_geotransform`,
  `check_/assert_grids_aligned`.
- **Utilities**: `estimate_conductance_bytes`, `format_bytes`,
  `block_reduce_mean`.

## Scope: bring your own raster I/O

This is a numerics library — it works on **numpy arrays + a GDAL-style
geotransform tuple**. It does **not** depend on GDAL and does **not** read or
write raster files. Load your DEM with whatever you already use
(`rasterio`, `osgeo.gdal`, `xarray`/`rioxarray`, …) and pass the array in.

Use a **projected CRS in metres** so slope and distance are metric.

## Relation to the QGIS plugin

The same code ships inside the
[Itinera QGIS plugin](https://github.com/leiverkus/itinera) (where it is the
plugin's private `core` package, plus QGIS/GDAL wrappers). The PyPI package and
the QGIS plugin share the top-level import name `itinera`; they are meant for
**separate environments**. Don't `pip install itinera` into the Python
interpreter that runs QGIS — the plugin already bundles this code, and the two
would shadow each other on `sys.path`.

## Licence

MIT — see [LICENSE](https://github.com/leiverkus/itinera/blob/main/LICENSE).
The QGIS plugin wrapper is licensed separately under GPL-3.0-only.

References for the methods (Tobler, Naismith, Herzog, Llobera & Sluckin,
Irmischer & Clarke, Minetti, Pandolf/Santee, White & Barber, Lewis, Jan et al.
for PDI, Goodchild & Hunter for buffer overlap, Manière et al. for calibration
and additive penalties, Panzacchi/Saerens & van Etten for RSP, McRae for circuit
theory) are in
[`docs/REFERENCES.md`](https://github.com/leiverkus/itinera/blob/main/docs/REFERENCES.md).
