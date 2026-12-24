# Itinera – Least-Cost Pathways

[![tests](https://github.com/leiverkus/itinera/actions/workflows/tests.yml/badge.svg)](https://github.com/leiverkus/itinera/actions/workflows/tests.yml)
[![release](https://img.shields.io/badge/release-v0.21.0-2ea44f)](https://github.com/leiverkus/itinera/releases)
[![QGIS Plugin Repository](https://img.shields.io/badge/QGIS%20Plugin%20Repository-itinera-589632?logo=qgis&logoColor=white)](https://plugins.qgis.org/plugins/itinera/)
[![PyPI](https://img.shields.io/pypi/v/itinera?logo=pypi&logoColor=white&label=PyPI)](https://pypi.org/project/itinera/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20716730.svg)](https://doi.org/10.5281/zenodo.20716730)
[![license: split MIT/GPLv3](https://img.shields.io/badge/license-core%20MIT%20%7C%20plugin%20GPLv3-blue.svg)](LICENSE)
[![QGIS 3.28+ and 4.0](https://img.shields.io/badge/QGIS-3.28%2B%20%C2%B7%204.0-589632?logo=qgis&logoColor=white)](https://qgis.org)
[![Qt5 / Qt6 ready](https://img.shields.io/badge/Qt-5%20%2F%206%20ready-41cd52?logo=qt&logoColor=white)](https://www.qt.io)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-3776AB?logo=python&logoColor=white)](https://www.python.org)
![dependencies: numpy · scipy · GDAL](https://img.shields.io/badge/deps-numpy%20%C2%B7%20scipy%20%C2%B7%20GDAL-orange)

Anisotropic least-cost path, corridor (LCC), From-Everywhere-To-Everywhere
(FETE), stochastic (probabilistic) paths, sensitivity analysis, route
validation (Path Deviation Index, buffer overlap, batch validation against
known routes) and cost-model calibration for QGIS — built for archaeological
movement modelling.

No external pip packages required: the numerics use **numpy** and **scipy**, raster
I/O uses **GDAL**. On Windows and macOS QGIS brings all three along. The QGIS packages
of Debian and Ubuntu do not include scipy (`sudo apt install python3-scipy`).

## What's inside

| Component | Form | Status |
|---|---|---|
| Slope cost surface (accumulated) | Processing | working |
| Friction cost surface (accumulated) | Processing | working |
| Composite friction (multi-criteria) | Processing | working |
| Accessibility / cost catchment | Processing | working |
| Least-cost path | Processing | working |
| Stochastic LCP (probabilistic corridor) | Processing | working |
| Direction check (A→B vs B→A) | Processing | working |
| Least-cost corridor (LCC) | Processing | working |
| FETE | Processing | working |
| Randomized shortest paths (RSP) | Processing | working |
| Circuit current density / pinch points | Processing | working |
| Connectivity barriers / restoration | Processing | working |
| Sensitivity analysis (cost fn × connectivity) | Processing | working |
| PDI validation | Processing | working |
| Buffer-overlap validation | Processing | working |
| Validate against reference routes (batch; optionally over several DEMs) | Processing | working |
| Calibrate cost model against reference routes (optionally over several DEMs) | Processing | working |
| Resample DEM (block mean) | Processing | working |
| DEM error realisation | Processing | working |
| Interactive two-click LCP | Toolbar tool | working (cost fn, neighbourhood, maximum slope selectable) |

## Method

Each cell becomes a graph node; edges connect neighbouring cells (4/8/16).
Edge weight is a **directional** cost function (slope = rise/run signed by
travel direction), so the conductance matrix is **asymmetric** = true
anisotropy. Paths are solved with `scipy.sparse.csgraph.dijkstra`.

- **Corridor**: sum of two accumulated surfaces — one from the origin, one
  from the destination grown on the *reversed* graph (correct for anisotropy).
- **FETE**: LCPs between all `n(n-1)` **directed** ordered pairs (both
  directions, for anisotropy), traversal frequency per cell (White & Barber
  2012). Cost scales ~O(n²) in the number of points.
- **PDI** (Jan et al. 2000): area between modelled and reference polyline /
  straight-line O–D distance = mean lateral deviation in map units (endpoints
  snapped to the reference O/D first, per `leastcostpath`).
- **Buffer-overlap validation** (Goodchild & Hunter 1997): for each tolerance
  distance, the share (%) of the modelled path within that distance of the
  reference — a multi-distance similarity table beside the PDI.
- **Sensitivity analysis**: sweeps the selected cost functions × connectivities
  for one O/D pair → an agreement raster (per-cell path frequency), a
  per-configuration summary table, optional individual paths, and a
  route-stability scalar (mean pairwise buffer-overlap).
- **Friction**: a cost-per-metre raster (vegetation, wadis, geology) drives the
  surface directly (isotropic), or — with an optional DEM — acts as a
  dimensionless multiplier on the anisotropic slope cost (combined mode).
- **Composite friction (multi-criteria)** — a **generic Itinera heuristic**
  combiner (in the spirit of Herzog 2022; Litvine 2024, not a reproduction of
  their domain-calibrated models): merges several penalty rasters (hydrology,
  wetness, land cover, viewshed masks) into one friction multiplier — each
  min-max normalised, optionally inverted, weighted, and combined by a weighted
  sum or product; NoData → impassable. Note min-max normalisation makes the
  result **extent-dependent**. A third method, **additive penalties**
  (`1 + Σ wᵢ·rᵢ`), adds the raw values (0 = no extra cost, or another value you
  give, e.g. 1) without normalising, so calibrated values keep their meaning and the result does not
  depend on the extent (Manière et al. 2021). Feed the result into the slope
  tools as the barrier/multiplier raster.
- **Accessibility / cost catchment** (Verhagen 2019): cost-distance from source
  point(s) — a movement-potential surface — plus an optional catchment mask
  (reachable within a cost budget) and isochrone bands.
- **Barrier / multiplier**: an optional raster on every slope-based algorithm
  (cost surface, LCP, stochastic LCP, LCC, FETE, RSP, circuit theory,
  accessibility, sensitivity, direction check, validation, calibration) scales
  edge cost by the mean of its two cells (>1 discourages, <1 prefers known roads); NoData/≤0 cells are
  impassable (cliffs, deep wadis).
- **Maximum slope**: an optional limit for every cost function; steeper moves,
  uphill or downhill, are impassable. It applies to the slope along the move, so
  a hillside can still be crossed along the contour.
- **Direction check**: computes the least-cost path A→B and the path back
  B→A and reports how far they diverge (cost ratio, shared cells, buffer
  overlap, maximum separation, PDI). With anisotropic cost functions — above
  all the Wheeled / Pack animal presets — the two can take different courses,
  so a single-direction path can mislead for routes used both ways.
- **Stochastic LCP** (Lewis 2021): N Monte-Carlo realisations adding a
  spatially-correlated DEM error (RMSE-scaled) and/or randomly dropping edges,
  accumulating how often each cell lies on the least-cost path → a
  probabilistic corridor in [0, 1]. The error field is a **variogram** Gaussian
  random field (exponential/spherical/gaussian + nugget, FFT spectral
  simulation) — an Itinera construction *in the spirit of* the correlated
  DEM-error literature (Hunter & Goodchild 1997 use an autoregressive model;
  Lewis 2021 uses filtered noise + sink-fill), not a reproduction of either —
  with a fast Gaussian-filter option; a standalone *DEM error realisation* tool
  outputs a single perturbed DEM. The
  corridor also propagates **cost-model** uncertainty (Herzog 2022): each
  realisation can sample a cost function from a weighted set and jitter its
  parameters. An optional **convergence criterion** (stabilisation or precision)
  stops the Monte-Carlo loop early once the corridor has settled, reporting the
  live metric. Set a seed for reproducibility. Optionally every realisation's
  path is written out, for per-realisation statistics.
- **Randomized shortest paths (RSP)** (Panzacchi 2015; van Etten 2017): a single
  parameter θ tunes between the least-cost path (θ→∞) and a random walk (θ→0),
  with exploratory movement in between; total or net passages.
  Output is a movement-density surface plus the RSP free-energy distance, solved
  in pure `scipy.sparse` over the existing conductance matrix.
- **Circuit theory** (McRae 2008, 2012): movement as electrical current flow —
  solve the graph Laplacian (`Lv = i`) for **current density** (where movement
  concentrates), **pinch points** (high current within the least-cost corridor),
  and **barriers / restoration** (McRae 2012 moving-window improvement score).
  Circuit theory is undirected, so the conductance is symmetrised — for the
  anisotropic current use RSP at small θ.
- **Validate against reference routes (batch)**: for every leg of a reference
  layer (e.g. stages of an itinerary, known road sections) the least-cost path
  between its ends is compared with the leg — PDI, **normalized deviation
  area** (area / reference length; Manière et al. 2021), buffer overlap and
  length difference, maximum deviation — with median and quartiles per set (e.g. training /
  validation).
- **Calibrate cost model** (after Manière et al. 2021): a grid search over
  cost-function parameters, the weights of additive penalty rasters, or the
  cost function itself. Candidates are ranked on the training legs; the
  validation legs are scored but not used for ranking, since the best of many
  training fits is optimistic. The log warns if the legs cannot tell the candidates
  apart, e.g. time- from energy-based functions (Lewis 2024).
- **Over several DEMs**: with few legs, a fit or a ranking can hinge on details
  of the DEM. Validation and calibration can repeat the run over stochastic
  DEM realisations or alternative DEMs and report the spread of the fit and
  the share of DEMs in which each candidate comes first.

Cost functions included (eleven, plus a user formula and a slope-cost
table): Tobler (on/off-path), Herzog, Naismith, Llobera & Sluckin, **Irmischer & Clarke** (GPS-calibrated speed), **Minetti**
(cost of transport), **Pandolf** (load-aware metabolic rate with the
Santee downhill correction), and the movement-mode presets **Wheeled**
(cart) and **Pack animal** — **experimental Itinera heuristics** (anisotropic
critical-slope functions with illustrative default thresholds; the critical-slope
*concept* is from Herzog 2013 / Verhagen 2019, but Herzog's vehicle function is
symmetric and no validated pack-animal function exists — set the thresholds to
your own evidence) — and **Herzog vehicle**, Herzog's (2014) symmetric
critical-slope function `1 + (|s|/š)²` (š = 8 % default, 8–15 % range), the
one deliberately direction-independent function. **Custom formula** takes
your own cost in `s` (slope) and `d` (metres), e.g.
`(1 + (abs(s)/0.08)**2) * d`, parsed safely against a whitelist (never run
as Python code); **Slope-cost table** takes an empirical `slope, cost` CSV,
e.g. the camel-caravan table of Manière et al. 2021 shipped in
`docs/examples/`. Pandolf reads optional
body-mass / load / terrain parameters, threaded from the GUI via `cost_params`
on every conductance-building algorithm. Add your own in `core/cost_functions.py`
(signature `(slope, distance, **_) -> cost`) and register it in the
`COST_FUNCTIONS` dict + labels list.

## Documentation

- **[User manual](docs/MANUAL.md)** — concepts, per-algorithm guide with
  parameters, a worked example, performance/memory notes and troubleshooting.
- **[References](docs/REFERENCES.md)** / **[references.bib](docs/references.bib)**
  — the literature behind each cost function and method.
- **Python library** — the GUI-free numerics are also on PyPI
  (`pip install itinera`); see [`README-pypi.md`](README-pypi.md).

## Install

**From the QGIS Plugin Repository (recommended):** the plugin is published at
[plugins.qgis.org/plugins/itinera](https://plugins.qgis.org/plugins/itinera/).
In QGIS → Plugins → Manage and Install Plugins, search for *Itinera* and click
Install. (It is currently flagged experimental, so tick *Settings → Show also
experimental plugins* if it doesn't appear.)

**From a ZIP (alternative):**

1. Download `itinera-<version>.zip` from the
   [Releases](https://github.com/leiverkus/itinera/releases) page — or build it
   yourself with `make zip` (wraps `scripts/package-plugin.sh`, which packages
   only the committed runtime files, dev/CI files stripped).
2. QGIS → Plugins → Manage and Install Plugins → Install from ZIP.
3. Enable **Itinera – Least-Cost Pathways**.
4. Algorithms appear in the Processing Toolbox under *Itinera – Least-Cost
   Pathways*. The interactive tool and its settings appear as two buttons on the
   **Plugins toolbar** (View → Toolbars → Plugins Toolbar if it's hidden) and
   also under *Plugins → Itinera*.

Requires QGIS ≥ 3.28 and runs on **QGIS 4.0 (Qt6)** as well — Qt access goes
through the `qgis.PyQt` compatibility layer. Use a **projected CRS** in metres
(e.g. EPSG:32637 / EPSG:28191) for DEM and points so slope and distance are
metric.

## Tests

The GUI-free `core/` numerics have a pytest suite that runs outside QGIS (no
qgis/GDAL needed):

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements-dev.txt
pytest
```

It gates on the project invariants — the conductance matrix stays asymmetric,
edge/path costs are finite and positive, friction-only surfaces are symmetric,
and the corridor's transpose contract holds. It also compares Itinera with the R
packages `leastcostpath` and `movecost`: with the same cost function, all three give
the same costs and the same paths ([details and known
differences](https://github.com/leiverkus/itinera/blob/main/tests/reference/README.md)).

A second suite, `tests_qgis/`, runs every tool, the map tool and its settings dialog
inside QGIS 3.28, the long-term release and the current release. It needs Docker:

```bash
scripts/test-qgis.sh ltr
```

CI runs both suites (`.github/workflows/tests.yml`). See
[CONTRIBUTING](https://github.com/leiverkus/itinera/blob/main/CONTRIBUTING.md) for how
to report a bug or change the code.

## Notes & limits (v0.21.0)

- The interactive map tool's cost function, neighbourhood and maximum slope are set via the
  "Interactive LCP settings…" button on the Plugins toolbar (or *Plugins →
  Itinera*); defaults are Tobler, 8-neighbour, no slope limit.
- The full conductance matrix is held in memory (~`cells × neighbours` edges).
  The graph algorithms warn above ~4M cells; for very large DEMs, clip or run
  *Resample DEM (block mean)* first (cuts cells by `factor²`). A true tiled
  builder with cross-tile path stitching is out of scope for now.
- 16-neighbour reduces grid metric distortion but quadruples edge count. Long
  edges do not cross impassable cells, but ignore raised costs in the cells they
  pass; diagonal steps still slip between two blocked cells touching at a corner.
- PDI and normalized deviation area from versions up to v0.16.1 are too low where
  the path crosses its reference; do not compare them with newer values.
- FETE runs one search per point; with many points on a large DEM, start small.
- DEMs must be in a projected CRS in metres: a geographic CRS stops with an
  error, and degree-like cell sizes or implausible elevations are flagged.
- With anisotropic cost functions the path A→B can differ from B→A; use
  *Direction check* for routes used both ways.
- With few reference legs, a fit or a ranking of cost models can depend on
  details of the DEM; repeat validation and calibration over several DEMs.

## Roadmap

The original methods roadmap (Tiers 1–3) is complete. One methodological item
remains a **recognised open gap**:

- **Switchback / turn costs.** Generating realistic hairpin curves above the
  critical slope requires a *turn-aware* graph (a node per *cell + incoming
  direction*, with a penalty on direction change) rather than the cell-to-cell
  conductance Itinera currently builds — an architectural extension, not just
  another cost function (Llobera & Sluckin 2007; Herzog 2014).

Further possible directions — built **as needed and in response to user
feedback**, not committed milestones:

- a true tiled conductance builder with cross-tile path stitching (for DEMs too
  large to hold in memory);
- a FETE-style *stochastic* network (probabilistic all-pairs corridors);
- additional cost functions.

Have a use case that needs one of these, or something else? Please open an
[issue](https://github.com/leiverkus/itinera/issues) — priorities follow demand.

## Versioning, changelog & licence

Versions follow [Semantic Versioning](https://semver.org); `metadata.txt`
`version=` is the single source of truth. Release notes live in
[`CHANGELOG.md`](CHANGELOG.md).

Itinera uses a **split licence** — see [`LICENSE`](LICENSE):

- `itinera-core` / the reusable GUI-free numerics in `core/`: **MIT License**.
- `itinera-plugin` / the QGIS plugin packaging and integration code:
  **GNU GPL v3.0 (GPL-3.0-only)**, full text in [`COPYING`](COPYING).
