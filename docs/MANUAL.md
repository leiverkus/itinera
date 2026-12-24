# Itinera – User Manual

Itinera models **anisotropic movement** across a landscape for archaeological
route reconstruction: least-cost paths (LCP), corridors (LCC),
From-Everywhere-To-Everywhere (FETE), probabilistic (stochastic) paths,
randomized shortest paths (RSP), circuit-theory connectivity (current density,
pinch points, barriers), multi-criteria composite friction, sensitivity
analysis, route validation (Path Deviation Index, buffer overlap, batch
validation against known routes) and cost-model calibration, optionally
repeated over several DEMs. It is a from-scratch reimplementation of
the core ideas of the R package `leastcostpath` (J. Lewis) with numpy, scipy
and GDAL — **no external pip packages**.

Literature for every method is in [REFERENCES.md](REFERENCES.md) /
[references.bib](references.bib).

## Contents

1. [Installation](#1-installation)
2. [Key concepts](#2-key-concepts)
3. [Data requirements](#3-data-requirements)
4. [Algorithm reference](#4-algorithm-reference)
5. [Interactive map tool](#5-interactive-map-tool)
6. [Worked examples](#6-worked-examples)
7. [Performance & memory](#7-performance--memory)
8. [Troubleshooting](#8-troubleshooting)

---

## 1. Installation

1. **QGIS ≥ 3.28** (incl. **QGIS 4 / Qt6**). Itinera uses only numpy, scipy and
   GDAL. On Windows and macOS QGIS brings all three along. The QGIS packages of
   Debian and Ubuntu do not include scipy: install it with
   `sudo apt install python3-scipy` and restart QGIS.
2. Install the plugin ZIP via *Plugins → Manage and Install Plugins → Install
   from ZIP*, or download from the
   [releases page](https://github.com/leiverkus/itinera/releases).
3. Enable **Itinera – Least-Cost Pathways**. The algorithms appear in the
   Processing Toolbox under *Itinera – Least-Cost Pathways*; the interactive
   tool and its settings appear as two buttons on the **Plugins toolbar**
   (enable it via *View → Toolbars → Plugins Toolbar* if hidden) and under
   *Plugins → Itinera*.
4. This is an experimental plugin — tick *"Show also experimental plugins"* in
   the Plugin Manager settings if you don't see it.

## 2. Key concepts

- **Anisotropy.** Cost depends on the *direction* of travel: walking uphill is
  slower than the same slope downhill. Itinera builds a graph (one node per DEM
  cell) whose edge weights are a directional cost function of the signed slope,
  so the cost matrix is **asymmetric** — `cost(A→B) ≠ cost(B→A)`. This is the
  central difference from isotropic raster cost-distance tools.

  A consequence: **results depend on the direction of travel.** The least-cost
  path from A to B can take a different course than the path from B to A, and
  likewise for corridors and stochastic runs. This is strongest with the
  *Wheeled* and *Pack animal* presets, whose uphill and downhill thresholds
  differ (8 % / 15 % for the cart). For routes used in both directions (most
  roads), compute both directions — with the *Direction check* algorithm, or
  by swapping origin and destination — and report the difference rather than
  a single path.

- **Cost functions.** Each maps `(slope, distance) → cost` (thirteen available,
  the last two user-defined):
  | Key | Reference | Cost type | Direction |
  |---|---|---|---|
  | Tobler / Tobler off-path | Tobler 1993 | travel time | uphill costlier; max speed on gentle downhill |
  | Naismith | Naismith 1892 | travel time | ascent penalty only |
  | Herzog | Herzog 2013 | metabolic | uphill costlier |
  | Llobera & Sluckin | Llobera & Sluckin 2007 (Eq. 16) | metabolic energy | uphill costlier; minimum on gentle downhill (~−0.175) |
  | Irmischer & Clarke | Irmischer & Clarke 2018 | travel time | GPS-calibrated; uphill costlier |
  | Minetti | Minetti et al. 2002 | metabolic energy | uphill costlier; minimum on gentle downhill |
  | Pandolf | Pandolf 1977 + Santee 2003 | metabolic energy | load-aware; uphill costlier; minimum on a descent of about −10 % |
  | Wheeled (cart) | *experimental heuristic* (concept: Herzog 2013; Verhagen 2019) | critical slope | uphill costlier; 8 % up / 15 % down (illustrative defaults) — **direction-dependent** |
  | Pack animal | *experimental heuristic* (no validated function exists) | critical slope | uphill costlier; ~25 % critical up (illustrative default) |
  | Herzog vehicle | Herzog 2014 (sect. 5.1.4) | critical slope | **symmetric** by design: `1 + (abs(s)/š)²`, š = 8 % default (range 8–15 %) |
  | Custom formula | your own | any | depends on the formula (see below) |
  | Slope-cost table | your own (e.g. Manière et al. 2021) | any | depends on the table; non-negative slopes only = symmetric |

  **Wheeled** and **Pack animal** are anisotropic *critical-slope* presets:
  cost rises quadratically with grade (uphill limit tighter than downhill), so a
  cart avoids steep ground far more strongly than a pack animal or a pedestrian.
  The thresholds are illustrative, not calibrated. Herzog (2014) gives the
  vehicle function as **symmetric**, `1 + (s/š)²` with š = 8–15 %; no evidence
  was found for a milder downhill threshold. In the Python API you get that form
  with `critical_down = critical_up`, or directly with the **Herzog vehicle**
  function, which is symmetric by design (the only registered function that
  is): cost(A→B) = cost(B→A), so the path does not depend on the direction of
  travel. Its critical slope š is decisive — in a Via Egnatia model š = 8 %
  kept 62 % of the path within 1 km of the reference route, š = 15 % only
  40 % — so test the range 8–15 % rather than trusting one value.

  **Custom formula** lets you enter your own cost function in the advanced
  field *Custom cost formula*, in `s` (signed slope, rise/run: 0.08 = 8 %
  uphill, −0.08 downhill) and `d` (edge length in metres). Examples:
  - `(1 + (abs(s)/0.08)**2) * d` — Herzog's symmetric vehicle function;
  - `where(s > 0, 1 + (s/0.06)**2, 1 + (s/0.12)**2) * d` — an asymmetric
    critical-slope variant with your own thresholds;
  - `where(abs(s) < 0.2, 1 + 10*s**2, -1) * d` — impassable from 20 % upwards;
    for the same limit with any cost function, see *Maximum slope* below.

  Allowed: numbers, `s`, `d`, `pi`, `e`, `+ - * / **`, single comparisons
  (`< <= > >=`, for `where`), and the functions `abs sqrt exp log log10 sin
  cos tan arctan degrees radians minimum maximum where`. Nothing else — no
  other names, attributes, imports or strings. The formula is **never run as
  Python code**: Itinera parses it into a syntax tree, checks every element
  against this list and evaluates the tree itself, so a formula inside a
  shared model or batch file cannot execute anything.

  Where the formula gives a non-positive or non-finite result (such as the `-1`
  above), the slope is impassable. Itinera checks the formula on slopes
  −50 %…+50 % and rejects what is most likely a mistake: no cost on level
  ground; passable slopes beyond impassable ones; a cost that falls to zero
  towards the limit, as `(1 + 10*s) * d` does at −10 %, because such slopes
  would be almost free; and a cost that falls as `d` grows. The limits uphill
  and downhill may differ. Whether the result is direction-dependent
  depends on your formula (`abs(s)` only = symmetric). The formula is recorded
  with the other inputs in the Processing history. It is not offered in the
  interactive map tool. Python API: `itinera.parse_cost_formula(text)` returns
  a cost function (in Python you can also pass any callable).

  **Slope-cost table** takes an empirical cost curve as a CSV file (advanced
  fields *Slope-cost table file* and *Slope unit of the table*: degrees or
  percent). One `slope, cost` pair per line — cost per metre, slope signed
  (positive = uphill); comma, semicolon, tab or space as separator, decimal
  **point** only; a header line and `#` comments are ignored. Between rows the
  cost is interpolated linearly; **outside the table's slope range the slope is
  impassable**, so a table ending at ±25° is a hard limit. A table listing only
  slopes ≥ 0 is read as symmetric (same cost up and down); otherwise give
  negative slopes too. The table must include slope 0. Use it for calibrated
  models that exist only as tables, such as the camel-caravan slope costs of
  Manière, Crépy & Redon (2021, Appendix A), shipped as
  `docs/examples/slope_table_maniere2021_camel.csv` — note the authors' caveat
  that these values are relative weights for the arid Eastern Desert and do not
  transfer to other regions. The file is read as numbers only, never run as
  code. Not offered in the interactive map tool. Python API:
  `itinera.make_slope_table_cost(text, unit)`.

  **Pandolf** additionally takes a body mass, carried load and terrain factor.
  These appear as *advanced* parameters on every algorithm that builds a cost
  surface (collapsed unless Pandolf is selected); other cost functions ignore
  them. The body mass must be at least 25 kg: for lighter bodies the downhill
  correction makes descents almost free, so the run stops with an error. The same
  happens if other values lead to a rate below half of that for standing still.

  **Critical slopes** for *Wheeled* and *Pack animal* are advanced parameters
  too: *Critical uphill slope [%]* and *Critical downhill slope [%]*. The
  default 0 keeps each preset (Wheeled 8 / 15 %, Pack animal 25 / 30 %); any
  value > 0 replaces it. Both presets read the same two fields. Setting both
  to the same value (e.g. 8 / 8) gives Herzog's symmetric vehicle form, which
  removes the direction dependence. The fields can be set per row in batch
  mode, e.g. for a sensitivity series 6/12, 8/15, 10/20, 12/25 %. The *Herzog
  vehicle* function has its own field, *Critical slope š [%]* (0 = 8 %).

  **Maximum slope** is an advanced parameter that works with **every** cost
  function: *Maximum slope [%]* makes all moves steeper than this value
  impassable, uphill and downhill (a move of exactly this slope is allowed). The
  default 0 sets no limit. It differs from a critical slope, which only makes
  steep ground more expensive.
  - The limit applies to the slope **along the move**, not to the slope of the
    terrain. A steep hillside can still be crossed along the contour. To close
    steep terrain altogether, use a barrier raster made from a slope raster.
  - With 16 neighbours, both halves of a long move are checked, so a path cannot
    step over a narrow ditch or bank that is too steep.
  - The slope between two cells depends on the cell size: a coarse DEM smooths
    short steep steps, a fine or noisy one exaggerates them. Test several values.
    A low limit can leave points without any path.
  - Fewer neighbours need a higher limit, because a path has fewer directions in
    which to climb at an angle. In one synthetic test terrain, two points were
    connected from a limit of 17.5 % with 4 neighbours, 9.1 % with 8 and 6.2 %
    with 16. In *Sensitivity analysis*, which compares neighbourhoods, a limit can
    therefore leave only some of them without a path; the log names these.
  - In *Friction cost surface* the limit needs the optional DEM.
  - Python API: `cost_params={"max_slope": 0.2}` (rise/run, 0.2 = 20 %) in
    `build_conductance`, `build_conductance_friction`, `stochastic_lcp` and
    `calibrate` (there as `base_params`).

- **Neighbourhood.** Each cell connects to its 4, 8 or 16 neighbours. More
  neighbours reduce the "grid metric distortion" of paths (fewer forced 45°
  steps) but multiply edge count and memory; 8 is the usual default, 16 for
  smoother paths on important runs.

- **Accumulated cost surface.** The minimum cost to reach every cell from one or
  more sources (Dijkstra). Used directly (Slope/Friction cost surface) and as
  the building block of corridors and FETE.

## 3. Data requirements

- **Projected CRS in metres** (e.g. EPSG:32637 UTM 37N, EPSG:28191 Palestine
  1923). Slope (`Δz / horizontal distance`) and Tobler speed are only meaningful
  in metric units. Geographic (degree) CRSs are **not** supported: the
  algorithms and the map tool stop with an error if the DEM (or friction
  raster) is in a geographic CRS such as EPSG:4326, and warn if a projected CRS
  is not in metres. Reproject first (*Raster ▸ Projections ▸ Warp*, e.g. to the
  local UTM zone).
- **Cell size is read as metres.** A cell size below 1 m triggers a warning;
  below 0.01 it almost certainly is in degrees (1″ ≈ 0.000278). This also
  catches a metric CRS that was only *assigned* to a degree grid without
  reprojecting. Sub-metre survey DEMs are fine — ignore the warning then. In
  the Python API, `build_conductance` emits a `UserWarning` for such cell
  sizes; `itinera.check_cellsize(cellsize)` runs the same check directly.
- **DEM**: single-band elevation raster, north-up, unrotated, **square pixels**.
  Rotated or non-square rasters are rejected with a clear error.
- **NoData** becomes unreachable: edges touching a NoData cell are dropped (the
  cell has infinite cost, never zero).
- **Elevations are read as metres, raw.** Itinera warns when elevations lie
  outside the terrestrial range (−500 to 9000 m; e.g. a DEM in centimetres) and
  when the raster carries a *scale factor / offset* in its metadata — Itinera
  does **not** apply it. Know your product: GEDTM30 v1.2, for example, stores
  Float32 metres yet carries a scale factor of 0.1; applying it during data
  preparation makes every height ten times too small, and that error stays
  within the plausible range, so no check can catch it once the factor has
  been baked into a new file. Python API: `itinera.check_elevation_range(dem)`.
- **Point/line layers** may be in a different CRS than the DEM — Itinera
  reprojects them into the DEM CRS automatically. Optional rasters
  (barrier/friction) must share the DEM's CRS *and* grid (extent, resolution,
  origin); misaligned rasters are rejected rather than silently mis-overlaid.

## 4. Algorithm reference

All Processing algorithms live under *Itinera – Least-Cost Pathways* and can be
run from the Toolbox, the graphical modeller, the Python console, or
`qgis_process`.

### Slope cost surface (accumulated)
- **Purpose**: accumulated least-cost surface from source point(s) over slope.
- **Inputs**: DEM; source point(s); cost function; neighbourhood; optional
  barrier/multiplier raster.
- **Output**: cost raster (cost to reach each cell from the nearest source).
- **Use for**: catchments, accessibility, "how far in N hours" bands (threshold
  the output).

### Friction cost surface (accumulated)
- **Purpose**: cost surface from an arbitrary **friction** raster
  (vegetation, wadis, geology, land cover) instead of, or combined with, slope.
- **Inputs**: friction raster (cost per metre); **optional** DEM (enables the
  anisotropic combined mode); cost function (used only with a DEM); source
  point(s); neighbourhood.
- **Modes**:
  - *Isotropic* (no DEM): `edge cost = mean(friction_A, friction_B) × distance`.
  - *Combined* (with DEM): `edge cost = mean(friction) × cost_fn(slope, distance)`
    — friction acts as a dimensionless multiplier (>1 harder, <1 preferred).
- **NoData / ≤0 friction** = impassable.

### Composite friction (multi-criteria)
- **Purpose**: build one friction/multiplier raster from **several** penalty
  rasters — hydrology, wetness, land cover, intervisibility masks. A **generic
  Itinera heuristic** combiner, in the spirit of Herzog 2022 / Litvine et al.
  2024 (not a reproduction of their domain-calibrated models). Closes the
  "slope-only cost" gap without touching the anisotropy machinery.
- **Caveat**: for *weighted sum* and *product*, min-max normalisation is taken
  over each layer's own cells, so the composite is **extent-dependent** —
  pre-normalise the inputs to fixed, meaningful ranges, or use *additive
  penalties* (below), if you need results stable across study-area extents.
- **Inputs**: the penalty rasters (the first sets the reference grid; the rest
  are aligned to it); per-layer **weights** (comma-separated, blank = equal);
  per-layer **invert** flags (`0/1`; high input → low cost); **method**
  (weighted sum, product/geometric, or additive penalties); output friction
  **range** (default 1–10; not used by additive penalties); **value meaning no
  extra cost** (default 0; additive penalties only).
- **How it combines**: each layer is min-max normalised to 0–1, optionally
  inverted and weighted, then a weighted **arithmetic** mean (sum) or **geometric**
  mean (product) maps to the friction range. **1 = neutral, > 1 discourages,
  < 1 prefers**. **NoData in any layer → impassable** (hard-constraint masks).
- **Additive penalties on raw values** keeps your values as they are: **0 means
  no extra cost**, and each layer adds its weighted value:
  `friction = 1 + Σ wᵢ·rᵢ`. Calibrated values keep their
  meaning and the result does **not** depend on the extent; invert flags and
  the output range do not apply. A value below 0 lowers the cost
  (preferred); cells that come out ≤ 0 become impassable (the log counts
  them).
- **Manière, Crépy & Redon (2021)** calibrated rasters that start at 1 for camel
  caravans (terrain 1 = sandy-gravel, 3 = rough; navigation 1 = easy wadi, 2 =
  outside wadis), combined as `navigation + terrain − 1`. To reproduce their model,
  combine the two rasters as additive penalties with **1** as the value meaning no
  extra cost and weights of 1, and use the result as the multiplier raster together
  with the *Slope-cost table* cost function and `docs/examples/slope_table_maniere2021_camel.csv`.
- **Which value means "no extra cost"?** Costs need a true zero: adding the same
  amount everywhere changes the best route (Goodchild 2020). Additive penalties take
  0 as that value unless you enter another one; the rule is then
  `1 + Σ wᵢ·(rᵢ − value)`. Example: normal ground is 1 and scree is 3 in your raster,
  with a weight of 1. Read with the default, normal ground costs 2 and scree 4, twice
  as much. With **1** as the value meaning no extra cost, normal ground costs 1 and
  scree 3, three times as much. The log warns about layers that have no cell with the
  value given, and about values below it. Values below it are allowed if you mean ground
  that is easier than normal. *Up to version 0.18.0 the value was always 1: enter 1 to
  repeat older runs. Models, batch files and scripts made before 0.19.0 do not contain
  the value; the log warns when they run. Opening such a step in the model designer
  fills in 0, so change it there to 1.*
  *Weighted sum* and *product* have no such field: they take the **lowest value in
  the raster** (the highest, if inverted) as the cheapest ground, which is neutral with the
  default output range. In an area that is swamp throughout, swamp is neutral. The log names these values.
- **Output → chain it**: feed the result into any algorithm with a **barrier /
  multiplier** raster (*Least-cost path*, *Corridor*, *FETE*, *Validate against
  reference routes*, *Calibrate cost model*, …), or into the *Friction cost
  surface* as the **friction** raster.

### Accessibility / cost catchment
- **Purpose**: a movement-potential surface (Verhagen et al. 2019) — how costly
  each cell is to reach from the source(s), plus the catchment and isochrones
  archaeologists usually want.
- **Inputs**: DEM; source point(s); cost function; neighbourhood; optional
  barrier; a **catchment cost budget** (0 = none); an **isochrone band interval**
  (0 = none).
- **Outputs**: the **cost-distance** surface; optionally a **catchment** mask
  (1 where reachable within the budget) and **isochrone bands** (cost rings).
  Budget/interval are in the cost function's units (e.g. seconds for Tobler) — use
  a projected CRS in metres. Pair with the *Wheeled* / *Pack animal* cost
  functions for vehicle/animal catchments.

### Least-cost path
- **Purpose**: the cheapest route from one origin to one or more destinations.
- **Inputs**: DEM; origin point; destination point(s); cost function;
  neighbourhood; optional barrier/multiplier raster.
- **Output**: line layer, one feature per destination, with accumulated `cost`
  and the distance each end point was moved (`origin_shift_m`,
  `dest_shift_m`; 0 if not moved).
- **Points in impassable cells**: a station on a NoData pixel or a barrier
  cell (multiplier ≤ 0, e.g. a masked lake or river band) has no edges, so no
  path can start or end there. The same holds for a cell with only slopes
  steeper than the *maximum slope* around it. The log names such a point and its
  cell.
  Tick **Move points in impassable cells to the nearest passable cell** to
  snap it to the nearest cell that has edges in both directions; the move is
  logged and stored per path. *Maximum move distance [m]* (advanced, 0 =
  unlimited) keeps a badly placed point from being moved far. The nearest
  passable cell may still be cut off from the network (an island); the path
  search then reports no path as before. Python API:
  `itinera.passable_nodes(matrix)` and `itinera.snap_to_passable(...)`.
- **Direction**: the path is computed from origin to destination. With
  anisotropic cost functions the reverse run can follow a different course —
  swap the two point layers to compare (see *Anisotropy* in §2).

### Stochastic least-cost path (probabilistic corridor)
- **Purpose**: propagate **uncertainty** into the result (Lewis 2021). Runs N
  Monte-Carlo realisations and records how often each cell lies on the LCP.
- **Inputs**: DEM; origin; destination(s); **cost function(s) to sample** (one or
  several) + optional **weights** + **parameter jitter**; neighbourhood; optional
  barrier raster; **Iterations** (N); **DEM vertical RMSE** (m); **autocorrelation
  range** (m); **DEM error model** + **nugget**; **edge-drop fraction** (0–1);
  **seed**.
- **Output**: probability raster in **[0, 1]** (a probabilistic corridor).
  Optionally, **Individual paths per realisation**: a line layer with one
  feature per realisation and destination (`iteration`, `dest_id` = position
  among the destinations inside the DEM, `cost` in the units of the sampled
  function, `cost_fn`). Use it for per-realisation statistics — e.g. median and
  5–95 % range of a fit to a reference route — which the probability map alone
  cannot give. With many iterations this layer gets large.
- **Points in impassable cells**: as in *Least-cost path* — reported, and
  optionally moved to the nearest passable cell (logged). Passability is taken
  from the unperturbed DEM and barrier raster. With several cost functions a
  point is usable if at least one of them (with a weight above 0) can use it. A
  destination that cannot be used is skipped with a warning, and `dest_id` in the
  path layer keeps the destination's original position. A cost function with a
  slope limit, random edge-dropping, or DEM error together with a maximum slope
  can still isolate a point in single realisations. These
  contribute no path and lower the probabilities; the log says how many searches
  found none (Python API: `n_no_path` in the diagnostics).
- **Several cost functions = a mixture.** *Tobler* is preselected. If you tick
  another function without unticking Tobler, each iteration samples one of the
  two and the corridor mixes both models — a broad, noisy band. That is
  intended for cost-model uncertainty, and the log now warns whenever more
  than one function is selected; untick Tobler if you meant a single model.
- **Cost-model uncertainty** (Herzog 2022 — no universal best model): select
  **several** cost functions and each iteration samples one (uniformly or by the
  given weights); set a **parameter jitter** (±fraction) to perturb the Pandolf
  mass/load/terrain — and the critical slopes, if set — each iteration (the
  maximum slope stays fixed). The
  corridor then integrates *which-function* and *which-parameters* uncertainty
  alongside the DEM error.
- **Notes**: set RMSE > 0 to model DEM error. The **error model** is a variogram
  Gaussian random field — *Exponential* (default), *Spherical* or *Gaussian* —
  with an optional **nugget** (the fraction of error that is spatially
  uncorrelated); a fast *Gaussian filter* approximation is also available. (This
  field is an Itinera construction in the spirit of the correlated-DEM-error
  literature, not a reproduction of Hunter & Goodchild's autoregressive model or
  Lewis's filtered-noise + sink-fill — see *DEM error realisation* below.) Add an
  edge-drop fraction for random local impassability. Set a
  seed for reproducible runs. Cost scales with N. With RMSE = 0 and edge-drop = 0
  the result is just the deterministic path (probability 1 on it).
- **Convergence / stop criterion**: set **Maximum iterations** as a cap and a
  **convergence tolerance** > 0 to stop early once the corridor is good enough
  (after at least the **minimum iterations**). Two criteria: *Stabilisation* —
  the corridor probability map stops changing (max |Δp| < tolerance); *Precision*
  — each cell's route probability is bounded to within ±tolerance at 95 %
  *pointwise* confidence (max per-cell Wilson confidence-interval error on the
  reported fraction — the larger gap to either interval bound — < tolerance,
  which makes a rarely-sampled route unlikely to fake convergence, to the chosen
  confidence level rather than with certainty). The intervals are pointwise per
  cell, not a joint guarantee across all cells. The log reports the metric at
  each checkpoint and how
  many iterations it took to converge. Tolerance 0 runs all iterations.

### Direction check (A→B vs B→A)
- **Purpose**: test whether the result depends on the direction of travel.
  With anisotropic cost functions the cheapest route from A to B need not be
  the reverse of the cheapest route from B to A (see *Anisotropy* in §2). In a
  Via Egnatia model the share of the path near the reference route was 68 %
  east→west but 59 % west→east. Run this before interpreting a single path for
  a route that was used both ways.
- **Inputs**: DEM; point A; point(s) B; cost function (+ its parameters);
  neighbourhood; optional barrier raster; optional moving of points in
  impassable cells (as in *Least-cost path*); **buffer distance** for the
  overlap (default 100 m).
- **Output**: line layer with two features per B — `direction` `A->B` and
  `B->A`, each with its `cost` — carrying the pair's metrics:
  - `cost_ratio` — cost B→A / cost A→B (1 = same cost);
  - `shared_pct` — cells on both paths / cells on either path (%);
  - `overlap_pct` — share of path length within the buffer distance of the
    other path, averaged over both directions (%; Goodchild & Hunter 1997);
  - `max_sep_m` — largest distance between the two paths (m);
  - `pdi` — Path Deviation Index of B→A against A→B.
  A one-line summary per B is written to the log.
- **Reading it**: `shared_pct` is strict — two paths that zig-zag through
  neighbouring cells share few cells yet run side by side; judge the course by
  `overlap_pct` and `max_sep_m` at a buffer that matches your question (e.g.
  the 1 km used against a reference route). With the symmetric *Herzog
  vehicle* function both directions coincide (barring cost ties). Python API:
  `itinera.direction_check(matrix, origin, destination, n_cols, cellsize,
  buffer_distance)`.

### DEM error realisation
- **Purpose**: generate **one** spatially-autocorrelated DEM error realisation
  and add it to the DEM — the building block of the stochastic corridor, exposed
  for inspection and the reproducible benchmark. The generator is an Itinera
  variogram-FFT field in the spirit of (not a reproduction of) Hunter & Goodchild
  1997 (autoregressive) and Lewis 2021 (filtered noise + sink-fill).
- **Inputs**: DEM; **RMSE** (m); **autocorrelation range** (m); **error model**
  (exponential / spherical / gaussian variogram, or the fast Gaussian filter);
  **nugget**; **seed**.
- **Output**: a perturbed DEM (DEM + one error field). Subtract the input DEM to
  view the error field itself.

### Least-cost corridor (LCC)
- **Purpose**: a *band* of near-optimal routes rather than a single brittle line.
- **Inputs**: DEM; origin; destination; cost function; neighbourhood; optional
  barrier raster.
- **Output**: corridor surface = `cost(origin→cell) + cost(cell→destination)`.
  The minimum traces the optimal path; threshold near the minimum to extract a
  corridor of a chosen cost tolerance.
- **Points in impassable cells**: reported, and optionally moved to the
  nearest passable cell (logged), as in *Least-cost path*.

### From-Everywhere-To-Everywhere (FETE)
- **Purpose**: emergent movement network from a set of points (White & Barber
  2012). Computes the LCP between every **ordered** pair — both directions, since
  the surface is anisotropic — and accumulates traversal frequency.
- **Inputs**: DEM; input points; cost function; neighbourhood; optional barrier.
- **Output**: traversal-frequency raster — high values mark terrain-driven
  corridors. Runtime grows with the number of points (one search per point),
  the optional path layer with its square: n points give n(n−1) lines.
- **Points in impassable cells**: skipped with a warning (they never produced
  a path), or optionally moved to the nearest passable cell (logged), as in
  *Least-cost path*. `from_id` / `to_id` in the optional path layer keep each
  point's position among the input points inside the DEM.

### Randomized shortest paths (RSP)
- **Purpose**: span the whole optimal↔random movement axis with one parameter
  (Panzacchi et al. 2015; van Etten 2017). A temperature **θ** tunes between the
  deterministic least-cost path (large θ) and a random walk (small θ);
  intermediate θ is exploratory but cost-biased movement. It fitted wild reindeer
  best; for past human movement there is no such default, so treat θ as a range.
- **Inputs**: DEM; origin point; destination point(s); cost function;
  neighbourhood; **θ**; a **Normalise costs** flag; **net passages** (off by default); optional barrier.
- **Outputs**: a **movement-density surface** (expected passages per cell,
  0–1) from origin to destination(s), and the RSP **free-energy distance** to
  the nearest destination.
- **Total or net passages**: by default every passage counts, so cells where the
  walk goes back and forth score high, above all at small θ. With *net passages*
  opposite steps between two cells cancel. Use them to compare RSP with the
  *circuit current density*, and compare **one origin with one destination**, leaving
  out the two end cells: there, for small θ, net passages tend to the current (up to a
  constant factor) where costs do not depend on direction. With slope-based
  (anisotropic) costs they do not, because the circuit is symmetrised. With several
  destinations the two tools answer different questions: RSP adds up one walk per
  destination, the circuit splits one current between all of them. The distance is
  the same either way.
- **θ guidance**: with *Normalise costs* on (default), costs are divided by
  their mean, so **θ ≈ 1** is a sensible start for any cost function — sweep up
  for path-like, down (e.g. 0.05) for diffuse results. With
  normalisation **off**, θ acts on raw cost units (gdistance-style) and a much
  smaller θ (≈ 1e-3) is typically needed. θ is **scale-dependent** — calibrate
  per study. Long paths and large θ are rescaled internally. If a reachable
  destination still cannot be computed reliably (e.g. cost contrasts beyond
  about 10¹⁵ between neighbouring cells), the tool stops with a numerical error;
  "not reachable" always means that no path exists.
- **Cost**: RSP factorises a sparse linear system (LU), heavier than the
  Dijkstra tools — clip or resample very large DEMs.
- **Points in impassable cells**: as in *Least-cost path* — an origin there
  stops with an error; destinations there are skipped with a warning, or
  optionally moved to the nearest passable cell (logged).

### Circuit current density / pinch points
- **Purpose**: model movement as electrical **current flow** over the resistance
  surface (McRae et al. 2008) — the random-walk end of the spectrum. High-current
  cells are where movement concentrates; the peaks within the least-cost corridor
  are **pinch points** (bottlenecks dispersers must pass through).
- **Inputs**: DEM; source point(s); target point(s); cost function;
  neighbourhood; optional barrier; **pinch-point corridor tolerance** (cost
  units, 0 = current density only) and an optional pinch-point output.
- **Outputs**: a **current-density** raster (0–1); optionally a **pinch-point**
  raster (current within the corridor band).
- **Caveat**: circuit theory is an **undirected** resistor network, so the
  anisotropic conductance is **symmetrised** (`(G+Gᵀ)/2`). For the
  direction-preserving movement, use **RSP** with net passages. Edges passable one
  way only conduct too, so swapping source and target gives the same map; the
  corridor behind the pinch points follows the direction of travel. Factorises a sparse
  Laplacian — heavier than the Dijkstra tools.

### Connectivity barriers / restoration (McRae 2012)
- **Purpose**: detect **barriers** and quantify **restoration benefit** — for
  each cell, how much the least-cost corridor would improve if a strip across the
  search window were restored to a low resistance. High scores mark the strongest
  barriers.
- **Inputs**: DEM; source/target point(s); cost function; neighbourhood;
  **search-window diameter** (map units); **restored resistance R'** (cost per
  metre of restored land).
- **Output**: a restoration / barrier-improvement raster (cost units saved);
  optionally the **least-cost distance after restoration** per window (the
  existing route's cost where the window does not help).
- **Complete barriers**: if no path joins source and target, the improvement is
  infinite. The raster then holds 1 where a single restored window reconnects
  them and 0 elsewhere (the log says so); rank these windows by the optional
  second raster (lower is better). The window must be wider than the barrier.
- **Note**: a moving-window approximation over the accumulated-cost corridor
  surfaces (fast, no per-cell re-solve). R' is scale-dependent — calibrate per
  study.

### Sensitivity analysis (cost function × connectivity)
- **Purpose**: test how stable a route is across modelling choices (Herzog 2022;
  Verhagen 2019). Re-runs the LCP for every selected cost function ×
  connectivity between one origin and destination.
- **Inputs**: DEM; origin point; destination point; the cost functions and
  connectivities to sweep (multi-select, default all); optional barrier; optional
  stability tolerance buffer (default = one DEM cell).
- **Outputs**: an **agreement raster** (per-cell count of how many
  configurations' paths cross it), a **summary table** (one row per
  configuration: length, total cost, cell count, reachability), an optional
  **individual-paths** line layer, and a **route-stability** value — the mean
  pairwise buffer-overlap across the reachable paths (100 % = all routes agree).
- **Tip**: the default sweep is every built-in cost function (not the custom
  formula or the slope-cost table) × all three connectivities, i.e. 11 × 3 = 33
  runs; limit the selection to keep it fast on large DEMs.

### PDI validation
- **Purpose**: quantify how far a modelled path deviates from a known reference
  line (Jan, Horowitz & Peng 2000): area between the lines / straight-line O–D
  distance. The modelled path's endpoints are snapped to the reference O/D first
  (as in R `leastcostpath`).
- **Inputs**: modelled line; reference line.
- **Output**: PDI (mean lateral deviation in map units), area, straight-line O–D
  distance (reference arc length also reported).
- **Crossing lines**: the areas on both sides of the reference add up (up to
  v0.16.1 they cancelled, so PDI and NDA came out too low). Both lines must be
  digitised in the same direction.

### Buffer validation
- **Purpose**: the Goodchild & Hunter (1997) buffer method, complementary to the
  PDI. For each tolerance distance, reports the share (%) of the modelled path's
  length lying within that distance of the reference (the metric R
  `leastcostpath` exposes as `buffer_validation`).
- **Inputs**: modelled line; reference line; buffer distances (comma-separated,
  **all must be > 0**); optional sampling step (0 = auto).
- **Output**: a table of (distance, similarity %). Higher is better; 100 % means
  the whole modelled path lies within the tolerance buffer.

### Validate against reference routes (batch)
- **Purpose**: test a cost model against **many** known legs at once — stages
  of historical itineraries, excavated road sections — instead of one line at
  a time, and keep calibration and validation legs apart (the design of
  Manière, Crépy & Redon 2021).
- **Inputs**: DEM; a line layer of reference legs, each digitised from start
  to end; an optional **set field** (e.g. `training` / `validation`); cost
  function and its parameters; neighbourhood; optional barrier raster;
  optional moving of leg ends in impassable cells; **buffer distance** for the
  overlap (default 100 m).
- **Output**: one modelled path per leg (least-cost path from the leg's first
  to its last vertex) with `leg_fid`, `set`, `cost` and the fit metrics:
  `ref_len_m`, `lcp_len_m`, `len_diff_m`, `pdi` (area / straight O-D
  distance), `nda_m` and `nda_km2_km` (normalized deviation area = area /
  reference length; in metres it is the mean lateral offset, ÷ 1000 gives the
  km²/km Manière et al. report), `overlap_pct` (share within the buffer) and
  `max_dev_m` (largest distance between the two lines, in either direction; one
  outlying bend decides it). The log gives median and quartiles per set and for all legs.
- **Choosing legs**: short, direct legs without detours to water, rest or
  points of interest (Manière et al. kept legs under 72 km); uncertain
  sections are better left out. The method shows how well a model fits — not
  that it is right; a model tuned to the training legs must be judged on the
  validation legs.
- **Over several DEMs** (advanced, off by default): see *Is the result
  robust against the DEM?* below.

### Calibrate cost model against reference routes
- **Purpose**: find the parameter values that best reproduce known legs —
  automating the trial-and-error calibration of Manière, Crépy & Redon (2021),
  where no validated cost function exists for a mode of travel.
- **Inputs**: as for *Validate against reference routes* (DEM, legs, optional
  set field, cost function and its fixed parameters, neighbourhood, fixed
  multiplier, moving leg ends, buffer), plus:
  - **Value marking training legs** (default `training`, not case-sensitive);
    all other legs are validation legs, except that legs with an empty set field
    are left out with a warning. With a set field this value must not be empty. Without a set field every leg trains
    and nothing validates — the log warns.
  - **Road field** (optional): legs with the same value, e.g. the road's name,
    count as one observation in the comparison of the candidates (see *Can the
    legs tell the candidates apart?* below). Set it if several legs belong to one
    road or if both directions of a leg are included.
  - **Penalty rasters** (optional) whose weights `w1`, `w2`, … are
    calibrated; they are combined as additive penalties, `1 + Σ wᵢ·rᵢ`.
    If they use another value than 0 for "no extra cost", e.g. 1, enter it in
    the field below them (see *Composite friction*). A wrong value is easy to miss:
    the paths can fit perfectly while the weights are wrong.
  - **Parameter grid**: one `key = value, value, …` per line (or separated by
    `;`). Keys: `critical_slope`, `critical_up`, `critical_down`, `max_slope`
    (rise/run fractions: 0.08 = 8 %), `mass`, `load`, `terrain`, `velocity`; `w1`, `w2`,
    … for the penalty rasters; `cost_fn` with registry keys (`tobler`,
    `herzog_vehicle`, `wheeled`, …) to compare functions. Every combination
    is tried (at most 1000). Example:
    `critical_slope = 0.06, 0.08, 0.10, 0.12, 0.15` and `w1 = 1, 2, 3`.
  - **Fit measure**: median normalized deviation area (default), median PDI,
    or median buffer overlap. Ties on the median are broken by the mean.
- **Output**: a ranked table of all candidates — `rank`, `params`, one column
  per grid key, and for training (`train_…`) and validation (`valid_…`) legs:
  `n`, `missing` (legs without a path), `median` / `q1` / `q3` of the fit
  measure (metres for NDA and PDI, % for overlap), `nda_km2_km`, `overlap`,
  `pdi`, `max_dev_m`; and `train_separable` / `valid_separable`, explained
  below. Optionally the **best candidate's paths** with per-leg metrics.
  Candidates that leave a training leg without a path rank last. Whether a leg
  end lies in an impassable cell is judged from the rasters (NoData, barrier
  ≤ 0), not from a cost model: every candidate is scored on the same legs, and
  one that cannot leave a leg end has a missing path there.
- **Reading it**: the best training fit is chosen from many candidates and is
  therefore optimistic; **judge the model on the validation legs**. Several
  candidates often fit almost equally well — look at the table, not only the
  winner. Keep the grid small (runtime grows with candidates × legs × DEM
  size; try a coarse grid first) and treat the calibrated values as relative
  weights for the region and legs they were fitted to.

### Can the legs tell the candidates apart?
A calibration always has a first place, however small its lead. Lewis (2024) showed
that time- and energy-minimising functions give paths as different within a group as
across groups, so a narrow lead is no evidence for one of them. *Calibrate cost
model* therefore draws the legs 1000 times with replacement and each time
compares the median fit of every candidate with that of the best one of the set on
the same legs. `train_separable` and `valid_separable` then read:

| Value | Meaning |
|---|---|
| `best` | the best candidate on this set (on the validation legs not necessarily rank 1) |
| `yes` | worse than the best one over the whole 90 % interval, or without a path on some leg where the best one has all |
| `no` | not distinguishable: other legs could have put it first |
| `too few legs` | fewer than 6 independent legs or roads, no verdict |

The log warns and names what remains possible: the groups of cost functions (time:
Tobler, Tobler off-path, Naismith, Irmischer & Clarke; energy: Herzog, Llobera &
Sluckin, Minetti, Pandolf; critical slope: wheeled, pack animal, Herzog vehicle;
user-defined: formula, table) and the range of parameter values.

`no` does not mean "equally good", only that these legs do not decide; small
differences need many legs (about 50 to find an error 20–40 % smaller in our
simulation). With many candidates the intervals are somewhat optimistic, because the
best one is chosen on the same legs. The fixed seed makes the result repeatable. The
ranking is not affected. With several DEMs the mean of the medians is compared.

### Is the result robust against the DEM?
*Validate against reference routes* and *Calibrate cost model* both work on one
DEM. On real terrain several routes often cost almost the same, and a small
change of the DEM (another resampling, a grid shifted by half a cell, noise
within its vertical accuracy) can switch a path from one to the other. With few
legs the median fit and the ranking of cost models then change too. Both
algorithms can therefore repeat the run over several DEMs (advanced
parameters). Use **one** of:

- **Stochastic DEM realisations**: number of realisations (0 = off; e.g. 20–50)
  with a simulated vertical error. Set the **RMSE** and the **autocorrelation
  range** to suit the DEM; error model, nugget and seed work as in *Stochastic
  least-cost path*. Without a seed one is drawn and logged.
- **Alternative DEMs**: one or more rasters of the same area in the same CRS,
  e.g. the DEM resampled by another method or on a shifted grid. They may have
  another grid; barrier and penalty rasters must then fit every DEM, or the run
  stops. The main DEM counts as the first variant. Legs that cannot be used on
  every DEM are left out with a warning.

All candidates of a calibration see the same DEMs, so they are compared pairwise.

**Extra output.** *Validate*: the log gives each set's median as mean and 5th–95th
percentile over the DEMs. Each path carries `dem_n`, `nda_dem_mean`,
`nda_dem_med`, `nda_dem_p05` and `nda_dem_p95` (the leg's NDA in km²/km over the
DEMs). An optional table lists all metrics per leg and DEM (`variant`, `leg_fid`).
*Calibrate*: candidates are ranked by the **mean over the DEMs of the training
median** instead of the main DEM alone. New columns for both sets, in the unit
of the fit measure: `…_dem_mean`, `…_dem_p05`, `…_dem_p95`; `…_dem_first_pct`, the
share of DEMs in which the candidate is the best one on that set (ties shared);
and `…_dem_missing`, leg results without a path. The other columns and the best
paths still refer to the main DEM.

**Reading it.** A best candidate that comes first in, say, half of the DEMs is
not better than the runner-up; the log warns below 90 %. A high share only says
that the ranking survives changes of the DEM. It does not make up for few legs,
or for legs that all lie on one road. Simulated error also **roughens** the
terrain: the log gives the mean slope before and after and warns above +25 %.
The fit then partly measures how a model copes with rough terrain. Runtime grows
with the number of DEMs.

### Resample DEM (block mean)
- **Purpose**: downsample a large DEM by an integer factor (NoData-aware block
  mean) to cut the cell count — and the conductance-matrix memory — by `factor²`.
- **Inputs**: DEM; downsample factor (≥ 2).
- **Output**: coarser DEM (same origin, pixel size × factor).

## 5. Interactive map tool

Itinera adds two buttons to the QGIS **Plugins toolbar** (and to *Plugins →
Itinera*). If you don't see them, enable the toolbar via *View → Toolbars →
Plugins Toolbar*.

The **Interactive LCP (two clicks)** button computes a path on the **active DEM
layer**: click the origin, then the destination, and the path is drawn and added
as a memory layer. Use **Interactive LCP settings…** to choose the cost function,
the neighbourhood and a maximum slope (defaults: Tobler, 8-neighbour, no limit). The graph is cached between
clicks and rebuilt only when the DEM or the settings change.

## 6. Worked examples

### A probabilistic corridor

A probabilistic corridor between two sites, accounting for DEM error:

1. Load a projected DEM (metres) and a point layer with two sites.
2. *Processing Toolbox → Itinera → Stochastic least-cost path*.
3. Set **Origin** and **Destination** to the two sites, **Cost function** =
   Tobler, **Iterations** = 100, **DEM vertical RMSE** = 5 m (typical SRTM-class
   error), **autocorrelation range** = 100 m, **seed** = 1.
4. Run. The output raster shows, per cell, the fraction of the 100 realisations
   in which it lay on the least-cost path. Style it 0→1 to see the corridor: a
   single sharp line means the route is robust to DEM error; a broad fuzzy band
   means it is not, and other factors likely governed the real route (Lewis
   2021).
5. Optionally validate a modelled LCP against a known road with **PDI
   validation**.

For large DEMs, run **Resample DEM (block mean)** (e.g. factor 2–4) first, or
clip to the study area.

### Calibrating a vehicle model against known roads

1. Prepare a line layer of known road sections, each digitised from start to
   end, with a field such as `leg_set` = `training` / `validation` (keep whole
   roads in one set).
2. *Itinera → Validation → Calibrate cost model against reference routes*:
   DEM, the legs, **Set field** = `leg_set`, **Cost function** = Herzog
   vehicle, and as **Parameter grid**:
   `critical_slope = 0.06, 0.08, 0.10, 0.12, 0.15`.
3. Run and open the results table. Read the validation columns
   (`valid_median`, `valid_nda_km2_km`), not only the rank, which comes from
   the training legs.
4. Read the warning in the log, or `train_separable`: every value marked `no` fits
   the legs about as well as the winner. Report that range, not a single value.
5. With few legs, rerun with **Stochastic DEM realisations** = 20 (advanced;
   RMSE and range to suit the DEM). If `train_dem_first_pct` of the winner is
   well below 100 %, the neighbouring values fit about as well.

## 7. Performance & memory

- The whole graph is held in RAM: roughly `cells × neighbours` edges. The
  algorithms **warn above ~4 million cells** and estimate the matrix size.
- To stay in memory: **clip** to the study area, or **Resample DEM (block mean)**
  (factor 2 ≈ ¼ the cells, factor 3 ≈ ⅑). 16-neighbour roughly doubles memory
  vs 8.
- FETE runs one search per point, the stochastic tool one per iteration (however
  many destinations); start small and scale up.
- *Calibrate cost model* builds one matrix per candidate and runs every leg on
  it, so its runtime grows with candidates × legs × DEM size; repeated over
  several DEMs it grows again with their number (main DEM + variants). On a
  0.5 M-cell DEM with 18 legs, three candidates took about 20 s on one DEM and
  about 160 s with six realisations. Try a coarse grid and few DEMs first.

## 8. Troubleshooting

| Symptom | Cause / fix |
|---|---|
| "Unsupported raster … rotated/non-square" | The DEM is rotated or has non-square pixels. Reproject/resample to a clean north-up grid. |
| "… must share the same grid as the DEM" | A barrier/friction raster differs in CRS, extent, resolution or origin. Align it to the DEM (same grid). |
| "… is outside the DEM extent" | The point falls off the DEM. Check it really lies over the DEM (CRS is handled automatically). |
| Point seems snapped to the DEM edge | Fixed in v0.2.2 — update if older. |
| QGIS runs out of memory / very slow | DEM too large: clip or *Resample DEM (block mean)*; reduce neighbourhood to 8 or 4. |
| "… lies in an impassable cell (row …, col …)" | The point (or leg end) is on NoData or a barrier cell, or all slopes around it are too steep for the cost model (maximum slope, slope table, custom formula). Move it, raise the limit, or enable *Move points in impassable cells to the nearest passable cell* (in LCP, stochastic LCP, LCC, FETE, RSP, direction check, validation and calibration). |
| "Elevations range from … outside the terrestrial range" | Wrong vertical units (cm, dm, feet) or a wrongly applied scale/offset. Fix the DEM's units. |
| "… carries a scale factor … does NOT apply it" | Check whether the raw values or the scaled values are metres for your product (GEDTM30 v1.2: raw values are metres). |
| Stochastic corridor broad and noisy | Several cost functions selected — Tobler is preselected and stays in the mix unless unticked (see the log warning). |
| Path hugs a NoData hole | NoData is impassable by design; fill or interpolate the DEM if that's not intended. |
| "… is in a geographic CRS (… degrees)" | The DEM is in degrees (e.g. EPSG:4326). Reproject it to a projected CRS in metres (e.g. UTM) with *Warp*. |
| "Cell size … looks like degrees, not metres" | The pixel size is in degrees although the CRS says metres (CRS assigned, not reprojected). Reproject the original DEM with *Warp*. |
| Path avoids all relief, crosses sea or lakes | Typical of a degree grid read as metres (slopes ~1e5 too steep). Check CRS and cell size as above. |
| Slope-cost table: "expected exactly two values" / "not two numbers" | A row is not `slope, cost`, or uses a decimal comma. Use a decimal point. |
| Slope-cost table: "must cover flat ground (slope 0)" | Add a row for slope 0. Other checks: at least two rows, no duplicate slopes, all costs > 0. |
| Calibration: "unknown parameter …" | A key in the parameter grid is misspelt or not calibratable; the message lists the allowed keys. `cost_fn` takes registry keys (`tobler`, `herzog_vehicle`, …). |
| Calibration: "the grid has … combinations (> 1000)" | Use fewer values per parameter, or calibrate in two steps (coarse, then fine). |
| Calibration: "No validation legs" | Without a set field (or with no leg outside the training value) every leg trains. Hold back some legs to test the result. |
| "Choose either stochastic DEM realisations or alternative DEMs" | Set the number of realisations to 0 or clear the alternative DEMs. |
| "Stochastic DEM realisations need a DEM vertical RMSE > 0" | Set the RMSE of the realisations. |
| "… several parts that do not join end to start" | A multipart line has gaps, or its parts are in the wrong order or direction. Merge them (*Merge lines*) or split the feature (*Multipart to singleparts*). Up to v0.19.1 only the first part was used, without notice. |
| "Leg(s) … cannot be used on every DEM" | These legs fall outside, or on NoData of, one of the alternative DEMs; they are left out of the whole run. |
| "The best candidate is first … in only …% of the DEM variants" | The ranking depends on the elevation model; read the candidates near the top as equally good. |
| "the linear algebra library (BLAS) … computes wrong results" (circuit current density, RSP) | A fault outside Itinera, known of OpenBLAS 0.3.20 (Ubuntu 22.04) on newer Intel Xeon processors. Update OpenBLAS, or start QGIS with `OPENBLAS_CORETYPE=Haswell qgis`. |
| "The simulated error raises the mean slope by …" | The RMSE is high or the range short for this DEM; check both against its stated accuracy. |

---

*Method citations: see [REFERENCES.md](REFERENCES.md). Contributions and issues:
<https://github.com/leiverkus/itinera>.*
