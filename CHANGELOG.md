# Changelog

All notable changes to **Itinera – Least-Cost Pathways** are documented here.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.22.2] - 2026-12-24

### Fixed

- **Stochastic paths with several cost functions** no longer depend on their order. The
  tool judged origin and destinations by the first function only. If that one closes all
  slopes around a point, e.g. a custom formula with a limit, the run stopped or left the
  destination out although other functions could use it. A point is now refused only if
  none of the functions can use it; searches without a path are counted as before.
- **Circuit current density** gives the message about extreme cost contrasts also when
  the system of equations cannot be solved at all, instead of a technical error.

## [0.22.1] - 2026-12-24

Includes the changes of 0.22.0, which was tagged but not published.

### Fixed

- **Circuit current density could be wrong without a message** on computers whose linear
  algebra library is faulty. This is known of OpenBLAS 0.3.20, which Ubuntu 22.04
  installs, on newer Intel Xeon processors with AVX-512. The tool now checks that the
  currents balance and stops with an error if they do not. Please repeat runs made on
  such a computer. Windows, macOS and other Linux systems are not known to be affected.
- **Randomized shortest paths** already stopped there, but blamed theta. Both tools now
  name the library and a remedy.

## [0.22.0] - 2026-12-24

### Changed

- **Library: optional arguments must be named.** `build_conductance(dem, 10.0, tobler, 16)`
  now stops with a `TypeError`; write `neighbours=16`. This holds for all functions with
  optional arguments, so that later versions can add arguments without breaking scripts.
- **Library: `calibrate` and `open_hypotheses` call the cost function `cost_fn`** instead
  of `cost_fn_key`, like all other functions.

### Added

- **Library: cost functions can be given by name**, e.g. `cost_fn="tobler"`, wherever a
  function was needed so far. `calibrate` in turn also takes functions. `COST_FUNCTIONS`
  is exported and lists the names.
- **Library: `itinera.__version__`.**
- **Comparison with the R packages** `leastcostpath` 2.0.13 and `movecost` 3.1.1 as part of
  the tests. With the same cost function, costs and paths are the same. `tests/reference/`
  explains the known differences.
- **Tests inside QGIS** for all tools, the map tool and its settings, run by the CI in
  QGIS 3.28, the long-term release and the current release.
- `CONTRIBUTING.md`: how to get help, report a bug and change the code.

### Fixed

- **A missing scipy is explained.** The QGIS packages of Debian and Ubuntu do not include
  it, although the documentation said so. The plugin then failed to load with an error
  that did not say what to do. It now names the package to install.

### Removed

- `docs/friction_verification.md`, an old checklist for tests by hand that was shipped
  with the plugin. The tests in QGIS cover its points.

## [0.21.0] - 2026-12-23

### Added

- **Maximum slope** for every cost function: steeper moves, uphill or downhill, are
  impassable. New advanced field *Maximum slope [%]* in all tools that build costs from
  slope (0 = no limit, the default; results then stay the same), also in the settings of
  the map tool and as `max_slope` in the calibration grid. In the library:
  `cost_params={"max_slope": 0.2}`. With 16 neighbours both halves of a long move are
  checked, so paths cannot step over a narrow ditch.
- **Stochastic paths** warn when searches found no path, because these lower the
  probabilities. In the library: `n_paths` and `n_no_path` in the diagnostics.

### Fixed

- **Custom formulas may make slopes impassable below 50 %.** The manual gave
  `where(abs(s) < 0.2, 1 + 10*s**2, -1) * d` as an example, but the check rejected it.
  Rejected are still formulas without a cost on level ground, with gaps between passable
  slopes, or whose cost falls to zero towards the limit. The messages now say which.

## [0.20.0] - 2026-12-22

### Changed

- **FETE, stochastic paths, batch validation, calibration and *Least-cost path*
  run one search per starting point** instead of one per path. FETE with 20 points
  on 500 × 500 cells takes 0.6 s instead of 11 s. Results are the same. New in the
  library: `least_cost_paths`, which returns the paths one by one.
- **Pandolf stops with an error for a body mass below 25 kg** and wherever walking
  would cost less than half of standing still. There the downhill correction makes
  descents almost free, and paths would follow them. A parameter jitter or a
  calibration grid that leads to such a mass is reported before the run starts.
  Edges closed by a barrier or NoData and cost functions with weight 0 do not count.
- **Stochastic paths**: the log no longer counts cost functions with weight 0 among
  the mixed models, and negative or all-zero weights stop with a clear message.

### Fixed

- **Pandolf: descents were far too expensive. Results change; please repeat runs
  with this cost function.** The downhill correction (Santee et al. 2003) took the
  grade without its sign and used a misprint of its source (`25 − V²` instead of
  `25·V²`, see Looney et al. 2018), so even a gentle descent cost more than flat
  ground. Now the minimum lies on a descent of about 10 %, as with Minetti. Flat
  ground and climbs are unchanged. The result agrees with the separate treadmill
  model of Santee et al. (2001) down to −12 %. The references had named that paper as
  the source of the correction; this is corrected.
- **Multipart lines** were cut to their first part without notice in the
  validation tools and in *Calibrate cost model*, which gave wrong metrics and leg
  ends. The parts are now joined; if they do not join end to start, the leg is
  skipped with a warning, and *PDI* and *Buffer validation* stop with an error. New
  in the library: `join_line_parts`.
- **Calibration**: legs with an empty set field counted as validation legs. They are
  now left out with a warning. In batch validation such legs were listed as "NULL".
  An empty value marking training legs is rejected when a set field is chosen; it
  made exactly the legs without a value the training legs.
- **Calibration log** named a 90 % interval even where the best candidate was separated
  from the others only because these leave legs without a path, for which no interval is
  computed. It now says which of the two decided, also with fewer than six legs or
  where other candidates remain possible.
  `open_hypotheses` returns their number as `n_no_path`.

## [0.19.1] - 2026-12-21

### Fixed

- **Older models with additive penalties no longer change their results without
  notice.** Models, batch files and scripts from before 0.19.0 do not contain the value
  meaning no extra cost, and QGIS fills in the new default 0 where 1 was used before.
  *Composite friction* and *Calibrate cost model* now warn whenever the value is not
  given. The default stays 0.
- **Calibration log**: the comparison of the candidates on the validation legs was left
  out when the training winner had no path on any of them, although others had. The
  results table was right.

### Documentation

- **RSP and circuit current**: net passages tend to the circuit current for small θ only
  for a single origin–destination pair and in the cells between the two. With several
  destinations RSP adds up one walk per destination, while the circuit splits one
  current between them. Help, manual and references said this without the limits.

## [0.19.0] - 2026-12-21

### Changed

- **Additive penalties now read 0 as "no extra cost", no longer 1.** This changes
  results: the rule is `1 + Σ wᵢ·rᵢ` instead of `1 + Σ wᵢ·(rᵢ − 1)`, in *Composite
  friction* (additive method), *Calibrate cost model* and the library
  (`composite_friction(..., method="additive")`, `calibrate(..., penalty_layers=...)`).
  **To repeat runs from 0.16.0 to 0.18.0, or for rasters that start at 1, set the new
  value meaning no extra cost (`neutral`) to 1.** Saved models that use additive
  penalties need this too. The log warns if a raster has no cell with the value set.
  Weighted sum, product and multiplier rasters are unchanged.

### Added

- **Calibration warns when the legs cannot tell the candidates apart.** The legs
  are resampled 1000 times; the columns `train_separable` and `valid_separable` say
  whether a candidate is worse than the best one over the whole 90 % interval, and
  the log names the groups of cost functions (time, energy, critical slope) and
  parameter values that remain possible. An optional road field keeps legs of one
  road together. The ranking is unchanged. In the library: `separability`,
  `open_hypotheses`, `COST_FUNCTION_GROUPS` and the leg key `unit`.
- **Maximum deviation** `max_dev_m` as a leg metric in batch validation and
  calibration, and `max_deviation` in the library. Reported only, not used for
  ranking.
- **Value meaning no extra cost** for additive penalties, in *Composite friction* and
  *Calibrate cost model* (`neutral` in `composite_friction` and `calibrate`), one for
  all rasters or one per raster. Until now 1 was assumed; rasters that use 0 gave wrong
  routes and wrong calibrated weights without notice, or impassable ground. The log
  also warns about values below it, and for weighted sum and
  product it names the values taken as cheapest and costliest.

## [0.18.0] - 2026-12-19

### Added

- **Net passages for RSP**: `rsp_passages(..., net=True)` and a *Net passages*
  option in the QGIS tool (off by default, so existing models are unchanged). Steps
  back and forth between two cells cancel, as in gdistance's net passages. This
  is the quantity to compare with the circuit current density.

### Changed

- *DEM error realisation* logs the RMSE actually applied and warns if it differs
  from the requested one, as with a single valid cell or an error too small for
  the Float32 output. New helper `applied_rmse`.
- `add_dem_error` returns at once if the DEM has fewer than two valid cells,
  instead of simulating a field it cannot use.

### Documentation

- **The small-θ limit of RSP was described wrongly.** Help, manual and references said
  that RSP tends to the circuit current density. The default output, total passages,
  does not; net passages do, and only where costs do not depend on direction.
- `add_dem_error` names its edge case: a DEM with a single valid cell gets no
  error, because mean 0 and a positive RMSE exclude each other there.

## [0.17.2] - 2026-12-19

### Fixed

- **RSP ignored one-way dead ends (regression in 0.17.1).** Cells from which the
  destination cannot be reached are left out of the system; since 0.17.1 the
  steps into them no longer counted as lost, so the free-energy distance came out
  too low and the passages were wrong. Affected are only cost models with edges
  passable one way (slope-cost tables, custom formulas).
- **PDI and normalized deviation area were slow where many edges cross in one
  place.** The work now grows with the number of edge pairs instead of crossings
  times edges; the values are unchanged.
- **The simulated DEM error could exceed the requested RMSE on masked DEMs.** The
  field is now centred over the valid cells before it is scaled to the RMSE. Only
  a constant offset changes, so slopes and paths stay the same; the output of
  *DEM error realisation* differs.

## [0.17.1] - 2026-12-19

Results of RSP at small `theta` (about 0.01 and below) can change; the other
results change only in the cases named.

### Fixed

- **RSP was inaccurate at small `theta` on hilly terrain.** Row exchanges in the
  LU factorisation drowned very small path weights in rounding; on a 200 × 200
  test relief with Minetti costs the distance was 9 % too low at `theta = 0.01`
  and 18 % at `0.0001`. Pivots now stay on the diagonal.
- **RSP returned distances that are too low, even negative, at small `theta` with
  strong cost contrasts**, because `I - W` is nearly singular there. The loss of
  the walk is now computed without cancellation and the solution refined.
  Results are checked against the shortest path, the conservation of walks and an
  estimate of the rounding error; what fails, including an exactly singular
  system (a bare `RuntimeError` before), raises `RspNumericalError`.
- **The least-cost distance after restoration could exceed the existing route's.**
  `restoration_score(..., return_restored=True)` and the optional QGIS raster now
  hold the cheaper of the two. The improvement score is unchanged.
- **The area between paths needed memory quadratic in the number of vertices** on
  switchbacks. It is now computed in blocks; the values are unchanged.
- **Circuit current density depended on the direction of travel** where edges are
  passable one way only (e.g. slope-cost tables): one direction gave a zero map.
  The cells that carry current are now determined on the symmetrised network. The
  corridor behind the pinch points stays directed; the tool warns if it is empty.

## [0.17.0] - 2026-12-19

Numerical and methodological fixes. **Results can change**: PDI and normalized
deviation area (and calibrations ranked by them) where paths cross their
reference, 16-neighbour paths near barriers or NoData, and Minetti costs beyond
±45 % slope.

### Fixed

- **RSP reported reachable destinations as unreachable.** On long paths (some 500
  cells at `theta = 1`) or at large `theta` the path weights underflowed, giving a
  zero map and an infinite distance. The system is now solved after a diagonal
  rescaling that leaves the passages and distances mathematically unchanged.
  Reachability is decided on the graph; a remaining numerical failure raises the
  new `RspNumericalError`.
- **16-neighbour edges jumped over barriers.** A knight move is now dropped when
  one of the two cells it crosses is NoData or impassable, in
  `build_conductance` and `build_conductance_friction`.
- **Minetti made steep descents almost free.** The polynomial turns negative
  beyond the measured range. Beyond ±45 % the cost now grows in proportion to the
  gradient, as Minetti et al. (2002, p. 1041) found for slopes beyond ±15 %.
- **PDI and normalized deviation area cancelled out** when a path deviated to both
  sides of the reference. Partial areas now add up; paths that do not cross the
  reference keep their values. This also affects the PDI of the direction check.
- **Calibration legs depended on the order of `cost_fn`.** Leg ends are now
  checked against the rasters (`core/snap.py::passable_by_data`), not against the
  first cost function; a candidate without a path is counted as `missing`.
- **Barriers / restoration returned a zero map for complete barriers.**
  `restoration_score` now returns `inf` where a restored window reconnects source
  and target, and with `return_restored=True` also the least-cost distance after
  restoration. The QGIS tool writes 1 / 0 in that case, warns, and offers the
  restored distance as an optional second raster.

## [0.16.1] - 2026-12-12

Documentation, metadata and licence files only: the algorithms and the Python
API are the same as in 0.16.0.

### Changed

- **Package metadata describe 0.16.0.** The plugin tags in `metadata.txt`
  add validation, calibration, circuit theory, randomized shortest paths and
  Roman roads. In `pyproject.toml` the PyPI summary and keywords name route
  validation and cost-model calibration, the build needs `hatchling>=1.27`
  (for `license-files` and metadata 2.4), and the redundant licence
  classifier is dropped (the SPDX expression `MIT` carries the licence).

### Documentation

- **Documentation brought up to date with 0.16.0.** README and MANUAL describe
  batch validation, calibration, the slope-cost table, additive penalties and
  validation over several DEMs, with a worked example on calibrating a vehicle
  model against known roads and new troubleshooting rows. REFERENCES extends
  the Manière, Crépy & Redon (2021) entry to calibration and additive
  penalties and adds Lewis (2024) for DEM variants and Herzog (2014) for the
  direction check.
  `CITATION.cff` and `.zenodo.json` declare the split licence (MIT core and
  library, GPL-3.0-only plugin), add the keywords route validation and
  calibration, and cite Manière et al. (2021).
- **PyPI page (`README-pypi.md`) revised.** The quick start uses a smooth hill
  instead of random noise, which gave absurd travel times, and states the cost
  unit. Additive penalties, snapping, plausibility checks and
  `legs_over_variants` are listed, and the licence link works on PyPI.
- **Licence files completed.** The full GPL-3.0 text is now included as
  `COPYING`, also in the plugin zip. `LICENSE` assigns the files it did not name
  (tests: MIT; documentation, icons and the rest: GPL-3.0-only) and lists the
  CC BY 4.0 camel slope table from Manière et al. (2021). The split itself is
  unchanged.

## [0.16.0] - 2026-12-11

### Added

- **Slope-cost table** — new cost function *Slope-cost table (CSV)* (appended
  to the registry; existing enum indices unchanged) with two advanced fields
  on every cost-surface algorithm: *Slope-cost table file* and *Slope unit of
  the table* (degrees / percent). Cost per metre is interpolated linearly
  between `slope, cost` rows; slopes outside the table are impassable; a table
  with only non-negative slopes is read as symmetric. Reproduces calibrated
  models that exist only as tables. `core/slope_table.py`
  (`parse_slope_table`, `make_slope_table_cost`, `SlopeTableError`) reads the
  file as numbers only, rejects malformed rows (including decimal commas,
  which would otherwise be misread), duplicates, non-positive costs and
  tables that do not cover slope 0. Example:
  `docs/examples/slope_table_maniere2021_camel.csv`, the camel-caravan slope
  costs of Manière, Crépy & Redon (2021, Appendix A).
- **Validate against reference routes (batch)** — new Validation algorithm.
  For every reference leg (line, digitised start → end) it computes the
  least-cost path between the leg's ends and reports PDI, the **normalized
  deviation area** (area / reference length; Manière et al. 2021), buffer
  overlap and length difference, per leg and as median / quartiles per set
  (optional field, e.g. training / validation). New `core/validation.py`
  helpers: `normalized_deviation_area`, `leg_metrics`, `summarise`,
  `path_length`.
- **Calibrate cost model against reference routes** — new Validation
  algorithm that grid-searches cost-model parameters against known legs:
  numeric cost parameters (`critical_slope`, `critical_up`, `critical_down`,
  `mass`, `load`, `terrain`, `velocity`), weights `w1`, `w2`, … of penalty
  rasters combined additively, and the cost function itself (`cost_fn`).
  Candidates are ranked on the training legs by median normalized deviation
  area, median PDI or median buffer overlap (ties broken by the mean); the
  validation legs are scored but not used for ranking. Outputs a ranked
  table and, optionally, the best candidate's paths. Automates the
  trial-and-error calibration of Manière, Crépy & Redon (2021). New
  `core/calibration.py` (`calibrate`, `parse_grid_spec`, `expand_grid`,
  `evaluate_legs`, `CalibrationError`); unknown grid keys are rejected so a
  typo cannot silently drop out. *Validate against reference routes* now
  uses the same `evaluate_legs` (no duplicated path logic) and a shared leg
  reader (`algorithms/_legs.py`).
- **Validation and calibration over several DEMs.** *Validate against
  reference routes* and *Calibrate cost model* can repeat the run over
  stochastic realisations of the DEM (simulated, spatially correlated vertical
  error) or over alternative DEM rasters (e.g. resampled differently or on a
  shifted grid). Validation reports the spread of each set's median fit and of
  each leg's NDA, with an optional table per leg and DEM. Calibration ranks
  candidates by the mean of the training median over the DEMs and reports
  its spread and the share of DEMs in which each candidate comes first. The log
  warns when the winner depends on the DEM and when the simulated error
  roughens the terrain noticeably. Off by default; results without the option
  are unchanged. Prompted by a check on Roman roads in the Negev, where
  resampling the DEM or shifting its grid changed the ranking of cost
  functions. New `core/dem_variants.py` (`stochastic_variants`,
  `legs_over_variants`) and `calibrate(..., variants=, n_variants=)`.
- **Composite friction: additive penalties on raw values** — a third
  combination method, `friction = 1 + Σ wᵢ·(rᵢ − 1)`, without min–max
  normalisation: each layer is a multiplier (1 = neutral) adding its weighted
  excess over 1. Two unit-weight layers give `navigation + terrain − 1`, as
  calibrated by Manière, Crépy & Redon (2021). Unlike the existing methods the
  result keeps calibrated values and does not depend on the raster extent;
  invert flags are rejected and the output range is ignored for this method,
  and the log counts cells that come out ≤ 0 (impassable as a multiplier).
  `core.multicriteria.composite_friction(..., method="additive")`.

### Changed

- `cost_functions.NEEDS_FORMULA` is now `NEEDS_USER_INPUT` (old name kept as
  an alias) and also holds `slope_table`.
- *Direction check (A→B vs B→A)* now also reports when a slope-cost table is
  symmetric (non-negative slopes only), as it already did for a symmetric
  custom formula.

## [0.15.0] - 2026-12-01

### Added

- **Guard against degree-based DEMs.** A DEM in a geographic CRS (e.g.
  EPSG:4326) used to run without warning: the pixel size (~0.0003°) was read as
  metres, every slope was inflated by ~1e5, and the path avoided any change in
  elevation (reported from a Via Egnatia model, where it crossed sea and lakes).
  - All Processing algorithms that read a DEM or friction raster as metric, and
    the interactive map tool, now **stop with an error** if that raster is in a
    geographic CRS, and warn if its projected CRS is not in metres or it has no
    CRS (shared helper `algorithms/_raster_params.py::load_metric_grid`).
    *Resample DEM (block mean)* is a preparation step and is not blocked.
  - New `core/grid_align.py::check_cellsize` (exported as
    `itinera.check_cellsize`, with `MIN_PLAUSIBLE_CELLSIZE`) flags a cell size
    below 1 m, and calls one below 0.01 "degree-like". This also catches a
    metric CRS merely *assigned* to a degree grid. The plugin reports it as a
    warning; `build_conductance` and `build_conductance_friction` emit a
    `UserWarning` and now raise `ValueError` for a non-positive or non-finite
    cell size.
- **Critical slopes of Wheeled / Pack animal settable in the plugin.** Two new
  advanced parameters on every algorithm that builds a cost surface, *Critical
  uphill slope [%]* and *Critical downhill slope [%]*, forwarded as
  `critical_up` / `critical_down` via `cost_params`. The default 0 keeps each
  preset (8/15 %, 25/30 %), so existing models and results are unchanged; both
  presets read the same pair. Equal values give Herzog's symmetric vehicle
  form; batch mode allows sensitivity series. The stochastic run's *parameter
  jitter* also perturbs the thresholds when they are set.

- **`herzog_vehicle` cost function** (*Herzog vehicle (symmetric critical
  slope)*, appended to the registry — existing enum indices unchanged):
  Herzog's (2014) vehicle function `cost/m = 1 + (|s|/š)²`, default š = 8 %
  (literature range 8–15 %), settable in the plugin via the new advanced field
  *Critical slope š [%]* (0 = preset). It is **symmetric by design** — the
  first registered function that is — and listed in the new
  `cost_functions.SYMMETRIC_COST_FUNCTIONS`; the anisotropy tests exempt it
  and check its symmetry instead (CLAUDE.md constraint 3 documents the
  exception). In a Via Egnatia model it was the best-supported vehicle
  variant at š = 8 % and broke down at š = 15 %, so test the threshold. Note
  that *Sensitivity analysis* selects all cost functions by default, so it now
  includes this one.

- **Least-cost path: points in impassable cells are named and can be moved.**
  Previously a station on NoData or a barrier cell only produced "No path to
  destination 0". The algorithm now reports which point lies in an impassable
  cell (and stops with a clear error for the origin). The new option *Move
  points in impassable cells to the nearest passable cell* (off by default)
  snaps such points, logs each move, and writes it to the new output fields
  `origin_shift_m` / `dest_shift_m`; an advanced *Maximum move distance [m]*
  caps the move. Backed by the new `core/snap.py`: `passable_nodes(matrix)`
  (a node with both an outgoing and an incoming edge) and
  `snap_to_passable(passable, n_cols, nodes, max_distance=None)` (Euclidean
  nearest passable cell via `scipy.ndimage.distance_transform_edt`), both
  exported from `itinera`.

- **The same point check and snapping option in *Least-cost corridor*,
  *Stochastic least-cost path*, *Randomized shortest paths (RSP)*, *FETE* and
  *Direction check*.** The shared helpers `add_snap_params` /
  `make_point_resolver` / `PointResolver` (in `algorithms/_points.py`) back
  all of them; moves are logged. An unusable origin stops with an error;
  unusable destinations (FETE: points) are skipped with a warning, and output
  ids (`dest_id`, FETE `from_id` / `to_id`, the RSP log) keep each point's
  original position. In the stochastic run passability comes from the
  unperturbed DEM and barriers.

- **Custom cost formula** — new cost function *Custom formula (in s and d)*
  (appended to the registry; existing enum indices unchanged) with an advanced
  field *Custom cost formula* on every algorithm that builds a cost surface,
  e.g. `(1 + (abs(s)/0.08)**2) * d`. The text is **never evaluated as Python**:
  `core/expression.py::parse_cost_formula` parses it with `ast`, checks every
  node against a whitelist (numbers, `s`, `d`, `pi`, `e`, arithmetic, single
  comparisons, a fixed set of numpy functions incl. `where`), caps length and
  size, evaluates the tree with its own interpreter (numbers as floats, so
  `9**9**9` cannot hang) and requires finite positive costs on −50 %…+50 %
  that do not fall with `d`. Non-positive results beyond that make the slope
  impassable. Exported as `itinera.parse_cost_formula`, `validate_cost_formula`,
  `is_symmetric_formula`, `FormulaError`. The stochastic run's parameter
  jitter now leaves non-numeric cost parameters untouched (numeric jitter and
  its random stream are unchanged); *Sensitivity analysis* no longer
  preselects the formula entry, and the map tool does not offer it.

- **Direction check (A→B vs B→A)** — new Processing algorithm (group
  *Paths*). Computes the least-cost path from A to each B and back, writes
  both as lines and reports per pair the cost ratio, the share of shared
  cells, the buffer overlap (`buffer_overlap`, both ways), the maximum
  separation (symmetric Hausdorff) and the PDI of the reverse against the
  forward path. Makes the direction dependence of anisotropic cost functions
  (Wheeled, Pack animal) visible without manual re-runs. Backed by the new
  `core/direction.py::direction_check` (exported as `itinera.direction_check`),
  which reuses `least_cost_path` and the validation metrics.

- **Stochastic least-cost path: individual paths per realisation.** New
  optional output *Individual paths per realisation* (line layer: `iteration`,
  `dest_id`, `cost`, `cost_fn`), so per-realisation statistics (median and
  spread of a fit-to-reference metric) can be computed, not only the
  probability map. Backed by a new `path_callback` argument of
  `core.stochastic.stochastic_lcp`, called once per realisation and
  destination; it consumes no random numbers, so results are unchanged.
- **DEM elevation plausibility.** New `core/dem_checks.py::check_elevation_range`
  (exported as `itinera.check_elevation_range`) flags elevations outside
  −500…9000 m (wrong vertical units or scale), an all-NoData DEM and a flat
  DEM. The plugin warns on these, and when the DEM band carries a scale
  factor / offset, which Itinera does not apply (`RasterGrid` now records
  `scale` / `offset`). Prompted by GEDTM30 v1.2, whose metres carry a 0.1
  scale factor in the metadata.

### Changed

- **Stochastic least-cost path warns when several cost functions are
  selected.** Tobler is preselected; ticking another function without
  unticking it silently mixed both models. The log now lists the selected
  functions and says they are sampled per iteration; the parameter label
  reads *Cost function(s) to sample (several = mixed, one per iteration)*.
  The default stays Tobler, so existing models and scripts run unchanged.

### Documentation

- **Direction dependence made explicit.** With anisotropic cost functions the
  least-cost path from A to B can take a different course than from B to A —
  strongest for the *Wheeled* (8 % up / 15 % down) and *Pack animal* presets.
  In a Via Egnatia model the share of the path near the reference route was
  68 % east→west but 59 % west→east. Stated in the `wheeled` / `pack_animal`
  docstrings, the help text of *Least-cost path*, *Stochastic least-cost path*
  and *Least-cost corridor*, and the MANUAL (§2 *Anisotropy*, cost-function
  table, *Least-cost path*). The `wheeled` docstring and REFERENCES now cite
  Herzog's symmetric vehicle function (2014, š = 8–15 %) and Parcero-Oubiña et
  al. (2019, 2023), and note that `critical_down = critical_up` gives the
  symmetric form. `wheeled` itself is unchanged.

## [0.14.2] - 2026-06-18

### Changed

- **Adopted split licensing:** `itinera-core` / `core/` remains under the MIT
  License, while `itinera-plugin` / the QGIS plugin integration is licensed
  under GNU GPL v3.0 (GPL-3.0-only). Packaging metadata now keeps the PyPI core
  package on MIT and marks the archived plugin artefact as GPLv3.

## [0.14.1] - 2026-06-16

Robustness and scientific-correctness fixes from code review and an
algorithm-vs-source audit. No public API additions. Some metrics change values
(FETE, RSP, PDI, Llobera & Sluckin) — see below.

### Added

- **Citation metadata for archival.** `CITATION.cff` (CFF 1.2.0) and
  `.zenodo.json` make the plugin citable and drive the Zenodo software-archive
  record (title, authors, description, related identifiers), crediting the
  upstream `leastcostpath` R package (Joseph Lewis).

### Fixed

- **FETE ignored directed return routes.** It used unordered point pairs
  (`itertools.combinations`), computing only `a→b` for each pair. On an
  anisotropic surface `a→b ≠ b→a` (White & Barber compute both), so corridor
  cells traversed only by the return leg were dropped. Now iterates all `n*(n-1)`
  **directed** ordered pairs; `return_paths` yields both `(i,j)` and `(j,i)`.
- **RSP passages did not match the cited absorbing process.** `rsp_passages` used
  one non-absorbing fundamental matrix shared across destinations. The cited RSP
  (Saerens et al.; Panzacchi 2015; gdistance `PASSAGE`) makes the **target
  absorbing** — its outgoing transition row is zeroed so walks terminate at `t`.
  Without that, passage values (and their ranking) can differ. Now zeros the
  target row per destination (`Z = (I − W_t)⁻¹`, `z_tt = 1`, free-energy distance
  `−(c̄/θ)·ln z_st`); the θ→LCP / θ→random-walk limits are unchanged. Costs one LU
  factorisation per destination instead of a shared one.
- **PDI used the wrong denominator, no endpoint snapping, and the wrong
  attribution.** It divided the area between the paths by the *reference path's
  arc length*; the published PDI (Jan, Horowitz & Peng 2000, as in R
  `leastcostpath`) divides by the **straight-line (Euclidean) O–D distance** and
  first **snaps the modelled path's endpoints to the reference O/D** so spurious
  end-cap area does not leak in (without snapping the counter-example gives 0.8;
  with it, 1.0). Now matches that definition and snapping, attributed to Jan et
  al. 1999 (Goodchild & Hunter remains the buffer-overlap citation). The result
  dict gains `straight_line_distance`; `reference_length` is retained for
  information. PDI values change for non-straight references.

- **Stochastic precision stop criterion could converge falsely.** The metric was
  a plug-in (later Jeffreys-adjusted) binomial *standard error*, which at 0 hits
  in 20 trials is only ~0.033 — below a typical `tol` of 0.05 — so a route
  sampled rarely (e.g. a 5 %-weighted cost model) could stay unobserved yet the
  loop would stop with a misleadingly deterministic map. The criterion now uses
  the **Wilson 95 % confidence-interval error on the reported fraction**
  (`core/stochastic.py::_max_ci_error`): the larger gap from each cell's reported
  `p_hat = freq/k` to either Wilson bound, `max(p_hat - lower, upper - p_hat)`.
  This measures the error on the value actually output — not the half-width
  around the interval's shifted centre, which understates it at the extremes (at
  0/40 the half-width is 0.044 but the interval still reaches 0.088). The error
  stays honestly wide where it matters (~0.161 at 0/20, ~0.088 at 0/40), so
  convergence requires enough realisations to bring each cell's **pointwise** 95%
  interval — including low-probability ones — below `tol`. This reduces the
  chance of stopping on a rare-route artefact to the chosen confidence level, but
  does not eliminate it: the intervals are **pointwise, not simultaneous** (they
  bound each cell at 95% individually, not all cells jointly — no family-wise
  correction), and repeated interim checks are not a formal confidence sequence,
  so effective coverage is looser than the nominal 95%.
- **Circuit current density produced phantom current on overlapping
  source/target.** A source that was also a grounded target had internal
  position `-1`, misdirecting its injection onto the last free node and yielding
  near-uniform current. Source = target now yields a null map.
- **Multi-criteria `out_range` accepted invalid ranges.** A minimum of `0` made
  cells impassable and a negative minimum broke the geometric mean (`log` of a
  non-positive multiplier → NaN). Both core (`core/multicriteria.py`) and the GUI
  algorithm now require `0 < lo < hi`, finite.
- **Non-finite cost-function weights were not caught.** `NaN` / `inf` slipped
  past the non-negative / positive-sum checks and surfaced as NumPy's opaque
  "Probabilities contain NaN". Rejected up front in core and the GUI with a clear
  message.
- **Llobera & Sluckin cost function over-priced descent.** The linear term used
  `abs(slope)` where the published quartic (Llobera & Sluckin 2007, Eq. 16) is
  `2.635 + 17.37·s + 42.37·s² − 21.43·s³ + 14.93·s⁴` with a *signed* `s`. The
  `abs` forced the cost minimum to flat ground and made a gentle downhill ~7×
  dearer than the paper (e.g. at s = −0.175 — the documented optimum — 7.10
  instead of 1.02), erasing the very downhill anisotropy the function exists to
  model. Now signed, so the minimum sits at s ≈ −0.175 ("easier to go slightly
  downhill"). Uphill costs are unchanged. Found by an algorithm-vs-source audit.

### Changed

- **Convergence parameters are now validated.** `stochastic_lcp` requires `tol`
  finite and `> 0`, and `min_iter` / `check_every` / `patience` to be integers
  `>= 1` (previously `check_every=0` raised `ZeroDivisionError` and `patience=0`
  could report convergence with an infinite metric).
- The precision `tol` is now interpreted as a **confidence-interval error bound**
  on the reported probability rather than a standard error — a stricter (more
  conservative) bar for the same numeric value.
- The precision criterion is now documented as a **pointwise** per-cell 95%
  interval, not a simultaneous (family-wise) guarantee across all cells.

### Documentation

Several methods were over-attributed to the literature; their docstrings now
state their true scope (no behaviour change):

- **Wheeled / pack-animal cost presets** are marked **experimental heuristics**.
  The critical-slope *concept* is from Herzog 2013 / Verhagen 2019, but the
  asymmetric thresholds and soft quadratic penalty are an Itinera construction
  (Herzog's vehicle function is symmetric; for pack animals the literature notes
  the absence of validated functions). The default thresholds are illustrative.
  The labelling is now consistent across docstrings, README, the manual, the
  REFERENCES bibliography **and the QGIS cost-function dropdown** (the two entries
  now read "… — experimental").
- **PDI citation corrected** to Jan, **Oliver** (not "Off"), Horowitz & Peng,
  **2000** (TRR 1725; the DOI record's year), bib key `jan2000`. Synchronised
  across all docs.
- **Stochastic DEM error** is documented as an Itinera implementation *in the
  spirit of* the correlated-DEM-error literature, not a reproduction: Hunter &
  Goodchild (1997) use an autoregressive model and Lewis (2021) uses filtered
  noise + sink-fill, whereas Itinera uses variogram FFT spectral simulation.
- **Multi-criteria builder** is documented as a generic Itinera heuristic (not a
  Litvine 2024 reproduction), with an explicit caveat that min–max normalisation
  makes the composite **extent-dependent**.

## [0.14.0] - 2026-06-10

### Added

- **Movement-mode cost presets** — two anisotropic critical-slope cost functions,
  `wheeled` (cart, ~8 % critical upward slope) and `pack_animal` (~25 %), where
  cost rises quadratically with grade and the uphill limit is tighter than
  downhill (Herzog 2013; Verhagen et al. 2019). They appear in every
  cost-function dropdown — ten cost functions total.
- **Accessibility / cost catchment** — a Processing algorithm (group "Cost
  surfaces") and `core/accessibility.py::accessibility` that compute the
  cost-distance (movement-potential) surface from source point(s), plus an
  optional catchment mask (the area reachable within a cost budget) and isochrone
  bands. Reuses the deterministic Dijkstra accumulation.

  Completes the Tier-1–3 methods roadmap.

## [0.13.0] - 2026-06-09

### Added

- **Convergence / stop criterion + progress reporting for the stochastic LCP.**
  The Monte-Carlo loop can stop early once the probabilistic corridor is good
  enough, instead of always running a fixed count. Two selectable criteria:
  *stabilisation* (the corridor probability map stops changing between
  checkpoints, `max|Δp| < tol`) and *precision* (every cell's probability is
  within a target binomial standard error, `max √(p(1-p)/k) < tol`). The
  *Stochastic least-cost path* algorithm gains **Maximum iterations** (the cap),
  **convergence tolerance**, **criterion** and **minimum iterations**, and logs
  the live metric per checkpoint. `stochastic_lcp` gains `tol`, `convergence`,
  `min_iter`, `check_every`, `patience`, `on_check` and `return_diagnostics`
  (with no tolerance the run is unchanged, including the RNG stream).

## [0.12.0] - 2026-06-09

### Added

- **Cost-model randomisation in the stochastic LCP** (Herzog 2022: no universal
  best cost model). The *Stochastic least-cost path* algorithm's cost function is
  now **multi-select** — each Monte-Carlo realisation samples one cost function
  from the chosen set (uniform or by comma-separated **weights**) — plus a
  **parameter-jitter** control that perturbs the Pandolf mass/load/terrain by
  ±a fraction each iteration. The probabilistic corridor now integrates
  cost-model uncertainty alongside DEM error and edge-dropping. `stochastic_lcp`
  gains `cost_fns`, `cost_weights` and `param_jitter` arguments (a single
  function with no jitter is unchanged, including the RNG stream).

## [0.11.0] - 2026-06-09

### Added

- **DEM error realisation** — a standalone Processing algorithm (group "Tools")
  that outputs one perturbed DEM, and `core/stochastic.py::simulate_error_field`
  in the library.

### Changed

- **Variogram-based DEM error fields.** The stochastic DEM-error model is now a
  true geostatistical Gaussian random field — exponential (new default),
  spherical or gaussian variogram with an optional nugget — generated by FFT
  spectral simulation (`scipy.fft`, no `gstat` dependency; Hunter & Goodchild
  1997), replacing the previous Gaussian-filter approximation. The fast Gaussian
  filter is retained as a selectable model. The *Stochastic least-cost path*
  algorithm gains **DEM error model** and **nugget** parameters; `add_dem_error`
  / `stochastic_lcp` gain `model` / `error_model` and `nugget` arguments (the
  default error model is now `"exponential"`).

## [0.10.0] - 2026-06-08

### Added

- **Multi-criteria composite friction** (Herzog 2022; Litvine et al. 2024) — a
  *Composite friction (multi-criteria)* Processing algorithm (group "Cost
  surfaces") and `core/multicriteria.py::composite_friction` that merge several
  penalty rasters (hydrology, wetness, land cover, viewshed masks) into one
  friction multiplier. Each layer is min-max normalised, optionally inverted and
  weighted, then combined by a weighted arithmetic (sum) or geometric (product)
  mean into a chosen friction range (1 neutral / >1 discourages / <1 prefers);
  NoData in any layer is impassable. The result plugs into the existing
  `multiplier` / `friction` slots of the slope and friction tools. Completes
  Tier 2 of the methods roadmap.

## [0.9.0] - 2026-06-08

### Added

- **Circuit-theory connectivity** (McRae 2008, 2012) — movement as electrical
  current flow, the random-walk complement to the LCP. Two Processing algorithms
  in a new *Connectivity* group, plus `core/circuit.py` (pure numpy/scipy):
  - **`current_density`** / *Circuit current density / pinch points* — solves the
    graph Laplacian (`Lv = i`, source injected, target grounded; one sparse LU)
    for a current-density raster, and optionally a **pinch-point** raster (high
    current within the least-cost corridor). The anisotropic conductance is
    symmetrised (`(G+Gᵀ)/2`); the docs steer users to RSP (small θ) for the
    direction-preserving current.
  - **`restoration_score`** / *Connectivity barriers / restoration (McRae 2012)*
    — a moving-window improvement map over the accumulated-cost corridor surfaces
    (vectorised with `scipy.ndimage.minimum_filter`), marking the strongest
    barriers / highest restoration benefit.

## [0.8.0] - 2026-06-08

### Added

- **Randomized Shortest Paths (RSP)** — a θ-tunable movement model that subsumes
  the whole optimal↔random axis: large θ → the least-cost path, small θ → the
  random-walk / circuit current density (Panzacchi et al. 2015; van Etten 2017).
  New `core/rsp.py::rsp_passages` (pure numpy/scipy: `W = P_ref ∘ exp(−θ·C)`,
  one sparse LU of `(I−W)` over the existing conductance matrix, expected
  passages `n_i = z_si·z_it/z_st`, free-energy distance) and a *Randomized
  shortest paths (RSP)* Processing algorithm (one origin → destination(s); a
  movement-density raster + the free-energy distance; a *Normalise costs* flag so
  θ≈1 is meaningful across cost functions, or raw gdistance-style θ when off).
  Keeps Itinera's anisotropy throughout (directed-random-walk current at θ→0).

## [0.7.1] - 2026-06-08

### Fixed

- **Buffer validation rejects non-positive distances.** `buffer_overlap` and the
  Buffer Validation algorithm now raise on a zero or negative buffer distance,
  and `buffer_overlap` rejects a non-positive explicit `step`;
  `mean_pairwise_overlap` likewise requires a positive distance. Previously a `0`
  distance collapsed the auto-step to ~epsilon, which could make the densifier
  allocate a near-unbounded number of points on long lines.

### Changed

- **Documentation brought up to date with 0.7.0.** README, the PyPI description
  (`README-pypi.md`) and the user manual now cover the eight cost functions,
  Buffer Validation and Sensitivity Analysis (previously they still listed only
  the five 0.6.x cost functions and `pdi`). README release badge → 0.7.1.

## [0.7.0] - 2026-06-08

### Added

- **Energetics cost functions** — Irmischer & Clarke (2018, GPS-calibrated
  speed), Minetti (2002, cost of transport) and load-aware Pandolf (1977) with
  the Santee/Yokota downhill correction, raising the menu to eight. The
  cost-function contract now accepts extra keyword parameters (body mass / load /
  terrain), threaded via `cost_params` through `build_conductance`,
  `build_conductance_friction` and `stochastic_lcp` and exposed on every
  conductance-building algorithm.
- **Buffer-overlap validation** (Goodchild & Hunter 1997) —
  `core/validation.py::buffer_overlap` plus `mean_pairwise_overlap`, and a
  Buffer Validation Processing algorithm producing a multi-distance similarity
  table beside the PDI.
- **Sensitivity analysis** — a Processing algorithm that sweeps the selected
  cost functions × connectivities for one origin/destination pair and outputs an
  agreement raster, a per-configuration summary table, an optional
  individual-paths layer, and a route-stability scalar.

## [0.6.1] - 2026-06-05

### Added

- **FETE optional path output.** The From-Everywhere-To-Everywhere algorithm
  can now also emit the individual least-cost paths as a line layer (one feature
  per point pair, with `from_id` / `to_id` / `cost`), in addition to the
  traversal-frequency raster. `core/fete.py::fete` gained a `return_paths` flag;
  the paths were already computed internally and are now exposed via an optional
  `FeatureSink` (`createByDefault=False`, so the raster stays the default
  output). No change to the frequency surface.

## [0.6.0] - 2026-06-04

### Added

- **`itinera` PyPI library.** The pure numpy/scipy `core/` is now also published
  as a standalone library (`pip install itinera`) from this same repo, single-
  sourced (no file moves): `pyproject.toml` (hatchling) maps `core/` to the
  import package `itinera`, excludes the GDAL-only `raster_io.py`, and reads the
  version from `metadata.txt`. Public API re-exported from `core/__init__.py`;
  built/published by `.github/workflows/publish.yml` via PyPI Trusted Publishing
  on GitHub release. Library README in `README-pypi.md`. The QGIS plugin and its
  packaging are unchanged.

## [0.5.9] - 2026-06-04

### Changed

- **flake8 is now a real CI check.** Added `flake8` to `requirements-dev.txt`
  and a `lint` job to the CI workflow. Set `max-line-length = 88` (Black's
  default) in `setup.cfg` and removed two unused `numpy` imports in the tests so
  the suite lints clean.
- The plugin zip now also excludes the maintainer/dev-only files `CLAUDE.md`,
  `setup.cfg`, `pytest.ini` and `requirements-dev.txt` (documented in
  `PUBLISHING.md`).

## [0.5.8] - 2026-06-04

### Fixed

- **QGIS 4 / Qt6 runtime crashes from Qt-native unscoped enums** (Qt6 removed
  the unscoped forms; QGIS keeps its *own* enums but not Qt's):
  - The interactive **settings dialog** raised
    `AttributeError: ... 'QDialogButtonBox' has no attribute 'Ok'`. Switched to
    the scoped `QDialogButtonBox.StandardButton.Ok/Cancel` (works on Qt5 & Qt6).
  - The **LCP** output built fields with `QVariant.Int`/`QVariant.Double`, which
    PyQt6 no longer exposes. Now version-branched: `QMetaType.Type.*` on Qt6
    (QGIS 4), `QVariant.*` on Qt5 (QGIS 3).
  Verified on QGIS 3.28 and QGIS 4.0.

## [0.5.7] - 2026-06-04

### Changed

- Removed unused imports flagged by flake8 (F401) across the algorithm wrappers
  and the map tool. Added a `setup.cfg` flake8 config that ignores W503/W504
  (mutually exclusive line-break-around-operator rules; we follow PEP 8's
  break-before-operator style). No behaviour change.

## [0.5.6] - 2026-06-04

### Fixed

- **QGIS 4 marked the plugin incompatible.** Without a `qgisMaximumVersion`,
  QGIS assumes a `<major>.99` maximum — i.e. 3.99 — so QGIS 4.0 refused to load
  it despite the code being Qt6-ready. Set `qgisMaximumVersion=4.99`. Verified
  loading and the settings dialog on QGIS 4.0.

## [0.5.5] - 2026-06-04

### Documentation

- Added QGIS 3.28+/4.0 and Qt 5/6 compatibility badges to the README.

## [0.5.4] - 2026-06-04

### Fixed

- **QGIS 4 / Qt6 compatibility.** The interactive-tool settings dialog called
  `QDialog.exec_()`, which PyQt6 (QGIS 4.0) removed — it would have raised
  `AttributeError` on QGIS 4. Switched to `exec()`, which works on both PyQt5
  (QGIS 3) and PyQt6 (QGIS 4). All Qt access already routes through the
  `qgis.PyQt` compatibility layer; the numpy/scipy core is Qt-independent.
  Remaining deprecated-but-working items (unscoped enums, `QVariant` field
  types) are left until QGIS 3.x support is dropped.

## [0.5.3] - 2026-06-04

### Added

- A distinct **gear icon** for the "Interactive LCP settings…" toolbar/menu
  button (`icon_settings.png`), so it reads as settings rather than reusing the
  least-cost-path icon of the interactive tool button.

## [0.5.2] - 2026-06-04

### Fixed

- Replaced the blank 16×16 placeholder plugin icon with a real, visible 48×48
  icon (a least-cost path over terrain). The two interactive-tool buttons
  previously rendered as empty/invisible buttons on the Plugins toolbar and were
  effectively impossible to find.

### Documentation

- Clarified in the README and manual that the interactive tool and its settings
  live on the QGIS **Plugins toolbar** (and under *Plugins → Itinera*), with how
  to show that toolbar.

## [0.5.1] - 2026-06-04

### Documentation

- Added status badges to the README (CI, latest release, MIT licence,
  QGIS ≥ 3.28, Python 3.9+, numpy/scipy/GDAL).
- Clarified that the post-roadmap directions are built as needed and in response
  to user feedback, not committed milestones.
- Removed the internal `PUBLISHING.md` link from the README and excluded
  `PUBLISHING.md` from the packaged plugin zip (maintainer-only).

No code changes — the runtime is identical to 0.5.0.

## [0.5.0] - 2026-06-04

### Added

- **Resample DEM (block mean)** Processing algorithm + `core/resample.py`
  (NoData-aware integer downsampling) — cuts the cell count by `factor²` to fit
  large DEMs in memory when clipping isn't an option.
- **Memory pre-flight warning.** The conductance-building algorithms (slope &
  friction cost surface, LCP, LCC, FETE, stochastic LCP) estimate the matrix RAM
  (`core/memory.py`) and warn above ~4M cells, pointing to clipping or the
  resample tool.

### Documentation

- Added a **user manual** (`docs/MANUAL.md`) — concepts, a per-algorithm guide
  with parameters, a worked example, performance/memory notes and
  troubleshooting — plus **`docs/REFERENCES.md`** and **`docs/references.bib`**
  with the (verified) literature behind each cost function and method.
- Corrected the stochastic-LCP citation from "Lewis 2023" to **Lewis 2021**
  (J. Archaeol. Method Theory 28: 911–924).

### Fixed

- `stochastic_lcp` now raises `ValueError` for `n_iter < 1` instead of dividing
  by zero (the Processing algorithm already enforced a minimum of 1, but a
  direct core call could trigger it).

## [0.4.0] - 2026-06-04

### Added

- **Interactive LCP tool settings.** The two-click map tool is no longer
  hard-wired to Tobler + 8-neighbour: a new "Interactive LCP settings…"
  toolbar/menu action opens a dialog (`gui/settings_dialog.py`) to pick the cost
  function and neighbourhood, matching the Processing algorithms. The graph
  cache is invalidated when the settings change and reused otherwise.

## [0.3.0] - 2026-06-04

### Added

- **Stochastic least-cost path** (Lewis 2021) — `core/stochastic.py` and the
  "Stochastic least-cost path (probabilistic corridor)" Processing algorithm.
  Runs N Monte-Carlo realisations, each optionally adding a spatially-correlated
  DEM error (`add_dem_error`: white noise smoothed with `scipy.ndimage.
  gaussian_filter` to an autocorrelation range, rescaled to a target vertical
  RMSE) and/or randomly dropping a fraction of edges
  (`add_global_stochasticity`), then accumulating how often each cell lies on
  the least-cost path → a probabilistic corridor in [0, 1]. Supports the
  optional barrier/multiplier raster and a random seed for reproducibility.
  Reuses `build_conductance` + `least_cost_path` (no duplicated path logic).

## [0.2.2] - 2026-06-04

### Fixed

- **`xy_to_rowcol` off-by-one for points west/north of the raster.** Index
  conversion now uses `math.floor` instead of `int` (which truncates toward
  zero), so coordinates just outside the raster to the west or north map to -1
  rather than being wrongly reported as row/column 0 (inside the grid). The
  arithmetic moved to the GUI-free `core/grid_align.py::xy_to_rowcol` and is
  unit-tested for just-outside coordinates; `RasterGrid` delegates to it.

## [0.2.1] - 2026-06-04

### Fixed

- **CRS handling for point inputs.** Point/origin/destination layers are now
  transformed into the DEM CRS before being mapped to grid cells, in all
  point-based algorithms (slope & friction cost surface, LCP, LCC, FETE) and in
  the interactive map tool (canvas/project CRS → DEM CRS). Previously, layers in
  a different CRS than the DEM produced wrong cells or spurious "outside DEM"
  errors. PDI validation likewise reprojects the reference line to the modelled
  line's CRS.
- **Real raster alignment checks.** Optional barrier/multiplier and friction
  DEM rasters are validated against the DEM's CRS and full geotransform (extent,
  resolution, origin), not just pixel count — so a same-sized but shifted /
  differently-resolved / differently-projected raster is rejected instead of
  silently mis-overlaid.
- **Raster regularity validation.** `RasterGrid.from_path` now rejects rotated
  or non-square-pixel rasters with a clear error instead of computing wrong
  row/col indices.

### Changed

- Documented the Path Deviation Index's limitations (the shoelace area is only
  meaningful for similar, roughly parallel, non-crossing lines) in
  `core/validation.py` and the algorithm help.
- New GUI-free `core/grid_align.py` (regularity/alignment helpers, unit-tested)
  and shared `algorithms/_points.py` / `algorithms/_raster_params.py` helpers;
  removed the duplicated point-to-node code across the algorithm wrappers.
- `PUBLISHING.md` build/upload steps are now version-neutral (derive the version
  from `metadata.txt`).

## [0.2.0] - 2026-06-04

### Added

- **Barrier / multiplier raster** — an optional per-cell raster on the slope
  cost path (`core/conductance.py::build_conductance(..., multiplier=...)`).
  Edge cost is multiplied by the mean of the two cells' values (>1 discourages,
  <1 prefers, e.g. known roads); NoData or ≤0 cells are impassable (cliffs, deep
  wadis). Exposed as an optional parameter on the Slope cost surface, LCP,
  Corridor (LCC) and FETE algorithms, with a shared
  `algorithms/_raster_params.py` helper enforcing same-grid alignment.

## [0.1.0] - 2026-06-04

Initial release. A from-scratch QGIS reimplementation of the core ideas of the
R package `leastcostpath` for anisotropic archaeological movement modelling,
built purely on the geostack bundled with QGIS (numpy / scipy / GDAL) — no
external pip dependencies.

### Added

- **Slope cost surface** (Processing): accumulated least-cost surface from a DEM
  and source point(s), with selectable cost function and neighbourhood.
- **Friction cost surface** (Processing): cost surface from an arbitrary friction
  raster (vegetation, wadis, geology). Isotropic (`mean(friction) × distance`)
  or, with an optional DEM, combined anisotropic mode where friction acts as a
  dimensionless multiplier on the slope cost. Non-positive/NoData friction is
  treated as impassable.
- **Least-cost path** (Processing): anisotropic LCP from one origin to one or
  more destinations, output as a line layer with accumulated cost per path.
- **Least-cost corridor / LCC** (Processing): sum of two accumulated surfaces,
  the second grown on the transposed graph for correct anisotropy.
- **From-Everywhere-To-Everywhere / FETE** (Processing): all-pairs LCP traversal
  frequency (White & Barber 2012).
- **PDI validation** (Processing): Path Deviation Index between a modelled and a
  reference polyline.
- **Interactive two-click LCP** map tool (Tobler, 8-neighbour).
- Cost functions: Tobler (on/off-path), Herzog, Naismith, Llobera & Sluckin.
- Anisotropic conductance builder: one node per cell, 4/8/16 neighbourhoods,
  directional (asymmetric) sparse cost matrix solved with
  `scipy.sparse.csgraph.dijkstra`.
- Packaged pytest suite for the GUI-free `core/` layer plus a CI workflow.
- MIT licence.

[Unreleased]: https://github.com/leiverkus/itinera/compare/v0.22.2...HEAD
[0.22.2]: https://github.com/leiverkus/itinera/compare/v0.22.1...v0.22.2
[0.22.1]: https://github.com/leiverkus/itinera/compare/v0.22.0...v0.22.1
[0.22.0]: https://github.com/leiverkus/itinera/compare/v0.21.0...v0.22.0
[0.21.0]: https://github.com/leiverkus/itinera/compare/v0.20.0...v0.21.0
[0.20.0]: https://github.com/leiverkus/itinera/compare/v0.19.1...v0.20.0
[0.19.1]: https://github.com/leiverkus/itinera/compare/v0.19.0...v0.19.1
[0.19.0]: https://github.com/leiverkus/itinera/compare/v0.18.0...v0.19.0
[0.18.0]: https://github.com/leiverkus/itinera/compare/v0.17.2...v0.18.0
[0.17.2]: https://github.com/leiverkus/itinera/compare/v0.17.1...v0.17.2
[0.17.1]: https://github.com/leiverkus/itinera/compare/v0.17.0...v0.17.1
[0.17.0]: https://github.com/leiverkus/itinera/compare/v0.16.1...v0.17.0
[0.16.1]: https://github.com/leiverkus/itinera/compare/v0.16.0...v0.16.1
[0.16.0]: https://github.com/leiverkus/itinera/compare/v0.15.0...v0.16.0
[0.15.0]: https://github.com/leiverkus/itinera/compare/v0.14.2...v0.15.0
[0.14.2]: https://github.com/leiverkus/itinera/compare/v0.14.1...v0.14.2
[0.14.1]: https://github.com/leiverkus/itinera/compare/v0.14.0...v0.14.1
[0.14.0]: https://github.com/leiverkus/itinera/compare/v0.13.0...v0.14.0
[0.13.0]: https://github.com/leiverkus/itinera/compare/v0.12.0...v0.13.0
[0.12.0]: https://github.com/leiverkus/itinera/compare/v0.11.0...v0.12.0
[0.11.0]: https://github.com/leiverkus/itinera/compare/v0.10.0...v0.11.0
[0.10.0]: https://github.com/leiverkus/itinera/compare/v0.9.0...v0.10.0
[0.9.0]: https://github.com/leiverkus/itinera/compare/v0.8.0...v0.9.0
[0.8.0]: https://github.com/leiverkus/itinera/compare/v0.7.1...v0.8.0
[0.7.1]: https://github.com/leiverkus/itinera/compare/v0.7.0...v0.7.1
[0.7.0]: https://github.com/leiverkus/itinera/compare/v0.6.1...v0.7.0
[0.6.1]: https://github.com/leiverkus/itinera/compare/v0.6.0...v0.6.1
[0.6.0]: https://github.com/leiverkus/itinera/compare/v0.5.9...v0.6.0
[0.5.9]: https://github.com/leiverkus/itinera/compare/v0.5.8...v0.5.9
[0.5.8]: https://github.com/leiverkus/itinera/compare/v0.5.7...v0.5.8
[0.5.7]: https://github.com/leiverkus/itinera/compare/v0.5.6...v0.5.7
[0.5.6]: https://github.com/leiverkus/itinera/compare/v0.5.5...v0.5.6
[0.5.5]: https://github.com/leiverkus/itinera/compare/v0.5.4...v0.5.5
[0.5.4]: https://github.com/leiverkus/itinera/compare/v0.5.3...v0.5.4
[0.5.3]: https://github.com/leiverkus/itinera/compare/v0.5.2...v0.5.3
[0.5.2]: https://github.com/leiverkus/itinera/compare/v0.5.1...v0.5.2
[0.5.1]: https://github.com/leiverkus/itinera/compare/v0.5.0...v0.5.1
[0.5.0]: https://github.com/leiverkus/itinera/compare/v0.4.0...v0.5.0
[0.4.0]: https://github.com/leiverkus/itinera/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/leiverkus/itinera/compare/v0.2.2...v0.3.0
[0.2.2]: https://github.com/leiverkus/itinera/compare/v0.2.1...v0.2.2
[0.2.1]: https://github.com/leiverkus/itinera/compare/v0.2.0...v0.2.1
[0.2.0]: https://github.com/leiverkus/itinera/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/leiverkus/itinera/releases/tag/v0.1.0
