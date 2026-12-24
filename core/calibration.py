# -*- coding: utf-8 -*-
"""Calibrate a cost model against known route legs by grid search.

Where no validated cost function exists for a mode of travel, the cost
parameters can be tuned until least-cost paths reproduce known routes, and then
tested on routes not used for tuning. Manière, Crépy & Redon (2021, JCAA 4(1))
did this by hand ("a process of trial and error") for camel caravans, with 56
training and 50 validation legs from historical itineraries. This module
automates it: every combination of the candidate values is scored on the
training legs, the candidates are ranked by a fit metric, and the same metric
is reported on the validation legs, which play no part in the ranking.

Calibrated parameters can be

* numeric cost-function parameters (``critical_slope``, ``critical_up``,
  ``critical_down``, ``mass``, ``load``, ``terrain``, ``velocity``) and the
  maximum slope ``max_slope`` (rise/run), which holds for every cost function,
* the weights ``w1``, ``w2``, … of penalty rasters combined additively
  (``1 + sum w_i (r_i - neutral_i)``, see :mod:`core.multicriteria`), and
* the cost function itself (``cost_fn``, by registry key).

**Caveat — overfitting.** The best training fit is chosen from many
candidates, so its training score is optimistic. Judge the model on the
validation legs, keep the grid small and the legs representative, and treat
the calibrated values as relative weights for the region and data they were
fitted to (Manière et al. 2021: they "cannot be reused outside the environment
in which they were established").

**Caveat — a best candidate is not yet a distinguishable one.** Time- and
energy-minimising functions often give paths as different within a group as
across groups (Lewis 2024, pp. 863–866), so a narrow first place says little.
:func:`separability` resamples the legs and marks the candidates that they
cannot tell from the best one; :func:`open_hypotheses` names what remains
possible. Neither affects the ranking.

**Caveat — one DEM.** With few legs the ranking can depend on details of the
elevation model. Pass ``variants`` to :func:`calibrate` to repeat it over
several DEMs (:mod:`core.dem_variants`).

Pure numpy/scipy — GUI-free, like the rest of ``core/``.
"""

import itertools
import re

import numpy as np

from . import cost_functions as cf
from .conductance import build_conductance
from .dem_variants import _variant_legs, first_shares, spread
from .lcp import least_cost_paths
from .multicriteria import composite_friction
from .validation import leg_metrics, summarise

NUMERIC_PARAMS = ("critical_slope", "critical_up", "critical_down",
                  "mass", "load", "terrain", "velocity", "max_slope")
MAX_CANDIDATES = 1000

# objective -> (metric key in leg_metrics, True if larger is better)
OBJECTIVES = {
    "nda": ("nda_m", False),
    "pdi": ("pdi", False),
    "overlap": ("overlap_pct", True),
}

# Separability test: resamples, seed, interval and fewest independent units.
N_RESAMPLES = 1000
RESAMPLE_SEED = 1
INTERVAL = (5.0, 95.0)
MIN_UNITS = 6

_WEIGHT = re.compile(r"^w([1-9][0-9]*)$")


class CalibrationError(ValueError):
    """Raised for an unusable grid specification or leg set."""


# --- parameter grid ----------------------------------------------------------

def parse_grid_spec(text, *, n_layers=0):
    """Parse ``"key = v1, v2, …; key2 = …"`` into ``{key: [values]}``.

    Entries are separated by ``;`` or new lines. Allowed keys: the numeric
    cost parameters in :data:`NUMERIC_PARAMS`, ``w1`` … ``w<n_layers>`` (penalty
    layer weights, > 0) and ``cost_fn`` (registry keys). Unknown keys are
    rejected, so a typo cannot silently drop out of the calibration.
    """
    spec = {}
    if not text or not text.strip():
        raise CalibrationError("the parameter grid is empty")
    for raw in re.split(r"[;\n]", text):
        entry = raw.split("#", 1)[0].strip()
        if not entry:
            continue
        if "=" not in entry:
            raise CalibrationError("expected 'key = value, value', got %r"
                                   % entry)
        key, values = (p.strip() for p in entry.split("=", 1))
        if key in spec:
            raise CalibrationError("%r is given twice" % key)
        tokens = [v.strip() for v in values.split(",") if v.strip()]
        if not tokens:
            raise CalibrationError("no values for %r" % key)
        if key == "cost_fn":
            bad = [t for t in tokens if t not in cf.COST_FUNCTIONS]
            if bad:
                raise CalibrationError(
                    "unknown cost function(s) %s; use registry keys: %s"
                    % (", ".join(bad), ", ".join(cf.COST_FUNCTION_KEYS)))
            spec[key] = tokens
            continue
        m = _WEIGHT.match(key)
        if m:
            if int(m.group(1)) > n_layers:
                raise CalibrationError(
                    "%s refers to penalty layer %s, but %d layer(s) are given"
                    % (key, m.group(1), n_layers))
        elif key not in NUMERIC_PARAMS:
            raise CalibrationError(
                "unknown parameter %r; allowed: %s, w1…w<n> (penalty layer "
                "weights) and cost_fn" % (key, ", ".join(NUMERIC_PARAMS)))
        try:
            nums = [float(t) for t in tokens]
        except ValueError:
            raise CalibrationError("values for %r must be numbers (decimal "
                                   "point): %r" % (key, values))
        if not all(np.isfinite(nums)) or any(v <= 0 for v in nums):
            raise CalibrationError("values for %r must be finite and > 0"
                                   % key)
        spec[key] = nums
    if not spec:
        raise CalibrationError("the parameter grid is empty")
    return spec


def expand_grid(spec, *, max_candidates=MAX_CANDIDATES):
    """Cartesian product of the grid as a list of ``{key: value}`` dicts."""
    keys = list(spec)
    n = int(np.prod([len(spec[k]) for k in keys]))
    if n > max_candidates:
        raise CalibrationError(
            "the grid has %d combinations (> %d); use fewer values per "
            "parameter" % (n, max_candidates))
    return [dict(zip(keys, combo))
            for combo in itertools.product(*(spec[k] for k in keys))]


def describe(candidate):
    """Readable one-line form, e.g. ``critical_slope=0.08, w1=2``."""
    return ", ".join("%s=%s" % (k, ("%g" % v) if isinstance(v, float) else v)
                     for k, v in candidate.items())


# --- legs ------------------------------------------------------------------

def nodes_to_xy(nodes, n_cols, gt):
    """Node indices -> (N, 2) map coordinates of the cell centres.

    ``gt`` is a GDAL geotransform (north-up, unrotated).
    """
    rows, cols = np.divmod(np.asarray(nodes, dtype=np.int64), n_cols)
    return np.column_stack([gt[0] + (cols + 0.5) * gt[1],
                            gt[3] + (rows + 0.5) * gt[5]]).astype(float)


def evaluate_legs(matrix, legs, n_cols, gt, buffer_distance):
    """Least-cost path and fit metrics for every leg on one matrix.

    ``legs`` is a list of dicts with ``start`` / ``end`` node indices and
    ``ref`` (Nx2 reference coordinates in the DEM's CRS). Returns one entry per
    leg: ``{"nodes", "cost", "xy", "metrics"}``, or ``None`` where no path
    exists. Legs with the same start share one Dijkstra run.
    """
    out = [None] * len(legs)
    by_start = {}
    for i, leg in enumerate(legs):
        by_start.setdefault(leg["start"], []).append(i)
    for start, members in by_start.items():
        found = least_cost_paths(matrix, start,
                                 [legs[i]["end"] for i in members])
        for i, (nodes, cost) in zip(members, found):
            if not nodes:
                continue
            xy = nodes_to_xy(nodes, n_cols, gt)
            out[i] = {"nodes": nodes, "cost": float(cost), "xy": xy,
                      "metrics": leg_metrics(xy, legs[i]["ref"],
                                             buffer_distance)}
    return out


# --- calibration --------------------------------------------------------------

def calibrate(dem, gt, cost_fn, legs, grid, *, base_params=None,
              neighbours=8, multiplier=None, penalty_layers=None,
              objective="nda", buffer_distance=100.0, progress=None,
              variants=None, n_variants=0, neutral=None):
    """Grid-search the cost model against reference legs.

    Parameters
    ----------
    dem : 2D float array (NoData = NaN); gt : its GDAL geotransform.
    cost_fn : the cost function or its name, for candidates that have no
        ``cost_fn`` of their own in the grid.
    legs : list of ``{"start", "end", "ref", "set"}`` dicts, ``set`` being
        ``"train"`` or ``"valid"``. Only training legs rank the candidates.
        An optional ``unit`` (e.g. the road's name) marks legs that are not
        independent of each other, such as stages of one road or the two
        directions of one leg; the separability test resamples them together.
    grid : list of candidate dicts (from :func:`expand_grid`).
    base_params : cost parameters that are not calibrated (e.g. a formula or
        table, or fixed Pandolf values); the candidate's values override them.
    multiplier : optional fixed multiplier raster, applied on top.
    penalty_layers : optional list of rasters combined additively with the
        candidate's weights ``w1``, ``w2``, … (default 1).
    neutral : value of the penalty layers that means "no extra cost", one
        number or one per layer (default 0). A wrong one is absorbed by the
        weights: the fit can be perfect and the weight still wrong.
    objective : ``"nda"`` (median normalized deviation area in metres, lower
        is better), ``"pdi"`` (median PDI in metres, lower) or ``"overlap"``
        (median buffer overlap in %, higher). Ties on the median are broken by
        the mean.
    variants : optional iterable of DEM variants (see
        :mod:`core.dem_variants`). Every candidate is also scored on each of
        them, and the candidates are then ranked by the **mean over the
        variants of the training median** instead of by ``dem`` alone.
    n_variants : number of variants, for the progress fraction only.

    Returns
    -------
    list of result dicts, best first: ``{"rank", "params", "label", "train",
    "valid", "train_legs", "valid_legs", "variants", "separability"}``;
    ``train`` / ``valid``
    are :func:`core.validation.summarise` dicts of the objective metric on
    ``dem`` plus ``missing`` (legs without a path) and the medians of the other
    metrics. Candidates leaving a training leg without a path (with variants:
    in any of them) rank last. Only the best candidate keeps its per-leg paths
    on ``dem`` (``train_legs`` / ``valid_legs``); the others have ``None``
    there, to bound memory.

    ``variants`` is ``None`` without variants, else ``{"n", "train", "valid"}``
    where both sets hold the spread of the median over the variants (``mean``,
    ``median``, ``p05``, ``p95``), ``mean_of_means``, ``missing`` (leg results
    without a path, summed over the variants) and ``first`` (share of the
    variants in which the candidate is the best one on that set; ties are
    shared; NaN without legs).

    ``separability`` holds for ``train`` and ``valid`` whether the legs of that
    set can tell the candidate from the set's best one, see
    :func:`separability`. On the validation legs the best one need not be the
    candidate ranked first.
    """
    if objective not in OBJECTIVES:
        raise CalibrationError("objective must be one of %s"
                               % (sorted(OBJECTIVES),))
    metric, larger_better = OBJECTIVES[objective]
    train = [leg for leg in legs if leg.get("set", "train") == "train"]
    valid = [leg for leg in legs if leg.get("set") == "valid"]
    if not train:
        raise CalibrationError("no training legs")
    if not grid:
        raise CalibrationError("no candidates")
    for cand in grid:                        # before any candidate is run
        mass = cand.get("mass", (base_params or {}).get("mass"))
        if mass is not None and cf.resolve_cost_fn(
                cand.get("cost_fn", cost_fn)) is cf.pandolf:
            try:
                cf.check_pandolf_mass(mass)
            except ValueError as exc:
                raise CalibrationError("%s: %s" % (describe(cand), exc))
    total = len(grid) * (1 + n_variants)
    done = 0

    def step():
        if progress:
            progress(min(done / total, 1.0))

    def score(cand, dem_, gt_, train_, valid_, mult, layers):
        matrix = _candidate_matrix(
            dem_, abs(float(gt_[1])), cost_fn, cand, base_params,
            neighbours, mult, layers, neutral)
        cols = dem_.shape[1]
        return (evaluate_legs(matrix, train_, cols, gt_, buffer_distance),
                evaluate_legs(matrix, valid_, cols, gt_, buffer_distance))

    results = []
    values = {"train": [], "valid": []}      # [candidate][DEM] -> per-leg fit
    for cand in grid:
        tr, va = score(cand, dem, gt, train, valid, multiplier, penalty_layers)
        results.append({
            "params": cand, "label": describe(cand),
            "train": _summary(tr, metric), "valid": _summary(va, metric),
            "train_legs": tr, "valid_legs": va, "variants": None,
        })
        values["train"].append([_values(tr, metric)])
        values["valid"].append([_values(va, metric)])
        done += 1
        step()

    if variants is not None:
        values = {name: [[] for _ in grid] for name in values}
        runs = []           # runs[variant][candidate] = (train, valid) summary
        for variant in variants:
            vgt = variant.get("gt", gt)
            vlegs = _variant_legs(variant, legs)
            # split by the main legs' set, so both lists keep their order
            vtrain = [v for v, leg in zip(vlegs, legs)
                      if leg.get("set", "train") == "train"]
            vvalid = [v for v, leg in zip(vlegs, legs)
                      if leg.get("set") == "valid"]
            row = []
            for k, cand in enumerate(grid):
                tr, va = score(
                    cand, variant["dem"], vgt, vtrain, vvalid,
                    variant.get("multiplier", multiplier),
                    variant.get("penalty_layers", penalty_layers))
                row.append((_summary(tr, metric), _summary(va, metric)))
                values["train"][k].append(_values(tr, metric))
                values["valid"][k].append(_values(va, metric))
                done += 1
                step()
            runs.append(row)
        if not runs:
            raise CalibrationError("no DEM variants")
        _add_variant_stats(results, runs, bool(valid), larger_better)

    def sort_key(r, name="train"):
        if r["variants"] is None:
            return _rank_key(r[name], larger_better)
        t = r["variants"][name]
        return _rank_key({"missing": t["missing"], "n": t["n"],
                          "median": t["mean"], "mean": t["mean_of_means"]},
                         larger_better)

    for r in results:
        r["separability"] = {}
    for name, subset in (("train", train), ("valid", valid)):
        keys = [sort_key(r, name) for r in results]
        tests = separability(
            values[name], keys.index(min(keys)),
            units=[leg.get("unit") for leg in subset],
            incomplete=[key[0] for key in keys], larger_better=larger_better)
        for r, test in zip(results, tests):
            r["separability"][name] = test

    results.sort(key=sort_key)
    for i, r in enumerate(results, start=1):
        r["rank"] = i
        if i > 1:                     # keep the paths of the best only
            r["train_legs"] = r["valid_legs"] = None
    return results


def _candidate_matrix(dem, cellsize, cost_fn, cand, base_params,
                      neighbours, multiplier, penalty_layers, neutral=None):
    """Conductance matrix of one candidate's cost model."""
    params = dict(base_params or {})
    layers = list(penalty_layers or [])
    weights = [1.0] * len(layers)
    for key, value in cand.items():
        if key == "cost_fn":
            cost_fn = value
        elif _WEIGHT.match(key):
            weights[int(key[1:]) - 1] = float(value)
        else:
            params[key] = float(value)
    mult = None
    if layers:
        mult = composite_friction(layers, weights=weights, method="additive",
                                  neutral=neutral)
    if multiplier is not None:
        mult = multiplier if mult is None else mult * multiplier
    return build_conductance(
        dem, cellsize, cost_fn, neighbours=neighbours,
        multiplier=mult, cost_params=params)[0]


def _rank_key(summary, larger_better):
    """Sort key of a leg-set summary (smaller = better).

    Complete candidates first, then the median, then the mean as a tie-break:
    medians tie easily when most legs already fit, and the mean still separates
    a model that misses a few legs badly.
    """
    complete = summary["missing"] == 0 and summary["n"] > 0
    keys = []
    for value in (summary["median"], summary["mean"]):
        if not np.isfinite(value):
            value = np.inf
        elif larger_better:
            value = -value
        keys.append(value)
    return (not complete, keys[0], keys[1])


def _add_variant_stats(results, runs, has_valid, larger_better):
    """Fill ``variants`` of every result from ``runs[variant][candidate]``."""
    for r in results:
        r["variants"] = {"n": len(runs)}
    for j, name in enumerate(("train", "valid")):
        shares = [[float("nan")] * len(results)]
        if name == "train" or has_valid:
            shares = [first_shares([_rank_key(c[j], larger_better)
                                    for c in row]) for row in runs]
        for k, r in enumerate(results):
            summaries = [row[k][j] for row in runs]
            s = spread([x["median"] for x in summaries])
            s["mean_of_means"] = spread([x["mean"] for x in summaries])["mean"]
            s["missing"] = sum(x["missing"] for x in summaries)
            s["first"] = float(np.mean([row[k] for row in shares]))
            r["variants"][name] = s


def _summary(results, metric):
    s = summarise([r["metrics"][metric] for r in results if r is not None])
    s["missing"] = sum(1 for r in results if r is None)
    for key in ("nda_m", "pdi", "overlap_pct", "length_diff", "max_dev_m"):
        s["median_" + key] = summarise(
            [r["metrics"][key] for r in results if r is not None])["median"]
    return s


def _values(results, metric):
    """The fit metric per leg, NaN where no path exists."""
    return [float("nan") if r is None else r["metrics"][metric]
            for r in results]


# --- can the legs tell the candidates apart? -------------------------------

def separability(values, best, *, units=None, incomplete=None,
                 larger_better=False):
    """Can the legs tell each candidate from the best one?

    Paired bootstrap: the legs are drawn with replacement, and every time the
    median fit of the candidate is compared with that of the best one on the
    same legs. A candidate is *separable* if it is worse over the whole 90 %
    interval of that difference. Otherwise another sample of legs could have
    put it first.

    Parameters
    ----------
    values : fit per candidate, DEM and leg (``values[candidate][dem][leg]``),
        NaN without a path. With several DEMs the mean of their medians is
        compared, as in the ranking.
    best : index of the best candidate.
    units : one label per leg; legs with the same label are drawn together.
        ``None`` or ``""`` makes a leg a unit of its own.
    incomplete : per candidate, whether it left a leg without a path. The
        ranking puts such candidates behind every complete one, so they count
        as separable from a complete best candidate without a test.

    Returns
    -------
    list of ``{"separable", "best", "diff", "low", "high", "n_units"}``, one
    per candidate. ``diff`` is how much worse the candidate is, ``low`` /
    ``high`` its 90 % interval. ``separable`` is ``None`` for the best
    candidate itself and where fewer than :data:`MIN_UNITS` units are left:
    an interval from so few draws would mean nothing.

    The best candidate is chosen on the same legs, so with many candidates the
    intervals are somewhat optimistic. "Not separable" does not mean "equally
    good", only that these legs do not decide.
    """
    values = np.asarray(values, dtype=float)
    if larger_better:
        values = -values
    n_legs = values.shape[2]
    units = list(units) if units is not None else [None] * n_legs
    # A leg without a label gets a label no text can equal.
    units = np.unique([("0:%d" % i) if u is None or u == "" else "1:%s" % u
                       for i, u in enumerate(units)],
                      return_inverse=True)[1] if n_legs else np.zeros(0, int)
    incomplete = incomplete or [False] * len(values)
    finite = np.isfinite(values).all(axis=1)
    draws = {}                         # usable legs -> draws per leg
    nan = float("nan")
    out = []
    for k, cand in enumerate(values):
        use = finite[k] & finite[best]
        test = {"separable": None, "best": k == best, "diff": nan, "low": nan,
                "high": nan, "n_units": len(np.unique(units[use]))}
        out.append(test)
        if use.any():
            once = np.ones((1, int(use.sum())), dtype=np.int64)
            test["diff"] = float(
                (_resampled_median(cand[:, use], once)
                 - _resampled_median(values[best][:, use], once))[0])
        if k == best:
            continue
        if incomplete[k] and not incomplete[best]:
            test["separable"] = True
            continue
        if test["n_units"] < MIN_UNITS:
            continue
        key = use.tobytes()
        if key not in draws:
            counts = _draw_units(units[use])
            draws[key] = counts, _resampled_median(values[best][:, use],
                                                   counts)
        counts, reference = draws[key]
        low, high = np.percentile(
            _resampled_median(cand[:, use], counts) - reference, INTERVAL)
        test["low"], test["high"] = float(low), float(high)
        # Round-off between candidates with the same paths is no difference.
        scale = float(np.abs(values[best][:, use]).max())
        test["separable"] = bool(low > 1e-9 * scale)
    return out


def _draw_units(units):
    """How often each leg is drawn, one row per resample."""
    labels, index = np.unique(units, return_inverse=True)
    rng = np.random.default_rng(RESAMPLE_SEED)
    n = len(labels)
    counts = rng.multinomial(n, np.full(n, 1.0 / n), size=N_RESAMPLES)
    return counts[:, index]


def _resampled_median(values, counts):
    """Median per row of ``counts`` (how often each leg is drawn), averaged
    over the DEMs (rows of ``values``)."""
    total = counts.sum(axis=1)
    rows = np.arange(len(counts))
    out = np.zeros(len(counts))
    for v in values:
        order = np.argsort(v)
        upto = np.cumsum(counts[:, order], axis=1)
        for position in ((total - 1) // 2, total // 2):
            at = np.argmax(upto > position[:, None], axis=1)
            out += 0.5 * v[order][at][rows]
    return out / len(values)


def open_hypotheses(results, *, name="train", cost_fn=None):
    """What the legs of one set leave open, from :func:`calibrate` results.

    ``name`` is ``"train"`` or ``"valid"``; ``cost_fn`` the cost function
    (or its name) of candidates without one of their own. Returns ``None`` if there
    is nothing to compare (one candidate, no legs, or no candidate with a path
    on any of them), else a dict:

    * ``testable``: False if the legs are too few for the test,
    * ``n_units``: independent units among the legs,
    * ``best``: label of the set's best candidate,
    * ``n_open`` / ``n_total``: candidates not separable from it (itself
      included) and candidates in all,
    * ``n_no_path``: candidates separated only because they leave legs without
      a path; no interval was computed for them,
    * ``groups``: their groups in ``COST_FUNCTION_GROUPS``, sorted,
    * ``ranges``: ``{parameter: (lowest, highest)}`` among them, for the
      numeric parameters that were varied.
    """
    # Any candidate counts, not only the training winner: it can miss every
    # validation leg that others reach. With DEM variants, they are compared.
    if len(results) < 2 or not any(
            (r[name] if r["variants"] is None else r["variants"][name])["n"]
            for r in results):
        return None
    tests = [r["separability"][name] for r in results]
    best = next(i for i, t in enumerate(tests) if t["best"])
    still = [r["params"] for r, t in zip(results, tests) if not t["separable"]]
    ranges = {}
    for key in results[0]["params"]:
        if key != "cost_fn" and len({r["params"][key] for r in results}) > 1:
            found = [p[key] for p in still]
            ranges[key] = (min(found), max(found))
    used = {p.get("cost_fn", cost_fn) for p in still} - {None}
    return {
        "testable": tests[best]["n_units"] >= MIN_UNITS,
        "n_units": tests[best]["n_units"], "best": results[best]["label"],
        "n_open": len(still), "n_total": len(results),
        "n_no_path": sum(1 for t in tests
                         if t["separable"] and not np.isfinite(t["low"])),
        "groups": sorted({cf.cost_function_group(f) for f in used}),
        "ranges": ranges}
