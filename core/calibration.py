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
  ``critical_down``, ``mass``, ``load``, ``terrain``, ``velocity``),
* the weights ``w1``, ``w2``, … of penalty rasters combined additively
  (``1 + sum w_i (r_i - 1)``, see :mod:`core.multicriteria`), and
* the cost function itself (``cost_fn``, by registry key).

**Caveat — overfitting.** The best training fit is chosen from many
candidates, so its training score is optimistic. Judge the model on the
validation legs, keep the grid small and the legs representative, and treat
the calibrated values as relative weights for the region and data they were
fitted to (Manière et al. 2021: they "cannot be reused outside the environment
in which they were established").

Pure numpy/scipy — GUI-free, like the rest of ``core/``.
"""

import itertools
import re

import numpy as np

from . import cost_functions as cf
from .conductance import build_conductance
from .lcp import least_cost_path
from .multicriteria import composite_friction
from .validation import leg_metrics, summarise

NUMERIC_PARAMS = ("critical_slope", "critical_up", "critical_down",
                  "mass", "load", "terrain", "velocity")
MAX_CANDIDATES = 1000

# objective -> (metric key in leg_metrics, True if larger is better)
OBJECTIVES = {
    "nda": ("nda_m", False),
    "pdi": ("pdi", False),
    "overlap": ("overlap_pct", True),
}

_WEIGHT = re.compile(r"^w([1-9][0-9]*)$")


class CalibrationError(ValueError):
    """Raised for an unusable grid specification or leg set."""


# --- parameter grid ----------------------------------------------------------

def parse_grid_spec(text, n_layers=0):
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


def expand_grid(spec, max_candidates=MAX_CANDIDATES):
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
    exists.
    """
    out = [None] * len(legs)
    for i, leg in enumerate(legs):
        nodes, cost = least_cost_path(matrix, leg["start"], leg["end"])
        if not nodes:
            continue
        xy = nodes_to_xy(nodes, n_cols, gt)
        out[i] = {"nodes": nodes, "cost": float(cost), "xy": xy,
                  "metrics": leg_metrics(xy, leg["ref"], buffer_distance)}
    return out


# --- calibration --------------------------------------------------------------

def calibrate(dem, gt, cost_fn_key, legs, grid, base_params=None,
              neighbours=8, multiplier=None, penalty_layers=None,
              objective="nda", buffer_distance=100.0, progress=None):
    """Grid-search the cost model against reference legs.

    Parameters
    ----------
    dem : 2D float array (NoData = NaN); gt : its GDAL geotransform.
    cost_fn_key : registry key of the cost function (unless ``cost_fn`` is in
        the grid).
    legs : list of ``{"start", "end", "ref", "set"}`` dicts, ``set`` being
        ``"train"`` or ``"valid"``. Only training legs rank the candidates.
    grid : list of candidate dicts (from :func:`expand_grid`).
    base_params : cost parameters that are not calibrated (e.g. a formula or
        table, or fixed Pandolf values); the candidate's values override them.
    multiplier : optional fixed multiplier raster, applied on top.
    penalty_layers : optional list of rasters combined additively with the
        candidate's weights ``w1``, ``w2``, … (default 1).
    objective : ``"nda"`` (median normalized deviation area in metres, lower
        is better), ``"pdi"`` (median PDI in metres, lower) or ``"overlap"``
        (median buffer overlap in %, higher). Ties on the median are broken by
        the mean.

    Returns
    -------
    list of result dicts, best first: ``{"rank", "params", "label", "train",
    "valid", "train_legs", "valid_legs"}``; ``train`` / ``valid`` are
    :func:`core.validation.summarise` dicts of the objective metric plus
    ``missing`` (legs without a path) and the medians of the other metrics.
    Candidates leaving a training leg without a path rank last. Only the best
    candidate keeps its per-leg paths (``train_legs`` / ``valid_legs``);
    the others have ``None`` there, to bound memory.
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
    rows, cols = dem.shape
    cellsize = abs(float(gt[1]))
    layers = list(penalty_layers or [])

    results = []
    for k, cand in enumerate(grid):
        params = dict(base_params or {})
        fn_key = cost_fn_key
        weights = [1.0] * len(layers)
        for key, value in cand.items():
            if key == "cost_fn":
                fn_key = value
            elif _WEIGHT.match(key):
                weights[int(key[1:]) - 1] = float(value)
            else:
                params[key] = float(value)
        mult = None
        if layers:
            mult = composite_friction(layers, weights=weights,
                                      method="additive")
        if multiplier is not None:
            mult = multiplier if mult is None else mult * multiplier
        matrix = build_conductance(
            dem, cellsize, cf.COST_FUNCTIONS[fn_key], neighbours=neighbours,
            multiplier=mult, cost_params=params)[0]
        tr = evaluate_legs(matrix, train, cols, gt, buffer_distance)
        va = evaluate_legs(matrix, valid, cols, gt, buffer_distance)
        results.append({
            "params": cand, "label": describe(cand),
            "train": _summary(tr, metric, larger_better),
            "valid": _summary(va, metric, larger_better),
            "train_legs": tr, "valid_legs": va,
        })
        if progress:
            progress((k + 1) / len(grid))

    def sort_key(r):
        # Complete candidates first, then the training median, then the mean
        # as a tie-break: medians tie easily when most legs already fit, and
        # the mean still separates a model that misses a few legs badly.
        t = r["train"]
        complete = t["missing"] == 0 and t["n"] > 0
        keys = []
        for value in (t["median"], t["mean"]):
            if not np.isfinite(value):
                value = np.inf
            elif larger_better:
                value = -value
            keys.append(value)
        return (not complete, keys[0], keys[1])

    results.sort(key=sort_key)
    for i, r in enumerate(results, start=1):
        r["rank"] = i
        if i > 1:                     # keep the paths of the best only
            r["train_legs"] = r["valid_legs"] = None
    return results


def _summary(results, metric, larger_better):
    s = summarise([r["metrics"][metric] for r in results if r is not None])
    s["missing"] = sum(1 for r in results if r is None)
    for key in ("nda_m", "pdi", "overlap_pct", "length_diff"):
        s["median_" + key] = summarise(
            [r["metrics"][key] for r in results if r is not None])["median"]
    return s
