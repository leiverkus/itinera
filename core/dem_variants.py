# -*- coding: utf-8 -*-
"""Validation of a cost model over several variants of the elevation model.

On real terrain several routes between two places often cost almost the same.
A small change of the DEM (another resampling, a shifted grid, or noise well
below its vertical accuracy) can then switch the least-cost path from one to
the other, and with few reference legs the median fit and the ranking of cost
models change with it. A fit computed on a single DEM hides this. The functions
here repeat it over many DEMs and report the spread.

A *variant* is a dict with ``dem`` (2D array, NoData = NaN) and optionally

* ``gt`` / ``legs``: geotransform and legs (node indices!) if the variant has
  another grid than the main DEM; the legs must be the same ones in the same
  order,
* ``multiplier`` / ``penalty_layers``: rasters on the variant's grid.

Missing keys are taken from the main DEM.

**Caveat:** added noise roughens a DEM and raises its mean slope (see
:func:`mean_slope`), most of all where cells are small and the error is
uncorrelated. At a high RMSE the fit therefore also measures how a cost model
copes with rough terrain. Use an RMSE and a range that suit the DEM.

Pure numpy/scipy, GUI-free like the rest of ``core/``.
"""

import numpy as np

from .conductance import build_conductance
from .stochastic import add_dem_error


def stochastic_variants(dem, n, rmse, autocorr_range, cellsize, rng,
                        *, model="exponential", nugget=0.0):
    """Yield ``n`` variants of ``dem`` with a simulated vertical error.

    ``rng`` is a ``numpy.random.Generator``; the other parameters are those of
    :func:`core.stochastic.add_dem_error`. A generator, so only one DEM is
    held in memory at a time.
    """
    if n < 1:
        raise ValueError("the number of DEM realisations must be >= 1")
    if not rmse > 0:
        raise ValueError("the DEM vertical RMSE must be > 0")
    for _ in range(n):
        yield {"dem": add_dem_error(dem, rmse, autocorr_range, cellsize, rng,
                                    model=model, nugget=nugget)}


def mean_slope(dem, cellsize):
    """Mean absolute slope (rise/run) between neighbouring cells, NaN-safe."""
    total, count = 0.0, 0
    for axis in (0, 1):
        d = np.abs(np.diff(dem, axis=axis))
        ok = np.isfinite(d)
        total += float(d[ok].sum())
        count += int(ok.sum())
    return total / (count * cellsize) if count else float("nan")


def spread(values):
    """``{n, mean, median, p05, p95}`` of the finite values (NaN if none)."""
    v = np.asarray([x for x in values if x is not None], dtype=float)
    v = v[np.isfinite(v)]
    if not len(v):
        nan = float("nan")
        return {"n": 0, "mean": nan, "median": nan, "p05": nan, "p95": nan}
    p05, med, p95 = np.percentile(v, [5, 50, 95])
    return {"n": int(len(v)), "mean": float(v.mean()), "median": float(med),
            "p05": float(p05), "p95": float(p95)}


def first_shares(keys):
    """Share of one variant's "first place" per candidate.

    ``keys`` holds one sort key per candidate (smaller = better). Candidates
    tied for the best key share the place equally, so the result sums to 1.
    """
    best = min(keys)
    tied = [k == best for k in keys]
    return [t / float(sum(tied)) for t in tied]


def legs_over_variants(variants, gt, legs, cost_fn, buffer_distance,
                       *, cost_params=None, neighbours=8, multiplier=None,
                       progress=None):
    """Evaluate one cost model on every variant.

    Returns a list (one entry per variant) of
    :func:`core.calibration.evaluate_legs` results without the paths: per leg
    its metrics dict, or ``None`` where no path exists. ``progress`` is called
    with the number of variants done.
    """
    from .calibration import evaluate_legs     # calibration imports this module
    out = []
    for variant in variants:
        dem = variant["dem"]
        vgt = variant.get("gt", gt)
        matrix, _, cols = build_conductance(
            dem, abs(float(vgt[1])), cost_fn, neighbours=neighbours,
            multiplier=variant.get("multiplier", multiplier),
            cost_params=cost_params)
        vlegs = _variant_legs(variant, legs)
        out.append([None if r is None else r["metrics"] for r in
                    evaluate_legs(matrix, vlegs, cols, vgt, buffer_distance)])
        if progress:
            progress(len(out))
    return out


def _variant_legs(variant, legs):
    vlegs = variant.get("legs", legs)
    if len(vlegs) != len(legs):
        raise ValueError("a DEM variant has %d leg(s), the main DEM %d"
                         % (len(vlegs), len(legs)))
    return vlegs
