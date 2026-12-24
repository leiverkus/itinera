# -*- coding: utf-8 -*-
"""Multi-criteria cost builder: combine penalty rasters into one friction.

Real routes are shaped by more than slope — water crossings, wetness, fords,
land cover, intervisibility. Herzog (2022) composes slope with hydrological cost;
Litvine et al. (2024) weight and combine many environmental rasters into one
cost surface. Itinera already multiplies its anisotropic slope cost by a single
penalty raster (the ``multiplier`` on the slope tools, or ``friction`` on the
friction cost surface); this module builds that penalty layer from several
rasters.

**Scope / provenance.** This is a **generic Itinera heuristic combiner**, *not* a
reproduction of a specific published multi-criteria model. Litvine et al. (2024),
for instance, use domain-calibrated, largely multiplicative components with
meaning-bearing units; here the layers are combined generically with no
per-domain calibration. Use it to prototype a composite friction, then justify
the weighting and components against your own evidence.

Each layer is min-max normalised to ``[0, 1]`` (NaN-aware; high = costlier,
unless inverted), then combined into a friction multiplier in ``out_range``:

* ``sum``     — weighted arithmetic mean (weighted linear combination);
* ``product`` — weighted geometric mean of the per-layer multipliers (the
  multiplicative, Herzog slope x hydrology analogue);
* ``additive`` — **additive penalties on the raw values**, no normalisation:
  ``friction = 1 + sum_i w_i * (layer_i - neutral_i)``. By default 0 means "no
  extra cost", so this is ``1 + sum_i w_i * layer_i``. For layers that use
  another value for it, e.g. multipliers with 1 = sandy-gravel and 3 = rough,
  set ``neutral``: costs need a true zero, since a constant added everywhere
  changes the optimal route (Goodchild 2020, p. 560). (Up to v0.18.0 the value
  was fixed at 1.) With two unit-weight layers and ``neutral=1`` this is
  ``navigation + terrain - 1``, the combination Manière, Crépy & Redon (2021,
  JCAA 4(1), p. 33) calibrated for camel caravans. Because the values are not
  rescaled, calibrated weights keep their meaning and the result does **not**
  depend on the raster extent; ``out_range`` and ``invert`` do not apply.

**Caveat — extent dependence.** Min-max normalisation is taken over each layer's
own finite cells, so the same input value maps to a different normalised cost
depending on the raster's *extent* (clip the study area differently and the
composite changes). For results that are stable across extents, pre-normalise the
layers to fixed, physically-meaningful ranges before combining.

``out_range = (lo, hi)`` (default ``(1.0, 10.0)``): ``1`` neutral, ``> 1``
discourages, ``< 1`` would prefer. NoData in *any* layer makes that cell NaN —
impassable once fed to the conductance builders. Pure numpy (GDAL-free).
"""

import numpy as np

_METHODS = ("sum", "product", "additive")


def _minmax_normalise(layer):
    """Min-max scale a 2D array to [0, 1] over its finite cells (NaN-aware).

    A constant (or all-NaN) layer maps to all zeros; NaNs are preserved.
    """
    layer = np.asarray(layer, dtype=float)
    finite = np.isfinite(layer)
    if not finite.any():
        return np.zeros_like(layer)
    lo = layer[finite].min()
    hi = layer[finite].max()
    if hi <= lo:
        out = np.zeros_like(layer)
        out[~finite] = np.nan
        return out
    norm = (layer - lo) / (hi - lo)
    return np.clip(norm, 0.0, 1.0)


def composite_friction(layers, *, weights=None, method="sum", invert=None,
                       out_range=(1.0, 10.0), neutral=None):
    """Combine penalty rasters into one friction-multiplier surface.

    Parameters
    ----------
    layers : list of equal-shape 2D arrays (penalty rasters).
    weights : per-layer weights (default equal). Must be all > 0.
    method : "sum" (weighted arithmetic mean), "product" (weighted geometric
        mean of the per-layer multipliers) or "additive" (raw values,
        ``1 + sum w_i (layer_i - neutral_i)``, see the module docstring).
    invert : optional per-layer bool; True flips a layer so that a *high* input
        value becomes a *low* cost. Not allowed with "additive".
    out_range : (lo, hi) friction range the composite is mapped onto. Ignored
        by "additive".
    neutral : value that means "no extra cost", one number or one per layer
        (default 0). Only for "additive"; the other methods take each layer's
        lowest value (highest, if inverted) as neutral.

    Returns
    -------
    2D ndarray — the composite friction (NaN where any input is NaN).
    """
    if not layers:
        raise ValueError("provide at least one layer")
    if method not in _METHODS:
        raise ValueError("method must be one of %s" % (_METHODS,))

    arrays = [np.asarray(la, dtype=float) for la in layers]
    shape = arrays[0].shape
    if any(a.shape != shape for a in arrays):
        raise ValueError("all layers must have the same shape")

    k = len(arrays)
    if weights is None:
        weights = np.ones(k)
    weights = np.asarray(weights, dtype=float)
    if weights.shape != (k,):
        raise ValueError("weights must have one entry per layer")
    if np.any(weights <= 0) or not np.all(np.isfinite(weights)):
        raise ValueError("weights must be finite and > 0")

    if invert is None:
        invert = [False] * k
    invert = list(invert)
    if len(invert) != k:
        raise ValueError("invert must have one entry per layer")

    if method == "additive":
        if any(invert):
            raise ValueError(
                "invert does not apply to the additive method: give each layer "
                "as a penalty, with higher values for costlier ground")
        return _additive(arrays, weights, shape, neutral_values(neutral, k))
    if neutral is not None:
        raise ValueError("neutral applies to the additive method only")

    lo, hi = float(out_range[0]), float(out_range[1])
    if not (np.isfinite(lo) and np.isfinite(hi)) or not 0.0 < lo < hi:
        # The geometric mean takes log(mult); lo <= 0 yields log(<=0) = -inf/NaN,
        # and lo == 0 yields impassable (zero-cost) cells. Both branches need a
        # strictly positive, finite, ordered range.
        raise ValueError(
            "out_range must be finite with 0 < lo < hi (got (%r, %r))"
            % (out_range[0], out_range[1]))

    nodata = np.zeros(shape, dtype=bool)
    norms = []
    for a, inv in zip(arrays, invert):
        nodata |= ~np.isfinite(a)
        n = _minmax_normalise(a)
        if inv:
            n = 1.0 - n
        norms.append(n)

    wsum = weights.sum()
    if method == "sum":
        stacked = np.stack([w * n for w, n in zip(weights, norms)], axis=0)
        index = np.nansum(stacked, axis=0) / wsum          # weighted mean, [0,1]
        friction = lo + (hi - lo) * index
    else:  # product: weighted geometric mean of per-layer multipliers
        log_acc = np.zeros(shape, dtype=float)
        for w, n in zip(weights, norms):
            mult = lo + (hi - lo) * np.nan_to_num(n, nan=0.0)
            log_acc += w * np.log(mult)
        friction = np.exp(log_acc / wsum)

    friction[nodata] = np.nan
    return friction


def neutral_values(neutral, n):
    """``neutral`` as a list of ``n`` numbers (``None`` = 0, one number = all)."""
    values = np.atleast_1d(np.asarray(0.0 if neutral is None else neutral,
                                      dtype=float))
    if values.ndim != 1 or len(values) not in (1, n):
        raise ValueError("neutral must be one value or one per layer "
                         "(%d values for %d layers)" % (values.size, n))
    if not np.all(np.isfinite(values)):
        raise ValueError("neutral values must be finite")
    return [float(v) for v in (values if len(values) == n
                               else np.repeat(values, n))]


def describe_layer(layer, *, neutral=0.0):
    """How a penalty layer lies around its neutral value.

    Returns ``{"min", "max", "below", "has_neutral"}``: the range of the finite
    values, the share of them below ``neutral`` (read as easier than normal
    ground), and whether any cell is neutral or below. Round-off from storing
    ``neutral`` in single precision does not count as a difference. ``None`` for
    a layer without finite values.
    """
    layer = np.asarray(layer, dtype=float)
    values = layer[np.isfinite(layer)]
    if not len(values):
        return None
    tol = 1e-6 * max(1.0, abs(neutral))
    low = float(values.min())
    return {"min": low, "max": float(values.max()),
            "below": float(np.mean(values < neutral - tol)),
            "has_neutral": low <= neutral + tol}


def _additive(arrays, weights, shape, neutral):
    """``1 + sum_i w_i (a_i - neutral_i)`` on the raw values; NaN where any is NaN.

    Cells that come out <= 0 are left as they are: the conductance builders
    treat a multiplier <= 0 as impassable, as for any barrier raster.
    """
    nodata = np.zeros(shape, dtype=bool)
    out = np.ones(shape, dtype=float)
    for w, a, zero in zip(weights, arrays, neutral):
        nodata |= ~np.isfinite(a)
        out += w * (np.nan_to_num(a, nan=zero) - zero)
    out[nodata] = np.nan
    return out
