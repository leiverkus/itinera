# -*- coding: utf-8 -*-
"""Path validation metrics: Path Deviation Index and buffer overlap.

**PDI** (Jan, Horowitz & Peng 2000) measures how far a modelled path deviates
from a reference path (e.g. a known Roman road): the area between the two
polylines divided by the **straight-line (Euclidean) distance between origin and
destination**. This matches the definition used by the R ``leastcostpath``
package (``PDI_validation``). Lower is better; the index has units of length
(mean lateral deviation along the O-D axis). NB: this is *not* normalised by the
reference path's own length (an earlier Itinera version did that, giving a
different, non-comparable number).

**Buffer overlap** (Goodchild & Hunter 1997), below, is a separate metric.

This module works on coordinate sequences (Nx2 arrays), independent of the
raster graph, so it can validate any two lines.

Area between the lines
----------------------
``modelled`` followed by ``reference`` reversed is a closed curve. The area is
the integral of the absolute winding number of that curve: where the lines cross,
the parts on either side of the reference **add up** instead of cancelling. (Up
to v0.16.1 the signed shoelace formula was used, so a route swinging out equally
to both sides scored a perfect 0.) For lines that do not cross the two agree.

Limitations: both lines must be digitised in the same direction and share one
projected CRS (metres); the index is in those map units. Ground enclosed several
times (loops) counts as often as it is enclosed, and a spur walked out and back
on the same line encloses nothing. Area alone therefore does not prove that two
lines coincide — read it next to the buffer overlap.
"""

import numpy as np
from scipy.spatial import cKDTree

_EPS = 1e-9

# Edge-slab pairs handled at once in _area_between (bounds the memory).
_SWEEP_BLOCK = 100_000

# Points whose distance to the other line max_deviation measures exactly.
_FARTHEST = 64


def _polyline_length(coords):
    d = np.diff(coords, axis=0)
    return float(np.sum(np.hypot(d[:, 0], d[:, 1])))


def _area_between(path_a, path_b):
    """Unsigned area between two polylines sharing both endpoints.

    Integral of ``|winding number|`` over the closed curve A + reversed B, so
    partial areas of opposite orientation add up. Plane sweep: between two
    neighbouring vertex abscissae every edge is a straight line; sorted by
    height, the running sum of edge directions is the winding number of the
    trapezoid above. Where edges cross, see :func:`_crossing_slab`.

    Edges and slabs can pair up quadratically (switchbacks), so the slabs are
    swept in blocks; the memory needed grows linearly with the vertex count.
    """
    poly = np.vstack([path_a, path_b[::-1]])
    poly = poly - poly[0]                    # keep precision at UTM magnitudes
    if _sweep_pairs(poly[:, 1]) < _sweep_pairs(poly[:, 0]):
        poly = poly[:, ::-1]                 # sweep along the cheaper axis
    p, q = poly, np.roll(poly, -1, axis=0)
    keep = p[:, 0] != q[:, 0]                # vertical edges bound no trapezoid
    p, q = p[keep], q[keep]
    if not len(p):
        return 0.0
    forward = p[:, 0] < q[:, 0]
    left = np.where(forward[:, None], p, q)
    right = np.where(forward[:, None], q, p)
    sign = np.where(forward, 1, -1)
    grad = (right[:, 1] - left[:, 1]) / (right[:, 0] - left[:, 0])
    # Round-off of coincident edges.
    tol = 1e-9 * float(np.ptp(poly, axis=0).max())

    xs = np.unique(poly[:, 0])
    first = np.searchsorted(xs, left[:, 0])
    last = np.searchsorted(xs, right[:, 0])              # exclusive
    n_slabs = len(xs) - 1
    per_slab = np.cumsum(np.bincount(first, minlength=n_slabs + 1)
                         - np.bincount(last, minlength=n_slabs + 1))[:-1]
    pairs = np.cumsum(per_slab)

    area, lo = 0.0, 0
    while lo < n_slabs:
        done = pairs[lo - 1] if lo else 0
        hi = max(lo + 1, int(np.searchsorted(pairs, done + _SWEEP_BLOCK,
                                             side="right")))
        use = np.flatnonzero((first < hi) & (last > lo))
        area += _sweep(xs[lo:hi + 1], left[use], grad[use], sign[use],
                       np.maximum(first[use], lo) - lo,
                       np.minimum(last[use], hi) - lo, tol)
        lo = hi
    return area


def _sweep_pairs(x):
    """Number of edge-slab pairs when sweeping a closed polygon along ``x``."""
    at = np.searchsorted(np.unique(x), x)
    return int(np.abs(at - np.roll(at, -1)).sum())


def _sweep(xs, left, grad, sign, first, last, tol):
    """Area in the slabs between neighbouring ``xs``; edge ``k`` spans the slabs
    ``first[k]`` to ``last[k] - 1``."""
    count = last - first
    edge = np.repeat(np.arange(len(count)), count)
    slab = (np.arange(len(edge)) - np.repeat(np.cumsum(count) - count, count)
            + first[edge])
    y0 = left[edge, 1] + grad[edge] * (xs[slab] - left[edge, 0])
    y1 = left[edge, 1] + grad[edge] * (xs[slab + 1] - left[edge, 0])

    order = np.lexsort((y0 + y1, slab))
    slab, y0, y1, sign = slab[order], y0[order], y1[order], sign[edge][order]
    # Every slab's directions sum to 0 (closed curve), so one running sum does.
    winding = np.abs(np.cumsum(sign))[:-1]
    same = slab[1:] == slab[:-1]
    d0, d1 = np.diff(y0), np.diff(y1)
    crossing = np.unique(slab[1:][same & ((d0 < -tol) | (d1 < -tol))])

    width = np.diff(xs)
    plain = same & ~np.isin(slab[1:], crossing)
    area = float(np.sum((winding * 0.5 * (d0 + d1) * width[slab[1:]])[plain]))
    start = np.searchsorted(slab, crossing, side="left")
    stop = np.searchsorted(slab, crossing, side="right")
    for k, a, b in zip(crossing, start, stop):
        area += width[k] * _crossing_slab(y0[a:b], y1[a:b], sign[a:b])
    return area


def _crossing_slab(y0, y1, sign):
    """``_area_between`` for one slab of unit width whose edges cross.

    Sorted at both sides, the edges fall into groups that only cross among
    themselves; each group is handled on its own (:func:`_crossing_group`). The
    area ``sum_k |w_k| (y_k+1 - y_k)`` is summed per edge as
    ``sum_k y_k (|w_k-1| - |w_k|)``, which needs no neighbours.
    """
    order = np.lexsort((y1, y0))
    y0, y1, sign = y0[order], y1[order], sign[order]
    n = len(y0)
    rank = np.empty(n, dtype=np.int64)
    rank[np.argsort(y1, kind="stable")] = np.arange(n)
    stop = np.flatnonzero(np.maximum.accumulate(rank) == np.arange(n)) + 1
    start = np.concatenate([[0], stop[:-1]])
    winding = np.concatenate([[0], np.cumsum(sign)])     # below each edge

    single = start[stop - start == 1]
    below, above = np.abs(winding[single]), np.abs(winding[single + 1])
    area = float(np.sum(0.5 * (y0[single] + y1[single]) * (below - above)))
    for a, b in zip(start, stop):
        if b - a > 1:
            area += _crossing_group(y0[a:b], y1[a:b], sign[a:b], winding[a])
    return area


def _crossing_group(y0, y1, sign, below):
    """``sum_k integral of y_k (|w below k| - |w above k|)`` over a unit slab.

    ``below`` is the winding number under the group. The winding number under an
    edge changes only where that edge itself crosses another one, so every edge
    is integrated piecewise between its own crossings. That takes one sort per
    edge, not one per crossing in the slab.
    """
    n = len(y0)
    index = np.arange(n)
    rows = max(1, _SWEEP_BLOCK // n)
    area = 0.0
    for a in range(0, n, rows):
        k = index[a:a + rows, None]
        d0, d1 = y0[k] - y0, y1[k] - y1
        # Order just right of the left side; coincident edges go by index.
        tie = np.where(d1 != 0.0, d1 > 0.0, k > index)
        under = np.where(d0 != 0.0, d0 > 0.0, tie)
        cross = d0 * d1 < 0.0
        at = np.divide(d0, d0 - d1, out=np.ones_like(d0), where=cross)
        step = np.where(cross, np.where(under, -sign, sign), 0)
        order = np.argsort(at, axis=1)
        at = np.take_along_axis(at, order, axis=1)
        step = np.take_along_axis(step, order, axis=1)
        edge = np.ones((len(k), 1))
        at = np.hstack([0.0 * edge, at, edge])
        start = below + (under * sign).sum(axis=1, keepdims=True)
        w = np.hstack([start, start + np.cumsum(step, axis=1)])
        weight = np.abs(w) - np.abs(w + sign[k])
        mid = y0[k] + 0.5 * (at[:, :-1] + at[:, 1:]) * (y1[k] - y0[k])
        area += float(np.sum(np.diff(at, axis=1) * mid * weight))
    return area


def pdi(modelled, reference):
    """Return the Path Deviation Index (Jan, Horowitz & Peng 2000).

    PDI = (area between the modelled and reference polylines) / (straight-line
    distance between origin and destination), following the R ``leastcostpath``
    definition. Areas on either side of the reference add up (see the module
    docstring). The origin/destination are taken as the first and last vertices
    of the *reference* path.

    Following ``leastcostpath``, the modelled path's **endpoints are snapped to
    the reference's** origin and destination before the area is measured. The two
    routes are meant to share O and D; if their digitised endpoints differ, the
    closing segments of the polygon would otherwise add spurious end-cap
    area to the index.

    Parameters
    ----------
    modelled, reference : Nx2 / Mx2 arrays of (x, y) coordinates (same projected
        CRS, metres).

    Returns
    -------
    dict with keys: ``pdi``, ``area``, ``straight_line_distance`` (the O-D
    Euclidean distance used as the denominator) and ``reference_length`` (the
    reference polyline's arc length, reported for reference only).
    """
    modelled = np.array(modelled, dtype=float)        # copy: endpoints overwritten
    reference = np.asarray(reference, dtype=float)
    # Align the modelled endpoints to the reference O/D (leastcostpath).
    modelled[0] = reference[0]
    modelled[-1] = reference[-1]

    area = _area_between(modelled, reference)
    od = reference[-1] - reference[0]
    straight = float(np.hypot(od[0], od[1]))
    value = area / straight if straight > 0 else np.inf

    return {"pdi": value, "area": area,
            "straight_line_distance": straight,
            "reference_length": _polyline_length(reference)}


def _densify(coords, step):
    """Resample a polyline to points spaced ~``step`` apart along its length.

    Returns an (M, 2) array of equally-spaced points (endpoints included). Equal
    spacing means counting points is a faithful proxy for arc length.
    """
    coords = np.asarray(coords, dtype=float)
    if len(coords) < 2:
        return coords.copy()
    seg = np.diff(coords, axis=0)
    seg_len = np.hypot(seg[:, 0], seg[:, 1])
    total = float(seg_len.sum())
    if total <= 0:
        return coords[:1].copy()
    cum = np.concatenate([[0.0], np.cumsum(seg_len)])
    m = max(2, int(np.ceil(total / max(step, _EPS))) + 1)
    s = np.linspace(0.0, total, m)
    idx = np.clip(np.searchsorted(cum, s, side="right") - 1, 0, len(seg_len) - 1)
    t = np.where(seg_len[idx] > 0, (s - cum[idx]) / seg_len[idx], 0.0)
    return coords[idx] + t[:, None] * seg[idx]


def _point_to_polyline_dist(points, polyline):
    """Min distance from each of ``points`` (P, 2) to the ``polyline`` (Q, 2).

    Vectorised point-to-segment distance, looping over the Q-1 segments and
    accumulating the running minimum (O(P) memory).
    """
    points = np.asarray(points, dtype=float)
    polyline = np.asarray(polyline, dtype=float)
    if len(polyline) < 2:
        diff = points - polyline[0]
        return np.hypot(diff[:, 0], diff[:, 1])

    a = polyline[:-1]
    ab = np.diff(polyline, axis=0)
    ab_len2 = np.einsum("ij,ij->i", ab, ab)
    best = np.full(len(points), np.inf)
    for k in range(len(a)):
        ap = points - a[k]
        if ab_len2[k] <= 0:
            d = np.hypot(ap[:, 0], ap[:, 1])
        else:
            t = np.clip((ap @ ab[k]) / ab_len2[k], 0.0, 1.0)
            diff = ap - t[:, None] * ab[k]
            d = np.hypot(diff[:, 0], diff[:, 1])
        best = np.minimum(best, d)
    return best


def buffer_overlap(modelled, reference, distances, *, step=None):
    """Goodchild & Hunter (1997) buffer validation.

    For each buffer distance ``d``, the share (%) of the modelled path's length
    that lies within distance ``d`` of the reference path — the buffer method
    used by R ``leastcostpath``'s ``buffer_validation``. Higher is better
    (100 % = the whole modelled path is within the tolerance buffer).

    Parameters
    ----------
    modelled, reference : Nx2 / Mx2 arrays of (x, y) coordinates (same projected
        CRS, metres).
    distances : iterable of buffer distances in map units. Every distance must
        be finite and strictly positive — a zero/negative buffer is meaningless
        and (via the auto-step below) would force a near-infinite densification,
        ``NaN`` would crash the densifier's int conversion, and ``inf`` would
        trivially report 100 %.
    step : densification spacing in map units, must be finite and > 0 if given.
        Default ``min(distances) / 20``; smaller is more accurate but slower.

    Returns
    -------
    list of ``{"distance": d, "similarity": pct}`` dicts, in input order.

    Raises
    ------
    ValueError
        If any distance is non-finite or <= 0, or if an explicit ``step`` is
        non-finite or <= 0.
    """
    modelled = np.asarray(modelled, dtype=float)
    reference = np.asarray(reference, dtype=float)
    distances = [float(d) for d in distances]
    if not distances:
        return []
    if any((not np.isfinite(d)) or d <= 0 for d in distances):
        raise ValueError(
            "buffer distances must be finite and strictly positive (> 0)")
    if step is not None and (not np.isfinite(step) or step <= 0):
        raise ValueError(
            "step must be finite and strictly positive (> 0) when given")
    if step is None:
        step = min(distances) / 20.0

    points = _densify(modelled, step)
    dist_to_ref = _point_to_polyline_dist(points, reference)
    n = len(dist_to_ref)

    out = []
    for d in distances:
        share = 100.0 * float(np.count_nonzero(dist_to_ref <= d)) / n if n else 0.0
        out.append({"distance": d, "similarity": share})
    return out


def mean_pairwise_overlap(paths, distance, *, step=None):
    """Mean buffer-overlap similarity (%) over all ordered pairs of ``paths``.

    A route-stability indicator: 100 % means every path stays within
    ``distance`` of every other; low values mean the routes disagree. Returns
    NaN for fewer than two paths. ``buffer_overlap`` is asymmetric, so averaging
    over ordered pairs symmetrises it. ``distance`` must be finite and > 0.
    """
    if not np.isfinite(distance) or distance <= 0:
        raise ValueError("distance must be finite and strictly positive (> 0)")
    paths = [np.asarray(p, dtype=float) for p in paths]
    n = len(paths)
    if n < 2:
        return float("nan")
    vals = []
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            vals.append(buffer_overlap(
                paths[i], paths[j], [distance], step=step)[0]["similarity"])
    return float(np.mean(vals)) if vals else float("nan")


# --- batch validation against many reference legs --------------------------

def join_line_parts(parts):
    """Join the parts of a multipart line into one Nx2 array.

    Every part must start where the one before it ends (equal up to round-off).
    Returns ``None`` if they do not: such parts form no single route, and
    bridging or dropping them would falsify every metric. Parts with fewer than
    two vertices are ignored; without any other part the result is empty.
    """
    parts = [np.asarray(p, dtype=float) for p in parts if len(p) > 1]
    if not parts:
        return np.empty((0, 2))
    tol = 1e-9 * max(float(np.abs(p).max()) for p in parts)
    for before, after in zip(parts, parts[1:]):
        if np.abs(after[0] - before[-1]).max() > tol:
            return None
    return np.vstack([parts[0]] + [p[1:] for p in parts[1:]])


def path_length(coords):
    """Arc length of a polyline (Nx2 coordinates, map units)."""
    coords = np.asarray(coords, dtype=float)
    return _polyline_length(coords) if len(coords) > 1 else 0.0


def normalized_deviation_area(modelled, reference):
    """Area between the paths divided by the **reference path's length**.

    The "normalized deviation area" of Manière, Crépy & Redon (2021, JCAA 4(1),
    Eq. 1): like the PDI (same area, same endpoint snapping), but normalised by
    the reference length instead of the straight O-D distance, so legs of
    different length and sinuosity compare. In metres it reads as the mean
    lateral offset between the paths; divide by 1000 for km²/km, the unit
    Manière et al. report. NaN for a reference of zero length.
    """
    res = pdi(modelled, reference)
    ref_len = res["reference_length"]
    return res["area"] / ref_len if ref_len > 0 else float("nan")


def max_deviation(modelled, reference, *, step=None):
    """Largest distance between two polylines, in either direction.

    The farthest any point of one line lies from the other (symmetric Hausdorff
    distance), so a bend that only the reference makes counts as much as one
    only the model makes. Both lines are sampled at their vertices and every
    ``step`` map units (default: 1/2000 of the longer line); the result is never
    too large and at most ``step`` too small. One outlying bend decides the
    value: read it next to the PDI, not instead of it.
    """
    lines = [np.asarray(c, dtype=float) for c in (modelled, reference)]
    if step is None:
        step = max(_EPS, max(path_length(c) for c in lines) / 2000.0)
    if not np.isfinite(step) or step <= 0:
        raise ValueError("step must be finite and strictly positive (> 0)")
    samples = [np.vstack([c, _densify(c, step)]) for c in lines]
    out = 0.0
    for pts, other, line in ((samples[0], samples[1], lines[1]),
                             (samples[1], samples[0], lines[0])):
        # Distances to the other line's samples find the farthest points fast;
        # the exact distance to the line is only needed for those.
        near = cKDTree(other).query(pts)[0]
        far = pts[np.argsort(near)[-_FARTHEST:]]
        out = max(out, float(_point_to_polyline_dist(far, line).max()))
    return out


def leg_metrics(modelled, reference, buffer_distance):
    """All fit metrics for one modelled path against one reference leg.

    Returns a dict: ``pdi`` (Jan et al.; area / straight O-D distance),
    ``area``, ``nda_m`` (normalized deviation area, area / reference length,
    metres) and ``nda_km2_per_km`` (the same in Manière et al.'s unit),
    ``overlap_pct`` (share of the modelled path within ``buffer_distance`` of
    the reference, Goodchild & Hunter 1997), ``max_dev_m`` (largest distance
    between the two lines, :func:`max_deviation`), ``reference_length``,
    ``modelled_length`` and ``length_diff`` (modelled - reference).
    Coordinates must share one projected CRS in metres.
    """
    modelled = np.asarray(modelled, dtype=float)
    reference = np.asarray(reference, dtype=float)
    res = pdi(modelled, reference)
    ref_len = res["reference_length"]
    nda = res["area"] / ref_len if ref_len > 0 else float("nan")
    mod_len = path_length(modelled)
    overlap = buffer_overlap(modelled, reference,
                             [buffer_distance])[0]["similarity"]
    return {
        "pdi": float(res["pdi"]), "area": float(res["area"]),
        "nda_m": float(nda), "nda_km2_per_km": float(nda) / 1000.0,
        "overlap_pct": float(overlap),
        "max_dev_m": max_deviation(modelled, reference),
        "reference_length": float(ref_len), "modelled_length": float(mod_len),
        "length_diff": float(mod_len - ref_len),
    }


def summarise(values):
    """``{n, median, q1, q3, mean}`` of the finite values (NaN if none)."""
    v = np.asarray([x for x in values if x is not None], dtype=float)
    v = v[np.isfinite(v)]
    if not len(v):
        nan = float("nan")
        return {"n": 0, "median": nan, "q1": nan, "q3": nan, "mean": nan}
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    return {"n": int(len(v)), "median": float(med), "q1": float(q1),
            "q3": float(q3), "mean": float(v.mean())}
