# -*- coding: utf-8 -*-
"""Path validation metrics: PDI and buffer overlap."""

import numpy as np
import pytest

from core.validation import (
    join_line_parts, path_length,
    _densify, _point_to_polyline_dist, buffer_overlap, leg_metrics,
    max_deviation, mean_pairwise_overlap, pdi,
)


def test_identical_lines_have_zero_pdi():
    line = [(0.0, 0.0), (10.0, 0.0), (20.0, 0.0)]
    result = pdi(line, line)
    assert result["area"] == 0.0
    assert result["pdi"] == 0.0


def test_midpoint_deviation_pdi():
    """A modelled line sharing the reference O/D but bowing 1 m out at the
    midpoint: triangle area 5 over a 10 m straight-line O-D => PDI 0.5. (Sharing
    the endpoints, so endpoint-snapping is a no-op here.)"""
    reference = [(0.0, 0.0), (10.0, 0.0)]
    modelled = [(0.0, 0.0), (5.0, 1.0), (10.0, 0.0)]
    result = pdi(modelled, reference)
    assert result["reference_length"] == 10.0
    assert result["area"] == 5.0           # triangle, base 10 x height 1 / 2
    assert result["pdi"] == 0.5


def test_zero_length_reference_is_inf():
    reference = [(5.0, 5.0), (5.0, 5.0)]
    modelled = [(0.0, 0.0), (10.0, 0.0)]
    result = pdi(modelled, reference)
    assert not np.isfinite(result["pdi"])


def test_pdi_normalised_by_straight_line_not_reference_length():
    """Jan, Horowitz & Peng (2000): PDI = area / straight-line O-D distance, NOT
    area / reference arc length. A bent reference makes the two denominators
    differ, so this pins which one PDI uses."""
    # L-shaped reference: arc length 20, but straight-line O-D = sqrt(200).
    reference = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0)]
    modelled = [(0.0, 0.0), (12.0, -2.0), (10.0, 10.0)]   # bulges out -> area > 0
    r = pdi(modelled, reference)
    assert r["reference_length"] == pytest.approx(20.0)
    assert r["straight_line_distance"] == pytest.approx(np.hypot(10.0, 10.0))
    assert r["straight_line_distance"] != pytest.approx(r["reference_length"])
    assert r["area"] > 0.0
    # the reported PDI divides by the straight-line distance, not the arc length
    assert r["pdi"] == pytest.approx(r["area"] / r["straight_line_distance"])


def test_pdi_snaps_modelled_endpoints_to_reference():
    """leastcostpath aligns the modelled path's endpoints to the reference O/D
    before measuring the area, so off-O/D endpoints don't add spurious end-cap
    area. Without snapping this example gives area 8 (PDI 0.8); with snapping the
    modelled path becomes (0,0)->(5,2)->(10,0), a triangle of area 10 (PDI 1.0)."""
    reference = [(0.0, 0.0), (10.0, 0.0)]            # O=(0,0), D=(10,0)
    modelled = [(1.0, 0.0), (5.0, 2.0), (9.0, 0.0)]  # endpoints off the O/D
    r = pdi(modelled, reference)
    assert r["area"] == pytest.approx(10.0)
    assert r["straight_line_distance"] == pytest.approx(10.0)
    assert r["pdi"] == pytest.approx(1.0)


# --- buffer overlap (Goodchild & Hunter 1997) ------------------------------

def test_buffer_overlap_identical_is_full():
    line = [(0.0, 0.0), (100.0, 0.0)]
    out = buffer_overlap(line, line, [0.5, 5.0, 50.0])
    assert all(row["similarity"] == 100.0 for row in out)


def test_buffer_overlap_offset_threshold():
    """A path 1 m off the reference is outside a 0.5 m buffer, inside a 2 m one."""
    reference = [(0.0, 0.0), (100.0, 0.0)]
    modelled = [(0.0, 1.0), (100.0, 1.0)]
    out = {row["distance"]: row["similarity"]
           for row in buffer_overlap(modelled, reference, [0.5, 2.0])}
    assert out[0.5] == 0.0
    assert out[2.0] == 100.0


def test_buffer_overlap_half_inside():
    """Run beside the reference (inside d=2) for half the length, offset far
    (distance 10, outside) for the other half => roughly 50 %."""
    reference = [(0.0, 0.0), (100.0, 0.0)]
    modelled = [(0.0, 1.0), (50.0, 1.0), (50.0, 10.0), (100.0, 10.0)]
    sim = buffer_overlap(modelled, reference, [2.0], step=0.5)[0]["similarity"]
    assert 35.0 < sim < 60.0


def test_buffer_overlap_monotonic_in_distance():
    reference = [(0.0, 0.0), (100.0, 0.0)]
    modelled = [(0.0, 3.0), (100.0, 12.0)]
    sims = [row["similarity"]
            for row in buffer_overlap(modelled, reference, [1.0, 5.0, 10.0, 20.0])]
    assert sims == sorted(sims)


def test_buffer_overlap_rejects_nonpositive_distance():
    ref = [(0.0, 0.0), (100.0, 0.0)]
    mod = [(0.0, 1.0), (100.0, 1.0)]
    for bad in ([0.0], [50.0, 0.0], [-10.0]):
        with pytest.raises(ValueError):
            buffer_overlap(mod, ref, bad)


def test_buffer_overlap_rejects_nonpositive_step():
    ref = [(0.0, 0.0), (100.0, 0.0)]
    mod = [(0.0, 1.0), (100.0, 1.0)]
    with pytest.raises(ValueError):
        buffer_overlap(mod, ref, [50.0], step=0.0)
    with pytest.raises(ValueError):
        buffer_overlap(mod, ref, [50.0], step=-1.0)


def test_buffer_overlap_rejects_nonfinite_distance():
    """NaN must not crash the densifier; inf must not report a fake 100 %."""
    ref = [(0.0, 0.0), (1000.0, 0.0)]
    mod = [(0.0, 1.0), (1000.0, 1.0)]
    for bad in ([np.nan], [np.inf], [50.0, np.nan], [50.0, np.inf]):
        with pytest.raises(ValueError):
            buffer_overlap(mod, ref, bad)


def test_buffer_overlap_rejects_nonfinite_step():
    ref = [(0.0, 0.0), (100.0, 0.0)]
    mod = [(0.0, 1.0), (100.0, 1.0)]
    for bad in (np.nan, np.inf):
        with pytest.raises(ValueError):
            buffer_overlap(mod, ref, [50.0], step=bad)


def test_mean_pairwise_overlap_rejects_nonpositive_distance():
    ref = np.array([[0.0, 0.0], [100.0, 0.0]])
    mod = np.array([[0.0, 1.0], [100.0, 1.0]])
    for bad in (0.0, -5.0, np.nan, np.inf):
        with pytest.raises(ValueError):
            mean_pairwise_overlap([ref, mod], bad)


def test_mean_pairwise_overlap():
    ref = np.array([[0.0, 0.0], [100.0, 0.0]])
    near = np.array([[0.0, 0.5], [100.0, 0.5]])
    far = np.array([[0.0, 500.0], [100.0, 500.0]])
    assert mean_pairwise_overlap([ref, near], 2.0) == 100.0
    assert mean_pairwise_overlap([ref, far], 2.0) == 0.0
    assert np.isnan(mean_pairwise_overlap([ref], 2.0))


# --- batch-validation metrics (Manière et al. 2021) ------------------------

def test_normalized_deviation_area_is_mean_offset():
    """A parallel path offset by 50 m along a 1 km leg: area 50,000 m²,
    NDA = 50 m = 0.05 km²/km. Endpoint snapping adds two end triangles."""
    from core.validation import normalized_deviation_area, leg_metrics
    ref = np.array([[0.0, 0.0], [1000.0, 0.0]])
    mod = np.array([[0.0, 0.0], [0.0, 50.0], [1000.0, 50.0], [1000.0, 0.0]])
    assert normalized_deviation_area(mod, ref) == pytest.approx(50.0)
    m = leg_metrics(mod, ref, buffer_distance=60.0)
    assert m["nda_m"] == pytest.approx(50.0)
    assert m["nda_km2_per_km"] == pytest.approx(0.05)
    assert m["pdi"] == pytest.approx(50.0)          # straight leg: same
    assert m["overlap_pct"] == pytest.approx(100.0)
    assert m["length_diff"] == pytest.approx(100.0)


def test_nda_differs_from_pdi_on_sinuous_reference():
    from core.validation import leg_metrics
    ref = np.array([[0.0, 0.0], [500.0, 500.0], [1000.0, 0.0]])
    mod = np.array([[0.0, 0.0], [1000.0, 0.0]])
    m = leg_metrics(mod, ref, buffer_distance=10.0)
    assert m["area"] == pytest.approx(250000.0)
    assert m["pdi"] == pytest.approx(250.0)                  # / 1000 m O-D
    assert m["nda_m"] == pytest.approx(250000.0 / (1000 * np.sqrt(2)))
    assert m["overlap_pct"] < 50.0


def test_identical_paths_score_perfectly():
    from core.validation import leg_metrics
    ref = np.array([[0.0, 0.0], [300.0, 400.0], [900.0, 400.0]])
    m = leg_metrics(ref, ref, buffer_distance=1.0)
    assert m["area"] == pytest.approx(0.0, abs=1e-6)
    assert m["nda_m"] == pytest.approx(0.0, abs=1e-9)
    assert m["overlap_pct"] == pytest.approx(100.0)
    assert m["length_diff"] == pytest.approx(0.0)


def test_summarise_quartiles_and_nan():
    from core.validation import summarise
    s = summarise([1.0, 2.0, 3.0, 4.0, float("nan"), None])
    assert s["n"] == 4 and s["median"] == pytest.approx(2.5)
    assert s["q1"] == pytest.approx(1.75) and s["q3"] == pytest.approx(3.25)
    assert summarise([])["n"] == 0


# --- areas on both sides add up ---------------------------

def test_deviations_to_both_sides_do_not_cancel():
    from core.validation import leg_metrics
    ref = [(0.0, 0.0), (400.0, 0.0)]
    mod = [(0.0, 0.0), (100.0, 100.0), (300.0, -100.0), (400.0, 0.0)]
    m = leg_metrics(mod, ref, buffer_distance=10.0)
    assert m["area"] == pytest.approx(20000.0)       # two triangles of 10,000
    assert m["pdi"] == pytest.approx(50.0)
    assert m["nda_m"] == pytest.approx(50.0)
    assert m["overlap_pct"] < 15.0


def test_area_ignores_frame_and_vertex_order():
    """Same area at UTM coordinates, rotated by 90 degrees, with extra
    vertices and with the two lines swapped."""
    ref = np.array([(0.0, 0.0), (400.0, 0.0)])
    mod = np.array([(0.0, 0.0), (100.0, 100.0), (200.0, 0.0), (300.0, -100.0),
                    (400.0, 0.0)])
    utm = np.array([700000.0, 3500000.0])
    assert pdi(mod + utm, ref + utm)["area"] == pytest.approx(20000.0)
    assert pdi(mod[:, ::-1], ref[:, ::-1])["area"] == pytest.approx(20000.0)
    dense = np.column_stack([np.linspace(0, 400, 38), np.zeros(38)])
    assert pdi(mod, dense)["area"] == pytest.approx(20000.0)
    assert pdi(ref, mod)["area"] == pytest.approx(20000.0)


def test_uncrossed_lines_keep_the_shoelace_area():
    rng = np.random.default_rng(3)
    x = np.linspace(0.0, 1000.0, 60)
    ref = np.column_stack([x, rng.uniform(-20, 20, 60)])
    mod = np.column_stack([x + rng.uniform(0, 5, 60), rng.uniform(50, 90, 60)])
    mod[0], mod[-1] = ref[0], ref[-1]
    poly = np.vstack([mod, ref[::-1]])
    px, py = poly.T
    shoelace = 0.5 * abs(px @ np.roll(py, -1) - py @ np.roll(px, -1))
    assert pdi(mod, ref)["area"] == pytest.approx(shoelace)


def test_area_of_crossing_random_profiles_matches_integral():
    """Two profiles over the same axis: the area is the integral of |dy|."""
    rng = np.random.default_rng(5)
    xa = np.concatenate([[0], np.sort(rng.uniform(0, 1000, 40)), [1000]])
    xb = np.concatenate([[0], np.sort(rng.uniform(0, 1000, 25)), [1000]])
    ya, yb = rng.normal(0, 50, 42), rng.normal(0, 50, 27)
    ya[[0, -1]] = yb[[0, -1]] = 0.0
    fine = np.linspace(0, 1000, 2_000_001)
    expected = np.mean(np.abs(np.interp(fine, xa, ya)
                              - np.interp(fine, xb, yb))) * 1000
    area = pdi(np.column_stack([xa, ya]), np.column_stack([xb, yb]))["area"]
    assert area == pytest.approx(expected, rel=1e-5)


def _switchbacks(n, offset):
    """n vertices zigzagging between x = 0 and 1000, all abscissae distinct."""
    k = np.arange(n)
    x = np.where((k // 2 + k) % 2 == 0, 0.0, 1000.0) + 1e-3 * k
    return np.column_stack([x, 10.0 * k + offset])


def test_area_memory_grows_linearly_on_switchbacks():
    """Two switchback lines, sheared so that neither axis is cheap to sweep."""
    import tracemalloc
    peaks = []
    for n in (500, 2000):
        a, b = _switchbacks(n, 3.0), _switchbacks(n, 0.0)
        a[:, 1] += 5.0 * n * a[:, 0] / 1000.0
        b[:, 1] += 5.0 * n * b[:, 0] / 1000.0
        tracemalloc.start()
        pdi(a, b)
        peaks.append(tracemalloc.get_traced_memory()[1])
        tracemalloc.stop()
    assert peaks[1] < 40 * 2**20
    assert peaks[1] < 6 * max(peaks[0], 2**20)


@pytest.mark.parametrize("block", [1, 7, 1000])
def test_area_does_not_depend_on_the_sweep_blocks(block, monkeypatch):
    from core import validation
    rng = np.random.default_rng(11)
    a, b = rng.normal(0, 100, (60, 2)), rng.normal(0, 100, (45, 2))
    whole = pdi(a, b)["area"]
    monkeypatch.setattr(validation, "_SWEEP_BLOCK", block)
    assert pdi(a, b)["area"] == pytest.approx(whole, rel=1e-12)


def test_area_of_tangled_lines_matches_pixel_count():
    """|winding number| integrated on a fine grid, as an independent check."""
    rng = np.random.default_rng(2)
    a, b = rng.uniform(0, 10, (9, 2)), rng.uniform(0, 10, (7, 2))
    a[0], a[-1] = b[0], b[-1]
    poly = np.vstack([a, b[::-1]])
    g = (np.arange(1200) + 0.5) / 120.0
    x, y = np.meshgrid(g, g)
    winding = np.zeros(x.shape)
    for (x0, y0), (x1, y1) in zip(poly, np.roll(poly, -1, axis=0)):
        if y0 == y1:
            continue
        hit = (np.minimum(y0, y1) <= y) & (y < np.maximum(y0, y1))
        left = x < x0 + (y - y0) * (x1 - x0) / (y1 - y0)
        winding += np.where(hit & left, np.sign(y1 - y0), 0.0)
    expected = np.abs(winding).sum() / 120.0**2
    assert pdi(a, b)["area"] == pytest.approx(expected, rel=2e-3)


def _dense_tangle(n, rng):
    """Every edge spans the full width, so nearly all pairs cross."""
    k = np.arange(n)
    return np.column_stack([np.where(k % 2, 1000.0, 0.0),
                            rng.uniform(0, 1000, n)])


def test_many_crossings_in_one_slab():
    """The work must grow with the number of edge pairs, not with crossings
    times edges (2.5 s for 800 vertices before, growing cubically)."""
    import time
    rng = np.random.default_rng(6)
    a, b = _dense_tangle(600, rng), _dense_tangle(600, rng)
    b[0], b[-1] = a[0], a[-1]
    began = time.perf_counter()
    area = pdi(a, b)["area"]
    assert time.perf_counter() - began < 5.0
    # Independent value: |winding| integrated along vertical sample lines.
    poly = np.vstack([a, b[::-1]])
    p, q = poly, np.roll(poly, -1, axis=0)
    keep = p[:, 0] != q[:, 0]
    p, q = p[keep], q[keep]
    total = 0.0
    xs = (np.arange(400) + 0.5) * 2.5
    for x in xs:
        y = p[:, 1] + (x - p[:, 0]) * (q - p)[:, 1] / (q - p)[:, 0]
        order = np.argsort(y)
        w = np.abs(np.cumsum(np.sign(q[:, 0] - p[:, 0])[order]))[:-1]
        total += float(np.sum(w * np.diff(y[order])))
    assert area == pytest.approx(total * 2.5, rel=1e-3)


def test_coincident_and_touching_edges():
    """Vertices on a coarse lattice: shared edges, shared vertices, overlaps.
    Shifting one line by a hair must change the area by a hair only."""
    rng = np.random.default_rng(9)
    for _ in range(40):
        a = np.round(rng.normal(0, 2, (14, 2))) * 10.0
        b = np.round(rng.normal(0, 2, (11, 2))) * 10.0
        b[0], b[-1] = a[0], a[-1]
        moved = b.copy()
        moved[1:-1] += rng.normal(0, 1e-7, (9, 2))
        assert pdi(a, b)["area"] == pytest.approx(
            pdi(a, moved)["area"], abs=1e-2)


def test_max_deviation_known_distances():
    ref = [(0, 0), (1000, 0)]
    assert max_deviation(ref, ref, step=5) == 0.0
    # a bend of the model and the same bend of the reference count alike
    bend = [(0, 0), (500, 120), (1000, 0)]
    assert max_deviation(bend, ref, step=5) == pytest.approx(120)
    assert max_deviation(ref, bend, step=5) >= 500 * 120 / np.hypot(500, 120) - 5
    # parallel lines
    assert max_deviation([(0, 30), (1000, 30)], ref, step=5) == pytest.approx(30)


def test_max_deviation_sees_a_detour_of_either_line():
    ref = [(0, 0), (1000, 0)]
    spur = [(0, 0), (500, 0), (500, 300), (500, 0), (1000, 0)]
    assert max_deviation(ref, spur, step=5) == pytest.approx(300)
    assert max_deviation(spur, ref, step=5) == pytest.approx(300)
    assert leg_metrics(spur, ref, 100)["max_dev_m"] == pytest.approx(300)


def test_max_deviation_is_symmetric_and_within_the_step():
    rng = np.random.default_rng(3)
    for _ in range(10):
        a = np.cumsum(rng.normal(20, 40, (60, 2)), axis=0)
        b = np.cumsum(rng.normal(20, 40, (60, 2)), axis=0)
        fine = max(_point_to_polyline_dist(_densify(a, 0.5), b).max(),
                   _point_to_polyline_dist(_densify(b, 0.5), a).max())
        got = max_deviation(a, b, step=5)
        assert got == max_deviation(b, a, step=5)
        assert fine - 5 <= got <= fine + 0.5


@pytest.mark.parametrize("step", [0, -1, np.nan, np.inf])
def test_max_deviation_rejects_bad_step(step):
    with pytest.raises(ValueError):
        max_deviation([(0, 0), (1, 0)], [(0, 0), (1, 0)], step=step)


def test_max_deviation_degenerate_lines():
    point = [(5, 5)]
    assert max_deviation(point, point) == 0.0
    assert max_deviation(point, [(5, 5), (5, 45)]) == pytest.approx(40)


# --- multipart lines -------------------------------------------------------

def test_joining_parts_keeps_the_whole_line():
    """Regression: only the first part of a multipart reference was used."""
    utm = np.array([500000.0, 3500000.0])
    a = utm + [[0, 0], [100, 0]]
    b = utm + [[100, 1e-6], [900, 0]]                # round-off at the joint
    line = join_line_parts([a, b])
    assert len(line) == 3
    assert path_length(line) == pytest.approx(900.0)
    assert np.array_equal(join_line_parts([a]), a)


def test_parts_that_do_not_meet_are_not_joined():
    a, b = [[0, 0], [100, 0]], [[101, 0], [900, 0]]
    assert join_line_parts([a, b]) is None
    assert join_line_parts([[[100, 0], [900, 0]], a]) is None   # wrong order
    assert join_line_parts([a, [[900, 0], [100, 0]]]) is None   # reversed


def test_empty_parts_are_ignored():
    a = [[0, 0], [100, 0]]
    assert len(join_line_parts([[], a, [[5, 5]]])) == 2
    assert join_line_parts([]).shape == (0, 2)
