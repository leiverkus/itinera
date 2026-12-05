# -*- coding: utf-8 -*-
"""Path validation metrics: PDI and buffer overlap."""

import numpy as np
import pytest

from core.validation import pdi, buffer_overlap, mean_pairwise_overlap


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
