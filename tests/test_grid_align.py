# -*- coding: utf-8 -*-
"""Geo-grid regularity and alignment checks (pure, no GDAL)."""

import numpy as np
import pytest

from core.grid_align import (
    check_regular_geotransform, assert_regular_geotransform,
    check_grids_aligned, assert_grids_aligned, xy_to_rowcol, check_cellsize,
)

# A north-up, unrotated, 10 m square-pixel geotransform.
GT = (500000.0, 10.0, 0.0, 4000000.0, 0.0, -10.0)


def test_xy_to_rowcol_inside():
    assert xy_to_rowcol(GT, 500000.0, 4000000.0) == (0, 0)   # origin corner
    assert xy_to_rowcol(GT, 500025.0, 3999975.0) == (2, 2)   # inside cell


def test_xy_to_rowcol_just_west_is_negative():
    """A point a fraction west of the origin must map to col -1, not 0."""
    row, col = xy_to_rowcol(GT, 499999.0, 3999975.0)
    assert col == -1


def test_xy_to_rowcol_just_north_is_negative():
    """A point a fraction north of the origin must map to row -1, not 0."""
    row, col = xy_to_rowcol(GT, 500025.0, 4000001.0)
    assert row == -1


def test_xy_to_rowcol_floor_not_truncate():
    """floor != int for negative offsets — this is the regression guard."""
    # 0.5 pixel west and north of origin.
    assert xy_to_rowcol(GT, 499995.0, 4000005.0) == (-1, -1)


def test_regular_geotransform_accepts_north_up_square():
    ok, reason = check_regular_geotransform(GT)
    assert ok, reason


def test_regular_geotransform_rejects_rotation():
    rotated = (500000.0, 10.0, 0.5, 4000000.0, 0.5, -10.0)
    ok, _ = check_regular_geotransform(rotated)
    assert not ok
    with pytest.raises(ValueError):
        assert_regular_geotransform(rotated)


def test_regular_geotransform_rejects_non_square():
    rect = (500000.0, 10.0, 0.0, 4000000.0, 0.0, -12.0)
    ok, _ = check_regular_geotransform(rect)
    assert not ok


def test_regular_geotransform_tolerates_rounding_noise():
    noisy = (500000.0, 10.0, 0.0, 4000000.0, 0.0, -10.000001)
    ok, reason = check_regular_geotransform(noisy)
    assert ok, reason


def test_aligned_grids_match():
    ok, reason = check_grids_aligned(GT, (100, 120), GT, (100, 120))
    assert ok, reason


def test_alignment_rejects_shape_mismatch():
    ok, _ = check_grids_aligned(GT, (100, 120), GT, (100, 121))
    assert not ok


def test_alignment_rejects_origin_shift():
    shifted = (500005.0, 10.0, 0.0, 4000000.0, 0.0, -10.0)   # half a pixel east
    ok, reason = check_grids_aligned(GT, (100, 120), shifted, (100, 120))
    assert not ok
    assert "x-origin" in reason


def test_alignment_rejects_resolution_mismatch():
    coarse = (500000.0, 20.0, 0.0, 4000000.0, 0.0, -20.0)
    ok, _ = check_grids_aligned(GT, (100, 120), coarse, (100, 120))
    assert not ok


def test_alignment_tolerates_rounding_noise():
    noisy = (500000.0 + 1e-7, 10.0, 0.0, 4000000.0 - 1e-7, 0.0, -10.0)
    ok, reason = check_grids_aligned(GT, (100, 120), noisy, (100, 120))
    assert ok, reason


def test_assert_grids_aligned_message_includes_label():
    coarse = (500000.0, 20.0, 0.0, 4000000.0, 0.0, -20.0)
    with pytest.raises(ValueError, match="Barrier/multiplier raster"):
        assert_grids_aligned(GT, (100, 120), coarse, (100, 120),
                             "Barrier/multiplier raster")


# --- cell-size plausibility (degree grids read as metres) -------------------

def test_check_cellsize_metric_is_silent():
    assert check_cellsize(30.0) == ""
    assert check_cellsize(1.0) == ""


def test_check_cellsize_flags_degree_grid():
    # 1 arc-second, the Via Egnatia failure case (EPSG:4326 DEM).
    msg = check_cellsize(1.0 / 3600.0)
    assert "degrees" in msg and "Reproject" in msg


def test_check_cellsize_sub_metre_is_soft_warning():
    msg = check_cellsize(0.5)
    assert msg and "degrees" not in msg and "sub-metre" in msg


@pytest.mark.parametrize("bad", [0.0, -10.0, float("nan"), float("inf"), "x"])
def test_check_cellsize_rejects_non_positive(bad):
    with pytest.raises(ValueError):
        check_cellsize(bad)


def test_build_conductance_warns_on_degree_cellsize(slope_dem):
    from core.conductance import build_conductance, build_conductance_friction
    from core.cost_functions import tobler

    with pytest.warns(UserWarning, match="degrees"):
        build_conductance(slope_dem, 1.0 / 3600.0, tobler)
    with pytest.warns(UserWarning, match="degrees"):
        build_conductance_friction(np.ones_like(slope_dem), 1.0 / 3600.0)


def test_build_conductance_metric_cellsize_no_warning(slope_dem, cellsize):
    import warnings

    from core.conductance import build_conductance
    from core.cost_functions import tobler

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        build_conductance(slope_dem, cellsize, tobler)


def test_build_conductance_rejects_zero_cellsize(slope_dem):
    from core.conductance import build_conductance
    from core.cost_functions import tobler

    with pytest.raises(ValueError):
        build_conductance(slope_dem, 0.0, tobler)
