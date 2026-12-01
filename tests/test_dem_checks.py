# -*- coding: utf-8 -*-
"""DEM elevation plausibility (units / scale-factor mistakes)."""

import numpy as np

from core.dem_checks import check_elevation_range


def test_normal_dem_is_silent(slope_dem):
    assert check_elevation_range(slope_dem) == ""


def test_dead_sea_and_high_mountains_are_fine():
    assert check_elevation_range(np.array([[-430.0, 0.0], [5000.0, 8849.0]])) == ""


def test_centimetre_dem_is_flagged(slope_dem):
    msg = check_elevation_range(slope_dem * 100.0 + 50000.0)
    assert "terrestrial range" in msg and "scale factor" in msg


def test_negative_out_of_range_is_flagged():
    assert check_elevation_range(np.array([[-2000.0, 10.0]]))


def test_nodata_ignored_and_all_nodata_flagged(slope_dem):
    dem = slope_dem.copy()
    dem[0, 0] = np.nan
    assert check_elevation_range(dem) == ""
    assert "no valid" in check_elevation_range(np.full((3, 3), np.nan))


def test_flat_dem_is_flagged(flat_dem):
    assert "flat" in check_elevation_range(flat_dem)
