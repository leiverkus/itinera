# -*- coding: utf-8 -*-
"""Geo-grid regularity and alignment checks — pure Python, no GDAL/QGIS.

Kept GUI-free so it is unit-testable outside QGIS. ``RasterGrid`` (the GDAL
layer in ``core/raster_io.py``) and the Processing algorithm wrappers call into
these helpers to fail loudly on rasters that would otherwise produce silently
wrong indices.

A GDAL geotransform is the 6-tuple
``(x_origin, pixel_width, row_rotation, y_origin, col_rotation, pixel_height)``.
``RasterGrid.xy_to_rowcol`` and the slope/distance maths assume an axis-aligned
(unrotated, north-up) grid with square pixels.
"""

import math

# Cell sizes (in CRS units) below this are reported as implausible for a metric
# DEM. Sub-metre survey DEMs are legitimate, so this only ever warns.
MIN_PLAUSIBLE_CELLSIZE = 1.0
# Below this the cell size almost certainly is in degrees (1 arc-second is
# ~0.000278, 30 arc-seconds ~0.0083), not metres.
DEGREE_LIKE_CELLSIZE = 0.01

# Relative tolerance (fraction of a pixel) for comparing origins / pixel sizes.
_ALIGN_TOL = 1e-6
# Squareness check is a little more lenient — real DEMs carry rounding noise.
_SQUARE_TOL = 1e-3


def xy_to_rowcol(gt, x, y):
    """Map map coordinates (x, y) to integer (row, col) indices.

    Uses ``math.floor`` (not ``int``) so coordinates just outside the raster to
    the west or north map to -1, not 0 — ``int`` truncates toward zero and would
    wrongly report such points as the first row/column (inside the grid).
    Assumes a north-up, unrotated geotransform (``gt[2] == gt[4] == 0``).
    """
    col = math.floor((x - gt[0]) / gt[1])
    row = math.floor((y - gt[3]) / gt[5])
    return row, col


def check_regular_geotransform(gt, *, square_tol=_SQUARE_TOL):
    """Return ``(ok, reason)`` for an axis-aligned, square-pixel geotransform."""
    if gt[2] != 0.0 or gt[4] != 0.0:
        return False, "raster is rotated (geotransform rotation terms non-zero)"
    px, py = abs(gt[1]), abs(gt[5])
    if px == 0.0 or py == 0.0:
        return False, "raster has a zero pixel dimension"
    if abs(px - py) > square_tol * max(px, py):
        return False, "raster pixels are not square (%.6g x %.6g)" % (px, py)
    return True, ""


def assert_regular_geotransform(gt, *, square_tol=_SQUARE_TOL):
    """Raise ValueError unless the geotransform is north-up, unrotated, square."""
    ok, reason = check_regular_geotransform(gt, square_tol=square_tol)
    if not ok:
        raise ValueError(
            "Unsupported raster: %s. Itinera assumes north-up, unrotated, "
            "square pixels in a projected CRS (metres)." % reason)


def check_grids_aligned(gt_a, shape_a, gt_b, shape_b, *, align_tol=_ALIGN_TOL):
    """Return ``(ok, reason)``: same shape, origin and pixel size.

    ``shape_*`` are ``(rows, cols)`` tuples; ``gt_*`` are GDAL 6-tuples.
    """
    if tuple(shape_a) != tuple(shape_b):
        return False, ("raster sizes differ (%dx%d vs %dx%d)" % (
            shape_a[0], shape_a[1], shape_b[0], shape_b[1]))
    tol = align_tol * max(abs(gt_a[1]), abs(gt_a[5]), 1.0)
    for i, name in ((0, "x-origin"), (1, "pixel width"),
                    (3, "y-origin"), (5, "pixel height")):
        if abs(gt_a[i] - gt_b[i]) > tol:
            return False, "%s differs (%.10g vs %.10g)" % (name, gt_a[i], gt_b[i])
    return True, ""


def assert_grids_aligned(gt_a, shape_a, gt_b, shape_b, what,
                         *, align_tol=_ALIGN_TOL):
    """Raise ValueError unless grid B aligns with reference grid A."""
    ok, reason = check_grids_aligned(gt_a, shape_a, gt_b, shape_b, align_tol=align_tol)
    if not ok:
        raise ValueError(
            "%s must share the same grid as the DEM (identical extent, "
            "resolution and origin): %s." % (what, reason))


def check_cellsize(cellsize, *, min_plausible=MIN_PLAUSIBLE_CELLSIZE):
    """Return a warning message if ``cellsize`` is implausible for metres, else "".

    Itinera reads the cell size as metres: slope = dz / (cellsize * step). A DEM
    whose pixel size is in degrees (a geographic CRS, or a metric CRS merely
    *assigned* to a degree grid) inflates every slope by roughly 1e5, and the
    least-cost path then avoids any change in elevation. This check catches
    that from the number alone, so it also works where no CRS is available
    (the Python API).

    Raises
    ------
    ValueError if ``cellsize`` is not a positive finite number.
    """
    try:
        size = float(cellsize)
    except (TypeError, ValueError):
        raise ValueError("cellsize must be a number, got %r" % (cellsize,))
    if not math.isfinite(size) or size <= 0.0:
        raise ValueError("cellsize must be positive and finite, got %r"
                         % (cellsize,))
    if size < DEGREE_LIKE_CELLSIZE:
        return ("Cell size %.6g is far below 1 m and looks like degrees, not "
                "metres. Itinera reads the cell size as metres, so slopes "
                "would be inflated by orders of magnitude. Reproject the DEM "
                "to a projected CRS in metres (e.g. UTM) first." % size)
    if size < min_plausible:
        return ("Cell size %.6g is below %g m. This is fine for a sub-metre "
                "survey DEM; if the CRS is not in metres, reproject the DEM "
                "to a projected CRS in metres first." % (size, min_plausible))
    return ""
