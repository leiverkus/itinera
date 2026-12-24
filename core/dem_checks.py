# -*- coding: utf-8 -*-
"""Plausibility checks on DEM elevation values — pure numpy, no GDAL/QGIS.

Itinera reads elevations as metres. Wrong vertical units or a mis-applied
scale factor (e.g. GEDTM30 v1.2 stores Float32 metres but carries a scale
factor of 0.1 in its metadata — applying it makes every height ten times too
small) scale every slope by the same factor and silently change the path.
These checks cannot prove the units right; they flag values outside the range
of terrestrial elevations, which catches centimetre/decimetre DEMs and
mis-scaled data in most real cases.
"""

import numpy as np

# Terrestrial elevation range with margin: Dead Sea shore ~ -430 m, Everest
# ~ 8849 m.
MIN_PLAUSIBLE_ELEVATION = -500.0
MAX_PLAUSIBLE_ELEVATION = 9000.0


def check_elevation_range(dem, *, min_plausible=MIN_PLAUSIBLE_ELEVATION,
                          max_plausible=MAX_PLAUSIBLE_ELEVATION):
    """Return a warning message for implausible elevations, else "".

    Ignores NoData (non-finite) cells. Flags an all-NoData DEM, values outside
    ``[min_plausible, max_plausible]`` metres (wrong units, e.g. centimetres,
    or a wrong scale/offset), and a DEM without any relief.
    """
    dem = np.asarray(dem, dtype=float)
    vals = dem[np.isfinite(dem)]
    if vals.size == 0:
        return "DEM has no valid (non-NoData) cells."
    lo, hi = float(vals.min()), float(vals.max())
    if lo < min_plausible or hi > max_plausible:
        return ("Elevations range from %.1f to %.1f, outside the "
                "terrestrial range (%g to %g m). Itinera reads elevations as "
                "metres; check the vertical units (cm, dm, feet?) and any "
                "scale factor / offset applied while preparing the DEM."
                % (lo, hi, min_plausible, max_plausible))
    if hi == lo:
        return ("DEM is flat (all elevations %.1f): slope-based cost "
                "functions will see no relief." % lo)
    return ""
