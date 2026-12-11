# -*- coding: utf-8 -*-
"""Shared parameters for repeating a validation over several DEMs.

Two kinds of variants, one at a time: stochastic realisations of the main DEM
(simulated vertical error, as in the stochastic least-cost path) or
alternative DEM rasters chosen by the user (another resampling, a shifted
grid, another product). Off by default, so existing models run unchanged.
"""

import numpy as np

from qgis.core import (
    QgsProcessing, QgsProcessingParameterEnum,
    QgsProcessingParameterMultipleLayers, QgsProcessingParameterNumber,
)

from ..core.dem_variants import mean_slope, stochastic_variants
from ._raster_params import load_metric_grid

N_DEM = "N_DEM"
RMSE = "DEM_RMSE"
AUTOCORR = "DEM_AUTOCORR"
MODEL = "DEM_ERROR_MODEL"
NUGGET = "DEM_NUGGET"
SEED = "DEM_SEED"
ALT_DEMS = "ALT_DEMS"

_MODELS = ["exponential", "spherical", "gaussian", "gaussian_filter"]
_MODEL_LABELS = ["Exponential variogram", "Spherical variogram",
                 "Gaussian variogram", "Fast Gaussian filter (approx.)"]


def add_dem_variant_params(alg):
    """Add the (advanced) DEM-variant parameters to ``alg``."""
    number = QgsProcessingParameterNumber
    params = (
        number(N_DEM, "Stochastic DEM realisations (0 = main DEM only)",
               type=number.Integer, defaultValue=0, minValue=0),
        number(RMSE, "DEM vertical RMSE of the realisations [m]",
               type=number.Double, defaultValue=0.0, minValue=0.0),
        number(AUTOCORR, "DEM error autocorrelation range [m]",
               type=number.Double, defaultValue=0.0, minValue=0.0),
        QgsProcessingParameterEnum(
            MODEL, "DEM error model", options=_MODEL_LABELS, defaultValue=0),
        number(NUGGET, "Nugget (uncorrelated fraction, 0–1; variogram only)",
               type=number.Double, defaultValue=0.0, minValue=0.0,
               maxValue=0.99),
        number(SEED, "Random seed of the realisations (optional)",
               type=number.Integer, optional=True),
        QgsProcessingParameterMultipleLayers(
            ALT_DEMS, "Alternative DEMs (optional; instead of realisations)",
            layerType=QgsProcessing.TypeRaster, optional=True),
    )
    for p in params:
        p.setFlags(p.flags() | number.FlagAdvanced)
        alg.addParameter(p)


def read_dem_variants(alg, parameters, context, feedback, grid, crs, legs,
                      prepare):
    """Read the DEM-variant parameters.

    Parameters
    ----------
    grid, crs : the main DEM (RasterGrid) and its CRS.
    legs : the legs read on the main DEM (:func:`algorithms._legs.read_legs`).
    prepare : callable(RasterGrid) -> dict with the variant's ``legs`` and the
        rasters aligned with it (``multiplier``, ``penalty_layers``); only
        called for alternative DEMs.

    Returns
    -------
    ``(legs, variants, n)``. ``variants`` is ``None`` (and ``n`` 0) when the
    option is off. With alternative DEMs the main DEM is the first variant,
    and ``legs`` is reduced to the legs usable on every DEM.
    """
    n = alg.parameterAsInt(parameters, N_DEM, context)
    layers = alg.parameterAsLayerList(parameters, ALT_DEMS, context) or []
    if n and layers:
        raise ValueError("Choose either stochastic DEM realisations or "
                         "alternative DEMs, not both.")
    if n:
        return legs, _realisations(
            alg, parameters, context, feedback, grid, n), n
    if not layers:
        return legs, None, 0

    variants = []
    for i, layer in enumerate(layers):
        what = "Alternative DEM %d (%s)" % (i + 1, layer.name())
        if layer.crs() != crs:
            raise ValueError("%s must have the CRS of the main DEM (%s)."
                             % (what, crs.authid()))
        vgrid = load_metric_grid(layer, feedback.pushWarning, what)
        feedback.pushInfo("Reading legs on %s …" % what)
        variants.append(dict(prepare(vgrid), dem=vgrid.array, gt=vgrid.gt))
    variants.insert(0, {"dem": grid.array, "legs": legs})

    common = set.intersection(*[{leg["fid"] for leg in v["legs"]}
                                for v in variants])
    dropped = sorted({leg["fid"] for leg in legs} - common)
    if dropped:
        feedback.pushWarning(
            "Leg(s) %s cannot be used on every DEM and are left out."
            % ", ".join(str(f) for f in dropped))
    for v in variants:
        v["legs"] = [leg for leg in v["legs"] if leg["fid"] in common]
    return variants[0]["legs"], variants, len(variants)


def _realisations(alg, parameters, context, feedback, grid, n):
    rmse = alg.parameterAsDouble(parameters, RMSE, context)
    vrange = alg.parameterAsDouble(parameters, AUTOCORR, context)
    model = _MODELS[alg.parameterAsEnum(parameters, MODEL, context)]
    nugget = alg.parameterAsDouble(parameters, NUGGET, context)
    if rmse <= 0:
        raise ValueError("Stochastic DEM realisations need a DEM vertical "
                         "RMSE > 0.")
    if vrange < grid.cellsize:
        feedback.pushWarning(
            "The DEM error autocorrelation range (%g m) is below the cell "
            "size (%g m): the error is uncorrelated noise, which roughens "
            "the terrain strongly. Real DEM error is spatially correlated."
            % (vrange, grid.cellsize))
    if parameters.get(SEED) is None:
        seed = int(np.random.default_rng().integers(2 ** 31 - 1))
    else:
        seed = alg.parameterAsInt(parameters, SEED, context)

    def variants(count):
        return stochastic_variants(
            grid.array, count, rmse, vrange, grid.cellsize,
            np.random.default_rng(seed), model=model, nugget=nugget)

    base = mean_slope(grid.array, grid.cellsize)
    rough = mean_slope(next(variants(1))["dem"], grid.cellsize)
    feedback.pushInfo(
        "%d DEM realisation(s), RMSE %g m, range %g m, seed %d. Mean slope "
        "between cells: main DEM %.1f %%, first realisation %.1f %%."
        % (n, rmse, vrange, seed, 100 * base, 100 * rough))
    if rough > 1.25 * base:
        feedback.pushWarning(
            "The simulated error raises the mean slope by %.0f %%. The fit "
            "then also measures how the cost model copes with rougher "
            "terrain; check RMSE and range against the DEM's accuracy."
            % (100 * (rough / base - 1) if base > 0 else 100))
    return variants(n)
