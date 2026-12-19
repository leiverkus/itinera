# -*- coding: utf-8 -*-
"""Generate one spatially-autocorrelated DEM error realisation."""

from qgis.core import (
    QgsProcessingAlgorithm, QgsProcessingParameterRasterLayer,
    QgsProcessingParameterEnum, QgsProcessingParameterNumber,
    QgsProcessingParameterRasterDestination,
)
import numpy as np

from ..core.stochastic import add_dem_error, applied_rmse
from ._raster_params import load_metric_grid


class DemErrorAlgorithm(QgsProcessingAlgorithm):
    DEM = "DEM"
    RMSE = "RMSE"
    AUTOCORR = "AUTOCORR"
    MODEL = "MODEL"
    NUGGET = "NUGGET"
    SEED = "SEED"
    OUTPUT = "OUTPUT"

    _ERROR_MODELS = ["exponential", "spherical", "gaussian", "gaussian_filter"]
    _MODEL_LABELS = ["Exponential (variogram)", "Spherical (variogram)",
                     "Gaussian (variogram)", "Gaussian filter (fast)"]

    def initAlgorithm(self, config=None):
        self.addParameter(QgsProcessingParameterRasterLayer(
            self.DEM, "Digital Elevation Model"))
        self.addParameter(QgsProcessingParameterNumber(
            self.RMSE, "Vertical RMSE (m)",
            type=QgsProcessingParameterNumber.Double,
            defaultValue=2.0, minValue=0.0))
        self.addParameter(QgsProcessingParameterNumber(
            self.AUTOCORR, "Autocorrelation range (m)",
            type=QgsProcessingParameterNumber.Double,
            defaultValue=100.0, minValue=0.0))
        self.addParameter(QgsProcessingParameterEnum(
            self.MODEL, "Error model", options=self._MODEL_LABELS,
            defaultValue=0))
        self.addParameter(QgsProcessingParameterNumber(
            self.NUGGET, "Nugget (uncorrelated fraction, 0–1; variogram only)",
            type=QgsProcessingParameterNumber.Double,
            defaultValue=0.0, minValue=0.0, maxValue=0.99))
        self.addParameter(QgsProcessingParameterNumber(
            self.SEED, "Random seed (optional, for reproducibility)",
            type=QgsProcessingParameterNumber.Integer, optional=True))
        self.addParameter(QgsProcessingParameterRasterDestination(
            self.OUTPUT, "Perturbed DEM (one error realisation)"))

    def processAlgorithm(self, parameters, context, feedback):
        dem_layer = self.parameterAsRasterLayer(parameters, self.DEM, context)
        rmse = self.parameterAsDouble(parameters, self.RMSE, context)
        autocorr = self.parameterAsDouble(parameters, self.AUTOCORR, context)
        model = self._ERROR_MODELS[
            self.parameterAsEnum(parameters, self.MODEL, context)]
        nugget = self.parameterAsDouble(parameters, self.NUGGET, context)
        out_path = self.parameterAsOutputLayer(parameters, self.OUTPUT, context)

        raw_seed = parameters.get(self.SEED)
        seed = None if raw_seed is None else self.parameterAsInt(
            parameters, self.SEED, context)
        rng = np.random.default_rng(seed)

        grid = load_metric_grid(dem_layer, feedback.pushWarning)
        feedback.pushInfo(
            "Simulating a %s error field (requested RMSE %.3g m, range "
            "%.3g m) …"
            % (model, rmse, autocorr))
        perturbed = add_dem_error(
            grid.array, rmse, autocorr, grid.cellsize, rng,
            model=model, nugget=nugget)

        # Measured on the values as saved: Float32 resolves about 0.1 mm at
        # 1000 m, so a tiny error can be rounded away.
        applied = applied_rmse(grid.array, grid.as_stored(perturbed))
        feedback.pushInfo("RMSE of the applied error: %.3g m" % applied)
        valid = int(np.count_nonzero(np.isfinite(grid.array)))
        if rmse > 0 and valid < 2:
            feedback.pushWarning(
                "No error field was added: the DEM has %d valid cell(s), and "
                "an error with mean 0 needs at least two. Requested RMSE "
                "%.3g m, applied %.3g m." % (valid, rmse, applied))
        elif rmse > 0 and abs(applied - rmse) > 0.01 * rmse:
            feedback.pushWarning(
                "The applied error has an RMSE of %.3g m instead of the "
                "requested %.3g m: the output raster (Float32) rounds "
                "elevations too coarsely for an error this small."
                % (applied, rmse))

        grid.write_like(out_path, perturbed)
        return {self.OUTPUT: out_path}

    def name(self):
        return "demerrorrealisation"

    def displayName(self):
        return "DEM error realisation"

    def group(self):
        return "Tools"

    def groupId(self):
        return "tools"

    def shortHelpString(self):
        return ("Generates one spatially-autocorrelated DEM error realisation "
                "and adds it to the DEM. The error field is a Gaussian random "
                "field with the chosen variogram model (exponential / spherical "
                "/ gaussian, FFT spectral simulation) scaled to the target "
                "vertical RMSE, with an optional nugget (uncorrelated fraction). "
                "A fast Gaussian-filter approximation is also available. This is "
                "an Itinera construction in the spirit of the correlated "
                "DEM-error literature (Hunter & Goodchild 1997 use an "
                "autoregressive model; Lewis 2021 uses filtered noise + "
                "sink-fill), not a reproduction of a specific method.\n\n"
                "Useful for inspecting how DEM uncertainty perturbs the terrain, "
                "and as the building block of the Stochastic LCP corridor. Set a "
                "seed for reproducibility.")

    def createInstance(self):
        return DemErrorAlgorithm()
