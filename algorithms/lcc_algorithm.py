# -*- coding: utf-8 -*-
"""Least-cost corridor between an origin and a destination."""

from qgis.core import (
    QgsProcessingAlgorithm, QgsProcessingParameterRasterLayer,
    QgsProcessingParameterFeatureSource, QgsProcessingParameterEnum,
    QgsProcessingParameterRasterDestination, QgsProcessing,
)

from ..core.conductance import build_conductance
from ..core.corridor import corridor
from ..core import cost_functions as cf
from ._raster_params import (
    load_aligned_raster, load_metric_grid, warn_if_large,
)
from ._points import (
    make_transform, source_to_nodes, add_snap_params, make_point_resolver,
)
from ._cost_params import add_cost_params, read_cost_params


class CorridorAlgorithm(QgsProcessingAlgorithm):
    DEM = "DEM"
    ORIGIN = "ORIGIN"
    DEST = "DEST"
    COST_FN = "COST_FN"
    NEIGHBOURS = "NEIGHBOURS"
    MULTIPLIER = "MULTIPLIER"
    OUTPUT = "OUTPUT"

    _NEIGHBOUR_VALS = [4, 8, 16]

    def initAlgorithm(self, config=None):
        self.addParameter(QgsProcessingParameterRasterLayer(
            self.DEM, "Digital Elevation Model"))
        self.addParameter(QgsProcessingParameterFeatureSource(
            self.ORIGIN, "Origin point", [QgsProcessing.TypeVectorPoint]))
        self.addParameter(QgsProcessingParameterFeatureSource(
            self.DEST, "Destination point", [QgsProcessing.TypeVectorPoint]))
        self.addParameter(QgsProcessingParameterEnum(
            self.COST_FN, "Cost function",
            options=cf.COST_FUNCTION_LABELS, defaultValue=0))
        add_cost_params(self)
        self.addParameter(QgsProcessingParameterEnum(
            self.NEIGHBOURS, "Neighbourhood",
            options=["4", "8", "16"], defaultValue=1))
        self.addParameter(QgsProcessingParameterRasterLayer(
            self.MULTIPLIER, "Barrier / multiplier raster (optional)",
            optional=True))
        add_snap_params(self)
        self.addParameter(QgsProcessingParameterRasterDestination(
            self.OUTPUT, "Corridor surface"))

    def processAlgorithm(self, parameters, context, feedback):
        dem_layer = self.parameterAsRasterLayer(parameters, self.DEM, context)
        origin_src = self.parameterAsSource(parameters, self.ORIGIN, context)
        dest_src = self.parameterAsSource(parameters, self.DEST, context)
        fn_idx = self.parameterAsEnum(parameters, self.COST_FN, context)
        nb = self._NEIGHBOUR_VALS[
            self.parameterAsEnum(parameters, self.NEIGHBOURS, context)]
        out_path = self.parameterAsOutputLayer(parameters, self.OUTPUT, context)

        grid = load_metric_grid(dem_layer, feedback.pushWarning)
        cost_fn = cf.COST_FUNCTIONS[cf.COST_FUNCTION_KEYS[fn_idx]]
        cost_params = read_cost_params(self, parameters, context)
        multiplier = load_aligned_raster(
            self.parameterAsRasterLayer(parameters, self.MULTIPLIER, context),
            grid, dem_layer.crs(), "Barrier/multiplier raster")

        warn_if_large(grid, nb, feedback)
        feedback.pushInfo("Building conductance matrix …")
        matrix, rows, cols = build_conductance(
            grid.array, grid.cellsize, cost_fn, neighbours=nb,
            multiplier=multiplier, cost_params=cost_params)

        tc = context.transformContext()
        dem_crs = dem_layer.crs()
        o = source_to_nodes(
            origin_src, grid, cols,
            make_transform(origin_src.sourceCrs(), dem_crs, tc),
            first_only=True)
        d = source_to_nodes(
            dest_src, grid, cols,
            make_transform(dest_src.sourceCrs(), dem_crs, tc),
            first_only=True)
        if o is None or d is None:
            raise ValueError("Origin or destination is outside the DEM extent.")

        resolve = make_point_resolver(
            self, parameters, context, matrix, cols, grid.cellsize)
        o, _ = resolve.require(o, "Origin point", feedback)
        d, _ = resolve.require(d, "Destination point", feedback)

        feedback.pushInfo("Computing corridor (two accumulations) …")
        surface, minimum = corridor(matrix, o, d)
        feedback.pushInfo("Corridor minimum cost: %.3f" % minimum)

        grid.write_like(out_path, surface.reshape(rows, cols))
        return {self.OUTPUT: out_path}

    def name(self):
        return "corridor"

    def displayName(self):
        return "Least-cost corridor (LCC)"

    def group(self):
        return "Cost surfaces"

    def groupId(self):
        return "costsurfaces"

    def shortHelpString(self):
        return ("Sums accumulated-cost surfaces grown from origin and "
                "destination (the latter on the reversed graph, for "
                "anisotropy). Low values delineate the band of near-optimal "
                "routes. Threshold the output to extract a corridor of a "
                "chosen cost tolerance. The corridor is for travel from origin "
                "to destination; with anisotropic cost functions the reverse "
                "direction can give a different corridor. A point in an "
                "impassable cell (NoData, barrier <= 0) is reported; "
                "optionally it is moved to the nearest passable cell.")

    def createInstance(self):
        return CorridorAlgorithm()
