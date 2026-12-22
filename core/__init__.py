# -*- coding: utf-8 -*-
"""Itinera — anisotropic least-cost path / corridor / FETE primitives.

Pure numpy/scipy, no QGIS and no GDAL. Kept GUI-free so it is unit-testable
outside QGIS and reused by both the Processing algorithms and the interactive
map tool. Published to PyPI this is the importable package ``itinera``; inside
the QGIS plugin it is the private ``core`` package.

Note: ``raster_io`` (GDAL) is intentionally NOT re-exported here, so importing
this package never pulls in ``osgeo``. The plugin imports ``raster_io`` directly
where it needs raster I/O.
"""

from .cost_functions import (
    tobler, tobler_offpath, herzog, naismith, llobera_sluckin,
    irmischer_clarke, minetti, pandolf, wheeled, pack_animal,
    herzog_vehicle, custom_formula, slope_table,
)
from .conductance import (
    build_conductance, build_conductance_friction,
    rowcol_to_node, node_to_rowcol,
)
from .lcp import accumulated_cost, least_cost_path, least_cost_paths
from .corridor import corridor, corridor_band
from .fete import fete
from .accessibility import accessibility
from .rsp import rsp_passages, RspNumericalError
from .circuit import current_density, restoration_score
from .multicriteria import composite_friction, describe_layer
from .validation import (
    pdi, buffer_overlap, mean_pairwise_overlap, path_length, join_line_parts,
    normalized_deviation_area, max_deviation, leg_metrics, summarise,
)
from .stochastic import (
    stochastic_lcp, add_dem_error, add_global_stochasticity,
    applied_rmse, simulate_error_field,
)
from .grid_align import (
    xy_to_rowcol,
    check_regular_geotransform, assert_regular_geotransform,
    check_grids_aligned, assert_grids_aligned,
    check_cellsize, MIN_PLAUSIBLE_CELLSIZE,
)
from .dem_checks import check_elevation_range
from .direction import direction_check
from .calibration import (
    calibrate, parse_grid_spec, expand_grid, evaluate_legs, separability,
    open_hypotheses, CalibrationError,
)
from .dem_variants import stochastic_variants, legs_over_variants
from .slope_table import (
    parse_slope_table, make_slope_table_cost, SlopeTableError,
)
from .expression import (
    parse_cost_formula, validate_cost_formula, is_symmetric_formula,
    FormulaError,
)
from .snap import passable_nodes, snap_to_passable
from .memory import estimate_conductance_bytes, format_bytes
from .resample import block_reduce_mean

__all__ = [
    # cost functions
    "tobler", "tobler_offpath", "herzog", "naismith", "llobera_sluckin",
    "irmischer_clarke", "minetti", "pandolf", "wheeled", "pack_animal",
    "herzog_vehicle", "custom_formula", "slope_table",
    # conductance
    "build_conductance", "build_conductance_friction",
    "rowcol_to_node", "node_to_rowcol",
    # paths
    "accumulated_cost", "least_cost_path", "least_cost_paths",
    "corridor", "corridor_band",
    "fete",
    # accessibility
    "accessibility",
    # randomized shortest paths
    "rsp_passages", "RspNumericalError",
    # circuit theory
    "current_density", "restoration_score",
    # multi-criteria
    "composite_friction", "describe_layer",
    # validation
    "pdi", "buffer_overlap", "mean_pairwise_overlap", "path_length",
    "join_line_parts",
    "normalized_deviation_area", "max_deviation", "leg_metrics", "summarise",
    # stochastic
    "stochastic_lcp", "add_dem_error", "add_global_stochasticity",
    "applied_rmse", "simulate_error_field",
    # grid / alignment
    "xy_to_rowcol",
    "check_regular_geotransform", "assert_regular_geotransform",
    "check_grids_aligned", "assert_grids_aligned",
    "check_cellsize", "MIN_PLAUSIBLE_CELLSIZE",
    # DEM plausibility
    "check_elevation_range",
    # user cost formulas (safe parser)
    "parse_cost_formula", "validate_cost_formula", "is_symmetric_formula",
    "FormulaError",
    # empirical slope-cost tables
    "parse_slope_table", "make_slope_table_cost", "SlopeTableError",
    # calibration against reference legs
    "calibrate", "parse_grid_spec", "expand_grid", "evaluate_legs",
    "separability", "open_hypotheses", "CalibrationError",
    # validation / calibration over DEM variants
    "stochastic_variants", "legs_over_variants",
    # direction check (forward vs reverse path)
    "direction_check",
    # snapping points to passable cells
    "passable_nodes", "snap_to_passable",
    # memory / resample
    "estimate_conductance_bytes", "format_bytes",
    "block_reduce_mean",
]
