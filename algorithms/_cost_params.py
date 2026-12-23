# -*- coding: utf-8 -*-
"""Shared GUI parameters for parameterised cost functions.

Most cost functions are pure ``f(slope, distance)``. Pandolf additionally needs
a body mass, a carried load and a terrain factor; these are exposed once here and
threaded into the core builders via the ``cost_params`` dict, so every algorithm
that builds a conductance matrix can offer them with three identical lines. The
parameters are advanced (collapsed by default) and ignored by the functions that
do not read them, so they are harmless when another cost function is selected.

The critical-slope presets (Wheeled, Pack animal) read ``critical_up`` /
``critical_down``. Their GUI fields default to 0, meaning "use the function's
own preset" (8/15 % for Wheeled, 25/30 % for Pack animal); only values > 0 are
forwarded, so leaving them at 0 reproduces earlier results exactly. The
symmetric Herzog vehicle function reads ``critical_slope`` the same way
(0 = its preset 8 %). The *Custom formula* function reads ``formula``, a
string parsed safely (never ``eval``) by ``core.expression``; the *Slope-cost
table* function reads ``table`` (the file's text) and ``table_unit``, parsed as
numbers by ``core.slope_table``.

``max_slope`` is the exception: it works with every cost function, because the
core builders apply it themselves (0 = no limit, the default).
"""

from qgis.core import (
    QgsProcessingParameterNumber, QgsProcessingParameterString,
    QgsProcessingParameterFile, QgsProcessingParameterEnum,
)

from ..core.cost_functions import PANDOLF_MIN_MASS
from ..core.slope_table import UNITS as _TABLE_UNITS

MASS = "BODY_MASS"
LOAD = "LOAD"
TERRAIN = "TERRAIN_FACTOR"
CRITICAL_UP = "CRITICAL_UP"
CRITICAL_DOWN = "CRITICAL_DOWN"
CRITICAL_SLOPE = "CRITICAL_SLOPE"
FORMULA = "COST_FORMULA"
TABLE = "SLOPE_TABLE"
TABLE_UNIT = "SLOPE_TABLE_UNIT"
MAX_SLOPE = "MAX_SLOPE"

# A slope-cost table is a few hundred bytes; refuse anything absurdly large.
_MAX_TABLE_BYTES = 1024 * 1024


def add_cost_params(alg):
    """Add the cost-function parameters to ``alg``.

    Pandolf body mass / load / terrain factor, the critical up/downhill slopes
    of the Wheeled / Pack animal presets, formula and table, and the maximum
    slope, which holds for every cost function. Call from ``initAlgorithm``.
    Each is flagged advanced so it stays out of the way unless it is needed.
    """
    advanced = QgsProcessingParameterNumber.Double

    mass = QgsProcessingParameterNumber(
        MASS, "Body mass [kg] (Pandolf cost function; at least %g)"
        % PANDOLF_MIN_MASS,
        type=advanced, defaultValue=70.0, minValue=1.0)
    load = QgsProcessingParameterNumber(
        LOAD, "Carried load [kg] (Pandolf cost function)",
        type=advanced, defaultValue=0.0, minValue=0.0)
    terrain = QgsProcessingParameterNumber(
        TERRAIN, "Terrain factor (Pandolf cost function; 1.0 = treadmill)",
        type=advanced, defaultValue=1.0, minValue=0.1)

    crit_up = QgsProcessingParameterNumber(
        CRITICAL_UP,
        "Critical uphill slope [%] (Wheeled / Pack animal; 0 = preset)",
        type=advanced, defaultValue=0.0, minValue=0.0)
    crit_down = QgsProcessingParameterNumber(
        CRITICAL_DOWN,
        "Critical downhill slope [%] (Wheeled / Pack animal; 0 = preset)",
        type=advanced, defaultValue=0.0, minValue=0.0)

    crit_slope = QgsProcessingParameterNumber(
        CRITICAL_SLOPE,
        "Critical slope š [%] (Herzog vehicle; 0 = preset 8 %)",
        type=advanced, defaultValue=0.0, minValue=0.0)

    formula = QgsProcessingParameterString(
        FORMULA,
        "Custom cost formula in s (slope) and d (metres) — for 'Custom "
        "formula', e.g. (1 + (abs(s)/0.08)**2) * d",
        defaultValue="", optional=True)

    table = QgsProcessingParameterFile(
        TABLE,
        "Slope-cost table file (CSV: slope, cost per metre) — for "
        "'Slope-cost table'",
        behavior=QgsProcessingParameterFile.File,
        fileFilter="CSV / text (*.csv *.txt);;All files (*.*)",
        optional=True)
    table_unit = QgsProcessingParameterEnum(
        TABLE_UNIT, "Slope unit of the table",
        options=["Degrees", "Percent"], defaultValue=0)

    max_slope = QgsProcessingParameterNumber(
        MAX_SLOPE,
        "Maximum slope [%], uphill and downhill (all cost functions; steeper "
        "moves are impassable; 0 = no limit)",
        type=advanced, defaultValue=0.0, minValue=0.0)

    for p in (mass, load, terrain, crit_up, crit_down, crit_slope, formula,
              table, table_unit, max_slope):
        p.setFlags(p.flags() | QgsProcessingParameterNumber.FlagAdvanced)
        alg.addParameter(p)


def read_cost_params(alg, parameters, context):
    """Return the ``cost_params`` dict to forward to the core cost builders.

    Critical and maximum slopes are entered in percent and passed as rise/run
    fractions; they are included only when set (> 0), so 0 keeps each function's
    preset and sets no limit.
    """
    params = {
        "mass": alg.parameterAsDouble(parameters, MASS, context),
        "load": alg.parameterAsDouble(parameters, LOAD, context),
        "terrain": alg.parameterAsDouble(parameters, TERRAIN, context),
    }
    for name, key in ((CRITICAL_UP, "critical_up"),
                      (CRITICAL_DOWN, "critical_down"),
                      (CRITICAL_SLOPE, "critical_slope"),
                      (MAX_SLOPE, "max_slope")):
        pct = alg.parameterAsDouble(parameters, name, context)
        if pct > 0:
            params[key] = pct / 100.0
    formula = alg.parameterAsString(parameters, FORMULA, context).strip()
    if formula:
        params["formula"] = formula
    path = alg.parameterAsFile(parameters, TABLE, context)
    if path:
        params["table"] = _read_table(path)
        params["table_unit"] = _TABLE_UNITS[
            alg.parameterAsEnum(parameters, TABLE_UNIT, context)]
    return params


def _read_table(path):
    """Read a slope-cost table file as text (parsed later, never executed)."""
    with open(path, "rb") as fh:
        raw = fh.read(_MAX_TABLE_BYTES + 1)
    if len(raw) > _MAX_TABLE_BYTES:
        raise ValueError("Slope-cost table file is larger than 1 MB: %s" % path)
    return raw.decode("utf-8-sig", errors="replace")
