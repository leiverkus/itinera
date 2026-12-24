# -*- coding: utf-8 -*-
"""The value of a penalty raster that means "no extra cost".

Shared by the composite friction and the calibration: the parameter, and
messages where a layer does not fit the value given.
"""

from qgis.core import QgsProcessingParameterString

from ..core.multicriteria import describe_layer, neutral_values

NEUTRAL = "NEUTRAL"


def add_neutral_param(alg, label):
    alg.addParameter(QgsProcessingParameterString(
        NEUTRAL, label, defaultValue="0", optional=True))


def read_neutral(alg, parameters, context, n, feedback):
    """The neutral value of each of the ``n`` layers (blank = 0).

    Models, batch files and scripts from before 0.19.0 do not pass the
    parameter. QGIS then fills in the default without a word, although these
    runs used 1, so say it here.
    """
    if n and NEUTRAL not in parameters:
        feedback.pushWarning(
            "The value meaning no extra cost was not given, so 0 is used. Up "
            "to version 0.18.0 it was always 1: an older model, batch file or "
            "script can now give OTHER PATHS. Set the value to 1 to repeat "
            "its results, or to 0 if 0 stands for 'no extra cost' in your "
            "penalty rasters.")
    text = alg.parameterAsString(parameters, NEUTRAL, context) or ""
    tokens = [t for t in text.replace(";", ",").split(",") if t.strip()]
    if not tokens or not n:
        return [0.0] * n
    try:
        return neutral_values([float(t) for t in tokens], n)
    except ValueError:
        raise ValueError(
            "The value meaning no extra cost must be one number, or one per "
            "penalty raster separated by commas (decimal point): %r for %d "
            "raster(s)." % (text, n))


def report_neutral(layers, neutral, feedback):
    """Warn about values below the neutral one and about layers without it."""
    for i, (layer, zero) in enumerate(zip(layers, neutral), start=1):
        d = describe_layer(layer, neutral=zero)
        if d is None:
            continue
        if d["below"]:
            text = (
                "Penalty raster %d has values below %g, the value meaning no "
                "extra cost (lowest %g, %.1f %% of its cells). They count as "
                "EASIER than normal ground, or as impassable if the result "
                "falls to 0 or less."
                % (i, zero, d["min"], 100 * d["below"]))
            if d["min"] == 0:
                text += (" If 0 stands for 'no extra cost' in this raster, set "
                         "the value meaning no extra cost to 0.")
            feedback.pushWarning(text)
        elif not d["has_neutral"]:
            feedback.pushWarning(
                "Penalty raster %d has no cell with the value %g, the value "
                "meaning no extra cost (lowest %g). It raises the cost "
                "everywhere, which weakens its contrasts and changes routes. "
                "If normal ground has another value in this raster, e.g. 1, "
                "set the value meaning no extra cost to it."
                % (i, zero, d["min"]))


def report_range(layers, invert, feedback):
    """Name the raw values the min-max methods take as cheapest and costliest."""
    for i, layer in enumerate(layers, start=1):
        d = describe_layer(layer)
        if d is None:
            continue
        flipped = bool(invert and invert[i - 1])
        if d["min"] == d["max"]:
            feedback.pushWarning(
                "Penalty raster %d has the same value (%g) everywhere. This "
                "method compares cells within the raster only and takes it as "
                "%s." % (i, d["min"], "the highest cost" if flipped
                         else "the lowest cost, however hard the ground is"))
            continue
        easy, hard = ((d["max"], d["min"]) if flipped
                      else (d["min"], d["max"]))
        feedback.pushInfo(
            "Penalty raster %d: %g gets the lowest cost, %g the highest "
            "(lowest and highest value within this raster)." % (i, easy, hard))
