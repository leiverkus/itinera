# -*- coding: utf-8 -*-
"""Read reference legs (known route sections) for validation and calibration.

Each line feature is one leg, digitised from start to end. Its first and last
vertex are mapped to DEM cells (optionally moved off impassable cells via the
shared point resolver); the full line is the reference the least-cost path is
compared with.
"""

from qgis.core import QgsFeatureRequest

from ._points import feature_line_coords


def read_legs(source, grid, n_cols, xform, resolve, feedback,
              set_field=None, train_value=None, unit_field=None):
    """Return a list of leg dicts for :mod:`core.calibration` / validation.

    Each dict has ``fid``, ``start`` / ``end`` (node indices), ``ref`` (Nx2
    coordinates in the DEM CRS), ``set_name`` (the set field's value as text,
    "" without a field) and ``set``: ``"train"`` when there is no set field or
    the value equals ``train_value`` (case-insensitive), else ``"valid"``.
    ``unit`` is the ``unit_field``'s value as text (``None`` without a field or
    value): legs sharing it are not independent of each other.
    Legs that cannot be used are skipped with a warning.
    """
    legs = []
    for feat in source.getFeatures(QgsFeatureRequest()):
        fid = int(feat.id())
        label = "Leg %d" % fid
        ref = feature_line_coords(feat, xform)
        if ref is None:
            feedback.pushWarning("%s has no line geometry – skipped." % label)
            continue
        nodes = []
        for (x, y), end in ((ref[0], "start"), (ref[-1], "end")):
            r, c = grid.xy_to_rowcol(x, y)
            if not grid.in_bounds(r, c):
                feedback.pushWarning("%s %s is outside the DEM – skipped."
                                     % (label, end))
                nodes = None
                break
            node, _ = resolve(r * n_cols + c, "%s %s" % (label, end), feedback)
            if node is None:
                feedback.pushWarning(resolve.last_error + " Skipped.")
                nodes = None
                break
            nodes.append(node)
        if nodes is None:
            continue
        set_name = ""
        if set_field:
            value = feat[set_field]
            set_name = "" if value is None else str(value)
        is_train = (not set_field or train_value is None
                    or set_name.strip().lower() == train_value.strip().lower())
        unit = None
        if unit_field:
            value = feat[unit_field]
            # An empty field is None or, in older PyQt, a null QVariant.
            if value is not None and not (
                    hasattr(value, "isNull") and value.isNull()):
                unit = str(value).strip() or None
        legs.append({"fid": fid, "start": nodes[0], "end": nodes[1],
                     "ref": ref, "set_name": set_name, "unit": unit,
                     "set": "train" if is_train else "valid"})
    return legs
