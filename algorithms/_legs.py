# -*- coding: utf-8 -*-
"""Read reference legs (known route sections) for validation and calibration.

Each line feature is one leg, digitised from start to end. Its first and last
vertex are mapped to DEM cells (optionally moved off impassable cells via the
shared point resolver); the full line is the reference the least-cost path is
compared with.
"""

from qgis.core import QgsFeatureRequest

from ._points import DisjointLineError, feature_line_coords


def _field_text(feature, field):
    """A field's value as text; "" if it is empty (None or, in older PyQt, a
    null QVariant, whose text would be "NULL")."""
    value = feature[field]
    if value is None or (hasattr(value, "isNull") and value.isNull()):
        return ""
    return str(value)


def read_legs(source, grid, n_cols, xform, resolve, feedback,
              set_field=None, train_value=None, unit_field=None):
    """Return a list of leg dicts for :mod:`core.calibration` / validation.

    Each dict has ``fid``, ``start`` / ``end`` (node indices), ``ref`` (Nx2
    coordinates in the DEM CRS), ``set_name`` (the set field's value as text,
    "" without a field) and ``set``: ``"train"`` when there is no set field or
    the value equals ``train_value`` (case-insensitive), else ``"valid"``. With
    a ``train_value``, a leg whose set field is empty belongs to neither set.
    ``unit`` is the ``unit_field``'s value as text (``None`` without a field or
    value): legs sharing it are not independent of each other.
    Legs that cannot be used are skipped with a warning. A blank ``train_value``
    raises ``ValueError``: it would match exactly the legs without a value.
    """
    if set_field and train_value is not None and not train_value.strip():
        raise ValueError(
            "A set field is chosen, but the value marking training legs is "
            "empty. Enter it, or clear the set field to train on every leg.")
    legs = []
    for feat in source.getFeatures(QgsFeatureRequest()):
        fid = int(feat.id())
        label = "Leg %d" % fid
        try:
            ref = feature_line_coords(feat, xform)
        except DisjointLineError as exc:
            feedback.pushWarning("%s: %s. Skipped." % (label, exc))
            continue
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
        set_name = _field_text(feat, set_field) if set_field else ""
        is_train = (not set_field or train_value is None
                    or set_name.strip().lower() == train_value.strip().lower())
        if not is_train and not set_name.strip() and train_value is not None:
            feedback.pushWarning(
                "%s has no value in the set field, so it counts neither as "
                "training nor as validation leg – skipped." % label)
            continue
        unit = None
        if unit_field:
            unit = _field_text(feat, unit_field).strip() or None
        legs.append({"fid": fid, "start": nodes[0], "end": nodes[1],
                     "ref": ref, "set_name": set_name, "unit": unit,
                     "set": "train" if is_train else "valid"})
    return legs
