# -*- coding: utf-8 -*-
"""Slope-cost tables: an empirical cost curve given as (slope, cost) pairs.

Some movement models have no formula, only calibrated values per slope class —
e.g. the camel-caravan model of Manière, Crépy & Redon (2021, JCAA 4(1),
Appendix A), which gives a cost for every degree from -25° to +25°. A table
reproduces such a model exactly where a fitted formula would only approximate
it.

The table maps slope (in degrees or percent, signed: positive = uphill) to a
cost per metre. Between rows the cost is linearly interpolated; **outside the
table's slope range the edge is impassable** (NaN, so ``build_conductance``
drops it) — a table that stops at ±25° states a hard limit. A table with only
non-negative slopes is read as symmetric (the same cost up- and downhill).

Text format (CSV-like): one ``slope, cost`` pair per line, separated by comma,
semicolon, tab or whitespace; a header line and ``#`` comment lines are
ignored. Decimal points only (no decimal commas). The text is parsed as
numbers, never evaluated as code.

Pure numpy — GUI-free, like the rest of ``core/``.
"""

import functools
import re

import numpy as np

UNITS = ("degrees", "percent")
MAX_TABLE_ROWS = 10000

_SPLIT = re.compile(r"[,;\t ]+")


class SlopeTableError(ValueError):
    """Raised for a slope table that cannot be read or used."""


def parse_slope_table(text):
    """Parse table text into ``(slopes, costs)`` float arrays, sorted by slope.

    Raises :class:`SlopeTableError` for malformed rows, fewer than two rows,
    duplicate slopes, or non-finite / non-positive costs.
    """
    if not isinstance(text, str) or not text.strip():
        raise SlopeTableError("slope table is empty")
    rows = []
    header_seen = False
    for lineno, raw in enumerate(text.splitlines(), start=1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        parts = [p for p in _SPLIT.split(line) if p]
        if not rows and not header_seen and not _is_number(parts[0]):
            header_seen = True              # first non-numeric line = header
            continue
        if len(parts) != 2:
            # Exactly two fields: a decimal comma ("0;1,5") would otherwise
            # split into three and be misread silently.
            raise SlopeTableError(
                "line %d: expected exactly two values 'slope, cost', got %r "
                "(use a decimal point, not a decimal comma)"
                % (lineno, raw.strip()))
        try:
            slope, cost = float(parts[0]), float(parts[1])
        except ValueError:
            raise SlopeTableError(
                "line %d: not two numbers: %r (use a decimal point, not a "
                "decimal comma)" % (lineno, raw.strip()))
        rows.append((slope, cost))
        if len(rows) > MAX_TABLE_ROWS:
            raise SlopeTableError("slope table has more than %d rows"
                                  % MAX_TABLE_ROWS)
    if len(rows) < 2:
        raise SlopeTableError("slope table needs at least two rows")
    arr = np.array(rows, dtype=float)
    if not np.all(np.isfinite(arr)):
        raise SlopeTableError("slope table contains non-finite values")
    order = np.argsort(arr[:, 0], kind="stable")
    slopes, costs = arr[order, 0], arr[order, 1]
    if np.any(np.diff(slopes) == 0):
        dup = slopes[1:][np.diff(slopes) == 0][0]
        raise SlopeTableError("slope %g appears more than once" % dup)
    if np.any(costs <= 0):
        raise SlopeTableError("all costs must be > 0 (a cost of 0 or less would "
                              "make movement free or negative)")
    return slopes, costs


def _is_number(token):
    try:
        float(token)
        return True
    except ValueError:
        return False


def _to_unit(slope, unit):
    """Rise/run fraction -> table unit (signed)."""
    if unit == "degrees":
        return np.degrees(np.arctan(slope))
    if unit == "percent":
        return 100.0 * slope
    raise SlopeTableError("unit must be one of %s" % (UNITS,))


@functools.lru_cache(maxsize=32)
def make_slope_table_cost(text, *, unit="degrees"):
    """Return a cost function ``f(slope, distance, **_)`` for a table.

    Cost per metre is linearly interpolated in the table (slope converted from
    rise/run to ``unit``) and multiplied by the edge length; slopes outside the
    table range give NaN (impassable). If every tabulated slope is >= 0 the
    table is mirrored, i.e. read as symmetric (|slope|). The table must cover
    flat ground (slope 0). Cached per (text, unit).
    """
    if unit not in UNITS:
        raise SlopeTableError("unit must be one of %s" % (UNITS,))
    slopes, costs = parse_slope_table(text)
    symmetric = bool(slopes[0] >= 0)
    if not (slopes[0] <= 0 <= slopes[-1]):
        raise SlopeTableError("the table must cover flat ground (slope 0); it "
                              "spans %g to %g %s" % (slopes[0], slopes[-1], unit))
    lo, hi = float(slopes[0]), float(slopes[-1])
    # Rise/run <-> degrees round-trips are inexact (tan(25 deg) -> 25.0000004);
    # a tiny tolerance keeps the table's own end rows passable.
    tol = 1e-9 * max(1.0, abs(lo), abs(hi))

    def cost(slope, distance, **_):
        x = _to_unit(np.asarray(slope, dtype=float), unit)
        if symmetric:
            x = np.abs(x)
        with np.errstate(invalid="ignore"):
            inside = (x >= lo - tol) & (x <= hi + tol)
            per_m = np.interp(x, slopes, costs)
        return np.where(inside, per_m, np.nan) * distance

    cost.symmetric = symmetric or bool(
        np.allclose(np.interp(-slopes[slopes > 0], slopes, costs,
                              left=np.nan, right=np.nan),
                    costs[slopes > 0], equal_nan=False))
    cost.slope_range = (-hi if symmetric else lo, hi)
    cost.unit = unit
    return cost
