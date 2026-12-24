# -*- coding: utf-8 -*-
"""Anisotropic cost functions.

Each function receives the *directional* slope (dz / horizontal_distance,
i.e. rise over run, signed: positive = uphill in direction of travel) and the
horizontal distance between the two cell centres in metres. It returns the
*cost* of traversing that edge (time in seconds, or an abstract cost).

Because slope is directional, A->B and B->A yield different costs => true
anisotropy. This is the central difference from isotropic MCP approaches.
"""

import numpy as np

from .expression import parse_cost_formula
from .slope_table import make_slope_table_cost

# Small epsilon to avoid division by zero in speed-based functions.
_EPS = 1e-9

# Steepest gradient measured by Minetti et al. (2002), up- and downhill.
_MINETTI_MAX_GRADIENT = 0.45

# Lightest body mass (kg) the Pandolf function accepts, see check_pandolf_mass.
PANDOLF_MIN_MASS = 25.0


def tobler(slope, distance, **_):
    """Tobler's Hiking Function (1993).

    Walking speed v (km/h) = 6 * exp(-3.5 * |slope + 0.05|), where slope is
    dh/dx (tan of the angle). Cost returned is travel time in seconds.
    The +0.05 offset makes the maximum speed occur on a gentle downhill,
    which is why this is genuinely anisotropic.
    """
    speed_kmh = 6.0 * np.exp(-3.5 * np.abs(slope + 0.05))
    speed_ms = speed_kmh * 1000.0 / 3600.0
    return distance / (speed_ms + _EPS)


def tobler_offpath(slope, distance, **_):
    """Tobler off-path variant: speed reduced to 0.6 of on-path."""
    speed_kmh = 0.6 * 6.0 * np.exp(-3.5 * np.abs(slope + 0.05))
    speed_ms = speed_kmh * 1000.0 / 3600.0
    return distance / (speed_ms + _EPS)


def herzog(slope, distance, **_):
    """Herzog (2013) metabolic cost function for wheeled/pedestrian movement.

    A symmetric-ish polynomial in slope (here s = dh/dx as a fraction).
    Returns an abstract metabolic cost scaled by distance.
    """
    s = slope
    # Herzog's sixth-order polynomial (cost per metre), normalised so that
    # flat ground ~ 1.0.
    cost_per_m = (1337.8 * s**6 + 278.19 * s**5 - 517.39 * s**4
                  - 78.199 * s**3 + 93.419 * s**2 + 19.825 * s + 1.64)
    cost_per_m = np.clip(cost_per_m, _EPS, None)
    return cost_per_m * distance


def naismith(slope, distance, **_):
    """Naismith's rule (1892) as a time cost.

    Base walking 5 km/h on the flat, plus extra time for ascent. Descent is
    treated as flat in the classic rule (anisotropic on the uphill side only).
    """
    base_ms = 5.0 * 1000.0 / 3600.0
    horiz_time = distance / base_ms
    dz = slope * distance  # vertical change over this edge
    ascent = np.where(dz > 0, dz, 0.0)
    # Naismith: +1 hour per 600 m ascent => 6 s per metre of climb.
    return horiz_time + ascent * 6.0


def llobera_sluckin(slope, distance, **_):
    """Llobera & Sluckin (2007) metabolic cost per unit distance (kJ/m).

    Their quartic fit to Margaria's (1938) data (Eq. 16, p. 210), in the
    *signed* gradient ``s = dh/dx``:

        M(s) = 2.635 + 17.37 s + 42.37 s^2 - 21.43 s^3 + 14.93 s^4

    The linear term is **signed** (not ``|s|``): the positive coefficient shifts
    the cost minimum to a gentle downhill at ``s ~ -0.175`` ("it is indeed easier
    to go slightly downhill"), which is precisely the downhill anisotropy the
    function exists to capture (cf. Minetti's minimum near i ~ -0.1). Using
    ``abs(s)`` here would force the minimum to flat ground and over-price descent.
    """
    s = slope
    e = (2.635 + 17.37 * s + 42.37 * s**2
         - 21.43 * s**3 + 14.93 * s**4)
    e = np.clip(e, _EPS, None)
    return e * distance


def irmischer_clarke(slope, distance, **_):
    """Irmischer & Clarke (2018) on-path walking speed as a time cost.

    GPS-derived walking speed (m/s) for on-path male travel:

        v = 0.11 + exp(-(G + 5)^2 / (2 * 30^2)),  G = slope * 100 (grade %)

    The grade is *signed* (not |G|, as in some R implementations), so the
    Gaussian peaks at a gentle downhill of ~-5 % grade -- genuinely
    anisotropic, exactly like Tobler's +0.05 offset. Cost returned is travel
    time in seconds. Uphill is slower (costlier) than the mirrored downhill.
    """
    grade = slope * 100.0
    speed_ms = 0.11 + np.exp(-((grade + 5.0) ** 2) / (2.0 * 30.0 ** 2))
    return distance / (speed_ms + _EPS)


def minetti(slope, distance, **_):
    """Minetti et al. (2002) metabolic cost of transport.

    Energy cost of walking per unit mass and distance (J/kg/m) as a quintic
    polynomial in the *signed* gradient i = dh/dx:

        C(i) = 280.5 i^5 - 58.7 i^4 - 76.8 i^3 + 51.9 i^2 + 19.6 i + 2.5

    Returns energy per kg over the edge (J/kg); body mass is a constant
    multiplier that does not change the optimal path, so it is omitted. The
    curve has its minimum near i ~ -0.1, so gentle downhill is the cheapest
    direction while uphill is costlier.

    **Beyond the measured range** (-0.45 <= i <= 0.45) the polynomial is not
    used: on steep descents it falls again and turns negative, which would make
    a cliff the cheapest route. There the cost grows in proportion to the
    gradient, ``C(i) = C(+-0.45) * |i| / 0.45``. This continues the finding of
    Minetti et al. (p. 1041) that beyond +-0.15 the cost of walking is directly
    proportional to the slope (constant mechanical efficiency). It is an
    extrapolation, not a measurement: it keeps extreme slopes expensive, but
    does not model whether they can be walked at all — use a barrier raster for
    cliffs.
    """
    slope = np.asarray(slope, dtype=float)
    i = np.clip(slope, -_MINETTI_MAX_GRADIENT, _MINETTI_MAX_GRADIENT)
    c = (280.5 * i**5 - 58.7 * i**4 - 76.8 * i**3
         + 51.9 * i**2 + 19.6 * i + 2.5)
    c = c * np.maximum(np.abs(slope) / _MINETTI_MAX_GRADIENT, 1.0)
    return c * distance


def check_pandolf_mass(mass):
    """Raise ``ValueError`` if ``mass`` (kg) is too low for :func:`pandolf`.

    The downhill correction contains 25 V^2, which does not depend on body mass.
    For light bodies it outweighs everything else, and the rate turns negative on
    descents (below about 20 kg at Tobler's speed). From 25 kg on, walking never
    costs less than standing still at that speed, for any load and terrain. This
    is a numerical limit, not a claim that the model was measured on such bodies.
    """
    if not float(mass) >= PANDOLF_MIN_MASS:
        raise ValueError(
            "Pandolf needs a body mass of at least %g kg (got %g kg): below that "
            "its downhill correction makes descents almost free."
            % (PANDOLF_MIN_MASS, float(mass)))


def pandolf(slope, distance, *, mass=70.0, load=0.0, terrain=1.0,
            velocity=None, **_):
    """Pandolf et al. (1977) metabolic rate, with the downhill correction of
    Santee et al. (2003), as an energy cost.

    Metabolic rate (Watts):

        M = 1.5 W + 2.0 (W+L)(L/W)^2 + N (W+L)(1.5 V^2 + 0.35 V G)

    with W = body mass (kg), L = carried load (kg), N = terrain factor,
    V = walking velocity (m/s) and G = slope * 100, the **signed** grade in %
    (negative downhill). For G < 0 the correction of Santee et al. (2003) is
    subtracted, because Pandolf alone makes descents far too cheap:

        M_dh = M - N [ G(W+L)V/3.5 - (W+L)(G+6)^2/W + 25 V^2 ]

    This is the form printed by Looney et al. (2018, Table I; Santee is a
    co-author). They take it from a USARIEM technical note (Santee, Blanchard et
    al. 2003, DTIC ADA415788) and note that it has ``25 - V^2`` by mistake; the
    note itself was not consulted. That G is signed follows from their condition
    "when G < 0". The earlier model of Santee et al. (2001, p. 564, Eq. 6-7) has
    another form, W_level + 2.4 m g h 0.3^(alpha/7.65), but gives nearly the
    same cost relative to flat ground down to -12 %, the steepest descent they
    measured (see ``tests/test_cost_functions.py``). Beyond that the correction
    used here rises much faster (at -18 % and no load 0.97 of the flat cost
    against 0.74), so treat steep descents as extrapolated. Gentle descents come
    out cheaper than flat ground, with the minimum near -10 % (measured: -8 %,
    with little difference between -6 and -12 %).

    Up to v0.19.1 the grade was taken as |slope| and the misprint was used, so
    every descent cost more than flat ground.

    Edge cost is energy = M * (distance / V) in joules. When ``velocity`` is
    None, V is derived per-edge from the Tobler on-path speed at the signed
    slope, which keeps the function anisotropic. ``mass``, ``load``,
    ``terrain`` and ``velocity`` are threaded from the GUI via ``cost_params``.

    Raises ``ValueError`` below :data:`PANDOLF_MIN_MASS` and wherever the
    metabolic rate falls below half of that for standing still. Such a result is
    outside the model's range, and near-zero costs would attract every path.
    """
    check_pandolf_mass(mass)
    W = float(mass)
    L = float(load)
    N = float(terrain)
    slope = np.asarray(slope, dtype=float)

    if velocity is None:
        speed_kmh = 6.0 * np.exp(-3.5 * np.abs(slope + 0.05))
        V = speed_kmh * 1000.0 / 3600.0          # Tobler-derived m/s (signed)
    else:
        V = np.full_like(slope, float(velocity))
    V = np.clip(V, _EPS, None)

    g = slope * 100.0                            # signed grade (%)
    standing = 1.5 * W + 2.0 * (W + L) * (L / W) ** 2
    base = standing + N * (W + L) * (1.5 * V**2 + 0.35 * V * g)
    correction = N * (g * (W + L) * V / 3.5
                      - (W + L) * (g + 6.0) ** 2 / W
                      + 25.0 * V**2)
    metabolic = np.where(g >= 0.0, base, base - correction)
    if np.any(metabolic < 0.5 * standing):
        raise ValueError(
            "Pandolf: with body mass %g kg, load %g kg, terrain factor %g and "
            "%s, some descents would cost less than half of standing still. "
            "These values are outside the model's range." % (
                W, L, N, "Tobler's speed" if velocity is None
                else "a speed of %g m/s" % float(velocity)))
    return metabolic * (distance / V)


def wheeled(slope, distance, *, critical_up=0.08, critical_down=0.15, **_):
    """Wheeled-transport (cart) critical-slope cost — **experimental heuristic**.

    The *concept* of a critical slope for vehicles is from the literature
    (Herzog 2013; Verhagen et al. 2019), but the concrete form below is
    **Itinera's own heuristic, not a published, empirically calibrated cost
    function**. In particular Herzog's vehicle function is *symmetric*; the
    asymmetric up/down thresholds and the soft quadratic penalty here are a
    modelling choice, and the default thresholds (~8 % up, ~15 % down for a cart)
    are illustrative defaults, not measured values. Treat results as exploratory
    and set ``critical_up`` / ``critical_down`` to your own evidence.

        cost/m = 1 + (uphill / critical_up)^2 + (downhill / critical_down)^2

    Slopes are rise/run fractions. There is no hard cut-off — steep ground is
    quadratically (softly) impassable.

    **Direction dependence.** Because the up- and downhill thresholds differ,
    the cost of an edge depends on the direction of travel, so the least-cost
    path from A to B can differ from the path from B to A — not only in cost but
    in its course. In a Via Egnatia model (Thessalonica–Dyrrhachium) the share
    of the path within 1 km of the reference route was 68 % east→west and 59 %
    west→east. Compute both directions (swap origin and destination) before
    interpreting a single path. Herzog (2014, sect. 5.1.4) gives the vehicle
    function as symmetric, ``1 + (s / s_crit)^2`` with s_crit = 8–15 %, and
    notes it is only appropriate where routes are used in both directions; no
    published evidence was found for a milder downhill threshold. To reproduce
    that symmetric form here, set ``critical_down = critical_up``.
    """
    up = np.maximum(slope, 0.0)
    down = np.maximum(-slope, 0.0)
    cost_per_m = 1.0 + (up / critical_up) ** 2 + (down / critical_down) ** 2
    return cost_per_m * distance


def pack_animal(slope, distance, *, critical_up=0.25, critical_down=0.30, **_):
    """Pack-animal (mule/donkey) critical-slope cost — **experimental heuristic**.

    Same anisotropic critical-slope form as :func:`wheeled`, with higher default
    thresholds (~25 % uphill) because pack animals tolerate steeper ground than
    carts. The literature on pack-animal movement stresses the *absence* of
    validated cost functions, so this is explicitly an Itinera heuristic with
    illustrative defaults — not a calibrated model. Set the thresholds to your
    own evidence and treat results as exploratory. Like :func:`wheeled`, the
    differing up/downhill thresholds make paths direction-dependent (A→B may
    differ from B→A); see there.
    """
    up = np.maximum(slope, 0.0)
    down = np.maximum(-slope, 0.0)
    cost_per_m = 1.0 + (up / critical_up) ** 2 + (down / critical_down) ** 2
    return cost_per_m * distance


def herzog_vehicle(slope, distance, *, critical_slope=0.08, **_):
    """Herzog's symmetric vehicle cost (critical slope) — Herzog (2014).

        cost/m = 1 + (|slope| / critical_slope)^2

    After Herzog (2014, *Internet Archaeology* 36, sect. 5.1.4), who gives
    ``critical_slope`` (š) as 8–15 % for wheeled vehicles; Parcero-Oubiña et
    al. (2019, 2023) use symmetric vehicle costs for Roman roads. The default
    š = 8 % is the lower end of that range. **The choice of š is decisive**: in
    a Via Egnatia model (Thessalonica–Dyrrhachium) š = 8 % kept 62 % of the
    path within 1 km of the reference route, š = 15 % only 40 %. Set it to your
    own evidence and test the range.

    **Deliberately symmetric** — the one registered cost function that is.
    It depends only on |slope|, so cost(A→B) == cost(B→A) and the matrix built
    from it comes out symmetric. That is *not* a forbidden after-the-fact
    symmetrisation of the conductance matrix (CLAUDE.md constraint 3): the
    matrix is still built edge by edge in both directions; the vehicle model
    simply has no preferred direction. Herzog notes the form is only
    appropriate where routes are used in both directions. For a direction-
    dependent cart model use :func:`wheeled`.

    Slopes are rise/run fractions; ``critical_slope`` likewise (0.08 = 8 %).
    No hard cut-off — steep ground is quadratically (softly) impassable.
    """
    s = np.abs(np.asarray(slope, dtype=float))
    return (1.0 + (s / critical_slope) ** 2) * distance


def custom_formula(slope, distance, *, formula=None, **_):
    """User-defined cost from a formula string in ``s`` and ``d``.

    ``formula`` (passed via ``cost_params``) is parsed safely — never with
    ``eval`` — by :func:`core.expression.parse_cost_formula`, e.g.
    ``(1 + (abs(s) / 0.08)**2) * d``. Non-positive or non-finite results make
    the edge impassable. Whether the result is anisotropic depends on the
    formula; one in ``abs(s)`` only is symmetric (see CLAUDE.md constraint 3).
    """
    if not formula:
        raise ValueError(
            "The custom formula cost function needs a formula (parameter "
            "'Custom cost formula'), e.g. (1 + (abs(s)/0.08)**2) * d")
    return parse_cost_formula(formula)(slope, distance)


def slope_table(slope, distance, *, table=None, table_unit="degrees", **_):
    """Empirical slope-cost table: cost per metre interpolated from
    ``(slope, cost)`` rows, impassable outside the table's slope range.

    ``table`` (the table text) and ``table_unit`` (``"degrees"`` or
    ``"percent"``) are passed via ``cost_params``; see
    :mod:`core.slope_table`. Reproduces calibrated models that exist only as a
    table, e.g. the camel-caravan slope costs of Manière, Crépy & Redon (2021,
    Appendix A). A table with non-negative slopes only is read as symmetric.
    """
    if not table:
        raise ValueError(
            "The slope-cost table function needs a table (parameter "
            "'Slope-cost table file'): one 'slope, cost' pair per line.")
    return make_slope_table_cost(table, unit=table_unit)(slope, distance)


# Registry consumed by the Processing algorithms (enum order matters for the
# parameter dropdown, so keep this list stable -- append new functions, never
# reorder).
COST_FUNCTIONS = {
    "tobler": tobler,
    "tobler_offpath": tobler_offpath,
    "herzog": herzog,
    "naismith": naismith,
    "llobera_sluckin": llobera_sluckin,
    "irmischer_clarke": irmischer_clarke,
    "minetti": minetti,
    "pandolf": pandolf,
    "wheeled": wheeled,
    "pack_animal": pack_animal,
    "herzog_vehicle": herzog_vehicle,
    "custom_formula": custom_formula,
    "slope_table": slope_table,
}

COST_FUNCTION_LABELS = [
    "Tobler's Hiking Function",
    "Tobler off-path",
    "Herzog (metabolic)",
    "Naismith's rule",
    "Llobera & Sluckin",
    "Irmischer & Clarke (speed)",
    "Minetti (energy)",
    "Pandolf (energy, load-aware)",
    "Wheeled (cart, critical slope — experimental)",
    "Pack animal (critical slope — experimental)",
    "Herzog vehicle (symmetric critical slope)",
    "Custom formula (in s and d)",
    "Slope-cost table (CSV)",
]

# Registered functions that are symmetric in slope by design (cost depends on
# |slope| only). Everything else is anisotropic; see CLAUDE.md constraint 3.
SYMMETRIC_COST_FUNCTIONS = frozenset({"herzog_vehicle"})

# Registered functions that cannot run without user-supplied input (a formula
# or a table). Excluded from "all functions" defaults and the map tool.
NEEDS_USER_INPUT = frozenset({"custom_formula", "slope_table"})
NEEDS_FORMULA = NEEDS_USER_INPUT     # backwards-compatible name

# What each function minimises. Calibration names the groups that known legs
# cannot tell apart (core.calibration.separability). The critical-slope
# functions are a group of their own: every critical slope is a hypothesis in
# itself (Lewis 2024, p. 867).
COST_FUNCTION_GROUPS = {
    "tobler": "time", "tobler_offpath": "time", "naismith": "time",
    "irmischer_clarke": "time",
    "herzog": "energy", "llobera_sluckin": "energy", "minetti": "energy",
    "pandolf": "energy",
    "wheeled": "critical slope", "pack_animal": "critical slope",
    "herzog_vehicle": "critical slope",
    "custom_formula": "user-defined", "slope_table": "user-defined",
}

COST_FUNCTION_KEYS = list(COST_FUNCTIONS.keys())


def resolve_cost_fn(cost_fn):
    """The cost function itself, given as a function or by its name.

    Everything that takes a ``cost_fn`` accepts both: a callable
    ``(slope, distance, **params) -> cost``, or one of the names in
    ``COST_FUNCTIONS`` such as ``"tobler"``.
    """
    if callable(cost_fn):
        return cost_fn
    try:
        return COST_FUNCTIONS[cost_fn]
    except (KeyError, TypeError):
        raise ValueError(
            "unknown cost function %r: give a function or one of %s"
            % (cost_fn, ", ".join(COST_FUNCTIONS))) from None


def cost_function_group(cost_fn):
    """What a cost function minimises, see ``COST_FUNCTION_GROUPS``."""
    fn = resolve_cost_fn(cost_fn)
    for key, registered in COST_FUNCTIONS.items():
        if registered is fn:
            return COST_FUNCTION_GROUPS[key]
    return "user-defined"
