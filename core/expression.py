# -*- coding: utf-8 -*-
"""User-defined cost functions from a formula string — evaluated safely.

A formula in ``s`` (signed slope, rise/run) and ``d`` (edge length, metres)
such as ``(1 + (abs(s) / 0.08)**2) * d`` becomes a vectorised cost function
``f(slope, distance, **_)``, usable wherever a built-in cost function is.

**Security.** The text is never passed to ``eval``/``exec``/``compile``. It is
parsed with :mod:`ast` into a syntax tree, every node is checked against a
small whitelist (numbers, the names ``s``, ``d``, ``pi``, ``e``, arithmetic,
single comparisons and a fixed set of numpy functions), and the tree is then
evaluated by the small interpreter below. Attribute access, subscripts,
imports, lambdas, comprehensions, keyword arguments, strings and any name or
function outside the whitelist are rejected. This matters because a formula is
an ordinary Processing parameter and travels inside saved models, batch files
and projects that people share — with ``eval`` such a file could run arbitrary
code. Text length and tree size are capped, and all numbers are evaluated as
floats (so ``9**9**9`` overflows to ``inf`` instead of building a huge
integer).

Pure numpy — GUI-free, like the rest of ``core/``.
"""

import ast
import functools

import numpy as np

MAX_FORMULA_LENGTH = 500
MAX_FORMULA_NODES = 200

_NAMES = {"pi": np.pi, "e": np.e}
_VARIABLES = ("s", "d")

# name -> (numpy function, allowed argument counts)
_FUNCTIONS = {
    "abs": (np.abs, (1,)),
    "sqrt": (np.sqrt, (1,)),
    "exp": (np.exp, (1,)),
    "log": (np.log, (1,)),
    "log10": (np.log10, (1,)),
    "sin": (np.sin, (1,)),
    "cos": (np.cos, (1,)),
    "tan": (np.tan, (1,)),
    "arctan": (np.arctan, (1,)),
    "degrees": (np.degrees, (1,)),
    "radians": (np.radians, (1,)),
    "minimum": (np.minimum, (2,)),
    "maximum": (np.maximum, (2,)),
    "where": (np.where, (3,)),
}

_BINOPS = {
    ast.Add: np.add, ast.Sub: np.subtract, ast.Mult: np.multiply,
    ast.Div: np.divide, ast.Pow: np.power,
}
_UNARYOPS = {ast.UAdd: np.positive, ast.USub: np.negative}
_COMPARE = {
    ast.Lt: np.less, ast.LtE: np.less_equal,
    ast.Gt: np.greater, ast.GtE: np.greater_equal,
}

# Slope range and edge lengths a formula must give finite, positive costs on.
_TEST_SLOPES = np.linspace(-0.5, 0.5, 101)
_TEST_DISTANCES = (10.0, 10.0 * np.sqrt(2.0), 10.0 * np.sqrt(5.0))


class FormulaError(ValueError):
    """Raised for a formula that is not allowed or not a usable cost."""


def _check(tree):
    """Validate every node of the parsed tree against the whitelist."""
    nodes = list(ast.walk(tree))
    if len(nodes) > MAX_FORMULA_NODES:
        raise FormulaError("formula is too complex (more than %d elements)"
                           % MAX_FORMULA_NODES)
    for node in nodes:
        if isinstance(node, (ast.Expression, ast.Load)):
            continue
        if isinstance(node, ast.Constant):
            if isinstance(node.value, bool) or not isinstance(
                    node.value, (int, float)):
                raise FormulaError("only numbers are allowed as constants, "
                                   "not %r" % (node.value,))
        elif isinstance(node, ast.Name):
            if node.id not in _VARIABLES and node.id not in _NAMES \
                    and node.id not in _FUNCTIONS:
                raise FormulaError(
                    "unknown name %r (use s, d, pi, e or one of: %s)"
                    % (node.id, ", ".join(sorted(_FUNCTIONS))))
        elif isinstance(node, ast.BinOp):
            if type(node.op) not in _BINOPS:
                raise FormulaError("operator not allowed: %s"
                                   % type(node.op).__name__)
        elif isinstance(node, ast.UnaryOp):
            if type(node.op) not in _UNARYOPS:
                raise FormulaError("operator not allowed: %s"
                                   % type(node.op).__name__)
        elif isinstance(node, ast.Compare):
            if len(node.ops) != 1 or type(node.ops[0]) not in _COMPARE:
                raise FormulaError("only single comparisons <, <=, >, >= "
                                   "are allowed (use them inside where())")
        elif isinstance(node, tuple(_BINOPS) + tuple(_UNARYOPS)
                        + tuple(_COMPARE)):
            continue                         # operator token of a checked node
        elif isinstance(node, ast.Call):
            if not isinstance(node.func, ast.Name) \
                    or node.func.id not in _FUNCTIONS:
                raise FormulaError("only these functions may be called: %s"
                                   % ", ".join(sorted(_FUNCTIONS)))
            if node.keywords:
                raise FormulaError("keyword arguments are not allowed")
            if any(isinstance(a, ast.Starred) for a in node.args):
                raise FormulaError("*args are not allowed")
            n_ok = _FUNCTIONS[node.func.id][1]
            if len(node.args) not in n_ok:
                raise FormulaError("%s() takes %s argument(s), got %d"
                                   % (node.func.id, n_ok[0], len(node.args)))
        else:
            raise FormulaError("not allowed in a formula: %s"
                               % type(node).__name__)
    # Functions may only appear as the callee of a call, not as values.
    callees = {id(n.func) for n in nodes if isinstance(n, ast.Call)}
    for node in nodes:
        if isinstance(node, ast.Name) and node.id in _FUNCTIONS \
                and id(node) not in callees:
            raise FormulaError("%s must be called, e.g. %s(s)"
                               % (node.id, node.id))


def _eval(node, env):
    """Evaluate a checked tree. Only the whitelisted node types occur."""
    if isinstance(node, ast.Expression):
        return _eval(node.body, env)
    if isinstance(node, ast.Constant):
        return np.float64(node.value)
    if isinstance(node, ast.Name):
        return env[node.id] if node.id in env else _NAMES[node.id]
    if isinstance(node, ast.BinOp):
        return _BINOPS[type(node.op)](_eval(node.left, env),
                                      _eval(node.right, env))
    if isinstance(node, ast.UnaryOp):
        return _UNARYOPS[type(node.op)](_eval(node.operand, env))
    if isinstance(node, ast.Compare):
        return _COMPARE[type(node.ops[0])](_eval(node.left, env),
                                           _eval(node.comparators[0], env))
    if isinstance(node, ast.Call):
        fn = _FUNCTIONS[node.func.id][0]
        return fn(*[_eval(a, env) for a in node.args])
    raise FormulaError("unsupported element: %s" % type(node).__name__)


@functools.lru_cache(maxsize=64)
def parse_cost_formula(formula):
    """Turn a formula string into a cost function ``f(slope, distance, **_)``.

    The returned function evaluates the formula element-wise; non-positive or
    non-finite results become NaN, so ``build_conductance`` drops those edges
    (the slope is impassable) instead of feeding Dijkstra a zero or negative
    weight. Raises :class:`FormulaError` for a formula that is not allowed or
    does not depend on ``d`` sensibly (see :func:`validate_cost_formula`).

    Results are cached per formula text.
    """
    if not isinstance(formula, str) or not formula.strip():
        raise FormulaError("formula is empty")
    text = formula.strip()
    if len(text) > MAX_FORMULA_LENGTH:
        raise FormulaError("formula is longer than %d characters"
                           % MAX_FORMULA_LENGTH)
    try:
        tree = ast.parse(text, mode="eval")
    except SyntaxError as exc:
        raise FormulaError("formula syntax error: %s" % exc.msg)
    except (RecursionError, MemoryError, ValueError):
        raise FormulaError("formula is nested too deeply or malformed")
    _check(tree)

    def cost(slope, distance, **_):
        s = np.asarray(slope, dtype=float)
        d = np.broadcast_to(np.asarray(distance, dtype=float), s.shape)
        with np.errstate(all="ignore"):
            out = np.asarray(_eval(tree, {"s": s, "d": d}), dtype=float)
            out = np.broadcast_to(out, s.shape)
            return np.where(np.isfinite(out) & (out > 0), out, np.nan)

    cost.formula = text
    cost.__doc__ = "User cost formula: %s" % text
    validate_cost_formula(cost)
    return cost


def validate_cost_formula(fn):
    """Check that a parsed formula gives finite, positive costs on slopes
    -50 %…+50 % for typical edge lengths, and that cost grows with distance.

    Steeper slopes may still be impassable (NaN) — that is a legitimate hard
    cut-off — but a formula that already fails on moderate terrain is almost
    certainly a mistake (wrong sign, a stray division).
    """
    for dist in _TEST_DISTANCES:
        c = fn(_TEST_SLOPES, dist)
        bad = ~np.isfinite(c)
        if bad.any():
            s_bad = _TEST_SLOPES[bad]
            raise FormulaError(
                "formula gives no finite positive cost for slopes %.0f %% to "
                "%.0f %% (it must be > 0 and finite on -50 %%…+50 %%)"
                % (100 * s_bad.min(), 100 * s_bad.max()))
    short = fn(_TEST_SLOPES, _TEST_DISTANCES[0])
    long_ = fn(_TEST_SLOPES, _TEST_DISTANCES[-1])
    if not np.all(long_ >= short):
        raise FormulaError("cost must not fall as the edge length d grows — "
                           "multiply by d (cost per metre * d)")


def is_symmetric_formula(fn):
    """True if the cost is the same up- and downhill (depends on |s| only)."""
    s = _TEST_SLOPES[_TEST_SLOPES > 0]
    return bool(np.allclose(fn(s, 10.0), fn(-s, 10.0)))
