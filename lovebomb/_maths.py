"""lovebomb maths core — type maths as strings, get objects that print, solve and plot.

Import it as ``import lovebomb as lb``; everything below is reached as ``lb.<name>``.

Core (strings → objects):
    parse, define, load, loads, save, system  → Fn / Relation / ODE / PDE / ODESystem
    every object has .equation(), .solution(), .plot()

Syllabus toolkits:
    lb.linalg        matrices, rank, Gauss/Gauss–Jordan, eigen, Cayley–Hamilton, quadratic forms, Gram–Schmidt
    lb.calculus      MVTs, Taylor, curvature/evolutes, partials, Jacobians, extrema, multiple integrals
    lb.transforms    Laplace, Fourier series/transforms, harmonic analysis, Z-transform
    lb.vector        grad/div/curl, line/surface/volume integrals, Green/Stokes/Gauss
    lb.complex       Cauchy–Riemann, Milne-Thomson, bilinear maps, Laurent, residues
    lb.pde_tools     forming PDEs, Lagrange's Pp + Qq = R, Charpit
    lb.numerical     bisection/Newton tables, interpolation, Simpson, Euler/RK4/Milne/Adams
    lb.probability   RVs, distributions, MGFs, Bayes, joint distributions, regression, random processes
    lb.stats         confidence intervals, z/t/χ²/F tests
    lb.markov        Markov chains, M/M/1 queues
    lb.discrete      logic, relations, posets/lattices, counting, recurrences
    lb.graphs        Euler/Hamilton, colouring, planarity, MST, shortest paths
    lb.algebra       groups, subgroups, cosets, rings, fields
    lb.numbertheory  Euclid, modular arithmetic, CRT, RSA
    lb.optimize      simplex (Big-M) and graphical LP
    lb.advanced      calculus of variations, tensors, FEM/Galerkin, Legendre/Bessel, Sturm–Liouville

Everything lives in this one file. Sections, in order (search for the banner, e.g. "# linalg"):
    parser, util, core, plotting, numerics, diffeq, api, linalg, calculus, transforms, vector,
    complex_analysis, pde_tools, numerical, probability, stats, markov, discrete, graphs,
    algebra, numbertheory, optimize, advanced, then the toolkit namespaces.
"""
from __future__ import annotations

import importlib as _importlib
import sys as _sys
import types as _types
from collections import Counter
from dataclasses import dataclass, field
from numbers import Number
import contextlib
import inspect
import keyword as _keyword
import itertools
import math
import os
import difflib
import re
import signal
import sys
import threading
import warnings

from sympy.logic import boolalg as _boolalg
from sympy.logic.inference import satisfiable
from sympy.parsing.sympy_parser import convert_xor, function_exponentiation, implicit_application, implicit_multiplication, parse_expr, standard_transformations
import numpy as np
import sympy as sp


class _LazyModule:
    """Import a heavy dependency (SciPy, networkx) only when it is first used."""

    def __init__(self, name):
        self._name, self._mod = name, None

    def __getattr__(self, attr):
        if self._mod is None:
            self._mod = _importlib.import_module(self._name)
        return getattr(self._mod, attr)

    def attr(self, attr):
        return lambda *a, **k: getattr(self, attr)(*a, **k)


solve_ivp = _LazyModule("scipy.integrate").attr("solve_ivp")
st = _LazyModule("scipy.stats")
nx = _LazyModule("networkx")
_integrate = _LazyModule("scipy.integrate")
_optimize = _LazyModule("scipy.optimize")

###############################################################################
# parser
###############################################################################
# String -> SymPy.
#
# Handles the things people actually type:
#
# * implicit multiplication:  ``xy + 6zx``  ->  ``x*y + 6*z*x`` (split against the
#   declared variables), ``2(x+1)``, ``sinx``, ``e^x``, ``|x|``
# * derivative notations, rewritten to ``sympy.Derivative`` objects:
#   ``y''``, ``y'(t)``, ``dy/dx``, ``d2y/dx2``, ``d^2u/dx^2``, ``∂u/∂t``,
#   ``u_t``, ``u_xx``, ``u_{xt}``
# * an optional header: ``label: ...`` and/or ``u(x,t): ...``

TRANSFORMS = standard_transformations + (
    convert_xor,
    implicit_multiplication,
    implicit_application,
    function_exponentiation,
)


class InputError(ValueError):
    """Something you passed in can't be used as given; the message says what to write instead."""


class ParseError(InputError):
    """The input string could not be understood."""


# --------------------------------------------------------------------------- vocab

def _log_base(base):
    return lambda a: sp.log(a, base)


_SYMPY_FUNCS = [
    "sin", "cos", "tan", "cot", "sec", "csc", "asin", "acos", "atan", "acot",
    "asec", "acsc", "atan2", "sinh", "cosh", "tanh", "coth", "sech", "csch",
    "asinh", "acosh", "atanh", "exp", "log", "sqrt", "cbrt", "Abs", "sign",
    "floor", "ceiling", "factorial", "erf", "erfc", "Heaviside", "DiracDelta",
    "besselj", "bessely", "besseli", "besselk", "sinc", "Min", "Max",
    "diff", "Derivative", "integrate", "Integral",
]
FUNCTIONS = {name: getattr(sp, name) for name in _SYMPY_FUNCS}
FUNCTIONS.update(
    ln=sp.log, abs=sp.Abs, sgn=sp.sign, ceil=sp.ceiling, min=sp.Min, max=sp.Max,
    arcsin=sp.asin, arccos=sp.acos, arctan=sp.atan, arcsinh=sp.asinh,
    arccosh=sp.acosh, arctanh=sp.atanh, heaviside=sp.Heaviside,
    log10=_log_base(10), log2=_log_base(2), conjugate=sp.conjugate, conj=sp.conjugate,
)

# Only lower-case e is Euler's number: E stays free for EMF, Young's modulus, field strength…
CONSTANTS = {"pi": sp.pi, "e": sp.E, "oo": sp.oo, "inf": sp.oo, "infinity": sp.oo}

GREEK = frozenset(
    "alpha beta gamma delta epsilon zeta eta theta iota kappa lamda mu nu xi "
    "omicron rho sigma tau upsilon phi chi psi omega "
    "Gamma Delta Theta Lambda Xi Sigma Upsilon Phi Psi Omega".split()
)

# Pieces an identifier like "xy", "sinx", "2pix" may be split into.
_SPLIT_CONSTANTS = {"pi", "e"}

_UNICODE = {
    "²": "^2", "³": "^3", "⁴": "^4", "¹": "^1", "∂": "d", "·": "*", "⋅": "*",
    "×": "*", "÷": "/", "−": "-", "–": "-", "’": "'", "′": "'", "″": "''",
    "‴": "'''", "π": "pi", "√": "sqrt", "∞": "oo", "θ": "theta", "α": "alpha",
    "β": "beta", "γ": "gamma", "δ": "delta", "ε": "epsilon", "ζ": "zeta",
    "η": "eta", "κ": "kappa", "λ": "lamda", "μ": "mu", "ν": "nu", "ξ": "xi",
    "ρ": "rho", "σ": "sigma", "τ": "tau", "φ": "phi", "χ": "chi", "ψ": "psi",
    "ω": "omega", "Γ": "Gamma", "Δ": "Delta", "Θ": "Theta", "Λ": "Lambda",
    "Σ": "Sigma", "Φ": "Phi", "Ψ": "Psi", "Ω": "Omega",
}

ASSUMPTIONS = {"positive": {"positive": True}, "real": {"real": True}, None: {}, "none": {}}


def normalize(text: str) -> str:
    for a, b in _UNICODE.items():
        text = text.replace(a, b)
    text = text.replace("==", "=")
    text = re.sub(r"\|([^|]+)\|", r" Abs(\1) ", text)
    text = re.sub(r"(?<![A-Za-z0-9_])lambda(?![A-Za-z0-9_])", "lamda", text)
    return text.strip()


# --------------------------------------------------------------------------- context

@dataclass
class Ctx:
    """What the parser knows: independent variables and the unknown function."""

    vars: dict = field(default_factory=dict)          # name -> Symbol
    func: str | None = None                            # name of the unknown, e.g. "u"
    func_expr: sp.Expr | None = None                   # u(x, t)
    placeholders: dict = field(default_factory=dict)   # "__D0__" -> Derivative(...)
    assume: str | None = "positive"
    extra: dict = field(default_factory=dict)          # name -> object (e.g. i -> I)
    functions: set = field(default_factory=set)        # names always read as functions
    funcs: dict = field(default_factory=dict)          # extra unknowns (ODE systems)

    @classmethod
    def make(cls, var_names=(), func=None, assume="positive"):
        vars_ = {n: sp.Symbol(n) for n in var_names}
        func_expr = sp.Function(func)(*vars_.values()) if func else None
        return cls(vars=vars_, func=func, func_expr=func_expr, assume=assume)

    @property
    def symbols(self):
        return tuple(self.vars.values())

    @property
    def unknowns(self):
        out = dict(self.funcs)
        if self.func:
            out[self.func] = self.func_expr
        return out

    def param(self, name):
        return sp.Symbol(name, **ASSUMPTIONS[self.assume])


# --------------------------------------------------------------------------- expressions

_TOKEN = re.compile(
    r"(?P<num>(?:\d+\.\d*|\.\d+|\d+)(?:[eE][+-]?\d+)?)"
    r"|(?P<name>[A-Za-z_][A-Za-z0-9_]*)"
    r"|(?P<ws>\s+)"
    r"|(?P<op>.)",
    re.S,
)
_CALL_ARGS = re.compile(r"\s*\(\s*([A-Za-z][A-Za-z0-9_]*(?:\s*,\s*[A-Za-z][A-Za-z0-9_]*)*)\s*\)")


def _split_name(name, ctx):
    """Cheapest split of an identifier into known pieces (fewest pieces wins)."""
    vocab = set(ctx.vars) | set(FUNCTIONS) | _SPLIT_CONSTANTS | GREEK | set(ctx.extra) | set(ctx.unknowns)
    best = {0: (0, 0, ())}
    for i in range(len(name)):
        if i not in best:
            continue
        count, fallbacks, seq = best[i]
        for j in range(i + 1, len(name) + 1):
            piece = name[i:j]
            if piece in vocab:
                cand = (count + 1, fallbacks, seq + (piece,))
            elif j == i + 1:
                cand = (count + 1, fallbacks + 1, seq + (piece,))
            else:
                continue
            if j not in best or cand[:2] < best[j][:2]:
                best[j] = cand
    return list(best[len(name)][2])


def _unknown(ctx, local, name=None):
    name = name or ctx.func
    key = "__U__" if name == ctx.func else f"__U_{name}__"
    local[key] = ctx.unknowns[name]
    return f" {key} "


def _resolve_piece(p, ctx, local):
    if p in ctx.extra:
        local[p] = ctx.extra[p]
    elif p in ctx.vars:
        local[p] = ctx.vars[p]
    elif p in ctx.unknowns:
        return _unknown(ctx, local, p)
    elif p in FUNCTIONS:
        local[p] = FUNCTIONS[p]
    elif p in CONSTANTS:
        local[p] = CONSTANTS[p]
    else:
        local[p] = ctx.param(p)
    return p


def _resolve_name(val, call, ctx, local):
    if val in ctx.placeholders:
        local[val] = ctx.placeholders[val]
        return val
    if val in ctx.extra:
        local[val] = ctx.extra[val]
        return val
    if val in ctx.vars:
        local[val] = ctx.vars[val]
        return val
    if val in ctx.unknowns:
        return _unknown(ctx, local, val)
    if val in ctx.functions:
        local[val] = sp.Function(val)
        return val
    if val in FUNCTIONS:
        local[val] = FUNCTIONS[val]
        return val
    if val in CONSTANTS:
        local[val] = CONSTANTS[val]
        return val
    if val in GREEK:
        local[val] = ctx.param(val)
        return val
    # g(x), F(x, t): an undefined function of the declared variables
    if call and all(a.strip() in ctx.vars for a in call.group(1).split(",")):
        local[val] = sp.Function(val)
        return val
    if len(val) > 1 and val.isalpha():
        pieces = _split_name(val, ctx)
        if any(p in ctx.vars or p in ctx.unknowns or p in FUNCTIONS or p in ctx.extra for p in pieces):
            out, k = [], 0
            while k < len(pieces):
                p = pieces[k]
                if p in FUNCTIONS and k + 1 < len(pieces) and pieces[k + 1] not in FUNCTIONS:
                    out.append(f"{_resolve_piece(p, ctx, local)}({_resolve_piece(pieces[k + 1], ctx, local)})")
                    k += 2
                else:
                    out.append(_resolve_piece(p, ctx, local))
                    k += 1
            return " ".join(out)
    local[val] = ctx.param(val)
    return val


def _application_spans(toks):
    """Textbook function application without parentheses: ``sin x cos y`` is
    sin(x)·cos(y) and ``sin 2x`` is sin(2x). Returns {open_index, close_index}."""
    opens, closes = set(), set()
    n = len(toks)
    for i, m in enumerate(toks):
        if m.lastgroup != "name" or m.group() not in FUNCTIONS:
            continue
        j = i + 1
        while j < n and toks[j].lastgroup == "ws":
            j += 1
        if j >= n or toks[j].lastgroup not in ("name", "num"):
            continue
        k = j
        if toks[j].lastgroup == "num" and j + 1 < n and toks[j + 1].lastgroup == "name":
            k = j + 1
        if toks[k].lastgroup == "name" and toks[k].group() in FUNCTIONS:
            continue
        opens.add(j)
        closes.add(k)
    return opens, closes


# SymPy's parser ends in Python's eval(), so anything that isn't maths is refused before it gets
# there: attribute access (x.__class__), indexing, strings (sympify parses string arguments
# again), statements and Python keywords. Decimals like 2.5 and .5 are number tokens, not dots.
_CODE_OPS = frozenset(".[]{};\\@`$#'\"")


def _refuse_code(text, toks):
    for m in toks:
        kind, val = m.lastgroup, m.group()
        if kind == "op" and val in _CODE_OPS:
            raise ParseError(_caret(text, m.start(), f"{val!r} isn't maths here"))
        if kind == "name" and _keyword.iskeyword(val):
            raise ParseError(_caret(text, m.start(), f"{val!r} is a reserved word; pick another name"))


def to_sympy(text: str, ctx: Ctx | None = None) -> sp.Expr:
    """Parse one side of an equation (already normalized) into a SymPy expression."""
    ctx = ctx or Ctx()
    text = text.strip()
    if not text:
        raise ParseError("empty expression")
    toks = list(_TOKEN.finditer(text))
    _refuse_code(text, toks)
    opens, closes = _application_spans(toks)
    out, local = [], {}
    prev = None
    for i, m in enumerate(toks):
        kind, val = m.lastgroup, m.group()
        if kind == "ws":
            out.append(val)
            continue
        adjacent = i > 0 and toks[i - 1].lastgroup != "ws"
        if i in opens:
            out.append("(")
        if kind == "name":
            emitted = _resolve_name(val, _CALL_ARGS.match(text, m.end()), ctx, local)
            if prev == "num" and adjacent:
                out.append("*")
            out.append(emitted)
        else:
            if kind == "op" and val == "(" and prev == "num" and adjacent:
                out.append("*")
            out.append(val)
        if i in closes:
            out.append(")")
        prev = kind
    src = "".join(out)
    try:
        return parse_expr(src, local_dict=local, transformations=TRANSFORMS)
    except Exception as exc:  # SymPy raises a zoo of exception types here
        raise ParseError(_diagnose(text, exc)) from None


def _caret(text, i, msg):
    return f"{msg}\n    {text}\n    {' ' * i}^"


def _diagnose(text, exc=None):
    """Explain in plain words why a maths string didn't parse, pointing at the spot."""
    stack = []
    pairs = {")": "(", "]": "[", "}": "{"}
    for i, ch in enumerate(text):
        if ch in "([{":
            stack.append((ch, i))
        elif ch in pairs:
            if not stack:
                return _caret(text, i, f"there's a '{ch}' with no matching '{pairs[ch]}' before it")
            op, j = stack.pop()
            if op != pairs[ch]:
                return _caret(text, i, f"'{ch}' closes the '{op}' opened at position {j + 1}")
    if stack:
        op, j = stack[-1]
        close = {"(": ")", "[": "]", "{": "}"}[op]
        return _caret(text, j, f"this '{op}' is never closed — add a '{close}'")
    m = re.search(r"[+\-*/^]\s*$", text)
    if m:
        return _caret(text, m.start(), f"the expression ends with '{m.group().strip()}' — something is missing after it")
    m = re.match(r"\s*([*/^])", text)
    if m:
        return _caret(text, m.start(1), f"the expression starts with '{m.group(1)}' — something is missing before it")
    m = re.search(r"([+\-*/^])\s*([*/^])", text)
    if m and m.group() not in ("**",):
        return _caret(text, m.start(2), f"two operators in a row ('{m.group(1)}{m.group(2)}')")
    m = re.search(r"\(\s*\)", text)
    if m:
        return _caret(text, m.start(), "empty brackets '()'")
    m = re.search(r"[^\w\s.+\-*/^()\[\]{},'|!<>=πθλμσωαβγδεφψρτκνξηζχ∞√∂²³°·∠∑∫∏−×÷]", text)
    if m:
        return _caret(text, m.start(), f"'{m.group()}' isn't something lovebomb can read in maths")
    detail = f" ({type(exc).__name__}: {exc})" if exc is not None and str(exc) else ""
    return (f"couldn't read {text!r} as maths{detail}. Check for a missing '*' or bracket; "
            f"multi-letter variables need declaring, e.g. 'f(rho, v) = rho v^2'.")


# --------------------------------------------------------------------------- derivatives

_LEIB = re.compile(
    r"(?<![A-Za-z_])d\s*(?:\^\s*(\d+)|(\d+))?\s*([A-Za-z][A-Za-z0-9]*?)\s*/\s*"
    r"((?:\s*d\s*[A-Za-z][A-Za-z0-9]*(?:\s*\^\s*\d+)?(?!\s*/))+)"
)
_DEN_PART = re.compile(r"d([A-Za-z]+?)\^?(\d*)(?=d|$)")
_PRIME_ANY = re.compile(r"([A-Za-z][A-Za-z0-9]*)\s*('+)")
_SUB_ANY = re.compile(r"(?<![A-Za-z0-9_])([A-Za-z][A-Za-z0-9]*)_\{?([A-Za-z]+)\}?(?![A-Za-z0-9_])")
_SUB_LETTERS = set("xyzt")  # subscript-only detection trusts just these
_IDENT = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")


def _base(name):
    """'xy' in "xy'" means x * y', so the function is the last letter."""
    if name in GREEK or len(name) == 1 or not name.isalpha():
        return name
    return name[-1]


def _parse_den(den, numer_order, var_names):
    den = re.sub(r"\s+", "", den)
    parts, pos = [], 0
    for m in _DEN_PART.finditer(den):
        if m.start() != pos:
            break
        parts.append((m.group(1), int(m.group(2) or 1)))
        pos = m.end()
    if pos != len(den) or not parts:
        raise ParseError(f"can't read derivative denominator {den!r}")
    if len(parts) == 1 and parts[0][1] == 1 and numer_order > 1:
        parts = [(parts[0][0], numer_order)]
    for v, _ in parts:
        if var_names is not None and v not in var_names:
            raise ParseError(f"derivative with respect to {v!r}, which isn't a variable "
                             f"({', '.join(var_names)})")
    return parts


def _split_vars(suffix, var_names):
    """Split a subscript like 'xt' into declared variables, or None."""
    best = {0: ()}
    for i in range(len(suffix)):
        if i not in best:
            continue
        for v in var_names:
            if suffix.startswith(v, i):
                j = i + len(v)
                if j not in best or len(best[i]) + 1 < len(best[j]):
                    best[j] = best[i] + (v,)
    return list(best[len(suffix)]) if len(suffix) in best else None


def _ordered_spec(names, ctx):
    counts = Counter(names)
    seen = list(dict.fromkeys(names))
    return [(ctx.vars[v], counts[v]) for v in seen]


def _detect(body, func, var_names, known=()):
    """Return (unknown, variable names) if the text is a differential equation.

    ``known``: names of defined functions, kept whole (so ans' is about ans, not s).
    """
    def base(name):
        return name if name in known else _base(name)

    leib = list(_LEIB.finditer(body))
    primes = list(_PRIME_ANY.finditer(body))
    subs_ = [m for m in _SUB_ANY.finditer(body)]

    if func is None:
        cands = [base(m.group(3)) for m in leib] + [base(m.group(1)) for m in primes]
        if cands:
            if len(set(cands)) > 1:
                raise ParseError(
                    f"found derivatives of several functions ({', '.join(sorted(set(cands)))}); "
                    "systems aren't supported. If one of those is a variable, say which "
                    "function is the unknown with func='...'"
                )
            func = cands[0]
        else:
            trusted = [m for m in subs_ if set(m.group(2)) <= (set(var_names or ()) or _SUB_LETTERS)]
            if not trusted:
                return None
            func = Counter(base(m.group(1)) for m in trusted).most_common(1)[0][0]

    U = re.escape(func)
    refs = (re.search(rf"{U}\s*'", body)
            or any(base(m.group(3)) == func for m in leib)
            or re.search(rf"{U}_\{{?[A-Za-z]+", body))
    if not refs:
        return None
    if var_names:
        return func, list(var_names)

    found = []  # (position, name)
    for m in re.finditer(rf"{U}\s*'+\s*\(\s*([A-Za-z][A-Za-z0-9]*)\s*\)", body):
        found.append((m.start(1), m.group(1)))
    for m in re.finditer(rf"(?<![A-Za-z0-9_]){U}\s*\(\s*([A-Za-z][A-Za-z0-9]*(?:\s*,\s*[A-Za-z][A-Za-z0-9]*)*)\s*\)", body):
        for a in m.group(1).split(","):
            found.append((m.start(1), a.strip()))
    for m in leib:
        if base(m.group(3)) == func:
            for v, _ in _parse_den(m.group(4), 1, None):
                found.append((m.start(4), v))
    for m in re.finditer(rf"{U}_\{{?([A-Za-z]+)\}}?(?![A-Za-z0-9_])", body):
        if set(m.group(1)) <= _SUB_LETTERS:
            found.extend((m.start(1) + k, ch) for k, ch in enumerate(m.group(1)))
    names = list(dict.fromkeys(n for _, n in sorted(found)))
    if not names:
        idents = set(_IDENT.findall(body)) - {func}
        names = ["t"] if "t" in idents and "x" not in idents else ["x"]
    if "t" in names and len(names) > 1:
        names = [n for n in names if n != "t"] + ["t"]
    return func, names


def _rewrite(text, ctx, name=None):
    """Replace every derivative notation of an unknown with a placeholder name."""
    if name is None:
        for n in ctx.unknowns:
            text = _rewrite(text, ctx, n)
        return text
    U = re.escape(name)
    fexpr = ctx.unknowns[name]
    names = list(ctx.vars)
    ukey = "__U__" if name == ctx.func else f"__U_{name}__"

    def place(spec):
        key = f"__D{len(ctx.placeholders)}__"
        ctx.placeholders[key] = sp.Derivative(fexpr, *spec)
        return f" {key} "

    def leib(m):
        if _base(m.group(3)) not in ctx.unknowns:
            raise ParseError(f"derivative of {m.group(3)!r}, which isn't an unknown "
                             f"({', '.join(ctx.unknowns)})")
        if _base(m.group(3)) != name:
            return m.group(0)
        numer = int(m.group(1) or m.group(2) or 1)
        parts = _parse_den(m.group(4), numer, names)
        return place([(ctx.vars[v], n) for v, n in parts])

    text = _LEIB.sub(leib, text)

    if re.search(rf"{U}\s*'", text):
        if len(names) != 1:
            raise ParseError("prime notation (y') only works with one variable; "
                             "use u_x or du/dx for partial derivatives")
        x = ctx.symbols[0]
        text = re.sub(rf"{U}\s*('+)(?:\s*\(\s*{re.escape(x.name)}\s*\))?",
                      lambda m: place([(x, len(m.group(1)))]), text)

    def sub(m):
        pieces = _split_vars(m.group(1), names)
        return m.group(0) if pieces is None else place(_ordered_spec(pieces, ctx))

    text = re.sub(rf"{U}_\{{?([A-Za-z]+)\}}?(?![A-Za-z0-9_])", sub, text)

    def call(m):
        args = [a.strip() for a in m.group(1).split(",")]
        return f" {ukey} " if args == names else m.group(0)

    text = re.sub(rf"(?<![A-Za-z0-9_]){U}\s*\(\s*([^()]*)\)", call, text)
    if ukey in text:
        ctx.placeholders[ukey] = fexpr
    return text


# --------------------------------------------------------------------------- top level

_HEADER = re.compile(
    r"^\s*(?:([A-Za-z_]\w*)\s*:(?!=))?\s*(?:([A-Za-z]\w*)\s*\(([^()]*)\)\s*:(?!=))?\s*(.*)$", re.S
)
_DEF = re.compile(r"\s*([A-Za-z]\w*)\s*\(\s*([A-Za-z]\w*(?:\s*,\s*[A-Za-z]\w*)*)?\s*\)\s*")
_BARE = re.compile(r"\s*([A-Za-z]\w*)\s*")


def _has_derivative(text):
    return bool(_LEIB.search(text) or "'" in text
                or any(set(m.group(2)) <= _SUB_LETTERS for m in _SUB_ANY.finditer(text)))


@dataclass
class Parsed:
    kind: str            # "function" | "relation" | "ode" | "pde"
    name: str
    vars: tuple
    lhs: sp.Expr
    rhs: sp.Expr
    func: sp.Expr | None
    ctx: Ctx
    named: bool = True   # False for anonymous expressions (not registered)


def split_eq(body, allow_missing=False):
    parts = body.split("=")
    if len(parts) == 1:
        if allow_missing:
            return body, "0"
        raise ParseError("expected an '='")
    if len(parts) > 2:
        raise ParseError("more than one '=' — one equation at a time")
    return parts[0], parts[1]


def split_top(text, sep=","):
    out, depth, cur = [], 0, []
    for ch in text:
        depth += ch in "([{"
        depth -= ch in ")]}"
        if ch == sep and depth == 0:
            out.append("".join(cur))
            cur = []
        else:
            cur.append(ch)
    out.append("".join(cur))
    return [p for p in out if p.strip()]


def _guess_vars(text, exclude=()):
    """For 'y = mx + c' style input: which of x, y, z, t look like variables."""
    idents = [i for i in _IDENT.findall(text)
              if i not in FUNCTIONS and i not in GREEK and i not in CONSTANTS]
    found = []
    for v in "xyzt":
        if v in exclude:
            continue
        if any(i == v or (i.isalpha() and v in i) for i in idents):
            found.append(v)
    return found


def _name_list(vars_):
    if vars_ is None:
        return None
    if isinstance(vars_, str):
        vars_ = vars_.split(",")
    return [str(v).strip() for v in vars_ if str(v).strip()]


def parse_text(text, func=None, vars=None, assume="positive", extra=None, env=None) -> Parsed:
    """``env``: {name: (vars, expr)} of functions already defined, which the text may
    refer to as f, f(…), f', f'', f_x, f_xy, df/dx, ∂²f/∂x∂y."""
    if assume not in ASSUMPTIONS:
        raise ValueError("assume must be 'positive', 'real' or None")
    s = normalize(text)
    m = _HEADER.match(s)
    label, sig_func, sig_args, body = m.groups()
    func = func or sig_func
    var_names = _name_list(vars) or _name_list(sig_args)

    if env and not func:
        r = _parse_with_refs(label, body, var_names, assume, env)
        if r is not None:
            return r

    d = _DEF.fullmatch(split_eq(body, allow_missing=True)[0]) if "=" in body else None
    if d and not func and not _has_derivative(split_eq(body)[1]):
        names = _name_list(d.group(2) or "")
        ctx = Ctx.make(names, assume=assume)
        expr = to_sympy(split_eq(body)[1], ctx)
        return Parsed("function", d.group(1), ctx.symbols, sp.Function(d.group(1))(*ctx.symbols),
                      expr, None, ctx)

    det = _detect(body, func, var_names)
    if det:
        U, names = det
        ctx = Ctx.make(names, U, assume)
        ctx.extra = dict(extra or {})
        lhs, rhs = split_eq(body, allow_missing=True)
        lhs, rhs = _rewrite(lhs, ctx), _rewrite(rhs, ctx)
        L, R = to_sympy(lhs, ctx), to_sympy(rhs, ctx)
        kind = "ode" if len(names) == 1 else "pde"
        return Parsed(kind, label or kind, ctx.symbols, L, R, ctx.func_expr, ctx)

    if "=" not in body:  # bare expression: "x^2 + 3x"
        names = var_names or _guess_vars(body)
        ctx = Ctx.make(names, assume=assume)
        expr = to_sympy(body, ctx)
        syms = ctx.symbols or tuple(sorted(expr.free_symbols, key=lambda s: s.name))
        return Parsed("function", label or "f", syms, sp.Function(label or "f")(*syms), expr, None, ctx,
                      named=bool(label))

    lhs, rhs = split_eq(body)
    d = _DEF.fullmatch(lhs)
    if d:  # f(x, y, z) = ...
        names = _name_list(d.group(2) or "")
        ctx = Ctx.make(names, assume=assume)
        expr = to_sympy(rhs, ctx)
        return Parsed("function", d.group(1), ctx.symbols, sp.Function(d.group(1))(*ctx.symbols),
                      expr, None, ctx)

    b = _BARE.fullmatch(lhs)
    if b and b.group(1) not in _IDENT.findall(rhs):  # y = m x + c
        names = var_names or _guess_vars(rhs, exclude=(b.group(1),))
        if names:
            ctx = Ctx.make(names, assume=assume)
            expr = to_sympy(rhs, ctx)
            return Parsed("function", b.group(1), ctx.symbols,
                          sp.Function(b.group(1))(*ctx.symbols), expr, None, ctx)

    names = var_names or _guess_vars(body)  # x^2 + y^2 = 1
    ctx = Ctx.make(names, assume=assume)
    L, R = to_sympy(lhs, ctx), to_sympy(rhs, ctx)
    syms = ctx.symbols or tuple(sorted((L - R).free_symbols, key=lambda s: s.name))
    return Parsed("relation", label or "eq", syms, L, R, None, ctx)


# --------------------------------------------------------------------------- references

def _ref_names(env, exclude):
    return sorted((n for n in env if n not in exclude), key=len, reverse=True)


def _mentions(text, names):
    if not names:
        return False
    alt = "|".join(map(re.escape, names))
    if re.search(rf"(?<![A-Za-z0-9_])(?:{alt})(?![A-Za-z0-9])", text):
        return True
    return any(_base(m.group(3)) in names or m.group(3) in names for m in _LEIB.finditer(text))


def _resolve_refs(text, env, ctx, exclude=()):
    """Swap references to defined functions for placeholders.

    f → its expression; f(a, b) → f with arguments substituted; f', f'' → derivatives
    (one-variable f); f_x, f_xy, df/dx, d²f/dxdy → partial derivatives. Each also accepts
    arguments: f'(2), f_x(1, 2, 3).
    Returns (text, refs) where refs is [(label, base, is_call)].
    """
    names = _ref_names(env, set(exclude) | set(ctx.vars))
    refs = []
    if not names:
        return text, refs
    alt = "|".join(map(re.escape, names))

    def deriv(name, spec):
        vs, e = env[name]
        byname = {v.name: v for v in vs}
        d = e
        for v, n in spec:
            if v not in byname:
                raise ParseError(f"{name} has no variable {v!r} (variables: {', '.join(byname)})")
            d = sp.diff(d, byname[v], n)
        label = name + ("_" + "".join(v * n for v, n in spec) if spec else "")
        return vs, d, label

    def place(vs, d, label, base, string, end):
        is_call = string[end:].lstrip().startswith("(")
        key = f"__R{len(ctx.placeholders)}__"
        if is_call:
            def call(*args, _vs=vs, _d=d, _label=label):
                if len(args) != len(_vs):
                    raise ParseError(f"{_label} takes {len(_vs)} argument(s), got {len(args)}")
                return _d.subs(dict(zip(_vs, args)), simultaneous=True)
            ctx.placeholders[key] = call
        else:
            ctx.placeholders[key] = d
        refs.append((label, base, is_call))
        return f" {key} "

    def leib(m):
        base = m.group(3) if m.group(3) in names else _base(m.group(3))
        if base not in names:
            return m.group(0)
        vs, _ = env[base]
        numer = int(m.group(1) or m.group(2) or 1)
        spec = _parse_den(m.group(4), numer, [v.name for v in vs])
        return place(*deriv(base, spec), base, m.string, m.end())

    text = _LEIB.sub(leib, text)

    def prime(m):
        base, n = m.group(1), len(m.group(2))
        vs, _ = env[base]
        if len(vs) != 1:
            raise ParseError(f"{base} has {len(vs)} variables, so {base}' is ambiguous — "
                             f"write {base}_{vs[0].name} (or d{base}/d{vs[0].name})")
        return place(*deriv(base, [(vs[0].name, n)]), base, m.string, m.end())

    text = re.sub(rf"(?<![A-Za-z0-9_])({alt})\s*('+)", prime, text)

    def sub(m):
        base = m.group(1)
        vs, _ = env[base]
        pieces = _split_vars(m.group(2), [v.name for v in vs])
        if pieces is None:
            return m.group(0)
        spec = [(v, pieces.count(v)) for v in dict.fromkeys(pieces)]
        return place(*deriv(base, spec), base, m.string, m.end())

    text = re.sub(rf"(?<![A-Za-z0-9_])({alt})_\{{?([A-Za-z]+)\}}?(?![A-Za-z0-9_])", sub, text)

    def plain(m):
        return place(*deriv(m.group(1), []), m.group(1), m.string, m.end())

    text = re.sub(rf"(?<![A-Za-z0-9_'])({alt})(?![A-Za-z0-9_'])", plain, text)
    return text, refs


def _ref_vars(refs, env):
    out = []
    for _, base, is_call in refs:
        if not is_call:
            out += [v.name for v in env[base][0]]
    return list(dict.fromkeys(out))


def _parse_with_refs(label, body, var_names, assume, env):
    """Definitions and expressions that refer to already-defined functions.

    A string whose derivatives belong to an unknown that *isn't* defined is a
    differential equation, even if it mentions defined functions (u_t = k u_xx with
    a function k defined elsewhere stays a PDE with constant k).
    """
    try:
        det = _detect(body, None, var_names, known=tuple(env))
    except ParseError:
        det = None
    if det and det[0] not in env:
        return None
    if "=" not in body:
        if not _mentions(body, _ref_names(env, ())):
            return None
        probe = Ctx.make((), assume=assume)
        _, refs = _resolve_refs(body, env, probe)
        names = var_names or list(dict.fromkeys(
            [v.name for _, b, _ in refs for v in env[b][0]] + _guess_vars(_strip_refs(body, env))))
        ctx = Ctx.make(names, assume=assume)
        txt, refs = _resolve_refs(body, env, ctx)
        expr = to_sympy(txt, ctx)
        keep = set(var_names or ()) | set(_ref_vars(refs, env))
        syms_ = tuple(s for s in ctx.symbols if s.name in keep or s in expr.free_symbols)
        single = len(refs) == 1 and txt.strip().startswith("__R") and txt.strip().endswith("__")
        if label:
            name, named = label, True
        elif single and not refs[0][2]:
            name, named = refs[0][0], True
        else:
            name, named = "expr", False
        return Parsed("function", name, syms_, sp.Function(name)(*syms_) if syms_ else sp.Symbol(name),
                      expr, None, ctx, named=named)

    lhs, rhs = split_eq(body)
    d = _DEF.fullmatch(lhs)
    b = _BARE.fullmatch(lhs)
    if d:
        args = _name_list(d.group(2) or "")
        if not _mentions(rhs, _ref_names(env, set(args))):
            return None
        ctx = Ctx.make(args, assume=assume)
        txt, _ = _resolve_refs(rhs, env, ctx, exclude=args)
        expr = to_sympy(txt, ctx)
        return Parsed("function", d.group(1), ctx.symbols, sp.Function(d.group(1))(*ctx.symbols),
                      expr, None, ctx)
    if b and _mentions(rhs, _ref_names(env, ())):
        probe = Ctx.make((), assume=assume)
        _, refs = _resolve_refs(rhs, env, probe)
        names = var_names or list(dict.fromkeys(
            [v.name for _, bb, _ in refs for v in env[bb][0]] + _guess_vars(_strip_refs(rhs, env))))
        ctx = Ctx.make(names, assume=assume)
        txt, refs = _resolve_refs(rhs, env, ctx)
        expr = to_sympy(txt, ctx)
        keep = set(var_names or ()) | set(_ref_vars(refs, env))
        syms_ = tuple(s for s in ctx.symbols if s.name in keep or s in expr.free_symbols)
        return Parsed("function", b.group(1), syms_, sp.Function(b.group(1))(*syms_), expr, None, ctx)
    return None


def _strip_refs(text, env):
    """Text with function names removed (so 'f' doesn't count as a variable guess)."""
    names = _ref_names(env, ())
    if not names:
        return text
    return re.sub(rf"(?<![A-Za-z0-9_])({'|'.join(map(re.escape, names))})(?![A-Za-z0-9])", " ", text)


def parse_conditions(conds, ctx):
    """'y(0)=1, y'(0)=0' or {"y(0)": 1, "y'(0)": 0}  ->  [(order, point, value)]."""
    if conds is None:
        return []
    if isinstance(conds, str):
        items = [split_eq(p) for p in split_top(normalize(conds))]
    elif isinstance(conds, dict):
        items = list(conds.items())
    else:
        items = list(conds)
    plain = Ctx(assume=ctx.assume)
    out = []
    for key, val in items:
        key = normalize(str(key))
        m = re.fullmatch(rf"\s*{re.escape(ctx.func)}\s*('*)\s*\((.+)\)\s*", key)
        if not m:
            raise ParseError(f"can't read condition {key!r}; write it like "
                             f"\"{ctx.func}(0)=1\" or \"{ctx.func}'(0)=0\"")
        point = to_sympy(m.group(2), plain)
        value = to_sympy(normalize(val), plain) if isinstance(val, str) else sp.sympify(val)
        out.append((len(m.group(1)), point, value))
    return out


def to_value(v, ctx=None):
    """User-supplied value (number, string, SymPy) -> SymPy."""
    if isinstance(v, str):
        return to_sympy(normalize(v), ctx or Ctx())
    return sp.sympify(v)


def parse_system(texts, funcs=None, var=None, assume="positive"):
    """Several ODEs in several unknowns: ["x' = 3x + 4y", "y' = -x + 2y"]."""
    texts = [normalize(t) for t in texts]
    if funcs is None:
        cands = []
        for t in texts:
            cands += [_base(m.group(3)) for m in _LEIB.finditer(t)]
            cands += [_base(m.group(1)) for m in _PRIME_ANY.finditer(t)]
        funcs = list(dict.fromkeys(cands))
    else:
        funcs = _name_list(funcs)
    if not funcs:
        raise ParseError("no derivatives found — is this really a system of ODEs?")
    if var is None:
        dens = [v for t in texts for m in _LEIB.finditer(t) for v, _ in _parse_den(m.group(4), 1, None)]
        var = dens[0] if dens else ("t" if "t" not in funcs else "x")
    v = sp.Symbol(var)
    ctx = Ctx(vars={var: v}, assume=assume,
              funcs={f: sp.Function(f)(v) for f in funcs})
    eqs = []
    for t in texts:
        lhs, rhs = split_eq(t, allow_missing=True)
        lhs, rhs = _rewrite(lhs, ctx), _rewrite(rhs, ctx)
        eqs.append(sp.Eq(to_sympy(lhs, ctx), to_sympy(rhs, ctx)))
    return eqs, [ctx.funcs[f] for f in funcs], v, ctx

###############################################################################
# util
###############################################################################
# Shared helpers: input coercion, Result / Table containers.

DEFAULT_VARS = ("x", "y", "z", "t")


# --------------------------------------------------------------------------- coercion

def ctx_for(vars=DEFAULT_VARS, *, extra=None, functions=(), assume="positive"):
    ctx = Ctx.make(vars, assume=assume)
    ctx.extra = dict(extra or {})
    ctx.functions = set(functions)
    return ctx


def ex(obj, vars=DEFAULT_VARS, **kw):
    """Anything (string, Fn, number, SymPy) -> SymPy expression."""
    if isinstance(obj, Fn):
        return obj.expr
    if isinstance(obj, Relation):
        return obj.lhs - obj.rhs
    if isinstance(obj, str):
        s = normalize(obj)
        if "=" in s:
            lhs, rhs = s.split("=", 1)
            c = ctx_for(vars, **kw)
            return to_sympy(lhs, c) - to_sympy(rhs, c)
        return to_sympy(s, ctx_for(vars, **kw))
    return sp.sympify(obj)


def sym(name):
    return name if isinstance(name, sp.Symbol) else sp.Symbol(str(name))


def syms(names):
    if isinstance(names, str):
        names = names.replace(",", " ").split()
    return tuple(sym(n) for n in names)


def free_var(e, default="x"):
    """The variable of a one-variable expression (x if ambiguous)."""
    fs = sorted(e.free_symbols, key=lambda s: s.name)
    plain = [s for s in fs if not s.is_positive]  # parsed parameters are positive
    pool = plain or fs
    for pref in DEFAULT_VARS:
        for s in pool:
            if s.name == pref:
                return s
    return pool[0] if pool else sp.Symbol(default)


def limits(spec, vars=DEFAULT_VARS):
    """("y", 0, "1-x") -> (y, 0, 1 - x); accepts a single tuple or a list of them."""
    if spec and not isinstance(spec[0], (tuple, list)):
        spec = [spec]
    out = []
    for item in spec:
        v, a, b = item
        out.append((sym(v), ex(a, vars), ex(b, vars)))
    return out


def matrix(obj, vars=DEFAULT_VARS):
    """'1 2; 3 4', '[[1,2],[3,4]]', nested lists, or a SymPy/NumPy matrix -> sympy.Matrix."""
    if isinstance(obj, sp.MatrixBase):
        return sp.Matrix(obj)
    if isinstance(obj, np.ndarray):
        return sp.Matrix(obj.tolist()).applyfunc(sp.nsimplify)
    if isinstance(obj, str):
        s = obj.strip()
        if s.startswith("["):
            s = s.replace(" ", "")
            s = s.replace("],[", ";").replace("[", "").replace("]", "")
        rows = [r for r in s.replace("\n", ";").split(";") if r.strip()]
        out = []
        for r in rows:
            cells = r.split(",") if "," in r else r.split()
            out.append([ex(c, vars) for c in cells])
        return sp.Matrix(out)
    rows = [[ex(c, vars) if isinstance(c, str) else sp.nsimplify(c) if isinstance(c, float) else sp.sympify(c)
             for c in (r if isinstance(r, (list, tuple)) else [r])] for r in obj]
    return sp.Matrix(rows)


def _vector(obj, vars=DEFAULT_VARS):
    """'[x^2, y z, 3]' or a tuple -> list of SymPy expressions."""
    if isinstance(obj, str):
        return [ex(c, vars) for c in split_top(_unwrap(obj.strip()))]
    if isinstance(obj, sp.MatrixBase):
        return list(obj)
    return [ex(c, vars) for c in obj]


def _unwrap(s):
    """Remove one outer [...] or (...) pair, only if it really encloses everything."""
    if len(s) >= 2 and (s[0], s[-1]) in (("[", "]"), ("(", ")")):
        depth = 0
        for i, ch in enumerate(s):
            depth += ch in "([{"
            depth -= ch in ")]}"
            if depth == 0 and i < len(s) - 1:
                return s          # the first bracket closes early: not an outer pair
        return s[1:-1]
    return s


def num(v):
    v = ex(v) if isinstance(v, str) else sp.sympify(v)
    try:
        return float(v)
    except TypeError:
        c = complex(sp.N(v))
        return c.real if abs(c.imag) < 1e-12 else c


def nice(v):
    """Round floats for display; leave exact values alone."""
    if isinstance(v, float):
        return float(f"{v:.10g}")
    return v


# --------------------------------------------------------------------------- containers

_DISPLAY = {"numbers": "both", "digits": 6}


def display(numbers=None, digits=None):
    """How results print. numbers: "both" (default: 18.6667 (= 56/3)), "decimal" or "exact";
    digits: significant figures for decimals (default 6). Values themselves are never rounded."""
    if numbers is not None:
        if numbers not in ("both", "decimal", "exact"):
            raise InputError(f"numbers={numbers!r}: choose 'both', 'decimal' or 'exact'")
        _DISPLAY["numbers"] = numbers
    if digits is not None:
        _DISPLAY["digits"] = int(digits)
    return dict(_DISPLAY)


def _dec(x, digits=None):
    d = digits or _DISPLAY["digits"]
    if isinstance(x, complex) or (isinstance(x, sp.Basic) and not x.is_real):
        z = complex(sp.N(x, d + 4)) if isinstance(x, sp.Basic) else x
        if abs(z.imag) < 1e-15 * max(1.0, abs(z.real)):
            return _dec(z.real, d)
        sign = "+" if z.imag >= 0 else "-"
        return f"{_dec(z.real, d)} {sign} {_dec(abs(z.imag), d)}j"
    f = float(x)
    if f == 0:
        return "0"
    s = f"{f:.{d}g}"
    if "e" in s:
        mant, ex_ = s.split("e")
        return f"{mant}e{int(ex_)}"
    return s


def _fmt_scalar(v):
    """Exact SymPy number → '18.6667 (= 56/3)', '1.73205 (= √3)', '4700', '2.2e-6'."""
    mode = _DISPLAY["numbers"]
    if mode == "exact" or v.is_Integer:
        return sp.pretty(v, use_unicode=True)
    try:
        dec = _dec(v)
    except (TypeError, ValueError):
        return sp.pretty(v, use_unicode=True)
    if mode == "decimal" or v.is_Float:
        return dec
    exact = sp.pretty(v, use_unicode=True)
    if "\n" in exact:
        exact = sp.sstr(v).replace("**", "^").replace("sqrt", "√").replace("*", "·")
    if len(exact) > 16 or exact == dec:
        return dec
    return f"{dec}  (= {exact})"


def _fmt(v):
    if isinstance(v, (Table, Result)):
        return repr(v)
    if isinstance(v, sp.MatrixBase):
        return sp.pretty(v, use_unicode=True)
    if isinstance(v, sp.Basic):
        if v.is_number and not v.free_symbols and not isinstance(v, (sp.logic.boolalg.BooleanAtom,)):
            return _fmt_scalar(v)
        return sp.pretty(v, use_unicode=True)
    if isinstance(v, bool):
        return repr(v)
    if isinstance(v, float) and getattr(v, "unit", None) is not None:
        return repr(v)
    if isinstance(v, (float, np.floating)):
        return _dec(float(v), max(_DISPLAY["digits"], 6))
    if isinstance(v, complex):
        return _dec(v)
    if isinstance(v, (list, tuple)) and v and all(isinstance(i, sp.Basic) for i in v):
        return "[" + ", ".join(_dec(i) if i.is_number and not i.is_Integer and _DISPLAY["numbers"] != "exact"
                               else sp.sstr(i) for i in v) + "]"
    if inspect.isroutine(v):
        return f"<{getattr(v, '__name__', 'function')}>"
    if isinstance(v, str):
        return v
    return repr(v)


# --------------------------------------------------------------------------- friendly errors
# Every public toolkit function is wrapped so that a bad call explains itself in plain words:
# missing or misspelt arguments, options that don't exist, and the usual "did you mean …?".

def _near(word, options, n=3, cutoff=0.6):
    import difflib
    options = [str(o) for o in options]
    exact = [o for o in options if o.lower() == str(word).lower()]
    return exact or difflib.get_close_matches(str(word), options, n=n, cutoff=cutoff)


def _did_you_mean(word, options):
    near = _near(word, options)
    return f" Did you mean {' or '.join(repr(x) for x in near)}?" if near else ""


def _call_text(qual, sig):
    return f"{qual}{sig}"


def _doc_options(fn, param=None):
    """The options a string argument can take: keys of a dict indexed by it in the source
    (``{"pinned": 1, …}[ends]``), else quoted words in the docstring and string defaults."""
    if param:
        try:
            src = inspect.getsource(fn)
            keys = []
            for body in re.findall(r"\{([^{}]*)\}\s*\[\s*" + re.escape(param) + r"\s*\]", src):
                keys += re.findall(r"['\"]([^'\"]+)['\"]\s*:", body)
            for body in re.findall(re.escape(param) + r"\s+(?:not\s+)?in\s+\(([^()]*)\)", src):
                keys += re.findall(r"['\"]([^'\"]+)['\"]", body)
            if keys:
                return sorted(set(keys))
        except (OSError, TypeError):
            pass
    doc = inspect.getdoc(fn) or ""
    opts = set(re.findall(r"['\"`]([A-Za-z_][\w\-]*)['\"`]", doc))
    try:
        for p in inspect.signature(fn).parameters.values():
            if isinstance(p.default, str):
                opts.add(p.default)
    except (TypeError, ValueError):
        pass
    return sorted(opts)


_PARAM_UNITS = {"deg": "deg", "km": "km", "kV": "kV", "MVA": "MVA", "eV": "eV", "MeV": "MeV", "MHz": "MHz",
                "cm": "cm", "kmh": "km/h", "MW": "MW", "kg": "kg"}
_PARAM_NAME_UNITS = {"T_C": "°C", "T_K": "K"}
_VALUE = [None]          # set by the engineering module: its value() understands units


def _param_unit(name):
    if name in _PARAM_NAME_UNITS:
        return _PARAM_NAME_UNITS[name]
    if "_" in name:
        return _PARAM_UNITS.get(name.rsplit("_", 1)[1])
    return None


def _friendly(fn, qual):
    import functools
    try:
        sig = inspect.signature(fn)
    except (TypeError, ValueError):
        return fn
    unit_params = {p: _param_unit(p) for p in sig.parameters if _param_unit(p)}

    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        try:
            bound = sig.bind(*args, **kwargs)
        except TypeError as exc:
            params = list(sig.parameters)
            bad = [k for k in kwargs if k not in sig.parameters]
            if bad and not any(p.kind == p.VAR_KEYWORD for p in sig.parameters.values()):
                raise InputError(f"{qual}() has no argument {bad[0]!r}.{_did_you_mean(bad[0], params)} "
                                 f"Call it as {_call_text(qual, sig)}") from None
            missing = re.findall(r"'(\w+)'", str(exc)) if "missing" in str(exc) else []
            if missing:
                raise InputError(f"{qual}() needs {', '.join(missing)}. Call it as {_call_text(qual, sig)}") from None
            raise InputError(f"{qual}(): {exc}. Call it as {_call_text(qual, sig)}") from None
        if unit_params and _VALUE[0] is not None:
            for p, u in unit_params.items():         # T_C="300 K" → 26.85, L_km="5000 m" → 5
                v = bound.arguments.get(p)
                if (isinstance(v, str) and re.search(r"[A-Za-z°%]", v)) or type(v).__name__ == "Quantity":
                    try:
                        bound.arguments[p] = _VALUE[0](v, unit=u, name=p)
                    except InputError as exc:
                        raise type(exc)(f"{qual}(): {exc}") from None
            args, kwargs = bound.args, bound.kwargs
        try:
            return fn(*args, **kwargs)
        except InputError as exc:
            msg = str(exc)
            raise type(exc)(msg if msg.startswith(qual) else f"{qual}(): {msg}") from None
        except KeyError as exc:
            key = exc.args[0] if exc.args else None
            given = {k: v for k, v in bound.arguments.items() if isinstance(v, str) and v == key}
            if given:
                name, val = next(iter(given.items()))
                opts = [o for o in _doc_options(fn, name) if o != val]
                hint = _did_you_mean(val, opts)
                listed = f" The options are {', '.join(repr(o) for o in opts[:15])}." if opts else ""
                raise InputError(f"{qual}(): {name}={val!r} isn't an option.{hint}{listed}") from None
            raise
        except ZeroDivisionError:
            zeros = [k for k, v in bound.arguments.items() if isinstance(v, (int, float)) and v == 0
                     or isinstance(v, str) and v.strip() in ("0", "0.0")]
            hint = f" {', '.join(zeros)} {'is' if len(zeros) == 1 else 'are'} 0 — is that intended?" if zeros else ""
            raise InputError(f"{qual}(): this input leads to a division by zero.{hint}") from None
    wrapper.__signature__ = sig
    return wrapper


def _attr_hint(cls):
    """Give a class a 'did you mean' for misspelt methods: TF(...).step_info → 'did you mean step?'."""
    def __getattr__(self, name):
        if name.startswith("_"):
            raise AttributeError(name)
        members = [n for n in dir(type(self)) if not n.startswith("_")] + \
                  [n for n in getattr(self, "__dict__", {}) if not n.startswith("_")]
        raise AttributeError(f"{type(self).__name__} has no {name!r}.{_did_you_mean(name, members)} "
                             f"Available: {', '.join(sorted(set(members)))}")
    if "__getattr__" not in cls.__dict__:
        cls.__getattr__ = __getattr__
    return cls


def _module_getattr(modname, members):
    def __getattr__(name):
        if name.startswith("__"):
            raise AttributeError(name)
        raise AttributeError(f"lb.{modname} has no {name!r}.{_did_you_mean(name, members)} "
                             f"lb.find({name!r}) searches every toolkit.")
    return __getattr__


class Result(dict):
    """A dict you can also read with dots: ``r.rank``, ``r["rank"]``. Prints as a report."""

    def __getattr__(self, k):
        try:
            return self[k]
        except KeyError:
            if k.startswith("_"):
                raise AttributeError(k) from None
            keys = [x for x in self.keys() if not str(x).startswith("_")]
            raise AttributeError(f"this result has no {k!r}.{_did_you_mean(k, keys)} "
                                 f"It has: {', '.join(map(str, keys))}") from None

    def __setattr__(self, k, v):
        self[k] = v

    def __dir__(self):
        return list(self.keys()) + list(super().__dir__())

    def __repr__(self):
        lines = []
        for k, v in self.items():
            if k.startswith("_") or (inspect.isroutine(v) or isinstance(v, type)) and not isinstance(v, sp.Basic):
                continue
            s = _fmt(v)
            if "\n" in s:
                lines.append(f"{k}:")
                lines.extend("    " + ln for ln in s.splitlines())
            else:
                lines.append(f"{k}: {s}")
        return "\n".join(lines)


class Table:
    """Rows with named columns. Prints aligned; ``t["x"]`` gives a column."""

    def __init__(self, columns, rows=None, title=None):
        self.columns = list(columns)
        self.rows = [list(r) for r in (rows or [])]
        self.title = title

    def add(self, *row):
        self.rows.append(list(row))

    def _col(self, key):
        for i, c in enumerate(self.columns):
            if c == key or str(c).split(" [")[0] == key:
                return i
        return None

    def __getitem__(self, key):
        """t[0] → first row; t["V"] → the V column; t["R1"] → the row whose first cell is R1 (as a Result)."""
        if isinstance(key, int):
            return self.rows[key]
        i = self._col(key)
        if i is not None:
            return [r[i] for r in self.rows]
        for r in self.rows:
            if r and str(r[0]) == str(key):
                return Result({str(c).split(" [")[0]: v for c, v in zip(self.columns, r)})
        names = ", ".join(map(str, self.columns))
        firsts = ", ".join(str(r[0]) for r in self.rows[:12]) + (" …" if len(self.rows) > 12 else "")
        raise KeyError(f"{key!r} is not a column ({names}) or a row ({firsts})")

    def __len__(self):
        return len(self.rows)

    def __iter__(self):
        return iter(self.rows)

    @staticmethod
    def _cell(v):
        if v is None:
            return ""
        if isinstance(v, bool):
            return str(v)
        if isinstance(v, float) and getattr(v, "unit", None) is not None:
            return repr(v)
        if isinstance(v, (float, np.floating)):
            return _dec(float(v), max(_DISPLAY["digits"], 6))
        if isinstance(v, sp.Basic):
            if v.is_number and not v.is_Integer and _DISPLAY["numbers"] != "exact" and not isinstance(v, sp.logic.boolalg.BooleanAtom):
                try:
                    return _dec(v)
                except (TypeError, ValueError):
                    pass
            return sp.sstr(v).replace("**", "^")
        return str(v)

    def __repr__(self):
        cells = [[self._cell(c) for c in self.columns]] + [[self._cell(v) for v in r] for r in self.rows]
        widths = [max(len(r[i]) for r in cells) for i in range(len(self.columns))]
        numeric = re.compile(r"^[-+−]?[\d.]+(e[-+]?\d+)?( [-+−] [\d.e+-]+j)?( \S+)?$|^$|^[—–-]$")
        left = [not all(numeric.match(r[i]) for r in cells[1:]) for i in range(len(self.columns))]
        just = lambda c, w, lft: c.ljust(w) if lft else c.rjust(w)
        out = []
        if self.title:
            out.append(self.title)
        out.append("  ".join(just(c, w, lf) for c, w, lf in zip(cells[0], widths, left)).rstrip())
        out.append("  ".join("─" * w for w in widths))
        out += ["  ".join(just(c, w, lf) for c, w, lf in zip(r, widths, left)).rstrip() for r in cells[1:]]
        return "\n".join(out)

    def to_dicts(self):
        return [dict(zip(self.columns, r)) for r in self.rows]


class FnList(list):
    """A list of solutions that prints one per block."""

    def __repr__(self):
        return "\n\n".join(repr(x) for x in self) if self else "[]"


def is_number(v):
    return isinstance(v, Number) or (isinstance(v, sp.Basic) and v.is_number)

###############################################################################
# core
###############################################################################
# Explicit functions (``f(x, y) = ...``) and plain equations (``x^2 + y^2 = 1``).

_FMTS = ("pretty", "latex", "text")


class Pretty(str):
    """A ``str`` whose repr is itself, so equations print cleanly in a REPL."""

    def __repr__(self):
        return str(self)


def _text(rel):
    """One-line form that parse() reads back (Euler's number written as e, not E)."""
    def show(e):
        if e.has(sp.E) and not any(s.name == "e" for s in e.free_symbols):
            e = e.xreplace({sp.E: sp.Symbol("e")})
        return sp.sstr(e)
    return f"{show(rel.lhs)} = {show(rel.rhs)}".replace("**", "^")


class MathObject:
    """Shared display behaviour: ``equation()``, ``latex()``, notebook rendering."""

    name: str = "f"
    note: str | None = None

    def _relation(self, notation=None):  # pragma: no cover - abstract
        raise NotImplementedError

    def equation(self, fmt: str = "pretty", notation: str | None = None) -> Pretty:
        """The formatted equation.

        fmt: ``"pretty"`` (unicode, multi-line), ``"latex"`` or ``"text"`` (one line).
        notation (ODEs/PDEs only): ``"leibniz"`` (default), ``"prime"`` (y''),
        or ``"subscript"`` (u_xx).
        """
        if fmt in ("text", "str") and notation is None:
            notation = getattr(self, "_text_notation", None)
        rel = self._relation(notation)
        if fmt == "pretty":
            return Pretty(sp.pretty(rel, use_unicode=True))
        if fmt == "latex":
            return Pretty(sp.latex(rel))
        if fmt in ("text", "str"):
            return Pretty(_text(rel))
        raise ValueError(f"fmt must be one of {_FMTS}")

    def to_line(self) -> str:
        """One line that ``lb.load`` / ``parse`` turns back into this object."""
        return str(self.equation("text"))

    def save(self, path, append=True):
        """Append this object to a text file (``lb.load`` reads it back)."""
        save([self], path, append=append)

    def latex(self) -> Pretty:
        return self.equation("latex")

    def mathml(self, display="inline") -> str:
        """The equation as presentation MathML, ready to drop into a web page.

        Browsers draw ``<math>`` natively, so no JavaScript is needed:
        ``lb.parse("f(x) = sin x / x").mathml()``. ``display="block"`` centres it on its own line.
        """
        if display not in ("inline", "block"):
            raise ValueError("display must be 'inline' or 'block'")
        body = sp.mathml(self._relation(), printer="presentation")
        return f'<math xmlns="http://www.w3.org/1998/Math/MathML" display="{display}">{body}</math>'

    def _repr_latex_(self):
        return f"$${sp.latex(self._relation())}$$"

    def __repr__(self):
        out = str(self.equation())
        return out + (f"\n  [{self.note}]" if self.note else "")

    def __str__(self):
        return str(self.equation("text"))


def _is_numeric(a):
    if isinstance(a, (Number, np.ndarray, np.number)):
        return True
    if isinstance(a, (list, tuple)):
        return True
    return isinstance(a, sp.Basic) and a.is_number


def _clean(out):
    arr = np.asarray(out)
    if np.iscomplexobj(arr):
        if np.all(np.abs(arr.imag) <= 1e-12 * np.maximum(1, np.abs(arr.real))):
            arr = arr.real
    if arr.ndim == 0:
        v = arr.item()
        return float(v) if isinstance(v, (int, float, np.floating)) else v
    return arr


class Fn(MathObject):
    """An explicit function ``name(vars) = expr``.

    >>> f = parse("f(x,y,z) = xy + 6zx + xy")
    >>> f(1, 2, 3)                      # 22.0
    >>> f.diff("x")                     # ∂f/∂x as a new Fn
    >>> f.plot(z=1)                     # fix z, surface over x and y
    """

    def __init__(self, name, vars, expr, *, source=None, note=None, ctx=None):
        self.name = name
        self.vars = tuple(vars)
        self.expr = sp.sympify(expr)
        self.source = source
        self.note = note
        self._ctx = ctx or Ctx(vars={v.name: v for v in self.vars})
        self._compiled = {}   # param names → compiled NumPy function (expr never changes)
        self.uses = ()        # defined functions this one was built from (names)

    # ------------------------------------------------------------------ structure
    @property
    def params(self):
        """Free symbols that aren't variables (constants like a, k, C1)."""
        return tuple(sorted((s for s in self.expr.free_symbols if s not in self.vars),
                            key=lambda s: s.name))

    @property
    def undefined_functions(self):
        return tuple(sorted({f.func for f in self.expr.atoms(sp.core.function.AppliedUndef)},
                            key=str))

    @property
    def lhs(self):
        return sp.Function(self.name)(*self.vars) if self.vars else sp.Symbol(self.name)

    def _relation(self, notation=None):
        return sp.Eq(self.lhs, self.expr, evaluate=False)

    def _lookup(self, name):
        for s in self.vars + self.params:
            if s.name == name:
                return s
        for f in self.undefined_functions:
            if str(f) == name:
                return f
        raise KeyError(name)

    def _resolve_kwargs(self, kw, allow_vars=True):
        out = {}
        for k, v in kw.items():
            try:
                sym = self._lookup(k)
            except KeyError:
                raise TypeError(
                    f"{self.name} has no variable or parameter {k!r} "
                    f"(variables: {_joined_names(self.vars) or 'none'}; parameters: {_joined_names(self.params) or 'none'})"
                ) from None
            if not allow_vars and sym in self.vars:
                raise TypeError(f"{k!r} is a variable, not a parameter")
            out[sym] = to_value(v, self._ctx) if isinstance(v, str) else v
        return out

    def _new(self, expr, vars=None, name=None, note=None):
        return Fn(name or self.name, self.vars if vars is None else vars, expr,
                  note=note, ctx=self._ctx)

    # ------------------------------------------------------------------ evaluation
    def __call__(self, *args, **params):
        """Evaluate. Numbers/arrays give numbers/arrays; symbols give an expression."""
        if len(args) != len(self.vars):
            raise TypeError(f"{self.name} takes {len(self.vars)} argument(s) ({_joined_names(self.vars)}), "
                            f"got {len(args)}")
        pvals = self._resolve_kwargs(params, allow_vars=False) if params else {}
        if all(_is_numeric(a) for a in args):
            fn = self._compile(tuple(pvals))
            with np.errstate(all="ignore"):
                vals = [np.asarray(a, dtype=float) if isinstance(a, (list, tuple)) else a for a in args]
                return _clean(fn(*vals, *[float(v) for v in pvals.values()]))
        subs = {v: sp.sympify(a) for v, a in zip(self.vars, args)}
        subs.update({k: sp.sympify(v) for k, v in pvals.items()})
        return self.expr.subs(subs)

    def _compile(self, psyms):
        """Compile once per set of supplied parameters; later calls reuse it."""
        key = tuple(s.name for s in psyms)
        fn = self._compiled.get(key)
        if fn is None:
            missing = [p for p in self.params if p not in psyms]
            if missing:
                raise ValueError(f"{self.name} has free parameter(s) {_joined_names(missing)}; pass them, "
                                 f"e.g. {self.name}(..., {missing[0].name}=1)")
            if self.undefined_functions:
                raise ValueError(f"{self.name} contains undefined function(s) "
                                 f"{_joined_names(self.undefined_functions)}; substitute them first")
            fn = sp.lambdify(self.vars + tuple(psyms), self.expr, "numpy")
            self._compiled[key] = fn
        return fn

    def lambdify(self, **params):
        """A fast NumPy function of the variables (parameters fixed via kwargs)."""
        expr = self.subs(**params).expr if params else self.expr
        return sp.lambdify(self.vars, expr, "numpy")

    # ------------------------------------------------------------------ algebra
    def subs(self, **values) -> "Fn":
        """Substitute variables/parameters by name: ``f.subs(a=2, z=0)``.

        Undefined functions (e.g. the F in a PDE's general solution) can be
        replaced with a SymPy callable: ``sol.subs(F=sympy.sin)``.
        """
        repl = self._resolve_kwargs(values)
        expr = self.expr
        for k, v in repl.items():
            if isinstance(k, sp.FunctionClass):
                expr = expr.replace(k, v)
            else:
                expr = expr.subs(k, v)
        vars_ = tuple(v for v in self.vars if v not in repl)
        return self._new(expr, vars_)

    def simplify(self) -> "Fn":
        return self._new(sp.simplify(self.expr))

    def expand(self) -> "Fn":
        return self._new(sp.expand(self.expr))

    def factor(self) -> "Fn":
        return self._new(sp.factor(self.expr))

    def _var(self, var):
        if var is None:
            if len(self.vars) != 1:
                raise ValueError(f"{self.name} has several variables; say which one")
            return self.vars[0]
        return var if isinstance(var, sp.Symbol) else self._lookup(str(var))

    def diff(self, var=None, n: int = 1) -> "Fn":
        """Derivative as a new Fn: ``f.diff()``, ``f.diff("x")``, ``f.diff("y", 2)``."""
        v = self._var(var)
        name = f"{self.name}_{v.name * n}"
        return self._new(sp.diff(self.expr, v, n), name=name)

    def gradient(self):
        return [self.diff(v) for v in self.vars]

    def integrate(self, var=None, bounds=None):
        """Antiderivative (a new Fn) or, with ``bounds=(a, b)``, a definite integral."""
        v = self._var(var)
        if bounds is not None:
            a, b = (to_value(x, self._ctx) for x in bounds)
            res = sp.integrate(self.expr, (v, a, b))
            rest = tuple(x for x in self.vars if x != v)
            return self._new(res, rest, name=self._anti_name()) if rest else res
        return self._new(sp.integrate(self.expr, v), name=self._anti_name())

    def _anti_name(self):
        return self.name.upper() if self.name.islower() else self.name + "_int"

    def solution(self, var=None, **params):
        """Solve ``f(...) = 0`` for ``var`` (default: the only/first variable)."""
        rel = Relation(self.expr, sp.Integer(0), self.vars, name=self.name, ctx=self._ctx)
        return rel.solution(var or self.vars[0], **params)

    roots = solution

    # ------------------------------------------------------------------ summary
    def describe(self, *ranges_by_position, n=None, **ranges):
        """Numbers worth knowing about the function over a range, as a Result.

        Ranges and fixed values work as in ``plot``: ``f.describe(x=[-2, 2], a=3)``.
        Unset ranges default to (−5, 5). With one free variable you get the minimum and
        maximum (and where), the zeros in the range, the derivative and the integral over
        the range; with two, the minimum and maximum over a grid. Returns a Result with
        equation, free, fixed, ranges and those numbers. Sampled, so a spike narrower than
        the grid can be missed.
        """
        ranges = _positional(self.vars, ranges_by_position, ranges, self.name)
        rng, fixed, pvals = _split(self.vars, self.params, ranges, self._ctx)
        if self.undefined_functions:
            raise ValueError(f"contains undefined function(s) {_joined_names(self.undefined_functions)}")
        expr = self.expr.subs({**fixed, **pvals})
        free = [v for v in self.vars if v not in fixed]
        span = {v: rng.get(v, (-5.0, 5.0)) for v in free}
        for v, (a, b) in span.items():
            if not (math.isfinite(a) and math.isfinite(b)) or a >= b:
                raise ValueError(f"the range for {v.name} must go from a smaller to a larger finite number")
        out = Result(equation=self.equation("text"), free=tuple(v.name for v in free),
                     fixed={k.name: v for k, v in {**fixed, **pvals}.items()},
                     ranges={v.name: span[v] for v in free})
        if len(free) == 1:
            (v,) = free
            a, b = span[v]
            xs = np.linspace(a, b, n or 2001)
            ys = _evaluate(expr, [v], [xs])
            out.poles = _sampled_poles(xs, ys)
            ok = np.isfinite(ys)
            out.min = out.argmin = out.max = out.argmax = None
            if ok.any() and not out.poles:
                i_min, i_max = np.nanargmin(np.where(ok, ys, np.nan)), np.nanargmax(np.where(ok, ys, np.nan))
                out.min, out.argmin = float(ys[i_min]), float(xs[i_min])
                out.max, out.argmax = float(ys[i_max]), float(xs[i_max])
            out.zeros = _sampled_zeros(expr, v, xs, ys)
            nan = np.isnan(ys)
            out.undefined = bool((nan[1:] & nan[:-1]).any())   # not real on part of the range (√x for x < 0)
            out.derivative = sp.diff(expr, v)
            out.integral = None if out.poles else _quad(expr, v, a, b)
        elif len(free) == 2:
            v1, v2 = free
            m = n or 201
            X, Y = np.meshgrid(np.linspace(*span[v1], m), np.linspace(*span[v2], m))
            Z = _evaluate(expr, [v1, v2], [X, Y])
            ok = np.isfinite(Z)
            if ok.any():
                Zm = np.where(ok, Z, np.nan)
                i_min, i_max = np.unravel_index(np.nanargmin(Zm), Z.shape), np.unravel_index(np.nanargmax(Zm), Z.shape)
                out.min, out.argmin = float(Z[i_min]), (float(X[i_min]), float(Y[i_min]))
                out.max, out.argmax = float(Z[i_max]), (float(X[i_max]), float(Y[i_max]))
        return out

    # ------------------------------------------------------------------ plotting
    def plot(self, *ranges_by_position, n=None, kind=None, show=True, ax=None, save=None, **ranges):
        """Plot with matplotlib.

        Variables in order, positionally: ``f.plot([-2, 2], [0, 3], 1)`` — a [start, end]
        list is a range, a number fixes the variable, None keeps the default (−5, 5).
        Or by name: ``f.plot(x=[-2, 2], z=1)``. Parameters by name: ``a=3``.
        1 free variable -> line, 2 -> surface (``kind="contour"`` / ``"heatmap"``),
        3 -> 3-D scatter coloured by value. Returns ``(fig, ax)``.
        """
        ranges = _positional(self.vars, ranges_by_position, ranges, self.name)
        return plot_fn(self, n=n, kind=kind, show=show, ax=ax, save=save, **ranges)


class Relation(MathObject):
    """A general equation ``lhs = rhs`` such as ``x^2 + y^2 = 1``."""

    def __init__(self, lhs, rhs, vars, *, name="eq", source=None, note=None, ctx=None):
        self.lhs, self.rhs = sp.sympify(lhs), sp.sympify(rhs)
        self.vars = tuple(vars)
        self.name = name
        self.source = source
        self.note = note
        self._ctx = ctx or Ctx(vars={v.name: v for v in self.vars})

    @property
    def params(self):
        free = (self.lhs - self.rhs).free_symbols
        return tuple(sorted((s for s in free if s not in self.vars), key=lambda s: s.name))

    def _relation(self, notation=None):
        return sp.Eq(self.lhs, self.rhs, evaluate=False)

    def to_line(self):
        return f"{self.name}: {self.equation('text')}"

    def _sym(self, name):
        for s in self.vars + self.params:
            if s.name == str(name):
                return s
        raise TypeError(f"unknown name {name!r}")

    def solution(self, var=None, **params):
        """Solve for ``var`` (default: y if present, else the first variable).

        Returns a list: numbers if nothing else is left, otherwise Fn objects
        (e.g. ``x^2 + y^2 = 1`` -> ``[y(x) = -√(1-x²), y(x) = √(1-x²)]``).
        """
        if var is None:
            names = _joined_names(self.vars).split(", ")
            var = "y" if "y" in names else (self.vars[0].name if self.vars else None)
        if var is None:
            raise ValueError("nothing to solve for")
        v = self._sym(var)
        subs = {self._sym(k): to_value(val, self._ctx) for k, val in params.items()}
        eq = sp.Eq(self.lhs.subs(subs), self.rhs.subs(subs))
        sols = sp.solve(eq, v)
        rest = tuple(x for x in self.vars if x != v)
        if not rest:
            return sols
        return FnList(Fn(v.name, rest, s, ctx=self._ctx) for s in sols)

    def plot(self, *ranges_by_position, n=None, show=True, ax=None, save=None, **ranges):
        """1 variable: plots lhs − rhs and marks the roots. 2 variables: the curve itself.
        Ranges positionally ``eq.plot([-3, 3], [-3, 3])`` or by name ``x=[-3, 3]``."""
        ranges = _positional(self.vars, ranges_by_position, ranges, self.name)
        return plot_relation(self, n=n, show=show, ax=ax, save=save, **ranges)


def _positional(vars, args, kw, owner):
    """Map positional plot arguments onto variables, in order.

    [start, end] → range, number/string → fixed value, None → default range.
    """
    if len(args) > len(vars):
        raise TypeError(f"{owner} has {len(vars)} variable(s) ({_joined_names(vars)}) but got {len(args)} "
                        "positional plot arguments")
    out = dict(kw)
    for v, a in zip(vars, args):
        if a is None:
            continue
        if v.name in out:
            raise TypeError(f"{v.name} given both positionally and as {v.name}=")
        if isinstance(a, (list, tuple, np.ndarray)) and len(a) != 2:
            raise TypeError(f"range for {v.name} must be [start, end], got {list(a)}")
        out[v.name] = tuple(a) if isinstance(a, (list, tuple, np.ndarray)) else a
    return out


def _joined_names(syms):
    return ", ".join(str(s) for s in syms)


_CONST = re.compile(r"C(\d+)$")


def renumber_constants(expr, start=1):
    """Rename C3, C7 ... to C{start}, C{start+1} ... in order of appearance."""
    cs = sorted((s for s in expr.free_symbols if _CONST.match(s.name)),
                key=lambda s: int(_CONST.match(s.name).group(1)))
    mapping = {c: sp.Symbol(f"C{start + i}") for i, c in enumerate(cs)}
    return expr.xreplace(mapping), len(cs)

###############################################################################
# plotting
###############################################################################
# Matplotlib rendering. Imported lazily so ``import lovebomb`` doesn't need a display.

INK = "#191919"
INK_2 = "#666666"
ACCENT = "#257de0"
GRID = "#e3e3e3"


def _plt():
    import matplotlib.pyplot as plt
    return plt


def _seq_cmap():
    from matplotlib.colors import LinearSegmentedColormap
    import matplotlib
    blues = matplotlib.colormaps["Blues"]
    return LinearSegmentedColormap.from_list("lovebomb_blues", blues(np.linspace(0.22, 1.0, 256)))


def _cmap_norm(values):
    """Sequential blue for one-signed data, diverging blue↔red centred on 0 otherwise."""
    from matplotlib.colors import TwoSlopeNorm, Normalize
    import matplotlib
    v = values[np.isfinite(values)]
    if v.size == 0:
        return _seq_cmap(), None
    lo, hi = float(v.min()), float(v.max())
    if lo < 0 < hi:
        return matplotlib.colormaps["RdBu_r"], TwoSlopeNorm(vmin=lo, vcenter=0.0, vmax=hi)
    if lo == hi:
        lo, hi = lo - 1, hi + 1
    return _seq_cmap(), Normalize(vmin=lo, vmax=hi)


def _title_for(rel, alt=None):
    """LaTeX via mathtext when it renders and fits; then the compact form; then plain text."""
    from matplotlib.mathtext import MathTextParser
    for r in (rel, alt):
        if r is None:
            continue
        tex = "$" + sp.latex(r) + "$"
        try:
            MathTextParser("path").parse(tex)
        except Exception:
            continue
        if len(tex) < 140:
            return tex
    return _plain_title(alt if alt is not None else rel)


def _short(v):
    """0.1, not 0.100000000000000."""
    v = sp.sympify(v)
    return f"{float(v):g}" if v.is_Float else sp.sstr(v)


def _plain_title(rel):
    s = f"{sp.sstr(rel.lhs)} = {sp.sstr(rel.rhs)}".replace("**", "^")
    return s if len(s) <= 90 else s[:87] + "…"


def _style(ax, three_d=False):
    ax.tick_params(colors=INK_2, labelsize=9)
    for lab in (ax.xaxis.label, ax.yaxis.label):
        lab.set_color(INK_2)
    if three_d:
        ax.zaxis.label.set_color(INK_2)
        for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
            axis.pane.set_facecolor("white")
            axis.pane.set_edgecolor(GRID)
            axis._axinfo["grid"].update(color=GRID, linewidth=0.6)
        return
    ax.grid(True, color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(INK_2)
        ax.spines[side].set_linewidth(0.8)


def _finish(fig, ax, title, subtitle, show, save):
    ax.set_title(title, color=INK, fontsize=11, pad=12)
    if subtitle:
        fig.text(0.01, 0.01, subtitle, color=INK_2, fontsize=8)
    fig.tight_layout()
    if save:
        fig.savefig(save, dpi=150, bbox_inches="tight")
    if show:
        _plt().show()
    return fig, ax


def _sampled_zeros(expr, v, xs, ys, limit=20):
    """Zeros of a 1-variable expression on a sampled grid: exact hits, plus sign changes
    refined with brentq. Sign changes across a pole (tan, 1/x) are skipped."""
    f = sp.lambdify([v], expr, "numpy")
    found = []
    with np.errstate(all="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for i in range(len(xs) - 1):
            y0, y1 = ys[i], ys[i + 1]
            if not (np.isfinite(y0) and np.isfinite(y1)):
                continue
            if y0 == 0:
                found.append(float(xs[i]))
            elif y0 * y1 < 0:
                try:
                    r = _optimize.brentq(lambda t: float(np.real(f(t))), xs[i], xs[i + 1])
                except Exception:
                    continue
                if abs(f(r)) <= 1e-6 * max(1.0, abs(y0), abs(y1)):
                    found.append(float(r))
            if len(found) >= limit:
                break
        if np.isfinite(ys[-1]) and ys[-1] == 0:
            found.append(float(xs[-1]))
    out = []
    for r in found:
        if not out or abs(r - out[-1]) > 1e-9 * max(1.0, abs(r)):
            out.append(r)
    return out


def _sampled_poles(xs, ys, limit=20):
    """Where a sampled 1-variable curve blows up: infinite samples, NaNs that aren't a single
    removable hole (sin x / x at 0), and big jumps across zero (tan x, 1/x between samples)."""
    finite = ys[np.isfinite(ys)]
    if finite.size < 5:
        return []
    q1, q99 = np.percentile(finite, [2, 98])
    span = (q99 - q1) or 1.0
    poles = []
    n = len(ys)
    for i in range(n):
        y = ys[i]
        if np.isinf(y):
            poles.append(float(xs[i]))
        elif np.isnan(y):
            prev_, next_ = (ys[i - 1] if i else np.nan), (ys[i + 1] if i + 1 < n else np.nan)
            hole = np.isfinite(prev_) and np.isfinite(next_) and abs(next_ - prev_) <= 0.5 * span
            big = max(abs(q1), abs(q99)) + 2 * span     # an edge of the domain (√x at 0) isn't a pole
            near = [abs(y_) for y_ in (prev_, next_) if np.isfinite(y_)]
            if not hole and near and max(near) > big:
                poles.append(float(xs[i]))
        elif i + 1 < n and np.isfinite(ys[i + 1]) and y * ys[i + 1] < 0 and abs(ys[i + 1] - y) > 3 * span:
            poles.append(float((xs[i] + xs[i + 1]) / 2))
        if len(poles) >= limit:
            break
    return poles


def _quad(expr, v, a, b):
    """∫ₐᵇ expr dv numerically, stepping off removable holes; None if it doesn't settle."""
    f = sp.lambdify([v], expr, "numpy")

    def g(t):
        y = f(t)
        if not np.isfinite(y):
            y = f(t + 1e-9 * max(1.0, abs(t)))
        y = complex(y)
        if abs(y.imag) > 1e-9 * max(1.0, abs(y.real)):
            raise ValueError("complex value")
        return y.real

    with np.errstate(all="ignore"), warnings.catch_warnings():
        warnings.simplefilter("error", _integrate.IntegrationWarning)
        try:
            val, _err = _integrate.quad(g, a, b, limit=200)
        except Exception:   # a pole, a complex value, an integral that won't converge
            return None
    return float(val) if math.isfinite(val) else None


def _real_array(arr):
    arr = np.asarray(arr)
    if np.iscomplexobj(arr):
        bad = np.abs(arr.imag) > 1e-9 * np.maximum(1, np.abs(arr.real))
        arr = np.where(bad, np.nan, arr.real)
    return arr.astype(float)


def _evaluate(expr, syms, grids):
    fn = sp.lambdify(syms, expr, "numpy")
    with np.errstate(all="ignore"):
        out = fn(*grids)
    return np.broadcast_to(_real_array(out), np.shape(grids[0])).copy()


def _tame(xs, ys):
    """Break lines at poles (tan, 1/x) and keep the y-range readable."""
    finite = ys[np.isfinite(ys)]
    if finite.size < 5:
        return ys, None
    q1, q99 = np.percentile(finite, [2, 98])
    span = (q99 - q1) or 1.0
    ys = ys.copy()
    jumps = np.abs(np.diff(ys)) > 3 * span
    ys[1:][jumps] = np.nan
    if finite.max() > q99 + 4 * span or finite.min() < q1 - 4 * span:
        return ys, (q1 - 0.3 * span, q99 + 0.3 * span)
    return ys, None


def _split(fn_vars, fn_params, kw, ctx):
    names = {v.name: v for v in fn_vars}
    pnames = {p.name: p for p in fn_params}
    ranges, fixed, pvals = {}, {}, {}
    for k, val in kw.items():
        if k in names:
            if isinstance(val, (tuple, list)) and len(val) == 2:
                ranges[names[k]] = tuple(float(to_value(x, ctx)) for x in val)
            else:
                fixed[names[k]] = to_value(val, ctx)
        elif k in pnames:
            pvals[pnames[k]] = to_value(val, ctx)
        else:
            raise TypeError(f"unknown argument {k!r} (variables: {', '.join(names) or 'none'}; "
                            f"parameters: {', '.join(pnames) or 'none'})")
    missing = [p for p in fn_params if p not in pvals]
    if missing:
        eg = ", ".join(f"{p.name}=1" for p in missing)
        raise ValueError(f"free parameter(s) {', '.join(p.name for p in missing)} need values: .plot({eg})")
    return ranges, fixed, pvals


# --------------------------------------------------------------------------- Fn

def plot_fn(fn, *, n, kind, show, ax, save, **kw):
    plt = _plt()
    ranges, fixed, pvals = _split(fn.vars, fn.params, kw, fn._ctx)
    if fn.undefined_functions:
        raise ValueError(f"contains undefined function(s) {', '.join(map(str, fn.undefined_functions))}; "
                         "replace them first, e.g. .subs(F=sympy.sin)")
    expr = fn.expr.subs({**fixed, **pvals})
    free = [v for v in fn.vars if v not in fixed]
    rng = lambda v: ranges.get(v, (-5.0, 5.0))
    fixed_txt = ", ".join(f"{k.name}={_short(v)}" for k, v in {**fixed, **pvals}.items())
    title = _title_for(fn._relation())

    if len(free) == 0:
        raise ValueError("every variable is fixed — nothing to plot")

    if len(free) == 1:
        (v,) = free
        a, b = rng(v)
        xs = np.linspace(a, b, n or 800)
        ys = _evaluate(expr, [v], [xs])
        ys, ylim = _tame(xs, ys)
        fig, ax = (ax.figure, ax) if ax is not None else plt.subplots(figsize=(7, 4.4))
        ax.plot(xs, ys, color=ACCENT, linewidth=2)
        if ylim:
            ax.set_ylim(*ylim)
        ax.set_xlabel(v.name)
        ax.set_ylabel(f"{fn.name}({', '.join(x.name for x in fn.vars)})")
        _style(ax)
        return _finish(fig, ax, title, fixed_txt, show, save)

    if len(free) == 2:
        v1, v2 = free
        (a1, b1), (a2, b2) = rng(v1), rng(v2)
        kind = kind or "surface"
        m = n or (70 if kind == "surface" else 200)
        X, Y = np.meshgrid(np.linspace(a1, b1, m), np.linspace(a2, b2, m))
        Z = _evaluate(expr, [v1, v2], [X, Y])
        cmap, norm = _cmap_norm(Z)
        if kind == "surface":
            if ax is None:
                fig = plt.figure(figsize=(7, 5.6))
                ax = fig.add_subplot(projection="3d")
            fig = ax.figure
            surf = ax.plot_surface(X, Y, np.ma.masked_invalid(Z), cmap=cmap, norm=norm,
                                   linewidth=0, antialiased=True, rstride=1, cstride=1)
            ax.set_zlabel(fn.name, labelpad=6)
            _style(ax, three_d=True)
            fig.colorbar(surf, ax=ax, shrink=0.6, pad=0.1)
        elif kind in ("contour", "heatmap"):
            fig, ax = (ax.figure, ax) if ax is not None else plt.subplots(figsize=(6.4, 5.2))
            if kind == "contour":
                cs = ax.contourf(X, Y, Z, levels=20, cmap=cmap, norm=norm)
                ax.contour(X, Y, Z, levels=20, colors="white", linewidths=0.4, alpha=0.6)
            else:
                cs = ax.pcolormesh(X, Y, Z, cmap=cmap, norm=norm, shading="auto")
            fig.colorbar(cs, ax=ax, label=fn.name)
            _style(ax)
        else:
            raise ValueError("kind must be 'surface', 'contour' or 'heatmap'")
        ax.set_xlabel(v1.name)
        ax.set_ylabel(v2.name)
        return _finish(fig, ax, title, fixed_txt, show, save)

    if len(free) == 3:
        m = n or 18
        axes = [np.linspace(*rng(v), m) for v in free]
        G = np.meshgrid(*axes, indexing="ij")
        W = _evaluate(expr, free, G)
        cmap, norm = _cmap_norm(W)
        if ax is None:
            fig = plt.figure(figsize=(7, 5.6))
            ax = fig.add_subplot(projection="3d")
        fig = ax.figure
        sc = ax.scatter(*(g.ravel() for g in G), c=W.ravel(), cmap=cmap, norm=norm, s=12,
                        alpha=0.75, linewidths=0)
        for setter, v in zip((ax.set_xlabel, ax.set_ylabel, ax.set_zlabel), free):
            setter(v.name)
        fig.colorbar(sc, ax=ax, shrink=0.6, pad=0.1, label=fn.name)
        _style(ax, three_d=True)
        note = "colour = value. Fix a variable for a surface, e.g. .plot(" + free[2].name + "=0)"
        return _finish(fig, ax, title, (fixed_txt + "   " if fixed_txt else "") + note, show, save)

    raise ValueError(f"{len(free)} free variables is too many to draw; fix some, e.g. "
                     f".plot({free[-1].name}=0)")


PALETTE = [ACCENT, "#eb6834", "#3a9e4f", "#8b5cf6", "#d63384", "#0fa3b1", "#b8860b", "#191919"]


def plot(*functions, labels=None, n=800, title=None, xlabel=None, ylabel=None, show=True, ax=None,
         save=None, **kw):
    """Several functions of one variable on one set of axes, each in its own colour, with a legend.

        lb.plot(f, g, x=[-2, 2])                        # functions you've parsed
        lb.plot("sin x", "cos x", "x - x^3/6", x=[0, 2*pi])   # or strings
        lb.plot(f, f.diff("x"), f.integrate("x"), labels=["f", "f'", "∫f"])
        lb.plot("A exp(-k t)", t=[0, 5], A=2, k=[0.5, 1, 2])  # a list of parameter values: one curve each

    Each argument is an Fn, a string ("x^2", "g(x) = f(x)^3"), a SymPy expression or a Python callable.
    The range is given by the variable's name (default −5…5); other keywords set parameters.
    Returns (fig, ax); pass ax= to draw onto an existing plot.
    """
    plt = _plt()
    if len(functions) == 1 and isinstance(functions[0], (list, tuple, FnList)):
        functions = tuple(functions[0])
    if not functions:
        raise InputError("give at least one function: lb.plot(f, g, x=[-2, 2])")
    curves = []                                       # (label, Fn or callable)
    for i, f in enumerate(functions):
        typed = f.strip() if isinstance(f, str) else None
        if isinstance(f, str):
            f = parse(f, env=dict(defined)) if "=" in f else Fn("y", (), ex(f))
        elif isinstance(f, sp.Basic):
            f = Fn("y", (), f)
        if isinstance(f, Fn) and not f.vars:          # a bare expression: its variable is its free symbol
            free = sorted(f.expr.free_symbols, key=lambda v: v.name)
            names = [v.name for v in free]
            var = next((v for v in free if v.name in kw and isinstance(kw[v.name], (list, tuple))
                        and len(kw[v.name]) == 2 and not isinstance(kw[v.name][0], (list, tuple))), None)
            var = var or next((v for v in free if v.name in ("x", "t", "r", "theta", "s", "z")), None)
            var = var or (free[0] if len(free) == 1 else None)
            if var is None and free:
                raise InputError(f"can't tell which of {', '.join(names)} is the variable in {f.expr}; "
                                 f"give its range, e.g. {names[0]}=[0, 1]")
            f = Fn("y", (var,) if var else (sp.Symbol("x"),), f.expr)
            f.source = typed or sp.sstr(f.expr).replace("**", "^")
        if not (isinstance(f, Fn) or callable(f)):
            raise InputError(f"can't plot {f!r}: give a function, a string like 'x^2', or a Python function")
        curves.append(f)

    # the shared horizontal variable and its range
    fns = [f for f in curves if isinstance(f, Fn)]
    var_names = [f.vars[0].name for f in fns if len(f.vars) >= 1]
    xname = next((k for k, v in kw.items() if k in var_names and isinstance(v, (list, tuple))), None)
    xname = xname or (var_names[0] if var_names else "x")
    rng = kw.pop(xname, (-5, 5))
    if not (isinstance(rng, (list, tuple)) and len(rng) == 2):
        raise InputError(f"{xname} should be a range like {xname}=[0, 10]")
    a, b = (float(to_value(v, Ctx())) for v in rng)
    xs = np.linspace(a, b, n)

    # a list of parameter values sweeps one curve per value
    sweep = {k: v for k, v in kw.items() if isinstance(v, (list, tuple))}
    if len(sweep) > 1:
        raise InputError(f"only one parameter can take a list of values at a time (got {', '.join(sweep)})")
    fixed = {k: v for k, v in kw.items() if k not in sweep}

    fig, ax = (ax.figure, ax) if ax is not None else plt.subplots(figsize=(7.4, 4.6))
    lines, lows, highs = [], [], []
    k = 0
    for i, f in enumerate(curves):
        values = [None]
        if sweep and isinstance(f, Fn) and next(iter(sweep)) in {p.name for p in f.params}:
            values = list(next(iter(sweep.values())))
        for val in values:
            if isinstance(f, Fn):
                if len(f.vars) != 1 and not (len(f.vars) > 1 and all(v.name in fixed for v in f.vars[1:])):
                    others = [v.name for v in f.vars if v.name != f.vars[0].name]
                    raise InputError(f"{f.name}({', '.join(v.name for v in f.vars)}) has more than one variable: "
                                     f"fix the others, e.g. lb.plot({f.name}, {others[0]}=1), or use {f.name}.plot()")
                who = f"'{f.source}'" if f.name == "y" and f.source else f.name
                params = {p.name: (val if val is not None and p.name in sweep else fixed.get(p.name))
                          for p in f.params}
                missing = [p for p, v in params.items() if v is None]
                if missing:
                    raise InputError(f"{who} has parameter{'s' if len(missing) > 1 else ''} "
                                     f"{', '.join(missing)} — give {'them' if len(missing) > 1 else 'it'} a value: "
                                     f"lb.plot(..., {', '.join(m + '=1' for m in missing)})")
                subs = {p: to_value(params[p.name], f._ctx) for p in f.params}
                subs.update({v: to_value(fixed[v.name], f._ctx) for v in f.vars[1:]})
                if f.undefined_functions:
                    raise InputError(f"{who} uses {', '.join(map(str, f.undefined_functions))}, which "
                                     "isn't defined, so it can't be drawn")
                ys = _evaluate(f.expr.subs(subs), [f.vars[0]], [xs])
                head = f"{f.name}({', '.join(v.name for v in f.vars)})"
                body = sp.sstr(f.expr).replace("**", "^")
                text = f.source if f.name == "y" and f.source else \
                    (f"{head} = {body}" if len(body) <= 32 else head)
                label = text if val is None else f"{text}, {next(iter(sweep))} = {_short(to_value(val, f._ctx))}"
            else:
                with np.errstate(all="ignore"):
                    try:
                        ys = np.asarray(f(xs), dtype=float)
                    except Exception:
                        ys = np.array([f(x) for x in xs], dtype=float)
                label = getattr(f, "__name__", f"curve {i + 1}")
            if labels is not None:
                label = labels[k] if k < len(labels) else label
            ys, ylim = _tame(xs, np.broadcast_to(ys, xs.shape).astype(float))
            if ylim:
                lows.append(ylim[0]); highs.append(ylim[1])
            ax.plot(xs, ys, color=PALETTE[k % len(PALETTE)], linewidth=2, label=label)
            k += 1
    if lows:
        ax.set_ylim(min(lows), max(highs))
    ax.axhline(0, color=GRID, linewidth=1, zorder=0)
    ax.set_xlabel(xlabel or xname)
    if ylabel:
        ax.set_ylabel(ylabel)
    ax.legend(frameon=False, fontsize=9)
    _style(ax)
    sub = ", ".join(f"{k_}={_short(to_value(v, Ctx()))}" for k_, v in fixed.items())
    return _finish(fig, ax, title or "", sub, show, save)


# --------------------------------------------------------------------------- Relation

def plot_relation(rel, *, n, show, ax, save, **kw):
    plt = _plt()
    ranges, fixed, pvals = _split(rel.vars, rel.params, kw, rel._ctx)
    expr = (rel.lhs - rel.rhs).subs({**fixed, **pvals})
    free = [v for v in rel.vars if v not in fixed]
    title = _title_for(rel._relation())
    fig, ax = (ax.figure, ax) if ax is not None else plt.subplots(figsize=(6.4, 5.2) if len(free) == 2 else (7, 4.4))
    if len(free) == 1:
        (v,) = free
        a, b = ranges.get(v, (-5.0, 5.0))
        xs = np.linspace(a, b, n or 800)
        ys, ylim = _tame(xs, _evaluate(expr, [v], [xs]))
        ax.axhline(0, color=INK_2, linewidth=0.8)
        ax.plot(xs, ys, color=ACCENT, linewidth=2)
        roots = []
        try:
            roots = [float(r) for r in sp.solve(expr, v) if r.is_real and a <= float(r) <= b]
        except Exception:
            pass
        if roots:
            ax.plot(roots, [0] * len(roots), "o", color=ACCENT, markersize=8,
                    markeredgecolor="white", markeredgewidth=2)
            for r in roots:
                ax.annotate(f"{r:.4g}", (r, 0), textcoords="offset points", xytext=(0, 10),
                            ha="center", color=INK, fontsize=9)
        if ylim:
            ax.set_ylim(*ylim)
        ax.set_xlabel(v.name)
        ax.set_ylabel("lhs − rhs")
    elif len(free) == 2:
        v1, v2 = free
        m = n or 400
        X, Y = np.meshgrid(np.linspace(*ranges.get(v1, (-5.0, 5.0)), m),
                           np.linspace(*ranges.get(v2, (-5.0, 5.0)), m))
        Z = _evaluate(expr, [v1, v2], [X, Y])
        ax.contour(X, Y, Z, levels=[0], colors=[ACCENT], linewidths=2)
        ax.set_aspect("equal", adjustable="box")
        ax.set_xlabel(v1.name)
        ax.set_ylabel(v2.name)
    else:
        raise ValueError("relations can be drawn with 1 or 2 free variables; fix the others")
    _style(ax)
    return _finish(fig, ax, title, None, show, save)


# --------------------------------------------------------------------------- ODE / PDE

def plot_curve(xs, ys, *, xlabel, ylabel, title_rel, subtitle, show, ax, save, title_alt=None):
    plt = _plt()
    fig, ax = (ax.figure, ax) if ax is not None else plt.subplots(figsize=(7, 4.4))
    ys, ylim = _tame(np.asarray(xs), _real_array(ys))
    ax.plot(xs, ys, color=ACCENT, linewidth=2)
    if ylim:
        ax.set_ylim(*ylim)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    _style(ax)
    return _finish(fig, ax, _title_for(title_rel, title_alt), subtitle, show, save)


def plot_field(x, t, U, *, xlabel, tlabel, zlabel, title_rel, kind, show, ax, save, title_alt=None):
    plt = _plt()
    import matplotlib
    title = _title_for(title_rel, title_alt)
    cmap, norm = _cmap_norm(U)
    if kind == "surface":
        if ax is None:
            fig = plt.figure(figsize=(7, 5.6))
            ax = fig.add_subplot(projection="3d")
        fig = ax.figure
        X, T = np.meshgrid(x, t)
        surf = ax.plot_surface(X, T, U, cmap=cmap, norm=norm, linewidth=0, antialiased=True,
                               rstride=1, cstride=1)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(tlabel)
        ax.set_zlabel(zlabel)
        fig.colorbar(surf, ax=ax, shrink=0.6, pad=0.1)
        _style(ax, three_d=True)
    elif kind == "heatmap":
        fig, ax = (ax.figure, ax) if ax is not None else plt.subplots(figsize=(6.4, 5.2))
        mesh = ax.pcolormesh(x, t, U, cmap=cmap, norm=norm, shading="auto")
        fig.colorbar(mesh, ax=ax, label=zlabel)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(tlabel)
        _style(ax)
    elif kind == "lines":
        fig, ax = (ax.figure, ax) if ax is not None else plt.subplots(figsize=(7, 4.4))
        k = 6
        idx = np.linspace(0, len(t) - 1, k).round().astype(int)
        ramp = matplotlib.colormaps["Blues"](np.linspace(0.35, 1.0, k))
        for c, i in zip(ramp, idx):
            ax.plot(x, U[i], color=c, linewidth=2, label=f"{tlabel} = {t[i]:.3g}")
        ax.legend(frameon=False, fontsize=9, labelcolor=INK_2)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(zlabel)
        _style(ax)
    else:
        raise ValueError("kind must be 'surface', 'heatmap' or 'lines'")
    return _finish(fig, ax, title, "numerical solution (method of lines)", show, save)

###############################################################################
# numerics
###############################################################################
# Numerical fallbacks: SciPy ODE integration and a method-of-lines PDE solver.

def _solve_highest(expr, target, what):
    sols = sp.solve(expr, target)
    if not sols:
        raise ValueError(f"can't isolate {target} — {what} isn't in a form I can integrate")
    if len(sols) > 1:
        warnings.warn(f"{len(sols)} branches for the highest derivative; using {sols[0]}", stacklevel=3)
    return sols[0]


def _check_free(F, allowed, owner):
    extra = F.free_symbols - set(allowed)
    if extra:
        names = ", ".join(sorted(s.name for s in extra))
        raise ValueError(f"{owner} has free parameter(s) {names}; pass values, e.g. {sorted(s.name for s in extra)[0]}=1")
    if F.atoms(sp.Derivative) or F.atoms(sp.core.function.AppliedUndef):
        raise ValueError("left-over derivatives/functions after isolating the highest derivative")


# --------------------------------------------------------------------------- ODE

def ode_numeric(ode, conds, span, psubs, n, method):
    x, f, order = ode.var, ode.func, ode.order
    expr = (ode.lhs - ode.rhs).subs(psubs)
    F = _solve_highest(expr, sp.Derivative(f, (x, order)), ode.name)
    Ys = sp.symbols(f"_y0:{order}")
    for k in range(order - 1, 0, -1):
        F = F.subs(sp.Derivative(f, (x, k)), Ys[k])
    F = F.subs(f, Ys[0])
    _check_free(F, (x, *Ys), ode.name)
    fn = sp.lambdify((x, *Ys), F, "numpy")

    by_order = {}
    for k, point, value in conds:
        by_order[k] = (float(point.subs(psubs)), float(value.subs(psubs)))
    missing = [k for k in range(order) if k not in by_order]
    if missing:
        need = ", ".join(f"{ode.func_name}{chr(39) * k}(x0)" for k in missing)
        raise ValueError(f"order-{order} ODE needs {order} initial condition(s); missing {need}")
    points = {p for p, _ in by_order.values()}
    if len(points) != 1:
        raise ValueError("numerical integration needs all initial conditions at the same point "
                         "(boundary-value problems: use .solution(ics=...) instead)")
    x0 = points.pop()
    y0 = [by_order[k][1] for k in range(order)]
    a, b = span if span else (x0, x0 + 10)

    def rhs(t, Y):
        return [*Y[1:], fn(t, *Y)]

    xs_all, ys_all = [], []
    for end in (a, b):
        if end == x0:
            continue
        grid = np.linspace(x0, end, max(2, int(n * abs(end - x0) / (b - a))))
        with np.errstate(all="ignore"):
            sol = solve_ivp(rhs, (x0, end), y0, t_eval=grid, method=method, rtol=1e-8, atol=1e-10)
        if sol.status != 0:
            warnings.warn(f"integration stopped early at {ode.var}={sol.t[-1]:.4g}: {sol.message}",
                          stacklevel=3)
        xs_all.append(sol.t)
        ys_all.append(sol.y[0])
    xs, ys = np.concatenate(xs_all), np.concatenate(ys_all)
    order_idx = np.argsort(xs)
    xs, ys = xs[order_idx], ys[order_idx]
    keep = np.concatenate([[True], np.diff(xs) > 0])
    return xs[keep], ys[keep]


# --------------------------------------------------------------------------- PDE

def _as_callable(obj, var, ctx, psubs, what):
    """number | string expression | callable  ->  vectorised numpy function of var."""
    if callable(obj) and not isinstance(obj, sp.Basic):
        return lambda a: np.broadcast_to(np.asarray(obj(a), dtype=float), np.shape(a)).copy()
    expr = to_value(obj, ctx) if isinstance(obj, str) else sp.sympify(obj)
    expr = expr.subs(psubs)
    extra = expr.free_symbols - {var}
    if extra:
        raise ValueError(f"{what} {expr} has unknown symbol(s) "
                         f"{', '.join(sorted(s.name for s in extra))}")
    fn = sp.lambdify(var, expr, "numpy")
    return lambda a: np.broadcast_to(np.asarray(fn(a), dtype=float), np.shape(a)).copy()


def pde_numeric(pde, ic, ic_t, bc, time, ranges, nx, nt, psubs, method):
    names = [v.name for v in pde.vars]
    if len(pde.vars) != 2 or time not in names:
        raise NotImplementedError(
            f"numerical solving covers u(x, {time}) evolution equations; {pde.name} has "
            f"variables ({', '.join(names)}). Name the time variable with time='...'")
    tv = next(v for v in pde.vars if v.name == time)
    xv = next(v for v in pde.vars if v.name != time)
    u = pde.func
    expr = (pde.lhs - pde.rhs).subs(psubs)

    t_orders, x_orders = [], []
    for d in expr.atoms(sp.Derivative):
        counts = dict(d.variable_count)
        if counts.get(tv, 0) and counts.get(xv, 0):
            raise NotImplementedError("mixed space-time derivatives aren't supported numerically")
        t_orders.append(counts.get(tv, 0))
        x_orders.append(counts.get(xv, 0))
    mt = max(t_orders, default=0)
    if mt not in (1, 2):
        raise NotImplementedError(f"need first or second order in {time}; got order {mt}")
    p = max(x_orders, default=0)
    if p > 4:
        raise NotImplementedError("spatial derivatives above 4th order aren't supported")

    F = _solve_highest(expr, sp.Derivative(u, (tv, mt)), pde.name)
    Us = sp.symbols(f"_u0:{p + 1}")
    V = sp.Symbol("_v")
    for k in range(p, 0, -1):
        F = F.subs(sp.Derivative(u, (xv, k)), Us[k])
    if mt == 2:
        F = F.subs(sp.Derivative(u, tv), V)
    F = F.subs(u, Us[0])
    _check_free(F, (xv, tv, *Us, V), pde.name)
    Fn = sp.lambdify((xv, tv, *Us, V), F, "numpy")

    xa, xb = ranges.get(xv.name, (0.0, 1.0))
    ta, tb = ranges.get(tv.name, (0.0, 1.0))
    periodic = bc == "periodic"
    neumann = bc == "neumann"
    X = np.linspace(xa, xb, nx, endpoint=not periodic)
    h = X[1] - X[0]
    T = np.linspace(ta, tb, nt)

    ctx_x = Ctx(vars={xv.name: xv}, assume=pde._ctx.assume)
    u0 = _as_callable(ic, xv, ctx_x, psubs, "initial condition")(X)
    v0 = _as_callable(ic_t if ic_t is not None else 0, xv, ctx_x, psubs, "ic_t")(X)

    if periodic:
        inner = slice(None)
        full = lambda ui, t: ui
    elif neumann:
        inner = slice(1, -1)
        full = lambda ui, t: np.concatenate([ui[:1], ui, ui[-1:]])
    else:
        if bc is None:
            left, right = (lambda t, c=u0[0]: c), (lambda t, c=u0[-1]: c)
        else:
            if isinstance(bc, str) or len(bc) != 2:
                raise ValueError("bc must be None, 'periodic', 'neumann' or (left, right)")
            ctx_t = Ctx(vars={tv.name: tv}, assume=pde._ctx.assume)
            fl, fr = (_as_callable(b, tv, ctx_t, psubs, "boundary condition") for b in bc)
            left, right = (lambda t: float(fl(np.float64(t)))), (lambda t: float(fr(np.float64(t))))
        inner = slice(1, -1)
        full = lambda ui, t: np.concatenate([[left(t)], ui, [right(t)]])

    if periodic:
        D1 = lambda a: (np.roll(a, -1) - np.roll(a, 1)) / (2 * h)
        D2 = lambda a: (np.roll(a, -1) - 2 * a + np.roll(a, 1)) / h**2
    else:
        D1 = lambda a: np.gradient(a, h, edge_order=2)

        def D2(a):
            r = np.empty_like(a)
            r[1:-1] = (a[2:] - 2 * a[1:-1] + a[:-2]) / h**2
            r[0], r[-1] = r[1], r[-2]
            return r

    def spatial(Uf):
        out = [Uf]
        if p >= 1:
            out.append(D1(Uf))
        if p >= 2:
            out.append(D2(Uf))
        if p >= 3:
            out.append(D1(out[2]))
        if p >= 4:
            out.append(D2(out[2]))
        return out

    m = len(X[inner])

    def rhs(t, y):
        ui = y[:m]
        Uf = full(ui, t)
        if mt == 2:
            vf = np.zeros_like(Uf)
            vf[inner] = y[m:]
        else:
            vf = np.zeros_like(Uf)
        val = np.broadcast_to(np.asarray(Fn(X, t, *spatial(Uf), vf), dtype=float), Uf.shape)
        return val[inner] if mt == 1 else np.concatenate([y[m:], val[inner]])

    y0 = u0[inner] if mt == 1 else np.concatenate([u0[inner], v0[inner]])
    with np.errstate(all="ignore"):
        sol = solve_ivp(rhs, (ta, tb), y0, t_eval=T, method=method, rtol=1e-6, atol=1e-8)
    if sol.status != 0:
        warnings.warn(f"integration stopped early at {time}={sol.t[-1]:.4g}: {sol.message}", stacklevel=3)
    U = np.array([full(sol.y[:m, i], ti) for i, ti in enumerate(sol.t)])
    return X, sol.t, U

###############################################################################
# diffeq
###############################################################################
# Ordinary and partial differential equations.

@contextlib.contextmanager
def _time_limit(seconds):
    """Best-effort timeout for SymPy calls (POSIX main thread only)."""
    usable = (seconds and hasattr(signal, "SIGALRM")
              and threading.current_thread() is threading.main_thread())
    if not usable:
        yield
        return

    def handler(signum, frame):
        raise TimeoutError("symbolic solve took too long")

    old = signal.signal(signal.SIGALRM, handler)
    signal.setitimer(signal.ITIMER_REAL, seconds)
    try:
        yield
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, old)


class _DiffEq(MathObject):
    def __init__(self, lhs, rhs, func, vars, *, name, source=None, ctx=None):
        self.lhs, self.rhs = lhs, rhs
        self.func = func                       # y(x) / u(x, t)
        self.vars = tuple(vars)
        self.name = name
        self.source = source
        self._ctx = ctx or Ctx.make([v.name for v in self.vars], func.func.__name__)
        self._solved = {}   # memoised symbolic solutions, keyed by the call's arguments

    def _memo(self, key, compute):
        key = repr(key)
        if key not in self._solved:
            self._solved[key] = compute()
        return self._solved[key]

    def to_line(self):
        sig = f"{self.func_name}({', '.join(v.name for v in self.vars)})"
        return f"{self.name}: {sig}: {self.equation('text')}"

    @property
    def eq(self):
        return sp.Eq(self.lhs, self.rhs, evaluate=False)

    @property
    def func_name(self):
        return self.func.func.__name__

    @property
    def params(self):
        free = (self.lhs - self.rhs).free_symbols
        return tuple(sorted((s for s in free if s not in self.vars), key=lambda s: s.name))

    @property
    def order(self):
        return max((sum(n for _, n in d.variable_count)
                    for d in (self.lhs - self.rhs).atoms(sp.Derivative)), default=0)

    def _relation(self, notation=None):
        rel = self.eq
        if notation in (None, "leibniz"):
            return rel
        reps = {}
        for d in (self.lhs - self.rhs).atoms(sp.Derivative):
            if notation == "prime" and len(self.vars) == 1:
                n = sum(c for _, c in d.variable_count)
                reps[d] = sp.Symbol(self.func_name + "'" * n)
            elif notation in ("subscript", "prime"):
                suffix = "".join(v.name * c for v, c in d.variable_count)
                reps[d] = sp.Symbol(f"{self.func_name}_{suffix}")
            else:
                raise ValueError("notation must be 'leibniz', 'prime' or 'subscript'")
        reps[self.func] = sp.Symbol(self.func_name)
        return sp.Eq(rel.lhs.xreplace(reps), rel.rhs.xreplace(reps), evaluate=False)

    def _param_subs(self, params):
        out = {}
        names = {p.name: p for p in self.params}
        for k, v in params.items():
            if k not in names:
                raise TypeError(f"{self.name} has no parameter {k!r} "
                                f"(parameters: {_joined_names(self.params) or 'none'})")
            out[names[k]] = to_value(v, self._ctx)
        return out

    def _split_plot_kwargs(self, kw):
        ranges, params = {}, {}
        var_names = {v.name for v in self.vars}
        for k, v in kw.items():
            if k in var_names:
                ranges[k] = tuple(float(to_value(x, self._ctx)) for x in v)
            else:
                params[k] = v
        return ranges, params

    def _wrap(self, sol, note=None):
        if isinstance(sol, (list, tuple)):
            return FnList(self._wrap(s, note) for s in sol)
        if isinstance(sol, sp.Eq) and sol.lhs == self.func:
            return Fn(self.func_name, self.vars, sol.rhs, note=note, ctx=self._ctx)
        return Relation(sol.lhs, sol.rhs, self.vars, name=self.func_name,
                        note=note or "implicit solution", ctx=self._ctx)


class ODE(_DiffEq):
    """An ordinary differential equation in one unknown, e.g. ``y'' + 3y' + 2y = sin(x)``.

    >>> ode.solution()                          # general solution, constants C1, C2
    >>> ode.solution(ics="y(0)=1, y'(0)=0")     # particular solution
    >>> ode.plot(ics="y(0)=1, y'(0)=0", x=(0, 10))
    """

    _text_notation = "prime"

    @property
    def var(self):
        return self.vars[0]

    def classify(self):
        """SymPy's solution methods that apply, best first."""
        return sp.classify_ode(self.eq, self.func)

    def _ics(self, ics, psubs):
        conds = parse_conditions(ics, self._ctx)
        out = {}
        for order, point, value in conds:
            point, value = point.subs(psubs), value.subs(psubs)
            key = (self.func.subs(self.var, point) if order == 0
                   else sp.Derivative(self.func, (self.var, order)).subs(self.var, point))
            out[key] = value
        return out, conds

    def solution(self, ics=None, *, hint="default", simplify=True, timeout=None, **params):
        """Solve symbolically with ``sympy.dsolve`` (memoised: repeat calls are instant).

        Returns an Fn (``y(x) = ...``), a list of Fn when there are several branches,
        or a Relation for implicit solutions. Arbitrary constants show up as
        parameters C1, C2 ... so ``ode.solution().plot(C1=1, C2=0)`` works.
        """
        key = ("ode", ics if not isinstance(ics, dict) else sorted(ics.items(), key=str), hint, simplify,
               sorted((k, str(v)) for k, v in params.items()))
        return self._memo(key, lambda: self._solve(ics, hint, simplify, timeout, params))

    def _solve(self, ics, hint, simplify, timeout, params):
        psubs = self._param_subs(params)
        eq = sp.Eq(self.lhs.subs(psubs), self.rhs.subs(psubs))
        ics_sym, _ = self._ics(ics, psubs)
        if hint == "legendre":
            return self._wrap(self._legendre(eq, ics_sym))
        try:
            with _time_limit(timeout):
                sol = sp.dsolve(eq, self.func, ics=ics_sym or None, hint=hint, simplify=simplify)
        except NotImplementedError:
            sol = self._legendre(eq, ics_sym)   # (ax+b)ⁿ y⁽ⁿ⁾ form SymPy doesn't know
        return self._wrap(sol)

    # ---------------------------------------------------------------- textbook extras
    _FRIENDLY = {
        "separable": "variables separable", "1st_exact": "exact", "1st_linear": "linear (1st order)",
        "Bernoulli": "Bernoulli", "1st_homogeneous_coeff_best": "homogeneous",
        "almost_linear": "reducible to linear", "Riccati_special_minus2": "Riccati",
        "nth_linear_constant_coeff_homogeneous": "linear, constant coefficients (homogeneous)",
        "nth_linear_constant_coeff_undetermined_coefficients": "linear, constant coefficients",
        "nth_linear_constant_coeff_variation_of_parameters": "solvable by variation of parameters",
        "nth_linear_euler_eq_homogeneous": "Cauchy–Euler (homogeneous)",
        "nth_linear_euler_eq_nonhomogeneous_undetermined_coefficients": "Cauchy–Euler",
        "nth_linear_euler_eq_nonhomogeneous_variation_of_parameters": "Cauchy–Euler",
        "Liouville": "Liouville", "2nd_power_series_ordinary": "power series",
    }

    @property
    def types(self):
        """Textbook names for this equation's type(s)."""
        names = [self._FRIENDLY[h] for h in self.classify() if h in self._FRIENDLY]
        ab = self._legendre_ab()
        if ab is not None:
            a, b = ab
            names.append("Legendre linear" if (a, b) != (1, 0) else "Cauchy–Euler")
        return list(dict.fromkeys(names))

    def _split_forcing(self):
        expr = sp.expand(self.lhs - self.rhs)
        has_y = [t for t in sp.Add.make_args(expr) if t.has(self.func)]
        forcing = -sp.Add(*[t for t in sp.Add.make_args(expr) if not t.has(self.func)])
        return sp.Add(*has_y), forcing

    def complementary_function(self, **params):
        """C.F.: general solution of the homogeneous equation (forcing set to 0)."""
        homog, _ = self._split_forcing()
        psubs = self._param_subs(params)
        try:
            sol = sp.dsolve(sp.Eq(homog.subs(psubs), 0), self.func)
        except NotImplementedError:
            sol = self._legendre(sp.Eq(homog.subs(psubs), 0), None)
        return self._wrap(sol)

    def particular_integral(self, **params):
        """P.I.: the general solution with every arbitrary constant set to 0."""
        sol = self.solution(**params)
        sol = sol[0] if isinstance(sol, list) else sol
        consts = {c: 0 for c in sol.params if re.fullmatch(r"C\d+", c.name)}
        return Fn(self.func_name, self.vars, sp.simplify(sol.expr.subs(consts)), ctx=self._ctx)

    def _legendre_ab(self):
        try:
            return self._legendre_ab_inner()
        except Exception:
            return None

    def _legendre_ab_inner(self):
        homog, _ = self._split_forcing()
        x = self.var
        n = self.order
        if n < 1:
            return None
        top = sp.factor(homog.coeff(sp.Derivative(self.func, (x, n))))
        lin = [b for b, e in sp.factor_list(top)[1] if sp.degree(b, x) == 1 and e == n]
        if not lin:
            return None
        P = sp.Poly(lin[0], x)
        a, b = P.all_coeffs()
        for k in range(n + 1):
            d = self.func if k == 0 else sp.Derivative(self.func, (x, k))
            c = homog.coeff(d) if k else homog.subs({sp.Derivative(self.func, (x, j)): 0 for j in range(1, n + 1)}).coeff(self.func)
            if sp.simplify(c / (a * x + b) ** k).has(x):
                return None
        return a, b

    def _legendre(self, eq, ics_sym):
        """Legendre linear / Cauchy–Euler: put ax + b = e^z, solve, substitute back."""
        ab = self._legendre_ab()
        if ab is None:
            raise NotImplementedError("SymPy can't solve this ODE and it isn't of Legendre/Euler form")
        a, b = ab
        x, n = self.var, self.order
        homog, forcing = self._split_forcing()
        z = sp.Symbol("z_")
        Y = sp.Function("Y")(z)
        new = 0
        for k in range(n + 1):
            d = self.func if k == 0 else sp.Derivative(self.func, (x, k))
            c = homog.coeff(d) if k else homog.subs({sp.Derivative(self.func, (x, j)): 0 for j in range(1, n + 1)}).coeff(self.func)
            ck = sp.simplify(c / (a * x + b) ** k)
            # (ax+b)^k D^k = a^k θ(θ−1)…(θ−k+1),  θ = d/dz
            theta = sp.Poly(sp.ff(sp.Symbol("th"), k), sp.Symbol("th"))
            term = sum(cf * (Y.diff(z, m) if m else Y) for (m,), cf in theta.terms())
            new += ck * a**k * term
        rhs = forcing.subs(x, (sp.exp(z) - b) / a)
        solz = sp.dsolve(sp.Eq(sp.expand(new), sp.simplify(rhs)), Y)
        sol = sp.Eq(self.func, sp.simplify(solz.rhs.subs(z, sp.log(a * x + b))))
        if ics_sym:
            consts = sorted(sol.rhs.free_symbols - set(self.vars) - set(self.params), key=lambda c: c.name)
            eqs = []
            for key, val in ics_sym.items():
                if isinstance(key, sp.Subs):
                    d = key.expr.subs(self.func, sol.rhs).doit()
                    eqs.append(sp.Eq(d.subs(x, key.point[0]), val))
                else:
                    eqs.append(sp.Eq(sol.rhs.subs(x, key.args[0]), val))
            cs = sp.solve(eqs, consts, dict=True)
            if cs:
                sol = sp.Eq(self.func, sp.simplify(sol.rhs.subs(cs[0])))
        return sol

    def solve_numeric(self, ics, *, n=600, method="LSODA", **kw):
        """Integrate numerically (SciPy). Returns ``(xs, ys)``.

        ``ics`` must give y, y', ... up to order−1 at one point.
        Range: ``x=(a, b)`` (default: 10 units from the initial point).
        """
        ranges, params = self._split_plot_kwargs(kw)
        psubs = self._param_subs(params)
        _, conds = self._ics(ics, psubs)
        return ode_numeric(self, conds, ranges.get(self.var.name), psubs, n, method)

    def plot(self, *args, ics=None, method="auto", n=600, show=True, ax=None, save=None, **kw):
        """Plot the solution through ``ics``.

        ``ode.plot("y(0)=1, y'(0)=0", [0, 20])`` or ``ode.plot(ics=..., x=[0, 20])``.
        method: ``"auto"`` (closed form if SymPy finds one quickly, else numerical),
        ``"symbolic"`` or ``"numeric"``. Parameters as keywords.
        """
        if args and isinstance(args[0], (str, dict)):
            if ics is not None:
                raise TypeError("initial conditions given twice")
            ics, args = args[0], args[1:]
        kw = _positional(self.vars, args, kw, self.name)
        if ics is None:
            raise ValueError("a specific solution needs initial conditions, e.g. "
                             f"{self.name}.plot(ics=\"{self.func_name}(0)=1\") — or plot a member "
                             f"of the family: {self.name}.solution().plot(C1=1, ...)")
        ranges, params = self._split_plot_kwargs(kw)
        psubs = self._param_subs(params)
        xs = ys = None
        label = "numerical solution"
        if method in ("auto", "symbolic"):
            try:
                with _time_limit(8 if method == "auto" else None):
                    sol = self.solution(ics=ics, **params)
                if isinstance(sol, list):
                    sol = sol[0]
                if not isinstance(sol, Fn) or sol.params or sol.undefined_functions \
                        or sol.expr.has(sp.Integral):
                    raise ValueError("no explicit closed form")
                _, conds = self._ics(ics, psubs)
                x0 = float(conds[0][1]) if conds else 0.0
                a, b = ranges.get(self.var.name, (x0, x0 + 10))
                xs = np.linspace(a, b, n)
                ys = np.asarray(sol(xs), dtype=float) * np.ones_like(xs)
                label = "closed-form solution"
            except Exception:
                if method == "symbolic":
                    raise
        if xs is None:
            xs, ys = self.solve_numeric(ics, n=n, **kw)
        return plot_curve(xs, ys, xlabel=self.var.name,
                          ylabel=f"{self.func_name}({self.var.name})",
                          title_rel=self.eq, title_alt=self._relation("prime"), subtitle=label, show=show, ax=ax, save=save)


class PDE(_DiffEq):
    """A partial differential equation, e.g. ``u_t = k u_xx``.

    >>> pde.solution()          # pdsolve, else separation of variables
    >>> pde.type                # 'parabolic' / 'hyperbolic' / 'elliptic'
    >>> pde.plot(ic="sin(pi x)", x=(0, 1), t=(0, 0.5), k=0.1)   # numerical (method of lines)
    """

    _text_notation = "subscript"

    @property
    def type(self):
        """Classification of a 2-variable second-order PDE via B² − 4AC."""
        if len(self.vars) != 2 or self.order != 2:
            return f"order {self.order}, {len(self.vars)} variables (classification needs 2 vars, order 2)"
        a, b = self.vars
        expr = sp.expand(self.lhs - self.rhs)
        u = self.func
        A = expr.coeff(sp.Derivative(u, (a, 2)))
        B = expr.coeff(sp.Derivative(u, a, b)) + expr.coeff(sp.Derivative(u, b, a))
        C = expr.coeff(sp.Derivative(u, (b, 2)))
        disc = sp.simplify(B**2 - 4 * A * C)
        if disc.is_zero:
            return "parabolic"
        if disc.is_positive:
            return "hyperbolic"
        if disc.is_negative:
            return "elliptic"
        return f"depends on the sign of {disc}"

    def classify(self):
        return self.type

    def solution(self, *, method="auto", **params):
        """Solve symbolically.

        method: ``"pdsolve"`` (SymPy's general solver: first-order linear PDEs),
        ``"separation"`` (product/sum separation of variables, giving the
        family of separable solutions with separation constant λ), or ``"auto"``.
        """
        key = ("pde", method, sorted((k, str(v)) for k, v in params.items()))
        return self._memo(key, lambda: self._solve_pde(method, params))

    def _solve_pde(self, method, params):
        psubs = self._param_subs(params)
        eq = sp.Eq(self.lhs.subs(psubs), self.rhs.subs(psubs))
        err = None
        if method in ("auto", "pdsolve"):
            try:
                sol = sp.pdsolve(eq, self.func)
                note = None
                if sol.atoms(sp.core.function.AppliedUndef) - {self.func}:
                    note = "general solution; F is an arbitrary function"
                return self._wrap(sol, note)
            except Exception as exc:  # NotImplementedError, ValueError, ...
                err = exc
                if method == "pdsolve":
                    raise
        if method in ("auto", "separation"):
            return self._separate(eq)
        raise ValueError(f"unknown method {method!r}") from err

    def _separate(self, eq):
        if len(self.vars) != 2:
            raise NotImplementedError("separation of variables is implemented for 2 variables")
        a, b = self.vars
        names = {self.func_name}
        def cap(v):
            n = v.name[0].upper() + v.name[1:]
            return n if n not in names else n + "_"
        A, B = sp.Function(cap(a))(a), sp.Function(cap(b))(b)
        lam = sp.Symbol("lamda", positive=True)
        mode, parts = "product", None
        try:
            parts = sp.pde_separate_mul(eq, self.func, [A, B])
        except Exception:
            parts = None
        if parts is None:
            mode = "sum"
            try:
                parts = sp.pde_separate_add(eq, self.func, [A, B])
            except Exception:
                parts = None
        if parts is None:
            raise NotImplementedError(f"{self.name} isn't separable as {A}·{B} or {A}+{B}; "
                                      "try .plot(ic=...) for a numerical solution")
        const = -lam**2 if mode == "product" else lam
        factors = []
        for part, F in zip(parts, (A, B)):
            ode = sp.numer(sp.together(part - const))
            s = sp.dsolve(ode, F)
            s = s[0] if isinstance(s, list) else s
            factors.append(s.rhs)
        if mode == "product":
            # A first-order factor's lone constant is absorbed by the other factor.
            for i, f in enumerate(factors):
                cs = [c for c in f.free_symbols if c.name.startswith("C")]
                if len(cs) == 1 and not sp.simplify(f / cs[0]).has(cs[0]) and \
                        any(c.name.startswith("C") for c in factors[1 - i].free_symbols):
                    factors[i] = f.subs(cs[0], 1)
        # both dsolve calls numbered from C1: shift the second factor's, then renumber
        shifted = []
        for i, f in enumerate(factors):
            reps = {c: sp.Symbol(f"C{(i + 1) * 100 + int(c.name[1:])}")
                    for c in f.free_symbols if re.fullmatch(r"C\d+", c.name)}
            shifted.append(f.xreplace(reps))
        expr = shifted[0] * shifted[1] if mode == "product" else shifted[0] + shifted[1]
        expr, _ = renumber_constants(expr)
        note = (f"separable solutions ({mode} form); λ is the separation constant. "
                "Superpose over λ and fit boundary conditions for a specific solution")
        return Fn(self.func_name, self.vars, expr, note=note, ctx=self._ctx)

    def solve_numeric(self, ic, *, ic_t=None, bc=None, time="t", nx=101, nt=121,
                      method="LSODA", **kw):
        """Method of lines for ``u_t = F(...)`` or ``u_tt = F(...)`` in one space variable.

        ic:   u(x, t0) — string ("sin(pi x)"), number or callable
        ic_t: u_t(x, t0) for second order in time (default 0)
        bc:   None (hold the ends at their initial values), (left, right) values
              or expressions in t, "periodic", or "neumann" (zero gradient)
        Ranges: ``x=(a, b)``, ``t=(t0, t1)``. Returns ``(x, t, U)`` with U[i, j] = u(x_j, t_i).
        """
        ranges, params = self._split_plot_kwargs(kw)
        psubs = self._param_subs(params)
        return pde_numeric(self, ic, ic_t, bc, time, ranges, nx, nt, psubs, method)

    def plot(self, *args, ic=None, kind="surface", ic_t=None, bc=None, time="t", nx=101, nt=121,
             method="LSODA", show=True, ax=None, save=None, **kw):
        """Plot u over space and time.

        With ``ic``: numerical solution (see ``solve_numeric``).
        Without: the symbolic solution, if it has no free constants left.
        kind: ``"surface"``, ``"heatmap"`` or ``"lines"`` (snapshots in time).
        Ranges positionally in variable order: ``heat.plot("sin(pi x)", [0, 1], [0, 0.5], k=0.1)``.
        """
        if args and not isinstance(args[0], (list, tuple, np.ndarray)) and args[0] is not None:
            if ic is not None:
                raise TypeError("initial condition given twice")
            ic, args = args[0], args[1:]
        kw = _positional(self.vars, args, kw, self.name)
        if ic is not None:
            x, t, U = self.solve_numeric(ic, ic_t=ic_t, bc=bc, time=time, nx=nx, nt=nt,
                                         method=method, **kw)
            xv = next(v for v in self.vars if v.name != time)
            return plot_field(x, t, U, xlabel=xv.name, tlabel=time, zlabel=f"{self.func_name}",
                              title_rel=self.eq, title_alt=self._relation("subscript"), kind=kind, show=show, ax=ax, save=save)
        ranges, params = self._split_plot_kwargs(kw)
        sol = self.solution(**params)
        sol = sol[0] if isinstance(sol, list) else sol
        if not isinstance(sol, Fn) or sol.params or sol.undefined_functions:
            left = _joined_names(sol.params + getattr(sol, "undefined_functions", ()))
            raise ValueError(
                f"the symbolic solution still has free pieces ({left}). Either give an initial "
                f"condition for a numerical solution, e.g. {self.name}.plot(ic=\"sin(pi*x)\", ...), "
                f"or plot one member: {self.name}.solution().plot(C1=1, ...)")
        kind = {"lines": None}.get(kind, kind)
        return sol.plot(kind=kind, show=show, ax=ax, save=save,
                        **{k: v for k, v in ranges.items()})


class ODESystem(MathObject):
    """Simultaneous ODEs, e.g. ``system("x' = 3x + 4y", "y' = -x + 2y")``."""

    def __init__(self, eqs, funcs, var, *, name="system", ctx=None):
        self.eqs, self.funcs, self.var, self.name = list(eqs), list(funcs), var, name
        self._ctx = ctx
        self.vars = (var,)

    def _relation(self, notation=None):
        return self.eqs[0]

    def equation(self, fmt="pretty", notation=None):
        if fmt == "pretty":
            return Pretty("\n".join(sp.pretty(e, use_unicode=True) for e in self.eqs))
        if fmt == "latex":
            return Pretty(r"\begin{cases} " + r" \\ ".join(sp.latex(e) for e in self.eqs) + r" \end{cases}")
        reps = {}
        for e in self.eqs:
            for d in e.atoms(sp.Derivative):
                n = sum(c for _, c in d.variable_count)
                reps[d] = sp.Symbol(d.expr.func.__name__ + "'" * n)
        reps.update({f: sp.Symbol(f.func.__name__) for f in self.funcs})
        return Pretty("; ".join(_text(sp.Eq(e.lhs.xreplace(reps), e.rhs.xreplace(reps), evaluate=False))
                                for e in self.eqs))

    def _repr_latex_(self):
        return "$$" + self.equation("latex") + "$$"

    @property
    def params(self):
        free = set().union(*[(e.lhs - e.rhs).free_symbols for e in self.eqs])
        return tuple(sorted(free - {self.var}, key=lambda s: s.name))

    def _conds(self, ics):
        out = {}
        if not ics:
            return out
        items = ([split_eq(p) for p in split_top(normalize(ics))] if isinstance(ics, str)
                 else list(ics.items()))
        names = {f.func.__name__: f for f in self.funcs}
        for k, v in items:
            m = re.fullmatch(r"\s*([A-Za-z]\w*)\s*('*)\s*\((.+)\)\s*", normalize(str(k)))
            if not m or m.group(1) not in names:
                raise ValueError(f"can't read condition {k!r}")
            f = names[m.group(1)]
            pt = to_value(m.group(3))
            n = len(m.group(2))
            key = f.subs(self.var, pt) if n == 0 else sp.Derivative(f, (self.var, n)).subs(self.var, pt)
            out[key] = to_value(v) if isinstance(v, str) else sp.sympify(v)
        return out

    def solution(self, ics=None, **params):
        """Solve with ``sympy.dsolve``; returns a list of Fn, one per unknown."""
        subs = {p: to_value(params[p.name]) for p in self.params if p.name in params}
        eqs = [sp.Eq(e.lhs.subs(subs), e.rhs.subs(subs)) for e in self.eqs]
        sols = sp.dsolve(eqs, self.funcs, ics=self._conds(ics) or None)
        return FnList(Fn(s.lhs.func.__name__, (self.var,), s.rhs, ctx=self._ctx) for s in sols)

    def solve_numeric(self, ics, *, n=600, method="LSODA", **kw):
        """First-order systems: returns ``(ts, {name: values})``."""
        from scipy.integrate import solve_ivp
        span = kw.pop(self.var.name, None)
        subs = {p: to_value(kw[p.name]) for p in self.params if p.name in kw}
        ders = [sp.Derivative(f, self.var) for f in self.funcs]
        sol = sp.solve([e.lhs.subs(subs) - e.rhs.subs(subs) for e in self.eqs], ders, dict=True)
        if not sol:
            raise ValueError("can't write the system as first-order x' = F(t, x)")
        S = sp.symbols(f"_s0:{len(self.funcs)}")
        rhs = [sol[0][d].subs(dict(zip(self.funcs, S))) for d in ders]
        F = sp.lambdify((self.var, *S), rhs, "numpy")
        conds = self._conds(ics)
        t0s = next(iter(conds)).args[0] if conds else sp.Integer(0)
        t0 = float(t0s)
        try:
            y0 = [float(conds[f.subs(self.var, t0s)]) for f in self.funcs]
        except KeyError:
            raise ValueError("give an initial value for every unknown at the same point, "
                             f"e.g. {', '.join(f.func.__name__ + '(0)=1' for f in self.funcs)}") from None
        a, b = span or (t0, t0 + 10)
        out = solve_ivp(lambda t, y: F(t, *y), (a, b), y0, t_eval=np.linspace(a, b, n),
                        method=method, rtol=1e-8, atol=1e-10)
        return out.t, {f.func.__name__: out.y[i] for i, f in enumerate(self.funcs)}

    def plot(self, ics, *args, phase=False, show=True, save=None, **kw):
        """Each unknown against the variable, or ``phase=True`` for x against y.
        Range positionally ``sys.plot("x(0)=1, y(0)=0", [0, 20])`` or ``t=[0, 20]``."""
        kw = _positional(self.vars, args, kw, self.name)
        ts, ys = self.solve_numeric(ics, **kw)
        plt = _plt()
        fig, ax = plt.subplots(figsize=(7, 4.4))
        names = list(ys)
        colors = [ACCENT, "#eb6834", "#3a9e4f", "#8b5cf6"]
        if phase and len(names) >= 2:
            ax.plot(ys[names[0]], ys[names[1]], color=ACCENT, linewidth=2)
            ax.set_xlabel(names[0]); ax.set_ylabel(names[1])
        else:
            for c, k in zip(colors, names):
                ax.plot(ts, ys[k], color=c, linewidth=2, label=k)
            ax.legend(frameon=False, labelcolor=INK_2)
            ax.set_xlabel(self.var.name)
        _style(ax)
        return _finish(fig, ax, self.equation("text"), "numerical solution", show, save)


def orthogonal_trajectories(family, param="c", *, polar=False):
    """Orthogonal trajectories of a one-parameter family.

    Cartesian: ``orthogonal_trajectories("y = c x^2")`` → dy/dx replaced by −dx/dy.
    Polar:     ``orthogonal_trajectories("r = c(1 + cos theta)", polar=True)`` → dr/dθ by −r²dθ/dr.
    """
    if polar:
        r, th = sp.Symbol("r"), sp.Symbol("theta")
        R = sp.Function("r")(th)
        F = ex(family, ("r", "theta")).subs(r, R)
        c = next(s for s in F.free_symbols if s.name == param)
        drdth = sp.solve(sp.diff(F, th), R.diff(th))[0]
        csol = sp.solve(F, c)
        if drdth.has(c) and csol:
            drdth = drdth.subs(c, csol[0])
        drdth = sp.simplify(drdth)
        family_ode = sp.Eq(R.diff(th), drdth)
        # replace dr/dθ by −r² dθ/dr, i.e. dr/dθ → −r²/(dr/dθ)
        orth = sp.Eq(R.diff(th), sp.simplify(-R**2 / drdth))
        sol = sp.dsolve(orth, R)
        return Result_(family_ode=family_ode, trajectory_ode=orth, trajectories=sol)
    x, y = sp.Symbol("x"), sp.Symbol("y")
    Yf = sp.Function("y")(x)
    F = ex(family, ("x", "y")).subs(y, Yf)
    c = next(s for s in F.free_symbols if s.name == param)
    dF = sp.diff(F, x)
    slope = sp.solve(dF, Yf.diff(x))[0]
    csol = sp.solve(F, c)
    slope = sp.simplify(slope.subs(c, csol[0])) if slope.has(c) and csol else sp.simplify(slope)
    fam = sp.Eq(Yf.diff(x), slope)
    orth = sp.Eq(Yf.diff(x), sp.simplify(-1 / slope))
    try:
        sol = sp.dsolve(orth, Yf)
    except Exception as exc:
        sol = f"couldn't solve symbolically: {exc}"
    return Result_(family_ode=fam, trajectory_ode=orth, trajectories=sol)


def Result_(**kw):
    return Result(**kw)

###############################################################################
# api
###############################################################################
# Public entry points: parse, define, load, loads.

class Defined(dict):
    """Functions ``parse`` has seen, by name — later strings can refer to them."""

    def __repr__(self):
        return "\n".join(str(f) for f in self.values()) if self else "(nothing defined)"


defined = Defined()


def forget(*names):
    """Remove functions from the registry (all of them if no names are given)."""
    if not names:
        defined.clear()
    for n in names:
        defined.pop(n, None)


def parse(text: str, *, func: str | None = None, vars=None, assume: str | None = "positive",
          env=None):
    """Turn a string into an Fn, Relation, ODE or PDE.

    text:   "f(x,y,z) = xy + 6zx + xy", "y'' + y = 0", "u_t = k u_xx", ...
            Optional prefixes: a label ("heat: u_t = k u_xx") and/or a signature
            ("u(r, theta): u_rr + u_r/r + u_thetatheta/r^2 = 0").
    func:   name of the unknown, when it can't be inferred.
    vars:   variable names ("x,t" or ["x", "t"]), overriding inference.
    assume: assumption for free parameters — "positive" (default; gives sin/cos
            solutions instead of complex exponentials), "real", or None.
    env:    dict of functions to resolve references against (default: ``lb.defined``).

    Named functions are remembered, so later strings can use them:
    ``parse("f(x) = x^3")`` then ``parse("f'")``, ``parse("g(x) = f''(x) + f(2x)")``,
    ``parse("f_x")``/``parse("df/dx")`` for partials of several-variable functions.
    """
    from ._latex import from_latex, looks_like_latex
    if looks_like_latex(text):                      # r"\frac{dy}{dx} = -k y" and friends
        label = re.match(r"^\s*([A-Za-z]\w*)\s*:\s*(?=\S)(?![^\\]*=\s*$)", text)
        body = text[label.end():] if label and not re.match(r"^\s*\w+\s*\(", text) else text
        conv = from_latex(body)
        if isinstance(conv, list):
            raise ParseError(f"that LaTeX holds {len(conv)} equations; parse them one at a time or use "
                             f"lb.loads(lb.from_latex(text, split=True))")
        text = (f"{label.group(1)}: " if body is not text else "") + conv
    reg = defined if env is None else env
    view = {n: (f.vars, f.expr) for n, f in reg.items()}
    p = parse_text(text, func=func, vars=vars, assume=assume, env=view)
    if p.kind == "function":
        fn = Fn(p.name, p.vars, p.rhs, source=text, ctx=p.ctx)
        rhs = text.split("=", 1)[1].strip() if "=" in text else ""
        fn.uses = tuple(n for n in reg if n != fn.name and
                        re.search(rf"(?<![\w]){re.escape(n)}\s*(?:'|\()", rhs))
        if fn.uses:
            parts = ", ".join(f"{reg[n].name}({', '.join(v.name for v in reg[n].vars)}) = "
                              f"{sp.sstr(reg[n].expr).replace('**', '^')}" for n in fn.uses)
            fn.note = f"from {rhs}, with {parts}"
        _hint_undefined(fn, reg)
        if p.named:
            old_fn = reg.get(fn.name)
            reg[fn.name] = fn
            if old_fn is not None and sp.simplify(old_fn.expr - fn.expr) != 0:
                stale = [g.name for g in reg.values() if fn.name in getattr(g, "uses", ())]
                if stale:
                    warnings.warn(
                        f"{', '.join(stale)} {'was' if len(stale) == 1 else 'were'} built from the old "
                        f"{fn.name} and still use{'s' if len(stale) == 1 else ''} it. To update, parse "
                        f"{'it' if len(stale) == 1 else 'them'} again, e.g. lb.parse({reg[stale[0]].source!r})",
                        stacklevel=2)
        return fn
    if p.kind == "relation":
        return Relation(p.lhs, p.rhs, p.vars, name=p.name, source=text, ctx=p.ctx)
    cls = ODE if p.kind == "ode" else PDE
    return cls(p.lhs, p.rhs, p.func, p.vars, name=p.name, source=text, ctx=p.ctx)


def _hint_undefined(fn, reg):
    """F(x) with no F defined is a valid unknown function, but usually a typo for f: say so."""
    known = list(reg) + list(FUNCTIONS)
    for f in fn.undefined_functions:
        close = [n for n in known if n.lower() == str(f).lower()] or difflib.get_close_matches(str(f), list(reg), 1, 0.75)
        if close:
            warnings.warn(f"{f}(…) in {fn.name} isn't defined, so it's kept as an unknown function. "
                          f"Did you mean {close[0]}?", stacklevel=3)


def system(*equations, funcs=None, var=None, assume="positive", name="system"):
    """Simultaneous ODEs: ``system("x' = 3x + 4y", "y' = -x + 2y")`` (variable defaults to t)."""
    if len(equations) == 1 and isinstance(equations[0], (list, tuple)):
        equations = equations[0]
    eqs, fs, v, ctx = parse_system(equations, funcs=funcs, var=var, assume=assume)
    return ODESystem(eqs, fs, v, name=name, ctx=ctx)


def define(text: str, **kwargs):
    """``parse`` + bind the result to its name in the caller's namespace.

    >>> define("f(x,y,z) = xy + 6zx + xy")
    >>> f.equation()          # f now exists
    """
    obj = parse(text, **kwargs)
    sys._getframe(1).f_globals[obj.name] = obj
    return obj


def loads(text: str, *, strict: bool = True, **kwargs) -> list:
    """Parse several equations, one per line (later lines may refer to earlier functions).

    Blank lines and ``# comments`` are skipped; a trailing ``\\`` continues a line.
    With ``strict=False`` lines that fail to parse are skipped with a warning
    instead of raising.
    """
    out, buf, start = [], "", 0
    lines = list(text) if isinstance(text, (list, tuple)) else text.splitlines()
    for i, raw in enumerate(lines, 1):
        line = raw.split("#", 1)[0].rstrip()
        if not buf:
            start = i
        if line.endswith("\\"):
            buf += line[:-1] + " "
            continue
        buf += line
        if buf.strip():
            try:
                out.append(parse(buf.strip(), **kwargs))
            except Exception as exc:
                msg = f"line {start}: {buf.strip()!r}: {exc}"
                if strict:
                    raise ParseError(msg) from None
                warnings.warn(msg, stacklevel=2)
        buf = ""
    if buf.strip():
        out.append(parse(buf.strip(), **kwargs))
    return out


def save(objects, path, *, append=False, encoding="utf-8"):
    """Write objects to a text file, one per line, in a form ``load`` reads back.

    >>> sf.save([f, f.diff("x")], "mine.txt")      # overwrite
    >>> f.diff("y").save("mine.txt")              # append one
    """
    if not isinstance(objects, (list, tuple)):
        objects = [objects]
    with open(path, "a" if append else "w", encoding=encoding) as fh:
        for obj in objects:
            fh.write(obj.to_line() + "\n")


def load(path: str | os.PathLike, *, strict: bool = True, encoding: str = "utf-8", **kwargs) -> list:
    """Read a text file of equations (one per line) and return a list of objects.

    >>> objs = load("equations.txt")
    >>> for o in objs: print(o.name, type(o).__name__)
    """
    with open(path, encoding=encoding) as fh:
        return loads(fh.read(), strict=strict, **kwargs)

###############################################################################
# linalg
###############################################################################
# Matrices, linear systems, eigen-stuff, quadratic forms, vector & inner-product spaces.
#
# Matrices can be given as ``"1 2 3; 4 5 6"``, ``"[[1,2],[3,4]]"``, nested lists or SymPy.
# Everything is exact (fractions, surds) unless you pass floats.

# --------------------------------------------------------------------------- row reduction

def _frac(f):
    return sp.sstr(f) if f.is_Atom else f"({sp.sstr(f)})"


def _row_reduce(M, jordan=False, ncols=None):
    """Gauss (echelon) or Gauss–Jordan (RREF), recording each row operation."""
    M = sp.Matrix(M)
    rows, cols = M.shape
    ncols = ncols or cols
    steps, pivots, r = [], [], 0
    for c in range(ncols):
        if r >= rows:
            break
        piv = next((i for i in range(r, rows) if sp.simplify(M[i, c]) != 0), None)
        if piv is None:
            continue
        if piv != r:
            M.row_swap(r, piv)
            steps.append((f"R{r + 1} ↔ R{piv + 1}", M.copy()))
        if jordan and M[r, c] != 1:
            p = M[r, c]
            M[r, :] = (M[r, :] / p).applyfunc(sp.simplify)
            steps.append((f"R{r + 1} → R{r + 1} / {_frac(p)}", M.copy()))
        for i in range(rows):
            if i == r or (not jordan and i < r):
                continue
            f = sp.simplify(M[i, c] / M[r, c])
            if f == 0:
                continue
            M[i, :] = (M[i, :] - f * M[r, :]).applyfunc(sp.simplify)
            sign, mag = ("+", -f) if f.could_extract_minus_sign() else ("−", f)
            coef = "" if mag == 1 else f"{_frac(mag)}·"
            steps.append((f"R{i + 1} → R{i + 1} {sign} {coef}R{r + 1}", M.copy()))
        pivots.append(c)
        r += 1
    return M, steps, pivots


class Steps(list):
    """Row operations with the matrix after each one."""

    def __repr__(self):
        out = []
        for op, M in self:
            out.append(op)
            out.extend("    " + ln for ln in sp.pretty(M, use_unicode=True).splitlines())
        return "\n".join(out) if out else "(no row operations needed)"


def rank(A):
    return matrix(A).rank()


def echelon(A):
    """Row-echelon form by Gauss elimination, with the steps and the rank."""
    E, steps, piv = _row_reduce(matrix(A))
    return Result(echelon=E, rank=len(piv), pivot_columns=[p + 1 for p in piv], steps=Steps(steps))


def rref(A):
    """Reduced row-echelon form (Gauss–Jordan), with steps."""
    R, steps, piv = _row_reduce(matrix(A), jordan=True)
    return Result(rref=R, rank=len(piv), pivot_columns=[p + 1 for p in piv], steps=Steps(steps))


def normal_form(A):
    """Normal (canonical) form: non-singular P, Q with PAQ = [I_r 0; 0 0]."""
    A = matrix(A)
    m, n = A.shape
    R, _, piv = _row_reduce(A.row_join(sp.eye(m)), jordan=True, ncols=n)
    P = R[:, n:]
    RA = R[:, :n]
    C, _, _ = _row_reduce(RA.T.row_join(sp.eye(n)), jordan=True, ncols=m)
    Q = C[:, m:].T
    N = (P * A * Q).applyfunc(sp.simplify)
    return Result(normal_form=N, rank=len(piv), P=P, Q=Q, check="P·A·Q = N")


def inverse(A, method="gauss-jordan"):
    """Inverse by Gauss–Jordan on [A | I] (with steps) or by adjoint."""
    A = matrix(A)
    n = A.shape[0]
    if A.det() == 0:
        raise ValueError("matrix is singular (|A| = 0) — no inverse")
    if method == "adjoint":
        return Result(inverse=A.adjugate() / A.det(), determinant=A.det(), adjoint=A.adjugate())
    R, steps, _ = _row_reduce(A.row_join(sp.eye(n)), jordan=True, ncols=n)
    return Result(inverse=R[:, n:], determinant=A.det(), steps=Steps(steps))


# --------------------------------------------------------------------------- AX = B

def _system_from_equations(eqs, unknowns=None):
    exprs = [ex(e) for e in eqs]
    if unknowns is None:
        fs = sorted(set().union(*[e.free_symbols for e in exprs]), key=lambda s: s.name)
        # x, y, z, t (and x1, x2, …) are unknowns; other letters such as λ, μ, k are parameters
        looks = [s for s in fs if s.name in ("x", "y", "z", "t", "w") or re.fullmatch(r"[a-z]\d+", s.name)]
        unknowns = looks or fs
    else:
        unknowns = list(syms(unknowns))
    # re-bind by name so parameter assumptions don't split symbols
    byname = {s.name: s for e in exprs for s in e.free_symbols}
    unknowns = [byname.get(u.name, u) for u in unknowns]
    A, b = sp.linear_eq_to_matrix(exprs, unknowns)
    return A, b, unknowns


def solve_system(A, b=None, *, method="gauss", unknowns=None):
    """Consistency and solution of AX = B.

    Either ``solve_system("1 1 1; 1 -1 2; 2 1 -1", "6; 5; 1")`` or
    ``solve_system(["x + y + z = 6", "x - y + 2z = 5", "2x + y - z = 1"])``.
    method: ``"gauss"`` (echelon + back substitution) or ``"gauss-jordan"`` (RREF).
    """
    if b is None:
        A, b, xs = _system_from_equations(A, unknowns)
    else:
        A, b = matrix(A), matrix(b)
        if b.shape[1] != 1:
            b = b.T
        xs = list(syms(unknowns)) if unknowns else list(sp.symbols(f"x1:{A.shape[1] + 1}"))
    aug = A.row_join(b)
    R, steps, piv = _row_reduce(aug, jordan=(method != "gauss"), ncols=A.shape[1])
    rA, rAb, n = A.rank(), aug.rank(), A.shape[1]
    if rA != rAb:
        status = f"inconsistent: rank(A) = {rA} ≠ rank([A|B]) = {rAb} — no solution"
        sol = None
    elif rA == n:
        status = f"consistent, unique solution (rank = {rA} = number of unknowns)"
    else:
        status = (f"consistent, infinitely many solutions (rank {rA} < {n} unknowns: "
                  f"{n - rA} free parameter{'s' if n - rA > 1 else ''})")
    if rA == rAb:
        sset = sp.linsolve((A, b), xs)
        sol = {x: v for x, v in zip(xs, next(iter(sset)))} if sset else None
    out = Result(augmented=aug, reduced=R, rank_A=rA, rank_augmented=rAb, unknowns=n,
                 status=status, solution=sol, steps=Steps(steps))
    params = sorted((A.free_symbols | b.free_symbols) - set(xs), key=lambda s: s.name)
    if params and A.shape[0] == A.shape[1]:
        out["status"] = "for general parameter values: " + status
        out.update(_parameter_cases(A, b, params))
    return out


def _parameter_cases(A, b, params):
    """Where det A = 0, decide between 'no solution' and 'infinitely many' (λ, μ questions)."""
    n = A.shape[1]
    det = sp.factor(A.det())
    cases = Table(["case", "result"])
    crit = {p: sp.solve(det, p) for p in params if det.has(p)}
    if crit:
        cases.add("det A ≠ 0 (" + ", ".join(f"{p} ≠ {', '.join(map(sp.sstr, v))}" for p, v in crit.items()) + ")",
                  "unique solution")
    for p, vals in crit.items():
        for v in vals:
            R, _, _ = _row_reduce(A.subs(p, v).row_join(b.subs(p, v)), ncols=n)
            conds = [sp.simplify(R[i, n]) for i in range(R.rows)
                     if all(sp.simplify(R[i, j]) == 0 for j in range(n)) and sp.simplify(R[i, n]) != 0]
            if not conds:
                cases.add(f"{p} = {v}", "infinitely many solutions")
            elif all(not c.free_symbols for c in conds):
                cases.add(f"{p} = {v}", "no solution")
            else:
                q = sorted(set().union(*[c.free_symbols for c in conds]), key=lambda s: s.name)[0]
                qv = sp.solve(conds, q, dict=True)
                if qv:
                    val = qv[0][q]
                    cases.add(f"{p} = {v}, {q} = {val}", "infinitely many solutions")
                    cases.add(f"{p} = {v}, {q} ≠ {val}", "no solution")
                else:
                    cases.add(f"{p} = {v}", "no solution")
    return {"determinant": det, "cases": cases}


# --------------------------------------------------------------------------- eigen

def eigen(A):
    """Characteristic equation, eigenvalues (with multiplicities) and eigenvectors."""
    A = matrix(A)
    lam = sp.Symbol("lamda")
    cp = A.charpoly(lam).as_expr()
    table = Table(["eigenvalue", "algebraic mult.", "geometric mult.", "eigenvector(s)"])
    vecs = {}
    for val, alg, vs in A.eigenvects():
        vs = [sp.simplify(v / _content(v)) for v in vs]
        vecs[val] = [list(v) for v in vs]
        table.add(val, alg, len(vs), ", ".join(sp.sstr(list(v)) for v in vs))
    return Result(characteristic_equation=sp.Eq(sp.factor(cp), 0), eigenvalues=list(vecs),
                  table=table, eigenvectors=vecs, trace=A.trace(), determinant=A.det())


def _content(v):
    """Scale an eigenvector to small integers where possible."""
    nz = [e for e in v if e != 0]
    if not nz:
        return 1
    if all(e.is_rational for e in nz):
        import math
        dens = math.lcm(*[int(sp.fraction(e)[1]) for e in nz])
        g = math.gcd(*[int(e * dens) for e in nz])
        return sp.Rational(g, dens) * (1 if nz[0] > 0 else -1)
    return nz[-1]


def cayley_hamilton(A, power=None):
    """Verify p(A) = 0; get A⁻¹ (and optionally Aⁿ) from the characteristic polynomial."""
    A = matrix(A)
    n = A.shape[0]
    lam = sp.Symbol("lamda")
    poly = A.charpoly(lam)
    coeffs = poly.all_coeffs()   # λⁿ + c₁λⁿ⁻¹ + ... + cₙ
    pA = sp.zeros(n)
    for k, c in enumerate(coeffs):
        pA += c * A ** (n - k)
    out = Result(characteristic_polynomial=poly.as_expr(), verified=pA.applyfunc(sp.simplify) == sp.zeros(n))
    if coeffs[-1] != 0:
        inv = sp.zeros(n)
        for k, c in enumerate(coeffs[:-1]):
            inv += c * A ** (n - 1 - k)
        out["inverse"] = (-inv / coeffs[-1]).applyfunc(sp.simplify)
        out["inverse_formula"] = "A⁻¹ = −(Aⁿ⁻¹ + c₁Aⁿ⁻² + … + cₙ₋₁I)/cₙ"
    if power is not None:
        rem = sp.rem(sp.Poly(lam ** power, lam), poly)
        out[f"A^{power} as polynomial"] = rem.as_expr()
        Ak = sp.zeros(n)
        for k, c in enumerate(rem.all_coeffs()[::-1]):
            Ak += c * A ** k
        out[f"A^{power}"] = Ak
    return out


def diagonalize(A):
    """Modal matrix P and spectral matrix D with P⁻¹AP = D.

    For a symmetric matrix P is orthogonal (normalised eigenvectors), so Pᵀ A P = D.
    """
    A = matrix(A)
    if not A.is_diagonalizable():
        bad = [(v, m, len(vs)) for v, m, vs in A.eigenvects() if len(vs) < m]
        why = "; ".join(f"λ = {v}: algebraic {m}, geometric {g}" for v, m, g in bad)
        raise ValueError(f"not diagonalisable — {why}")
    if A.is_symmetric():
        cols, D = [], []
        for val, m, vs in A.eigenvects():
            ortho = sp.GramSchmidt(vs, orthonormal=True)
            cols += ortho
            D += [val] * m
        P = sp.Matrix.hstack(*cols).applyfunc(sp.radsimp)
        return Result(P=P, D=sp.diag(*D), orthogonal=True, check="Pᵀ·A·P = D", verified=sp.simplify(P.T * A * P - sp.diag(*D)) == sp.zeros(*A.shape))
    P, D = A.diagonalize()
    P = sp.Matrix.hstack(*[P[:, i] / _content(P[:, i]) for i in range(P.shape[1])])
    return Result(P=P, D=D, orthogonal=False, check="P⁻¹·A·P = D",
                  verified=sp.simplify(P.inv() * A * P - D) == sp.zeros(*A.shape))


def quadratic_form(q, vars=None):
    """Matrix, canonical form, rank, index, signature and nature of a quadratic form.

    >>> quadratic_form("3x^2 + 5y^2 + 3z^2 - 2yz + 2zx - 2xy")
    """
    e = sp.expand(ex(q, vars or ("x", "y", "z", "t")))
    if vars is None:
        order = {"x": 0, "y": 1, "z": 2, "t": 3}
        vs = sorted(e.free_symbols, key=lambda s: (order.get(s.name, 9), s.name))
    else:
        byname = {s.name: s for s in e.free_symbols}
        vs = [byname.get(v, sym(v)) for v in syms(vars)]
    n = len(vs)
    A = sp.Matrix(n, n, lambda i, j: sp.diff(e, vs[i], vs[j]) / 2)
    d = diagonalize(A)
    lams = [d.D[i, i] for i in range(n)]
    ys = sp.symbols(f"y1:{n + 1}")
    pos = sum(1 for l in lams if l > 0)
    neg = sum(1 for l in lams if l < 0)
    r = pos + neg
    if pos == n:
        nature = "positive definite"
    elif neg == n:
        nature = "negative definite"
    elif neg == 0:
        nature = "positive semi-definite"
    elif pos == 0:
        nature = "negative semi-definite"
    else:
        nature = "indefinite"
    return Result(matrix=A, eigenvalues=lams,
                  canonical_form=sum(l * y**2 for l, y in zip(lams, ys)),
                  transformation="X = P·Y (orthogonal)", P=d.P,
                  rank=r, index=pos, signature=pos - neg, nature=nature)


# --------------------------------------------------------------------------- vector spaces

def _as_columns(vectors):
    cols = []
    for v in vectors:
        if isinstance(v, str):
            m = matrix(v)
            cols.append(m.reshape(len(m), 1))
        elif isinstance(v, sp.MatrixBase):
            cols.append(v.reshape(len(v), 1))
        else:
            cols.append(sp.Matrix([sp.sympify(c) if not isinstance(c, str) else ex(c) for c in v]))
    return sp.Matrix.hstack(*cols)


def is_independent(vectors):
    """Linear independence, and the dependency relation if there is one."""
    M = _as_columns(vectors)
    ns = M.nullspace()
    out = Result(independent=not ns, rank=M.rank())
    if ns:
        c = ns[0] / _content(ns[0])
        out["relation"] = " + ".join(f"({sp.sstr(ci)})·v{i + 1}" for i, ci in enumerate(c) if ci != 0) + " = 0"
    return out


def basis(vectors):
    """A basis (pivot vectors) and the dimension of the span."""
    M = _as_columns(vectors)
    _, piv = M.rref()
    return Result(basis=[list(M[:, j]) for j in piv], dimension=len(piv),
                  chosen=[f"v{j + 1}" for j in piv])


def coordinates(v, basis_vectors):
    """Coordinates of v relative to a basis."""
    B = _as_columns(basis_vectors)
    v = _as_columns([v])
    sol = B.solve(v) if B.shape[0] == B.shape[1] else B.gauss_jordan_solve(v)[0]
    return list(sol)


def null_space(A):
    A = matrix(A)
    ns = A.nullspace()
    return Result(basis=[list(v) for v in ns], nullity=len(ns), rank=A.rank(),
                  rank_nullity=f"{A.rank()} + {len(ns)} = {A.shape[1]} columns")


def column_space(A):
    A = matrix(A)
    return Result(basis=[list(v) for v in A.columnspace()], dimension=A.rank())


def row_space(A):
    A = matrix(A)
    return Result(basis=[list(v) for v in A.rowspace()], dimension=A.rank())


def inner(u, v, *, var="x", interval=None, weight=1):
    """Inner product: dot product for vectors, ∫ u v w dx over ``interval`` for functions."""
    if interval is not None or isinstance(u, str) and not u.strip().startswith(("[", "(")):
        x = sym(var)
        a, b = (ex(e) for e in (interval or (-1, 1)))
        return sp.simplify(sp.integrate(ex(u) * ex(v) * ex(weight), (x, a, b)))
    U, V = _as_columns([u]), _as_columns([v])
    return sp.simplify((U.T * V)[0])


def norm(u, **kw):
    return sp.sqrt(inner(u, u, **kw))


def projection(u, onto, **kw):
    """Projection of u onto v: (⟨u,v⟩/⟨v,v⟩) v."""
    c = inner(u, onto, **kw) / inner(onto, onto, **kw)
    if kw.get("interval") is not None or isinstance(onto, str) and not onto.strip().startswith(("[", "(")):
        return sp.simplify(c * ex(onto))
    return list(sp.simplify(c * _as_columns([onto])))


def gram_schmidt(vectors, *, normalize=True, var="x", interval=None, weight=1):
    """Orthogonalise vectors — or functions, with ``interval=(a, b)`` (⟨f,g⟩ = ∫ f g w dx).

    >>> gram_schmidt(["[1,1,0]", "[1,0,1]", "[0,1,1]"])
    >>> gram_schmidt(["1", "x", "x^2"], interval=(-1, 1))      # Legendre, up to scale
    """
    funcs = interval is not None
    kw = dict(var=var, interval=interval, weight=weight) if funcs else {}
    table = Table(["k", "vₖ", "uₖ (orthogonal)", "eₖ (normalised)" if normalize else "‖uₖ‖"])
    us = []
    for k, v in enumerate(vectors, 1):
        u = ex(v) if funcs else _as_columns([v])
        for w in us:
            c = sp.simplify(inner(_back(u, funcs), _back(w, funcs), **kw) / inner(_back(w, funcs), _back(w, funcs), **kw))
            u = sp.simplify(u - c * w)
        if (u == 0) if funcs else u.is_zero_matrix:
            table.add(k, _show(v), "0 (dependent — dropped)", "")
            continue
        us.append(u)
        nrm = sp.sqrt(inner(_back(u, funcs), _back(u, funcs), **kw))
        e = sp.simplify(u / nrm)
        table.add(k, _show(v), _show(u), _show(e) if normalize else nrm)
    es = [sp.simplify(u / sp.sqrt(inner(_back(u, funcs), _back(u, funcs), **kw))) for u in us]
    return Result(orthogonal=[_plain_list(u) for u in us],
                  orthonormal=[_plain_list(e) for e in es] if normalize else None, table=table)


def _back(u, funcs):
    return u if funcs else list(u)


def _plain_list(u):
    return list(u) if isinstance(u, sp.MatrixBase) else u


def _show(v):
    if isinstance(v, sp.MatrixBase):
        return sp.sstr(list(v))
    return v if isinstance(v, str) else sp.sstr(v)

###############################################################################
# calculus
###############################################################################
# Differential & integral calculus: MVTs, series, curvature, partial derivatives,
# extrema, improper/multiple integrals, change of order and of variables, and
# applications (area, volume, centre of gravity, moment of inertia).
#
# Functions take strings ("x^2 sin x"), Fn objects or SymPy expressions.
# Integration limits are tuples ``(var, lower, upper)``, innermost first (SymPy order):
# ``integral("x y", ("y", 0, "x"), ("x", 0, 1))``.

def _roots_in(e, x, a, b, open_=True):
    """Real roots of e = 0 in (a, b): exact when SymPy manages, numerical otherwise."""
    interval = sp.Interval.open(a, b) if open_ else sp.Interval(a, b)
    try:
        s = sp.solveset(e, x, domain=interval)
        if isinstance(s, sp.FiniteSet):
            return sorted(s, key=lambda v: float(v))
    except Exception:
        pass
    f = sp.lambdify(x, e, "numpy")
    from scipy.optimize import brentq
    xs = np.linspace(float(a), float(b), 2001)
    with np.errstate(all="ignore"):
        ys = np.asarray(f(xs), dtype=float) * np.ones_like(xs)
    out = []
    for i in range(len(xs) - 1):
        if np.isfinite(ys[i]) and np.isfinite(ys[i + 1]) and ys[i] * ys[i + 1] < 0:
            out.append(brentq(f, xs[i], xs[i + 1]))
    return out


def _continuity(e, x, a, b):
    try:
        dom = sp.calculus.util.continuous_domain(e, x, sp.Interval(a, b))
        cont = sp.Interval(a, b).is_subset(dom)
        ddom = sp.calculus.util.continuous_domain(sp.diff(e, x), x, sp.Interval.open(a, b))
        diff_ok = sp.Interval.open(a, b).is_subset(ddom)
        return bool(cont), bool(diff_ok)
    except Exception:
        return None, None


# --------------------------------------------------------------------------- MVTs

def rolle(f, a, b, var=None):
    """Rolle's theorem on [a, b]: checks the hypotheses and finds c with f'(c) = 0."""
    e = ex(f)
    x = sym(var) if var else free_var(e)
    a, b = ex(a), ex(b)
    cont, diff_ok = _continuity(e, x, a, b)
    fa, fb = sp.simplify(e.subs(x, a)), sp.simplify(e.subs(x, b))
    equal = sp.simplify(fa - fb) == 0
    cs = _roots_in(sp.diff(e, x), x, a, b)
    return Result(continuous=cont, differentiable=diff_ok, f_a=fa, f_b=fb, f_a_equals_f_b=equal,
                  applicable=bool(cont and diff_ok and equal), c=cs)


def lagrange_mvt(f, a, b, var=None):
    """Lagrange's MVT: c in (a, b) with f'(c) = (f(b) − f(a)) / (b − a)."""
    e = ex(f)
    x = sym(var) if var else free_var(e)
    a, b = ex(a), ex(b)
    cont, diff_ok = _continuity(e, x, a, b)
    slope = sp.simplify((e.subs(x, b) - e.subs(x, a)) / (b - a))
    cs = _roots_in(sp.diff(e, x) - slope, x, a, b)
    return Result(continuous=cont, differentiable=diff_ok, mean_slope=slope, c=cs)


def cauchy_mvt(f, g, a, b, var=None):
    """Cauchy's MVT: c with f'(c)/g'(c) = (f(b) − f(a)) / (g(b) − g(a))."""
    F, G = ex(f), ex(g)
    x = sym(var) if var else free_var(F + G)
    a, b = ex(a), ex(b)
    ratio = sp.simplify((F.subs(x, b) - F.subs(x, a)) / (G.subs(x, b) - G.subs(x, a)))
    cs = _roots_in(sp.numer(sp.together(sp.diff(F, x) - ratio * sp.diff(G, x))), x, a, b)
    cs = [c for c in cs if sp.simplify(sp.diff(G, x).subs(x, c)) != 0]
    return Result(ratio=ratio, c=cs)


# --------------------------------------------------------------------------- series

def taylor(f, about=0, n=4, vars=None):
    """Taylor polynomial up to degree n.

    One variable: ``taylor("e^x sin x", about=0, n=5)``.
    Several: ``taylor("e^x cos y", about=(0, "pi/2"), n=2)`` (total degree n).
    """
    e = ex(f)
    multi = isinstance(about, (tuple, list))
    if not multi:
        x = sym(vars) if vars else free_var(e)
        a = ex(about)
        terms = [sp.simplify(sp.diff(e, x, k).subs(x, a) / sp.factorial(k)) * (x - a) ** k
                 for k in range(n + 1)]
        poly = sp.Add(*terms)
        table = Table(["k", "f⁽ᵏ⁾(a)", "term"])
        for k in range(n + 1):
            table.add(k, sp.simplify(sp.diff(e, x, k).subs(x, a)), terms[k])
        return Result(polynomial=poly, about=a, table=table,
                      remainder=f"O((x - {a})^{n + 1})")
    vs = syms(vars) if vars else tuple(s for s in sorted(e.free_symbols, key=lambda s: s.name)
                                        if s.name in "xyzt")[:len(about)]
    pts = [ex(p) for p in about]
    at = dict(zip(vs, pts))
    poly = 0
    for k in range(n + 1):
        for combo in itertools.product(range(k + 1), repeat=len(vs)):
            if sum(combo) != k:
                continue
            d = e
            for v, m in zip(vs, combo):
                if m:
                    d = sp.diff(d, v, m)
            coef = d.subs(at) / sp.Mul(*[sp.factorial(m) for m in combo])
            poly += sp.simplify(coef) * sp.Mul(*[(v - p) ** m for v, p, m in zip(vs, pts, combo)])
    return Result(polynomial=sp.expand(poly) if all(p == 0 for p in pts) else poly, about=tuple(pts))


def maclaurin(f, n=4, vars=None):
    if vars and len(syms(vars)) > 1:
        return taylor(f, about=(0,) * len(syms(vars)), n=n, vars=vars)
    return taylor(f, about=0, n=n, vars=vars)


# --------------------------------------------------------------------------- curvature

def _param_derivs(curve, t):
    X, Y = curve
    return X, Y, sp.diff(X, t), sp.diff(Y, t), sp.diff(X, t, 2), sp.diff(Y, t, 2)


def curvature(f=None, *, at=None, parametric=None, polar=None, implicit=None, var=None):
    """Curvature κ, radius ρ = 1/κ and centre of curvature.

    y = f(x):        ``curvature("x^2", at=1)``
    parametric:      ``curvature(parametric=("a cos t", "b sin t"), at="pi/2")``
    polar r(θ):      ``curvature(polar="a(1 + cos theta)")``
    implicit F=0:    ``curvature(implicit="x^3 + y^3 - 3a x y", at=("3a/2", "3a/2"))``
    """
    if parametric is not None:
        t = sym(var or "t")
        X, Y = (ex(c) for c in parametric)
        X, Y, x1, y1, x2, y2 = _param_derivs((X, Y), t)
        num_ = x1 * y2 - y1 * x2
        rho = (x1**2 + y1**2) ** sp.Rational(3, 2) / num_
        cx = X - y1 * (x1**2 + y1**2) / num_
        cy = Y + x1 * (x1**2 + y1**2) / num_
        point = {t: ex(at)} if at is not None else None
    elif polar is not None:
        th = sym(var or "theta")
        r = ex(polar, ("r", "theta"))
        r1, r2 = sp.diff(r, th), sp.diff(r, th, 2)
        rho = (r**2 + r1**2) ** sp.Rational(3, 2) / (r**2 + 2 * r1**2 - r * r2)
        X, Y = r * sp.cos(th), r * sp.sin(th)
        _, _, x1, y1, x2, y2 = _param_derivs((X, Y), th)
        cx = X - y1 * (x1**2 + y1**2) / (x1 * y2 - y1 * x2)
        cy = Y + x1 * (x1**2 + y1**2) / (x1 * y2 - y1 * x2)
        point = {th: ex(at)} if at is not None else None
    elif implicit is not None:
        F = ex(implicit)
        x, y = sym("x"), sym("y")
        Fx, Fy = sp.diff(F, x), sp.diff(F, y)
        Fxx, Fxy, Fyy = sp.diff(F, x, 2), sp.diff(F, x, y), sp.diff(F, y, 2)
        rho = (Fx**2 + Fy**2) ** sp.Rational(3, 2) / -(Fxx * Fy**2 - 2 * Fxy * Fx * Fy + Fyy * Fx**2)
        y1 = -Fx / Fy
        y2 = -(Fxx * Fy**2 - 2 * Fxy * Fx * Fy + Fyy * Fx**2) / Fy**3
        cx, cy = x - y1 * (1 + y1**2) / y2, y + (1 + y1**2) / y2
        point = dict(zip((x, y), (ex(v) for v in at))) if at is not None else None
    else:
        e = ex(f)
        x = sym(var) if var else free_var(e)
        y1, y2 = sp.diff(e, x), sp.diff(e, x, 2)
        rho = (1 + y1**2) ** sp.Rational(3, 2) / y2
        cx, cy = x - y1 * (1 + y1**2) / y2, e + (1 + y1**2) / y2
        point = {x: ex(at)} if at is not None else None
    rho = sp.simplify(rho)
    out = Result(radius=sp.Abs(rho) if point is None else sp.Abs(sp.simplify(rho.subs(point))),
                 curvature=None, centre=None)
    if point is not None:
        R = sp.simplify(sp.Abs(rho.subs(point)))
        out["radius"] = R
        out["curvature"] = sp.simplify(1 / R)
        out["centre"] = (sp.simplify(cx.subs(point)), sp.simplify(cy.subs(point)))
    else:
        out["curvature"] = sp.simplify(1 / sp.Abs(rho))
        out["centre"] = (sp.simplify(cx), sp.simplify(cy))
    return out


def evolute(f=None, *, parametric=None, var=None):
    """Evolute (locus of centres of curvature): parametric form, plus a Cartesian
    equation when the parameter can be eliminated."""
    c = curvature(f, parametric=parametric, var=var)
    X, Y = c.centre
    out = Result(parametric=(X, Y))
    t = sym(var) if var else (sym("t") if parametric is not None else free_var(ex(f)))
    Xs, Ys = sp.symbols("X Y")
    try:
        p1 = sp.numer(sp.together(X - Xs))
        p2 = sp.numer(sp.together(Y - Ys))
        if p1.is_polynomial(t) and p2.is_polynomial(t):
            res = sp.factor(sp.resultant(p1, p2, t))
            res = res.as_independent(Xs, Ys, as_Add=False)[1]
            out["cartesian"] = sp.Eq(sp.expand(res), 0)
    except Exception:
        pass
    return out


def involute(parametric, *, start=0, var="t"):
    """Involute of a parametric curve, unwinding from t = start: r(t) − s(t)·T(t)."""
    t = sym(var)
    X, Y = (ex(c) for c in parametric)
    dx, dy = sp.diff(X, t), sp.diff(Y, t)
    speed = sp.simplify(sp.sqrt(dx**2 + dy**2))
    tau = sp.Dummy("tau")
    s = sp.simplify(sp.integrate(speed.subs(t, tau), (tau, ex(start), t)))
    return Result(arc_length=s, involute=(sp.simplify(X - s * dx / speed), sp.simplify(Y - s * dy / speed)))


# --------------------------------------------------------------------------- partials

def total_derivative(f, var="t", **paths):
    """df/dt along x = x(t), y = y(t), …: ``total_derivative("x^2 y", t="t", x="e^t", y="sin t")``."""
    e = ex(f)
    t = sym(var)
    subs = {sym(k): ex(v) for k, v in paths.items()}
    chain = sum(sp.diff(e, v) * sp.diff(p, t) for v, p in subs.items())
    direct = sp.diff(e, t) if t in e.free_symbols else 0
    rule = " + ".join(f"(∂f/∂{v.name})(d{v.name}/d{t.name})" for v in subs)
    return Result(chain_rule=f"df/d{t.name} = " + rule, in_terms_of_vars=sp.simplify(chain + direct),
                  derivative=sp.simplify((chain + direct).subs(subs)))


def implicit_derivative(F, y="y", x="x", order=1):
    """dy/dx (and d²y/dx²) for F(x, y) = 0."""
    e = ex(F)
    X, Y = sym(x), sym(y)
    d1 = sp.simplify(-sp.diff(e, X) / sp.diff(e, Y))
    out = Result(dy_dx=d1)
    if order >= 2:
        out["d2y_dx2"] = sp.simplify(sp.diff(d1, X) + sp.diff(d1, Y) * d1)
    return out


def euler_homogeneous(f, vars=("x", "y"), through=None):
    """Euler's theorem. Finds the degree n of a homogeneous f and verifies
    x fₓ + y f_y = n f and x²fₓₓ + 2xy fₓᵧ + y² fᵧᵧ = n(n − 1) f.

    through="sin" handles u where sin(u) is homogeneous: x uₓ + y uᵧ = n·F(u)/F'(u).
    """
    vs = syms(vars)
    k = sp.Symbol("k", positive=True)
    u = ex(f, tuple(v.name for v in vs))
    target = u
    if through:
        F = getattr(sp, through) if isinstance(through, str) else through
        target = sp.simplify(F(u))
    scaled = sp.simplify(target.subs({v: k * v for v in vs}, simultaneous=True) / target)
    n = sp.simplify(sp.log(scaled) / sp.log(k)) if scaled != 1 else sp.Integer(0)
    n = sp.simplify(sp.expand_log(sp.powsimp(n, force=True), force=True))
    if n.has(*vs):
        return Result(homogeneous=False, note="f(kx, ky) ≠ kⁿ f(x, y)")
    first = sp.simplify(sum(v * sp.diff(u, v) for v in vs))
    out = Result(homogeneous=True, degree=n, first_order=first)
    if through:
        F = getattr(sp, through) if isinstance(through, str) else through
        w = sp.Symbol("w")
        out["formula"] = f"x·uₓ + y·uᵧ = {sp.sstr(sp.simplify(n * F(sym('u')) / sp.diff(F(sym('u')), sym('u'))))}"
        out["expected"] = sp.simplify((n * F(w) / sp.diff(F(w), w)).subs(w, u))
        out["verified"] = sp.simplify(first - out["expected"]) == 0
    else:
        out["expected"] = sp.simplify(n * u)
        out["verified"] = sp.simplify(first - n * u) == 0
        if len(vs) == 2:
            x, y = vs
            second = sp.simplify(x**2 * sp.diff(u, x, 2) + 2 * x * y * sp.diff(u, x, y) + y**2 * sp.diff(u, y, 2))
            out["second_order"] = second
            out["second_verified"] = sp.simplify(second - n * (n - 1) * u) == 0
    return out


def jacobian(funcs, vars):
    """J = ∂(u, v, …)/∂(x, y, …): the matrix and its determinant (0 ⇒ functionally dependent)."""
    vs = syms(vars)
    fs = [ex(f, tuple(v.name for v in vs) + ("x", "y", "z")) for f in funcs]
    J = sp.Matrix([[sp.diff(f, v) for v in vs] for f in fs])
    det = sp.simplify(J.det())
    return Result(matrix=J, determinant=det, functionally_dependent=det == 0)


# --------------------------------------------------------------------------- extrema

def extrema(f, vars=None):
    """Stationary points and their nature (rt − s² test for two variables, Hessian in general)."""
    e = ex(f)
    vs = syms(vars) if vars else tuple(s for s in sorted(e.free_symbols, key=lambda s: s.name)
                                       if s.name in "xyzt")
    byname = {s.name: s for s in e.free_symbols}
    vs = tuple(byname.get(v.name, v) for v in vs)
    grad = [sp.diff(e, v) for v in vs]
    sols = sp.solve(grad, vs, dict=True)
    H = sp.hessian(e, vs)
    table = Table(["point", "f", "test", "nature"])
    pts = []
    for s in sols:
        if any(not sp.sympify(v).is_real for v in s.values() if sp.sympify(v).is_real is not None) or \
                any(sp.sympify(v).is_real is False for v in s.values()):
            continue
        pt = tuple(sp.simplify(s.get(v, v)) for v in vs)
        Hp = H.subs(s)
        if len(vs) == 2:
            r, s_, t = Hp[0, 0], Hp[0, 1], Hp[1, 1]
            D = sp.simplify(r * t - s_**2)
            test = f"rt − s² = {D}, r = {r}"
            if D > 0:
                nature = "maximum" if r < 0 else "minimum"
            elif D < 0:
                nature = "saddle point"
            else:
                nature = "inconclusive (needs further investigation)"
        else:
            ev = [sp.N(v) for v in Hp.eigenvals(multiple=True)]
            test = "Hessian eigenvalues " + ", ".join(f"{float(v):.4g}" for v in ev)
            if all(v > 0 for v in ev):
                nature = "minimum"
            elif all(v < 0 for v in ev):
                nature = "maximum"
            elif any(v > 0 for v in ev) and any(v < 0 for v in ev):
                nature = "saddle point"
            else:
                nature = "inconclusive"
        val = sp.simplify(e.subs(s))
        table.add(pt, val, test, nature)
        pts.append(Result(point=pt, value=val, nature=nature))
    return Result(gradient=grad, hessian=H, table=table, points=pts)


def lagrange_multipliers(f, constraints, vars=None):
    """Extreme values of f subject to g = 0 (one or more constraints)."""
    e = ex(f)
    cons = [ex(c) for c in ([constraints] if isinstance(constraints, str) else constraints)]
    allsyms = set(e.free_symbols).union(*[c.free_symbols for c in cons])
    byname = {s.name: s for s in allsyms}
    vs = tuple(byname.get(v.name, v) for v in syms(vars)) if vars else \
        tuple(sorted((s for s in allsyms if s.name in "xyzt"), key=lambda s: s.name))
    lams = sp.symbols(f"lamda1:{len(cons) + 1}") if len(cons) > 1 else (sp.Symbol("lamda"),)
    L = e - sum(l * c for l, c in zip(lams, cons))
    eqs = [sp.diff(L, v) for v in vs] + cons
    sols = sp.solve(eqs, list(vs) + list(lams), dict=True)
    table = Table(["point", "λ", "f"])
    vals = []
    for s in sols:
        if any(sp.sympify(s.get(v, 0)).is_real is False for v in vs):
            continue
        pt = tuple(sp.simplify(s.get(v, v)) for v in vs)
        val = sp.simplify(e.subs(s))
        lv = tuple(sp.simplify(s.get(l, l)) for l in lams)
        table.add(pt, lv[0] if len(lv) == 1 else lv, val)
        vals.append((val, pt))
    out = Result(lagrangian=L, equations=eqs, table=table)
    numeric = [(v, p) for v, p in vals if v.is_number]
    if numeric:
        out["max"] = max(numeric, key=lambda vp: float(vp[0]))
        out["min"] = min(numeric, key=lambda vp: float(vp[0]))
    return out


# --------------------------------------------------------------------------- integrals

def integral(f, *lims, numeric=False):
    """Definite, indefinite or multiple integral. ``integral("x^2")`` is indefinite."""
    e = ex(f)
    if not lims:
        return sp.integrate(e, free_var(e))
    L = limits(list(lims))
    if numeric:
        return float(sp.Integral(e, *L).evalf())
    val = sp.simplify(sp.integrate(e, *L))
    return val


def improper(f, a, b, var=None):
    """Improper integral and whether it converges."""
    e = ex(f)
    x = sym(var) if var else free_var(e)
    val = sp.integrate(e, (x, ex(a), ex(b)))
    conv = not (val.has(sp.oo, -sp.oo, sp.zoo, sp.nan) or isinstance(val, sp.Integral))
    return Result(value=sp.simplify(val), converges=conv)


def beta(m, n):
    """β(m, n) = Γ(m)Γ(n)/Γ(m + n)."""
    m, n = ex(m), ex(n)
    return Result(value=sp.simplify(sp.gamma(m) * sp.gamma(n) / sp.gamma(m + n)),
                  gamma_form=f"Γ({m})Γ({n})/Γ({m + n})",
                  integral=sp.Integral(sym("x") ** (m - 1) * (1 - sym("x")) ** (n - 1), (sym("x"), 0, 1)))


def gamma(n):
    n = ex(n)
    return Result(value=sp.simplify(sp.gamma(n)),
                  integral=sp.Integral(sp.exp(-sym("x")) * sym("x") ** (n - 1), (sym("x"), 0, sp.oo)))


def wallis(p, q=0):
    """∫₀^{π/2} sinᵖθ cosᵠθ dθ = ½ β((p+1)/2, (q+1)/2)."""
    p, q = ex(p), ex(q)
    return sp.simplify(sp.Rational(1, 2) * sp.gamma((p + 1) / 2) * sp.gamma((q + 1) / 2) / sp.gamma((p + q + 2) / 2))


def change_order(f, inner, outer):
    """Change the order of a double integral.

    ``change_order("x y", ("y", "x^2", "2 - x"), ("x", 0, 1))`` returns the equivalent
    dx dy form (split into strips where needed) and both values.
    """
    e = ex(f)
    (y, g1, g2), = limits([inner])
    (x, a, b), = limits([outer])
    xs = np.linspace(float(a), float(b), 4001)
    lo_f, hi_f = sp.lambdify(x, g1, "numpy"), sp.lambdify(x, g2, "numpy")
    lo = np.broadcast_to(lo_f(xs), xs.shape).astype(float)
    hi = np.broadcast_to(hi_f(xs), xs.shape).astype(float)
    # candidate y breakpoints: ends of each boundary curve and their extrema
    ys = {float(lo.min()), float(hi.max()), float(lo[0]), float(lo[-1]), float(hi[0]), float(hi[-1])}
    for g in (g1, g2):
        for c in _roots_in(sp.diff(g, x), x, a, b) if g.has(x) else []:
            ys.add(float(g.subs(x, c)))
    ys = sorted(v for v in ys)
    ys = [v for i, v in enumerate(ys) if i == 0 or v - ys[i - 1] > 1e-9]
    pieces = []
    for y0, y1 in zip(ys, ys[1:]):
        ym = (y0 + y1) / 2
        inside = (lo <= ym) & (ym <= hi)
        if not inside.any():
            continue
        xl, xr = xs[inside][0], xs[inside][-1]
        left = _boundary(xl, ym, x, y, a, b, g1, g2)
        right = _boundary(xr, ym, x, y, a, b, g1, g2)
        pieces.append((x, left, right, y, sp.nsimplify(y0, [sp.pi]), sp.nsimplify(y1, [sp.pi])))
    new = sum(sp.integrate(e, (x, l, r), (y, c, d)) for x, l, r, y, c, d in pieces)
    orig = sp.integrate(e, (y, g1, g2), (x, a, b))
    desc = " + ".join(f"∫[{y}={c}..{d}] ∫[{x}={sp.sstr(l)}..{sp.sstr(r)}]" for x, l, r, y, c, d in pieces)
    return Result(original=sp.Integral(e, (y, g1, g2), (x, a, b)),
                  changed=[sp.Integral(e, (x, l, r), (y, c, d)) for x, l, r, y, c, d in pieces],
                  regions=desc, value_original=sp.simplify(orig), value_changed=sp.simplify(new),
                  agree=sp.simplify(orig - new) == 0)


def _boundary(xv, yv, x, y, a, b, g1, g2):
    """Which boundary curve passes through (xv, yv): x = a/b, or y = g(x) solved for x."""
    tol = 1e-3 * (float(b) - float(a) + 1)
    if abs(xv - float(a)) < tol:
        return a
    if abs(xv - float(b)) < tol:
        return b
    best = None
    for g in (g1, g2):
        try:
            sols = sp.solve(sp.Eq(g, y), x)
        except Exception:
            continue
        for s in sols:
            try:
                val = complex(s.subs(y, yv))
            except TypeError:
                continue
            if abs(val.imag) < 1e-9 and abs(val.real - xv) < 10 * tol:
                cand = sp.simplify(s)
                if best is None or abs(val.real - xv) < best[0]:
                    best = (abs(val.real - xv), cand)
    if best is None:
        raise ValueError("couldn't invert a boundary curve; split the region by hand")
    return best[1]


_TRANSFORMS = {
    "polar": (("r", "theta"), lambda r, th: (r * sp.cos(th), r * sp.sin(th)), lambda r, th: r),
    "cylindrical": (("r", "theta", "z"), lambda r, th, z: (r * sp.cos(th), r * sp.sin(th), z),
                    lambda r, th, z: r),
    "spherical": (("r", "theta", "phi"),
                  lambda r, th, ph: (r * sp.sin(th) * sp.cos(ph), r * sp.sin(th) * sp.sin(ph), r * sp.cos(th)),
                  lambda r, th, ph: r**2 * sp.sin(th)),
}


def change_variables(f, *new_limits, to="polar"):
    """Integrate after switching to polar / cylindrical / spherical coordinates.

    Spherical uses x = r sinθ cosφ, y = r sinθ sinφ, z = r cosθ (|J| = r² sinθ).
    ``change_variables("x^2 + y^2", ("r", 0, "a"), ("theta", 0, "2pi"), to="polar")``
    """
    names, mapping, jac = _TRANSFORMS[to]
    new = syms(names)
    e = ex(f)
    xyz = syms("x y z")[:len(new)]
    integrand = sp.simplify(e.subs(dict(zip(xyz, mapping(*new))), simultaneous=True) * jac(*new))
    out = Result(jacobian=jac(*new), integrand=integrand)
    if new_limits:
        L = limits(list(new_limits), names + ("x", "y", "z", "a", "b"))
        out["value"] = sp.simplify(sp.integrate(integrand, *L))
    return out


def area(*lims):
    """Area of a plane region: ∬ dA. Limits innermost first, e.g. ("y", "x^2", "x"), ("x", 0, 1).
    In polar, give ("r", ...), ("theta", ...) and the Jacobian r is included."""
    L = limits(list(lims), ("x", "y", "r", "theta"))
    J = L[0][0] if L[0][0].name == "r" else 1
    return sp.simplify(sp.integrate(J, *L))


def volume(*lims, height=None):
    """Volume: ∭ dV over the limits, or ∬ height dA if ``height`` is given."""
    L = limits(list(lims), ("x", "y", "z", "r", "theta", "phi"))
    integrand = ex(height) if height is not None else 1
    return sp.simplify(sp.integrate(integrand, *L))


def mass(*lims, density=1):
    L = limits(list(lims))
    return sp.simplify(sp.integrate(ex(density), *L))


def centroid(*lims, density=1):
    """Centre of gravity (x̄, ȳ[, z̄]) of a lamina/solid with the given density."""
    L = limits(list(lims))
    rho = ex(density)
    M = sp.integrate(rho, *L)
    coords = [lim[0] for lim in L]
    coords = sorted(coords, key=lambda s: s.name)
    return Result(mass=sp.simplify(M),
                  centroid=tuple(sp.simplify(sp.integrate(c * rho, *L) / M) for c in coords))


def moment_of_inertia(*lims, axis="x", density=1):
    """Moment of inertia about the x/y/z axis or the origin ("origin" = polar MI)."""
    L = limits(list(lims))
    rho = ex(density)
    x, y, z = syms("x y z")
    dims = {lim[0].name for lim in L}
    r2 = {"x": y**2 + (z**2 if "z" in dims else 0),
          "y": x**2 + (z**2 if "z" in dims else 0),
          "z": x**2 + y**2,
          "origin": x**2 + y**2 + (z**2 if "z" in dims else 0)}[axis]
    return sp.simplify(sp.integrate(r2 * rho, *L))

###############################################################################
# transforms
###############################################################################
# Laplace, Fourier (series and transforms) and Z transforms.
#
# Laplace inputs may use ``u(t - a)`` / ``H(t - a)`` for the unit step and
# ``delta(t - a)`` for the Dirac delta. Piecewise functions are lists of
# ``(expression, a, b)`` pieces: ``[("x", "-pi", 0), ("pi - x", 0, "pi")]``.

_T, _S = sp.Symbol("t", positive=True), sp.Symbol("s", positive=True)
_STEP = {"u": sp.Heaviside, "H": sp.Heaviside, "step": sp.Heaviside, "delta": sp.DiracDelta,
         "dirac": sp.DiracDelta}


def _lex(f, vars=("t", "s")):
    """Laplace-domain parsing: t is positive, u/H are unit steps, delta is Dirac."""
    e = ex(f, vars, extra=_STEP)
    return e.xreplace({s: _T for s in e.free_symbols if s.name == "t"}) \
            .xreplace({s: _S for s in e.free_symbols if s.name == "s"})


# --------------------------------------------------------------------------- Laplace

def laplace(f):
    """L{f(t)} = F(s). ``laplace("t^2 e^(-3t) + u(t - 2) sin t")``"""
    F = sp.laplace_transform(_lex(f), _T, _S, noconds=True)
    return _tidy(F, _S)


def _tidy(e, v):
    """Pick the most textbook-looking of a few equivalent forms."""
    def cost(c):
        trig_pow = sum(1 for p in c.atoms(sp.Pow) if p.base.func in (sp.sin, sp.cos))
        return sp.count_ops(c) + 10 * trig_pow
    def best(f):
        simp = sp.simplify(f)
        return min([simp, sp.factor(simp), sp.expand(simp)], key=cost)
    return _at_unit_rate(best, e, v)


_MAX_EXP_DEGREE = 40


def _at_unit_rate(simplify, e, v):
    """``simplify(e)``, but quick when e holds fast exponentials such as e^(−5000 v).

    SymPy factors e^(−5000 v) as the 5000th power of e^v, which takes minutes. So the rates' common
    factor is moved into v first (−5000 and −20000 become −1 and −4) and put back afterwards. Rates
    that still differ too much (−1 and −5003) leave e as its plain expanded sum.
    """
    rates = []
    for a in e.atoms(sp.exp, sp.sinh, sp.cosh, sp.tanh, sp.coth):
        for term in sp.Add.make_args(sp.expand(a.args[0])):
            k = term.diff(v)
            if k != 0 and not k.has(v):
                c = k.as_coeff_Mul()[0]
                if c.is_Rational:
                    rates.append(abs(c))
    if not rates:
        return simplify(e)
    den = sp.ilcm(1, *(c.q for c in rates))
    if max(rates) * den <= _MAX_EXP_DEGREE:          # the degree SymPy would see
        return simplify(e)
    unit = sp.Rational(sp.igcd(0, *(c * den for c in rates)), den)
    if max(rates) / unit > _MAX_EXP_DEGREE:
        return sp.expand(e)
    return simplify(sp.expand(e.subs(v, v / unit))).subs(v, unit * v)


def _repeated_pair(term):
    """L⁻¹ of (αs + β)/(s² + bs + c)^m for m ≥ 2 and complex poles; None for any other term.

    With a = b/2 and w² = c − a², gₘ = L⁻¹{1/(s² + w²)^m} and hₘ = L⁻¹{s/(s² + w²)^m} follow from
    differentiating in s:  hₘ = t gₘ₋₁/(2(m−1)),  gₘ = [(2m−3) gₘ₋₁ − t hₘ₋₁]/(2(m−1)w²).
    """
    n, d = sp.fraction(sp.together(term))
    if not d.is_polynomial(_S) or d.free_symbols - {_S}:
        return None
    k, factors = sp.factor_list(d, _S)
    if len(factors) != 1 or factors[0][1] < 2 or sp.degree(factors[0][0], _S) != 2:
        return None
    (q, m), = factors
    lead, b, c = sp.Poly(q, _S).all_coeffs()
    a = b / lead / 2
    w2 = c / lead - a ** 2
    if not w2.is_positive or sp.degree(n, _S) > 1:
        return None
    w = sp.sqrt(w2)
    g, h = sp.sin(w * _T) / w, sp.cos(w * _T)
    for j in range(2, m + 1):
        g, h = ((2 * j - 3) * g - _T * h) / (2 * (j - 1) * w2), _T * g / (2 * (j - 1))
    alpha, beta = n.coeff(_S, 1), n.subs(_S, 0)
    return sp.exp(-a * _T) * sp.expand((alpha * h + (beta - a * alpha) * g) / (k * lead ** m))


def _inverse_repeated(F):
    """L⁻¹ of a rational F(s), or of delayed ones e^(−as) F(s), that has repeated complex poles. None otherwise.

    SymPy's own transform takes fractional powers of e^(iwt) for these, which is wrong once wt passes π.
    """
    delays = {a: sp.Dummy() for a in F.atoms(sp.exp) if a.has(_S)}
    E = F.xreplace(delays)
    n, d = sp.fraction(sp.together(E))
    if not E.is_rational_function(_S) or any(not a.args[0].is_polynomial(_S) for a in delays):
        return None
    under = 0                                         # e^(as) may also be written in the denominator
    if delays and d.has(*delays.values()):
        k, factors = sp.factor_list(d, _S, *delays.values())
        d = k
        for q, m in factors:
            a = next((a for a, x in delays.items() if x == q), None)
            if a is not None:
                under += m * a.args[0]
            elif q.has(*delays.values()):
                return None
            else:
                d *= q ** m
    if not any(m > 1 and sp.degree(q, _S) == 2 for q, m in sp.factor_list(d, _S)[1]):
        return None
    pieces = sp.Poly(n, *delays.values()).terms() if delays else [((), n)]
    out, found = 0, False
    for powers, c in pieces:
        rate = sp.expand(sum(p * a.args[0] for p, a in zip(powers, delays)) - under)
        wait = -rate.coeff(_S, 1)
        if sp.degree(rate, _S) > 1 or not wait.is_nonnegative:
            return None
        f = 0
        for term in sp.Add.make_args(sp.apart(c / d, _S)):
            g = _repeated_pair(term)
            found = found or g is not None
            f += g if g is not None else sp.inverse_laplace_transform(term, _S, _T).subs(sp.Heaviside(_T), 1)
        out += sp.exp(rate.coeff(_S, 0)) * (f.subs(_T, _T - wait) * sp.Heaviside(_T - wait) if wait else f)
    return out if found else None


def inverse_laplace(F):
    """L⁻¹{F(s)} = f(t), t > 0 (the Heaviside(t) factor is dropped)."""
    e = _lex(F)
    parts = sp.apart(e, _S) if e.is_rational_function(_S) else e
    f = _inverse_repeated(e)
    if f is None:
        f = sp.inverse_laplace_transform(parts, _S, _T)
    f = f.subs(sp.Heaviside(_T), 1)
    def cost(c):
        trig_pow = sum(1 for p in c.atoms(sp.Pow) if p.base.func in (sp.sin, sp.cos))
        return sp.count_ops(c) + 10 * trig_pow
    ex_ = sp.expand(f)
    simp = _tidy(f, _T)
    return ex_ if cost(ex_) <= 1.6 * cost(simp) and not ex_.has(sp.Heaviside) else simp


def laplace_periodic(f, period):
    """Laplace transform of a periodic function, given on one period [0, T].

    ``laplace_periodic([("1", 0, "a"), ("-1", "a", "2a")], "2a")`` (square wave)
    """
    T = _lex(period)
    pieces = f if isinstance(f, list) else [(f, 0, period)]
    body = sum(sp.integrate(sp.exp(-_S * _T) * _lex(e), (_T, _lex(a), _lex(b)), conds="none")
               for e, a, b in pieces)
    raw = sp.simplify(body / (1 - sp.exp(-_S * T)))
    F = min([_tidy(raw, _S), sp.simplify(raw.rewrite(sp.tanh))], key=sp.count_ops)
    return Result(transform=F, formula="F(s) = 1/(1 − e^(−sT)) ∫₀ᵀ e^(−st) f(t) dt")


def convolution(f, g):
    """(f * g)(t) = ∫₀ᵗ f(u) g(t − u) du, and its Laplace transform F(s)G(s)."""
    u = sp.Symbol("u", positive=True)
    F, G = _lex(f), _lex(g)
    conv = sp.simplify(sp.integrate(F.subs(_T, u) * G.subs(_T, _T - u), (u, 0, _T)))
    return Result(convolution=conv, transform=sp.simplify(laplace(F) * laplace(G)))


def solve_laplace(ode, ics=None):
    """Solve a constant-coefficient linear ODE by Laplace transforms, showing the steps.

    ``solve_laplace("y'' + 4y' + 3y = e^(-t)", "y(0)=1, y'(0)=1")``
    """
    if isinstance(ode, str):
        p = parse_text(ode, vars=["t"], extra=_STEP)
        lhs, rhs, f, ctx = p.lhs, p.rhs, p.func, p.ctx
    elif isinstance(ode, ODE):
        lhs, rhs, f, ctx = ode.lhs, ode.rhs, ode.func, ode._ctx
    else:
        raise TypeError("pass an ODE or a string")
    t = f.args[0]
    expr = sp.expand(lhs - rhs)
    n = max((sum(c for _, c in d.variable_count) for d in expr.atoms(sp.Derivative)), default=0)
    Ds = sp.symbols(f"_D0:{n + 1}")
    for k in range(n, 0, -1):
        expr = expr.subs(sp.Derivative(f, (t, k)), Ds[k])
    expr = expr.subs(f, Ds[0])
    coeffs = [expr.coeff(D) for D in Ds]
    if any(c.has(t) for c in coeffs):
        raise ValueError("the Laplace method here needs constant coefficients")
    forcing = -(expr - sum(c * D for c, D in zip(coeffs, Ds)))
    conds = {order: val for order, point, val in parse_conditions(ics, ctx)} if ics else {}
    y0 = [conds.get(k, sp.Symbol(f"y{k}0")) for k in range(n)]
    Y = sp.Symbol("Y")
    transformed = 0
    for k, c in enumerate(coeffs):
        Lk = _S**k * Y - sum(_S ** (k - 1 - j) * y0[j] for j in range(k))
        transformed += c * Lk
    Fs = laplace(forcing.xreplace({t: _T}))
    eqn = sp.Eq(sp.expand(transformed), Fs)
    Ysol = sp.solve(eqn, Y)[0]
    Ysol = sp.apart(sp.together(Ysol), _S) if sp.together(Ysol).is_rational_function(_S) else Ysol
    y = inverse_laplace(Ysol)
    return Result(transformed_equation=eqn, Y_s=Ysol, solution=sp.Eq(sp.Function(f.func.__name__)(_T), y))


# --------------------------------------------------------------------------- Fourier series

def _pieces(f, interval, var):
    x = sym(var)
    if isinstance(f, list):
        ps = [(ex(e, (var,)), ex(a, (var,)), ex(b, (var,))) for e, a, b in f]
    else:
        a, b = (ex(v, (var,)) for v in interval)
        ps = [(ex(f, (var,)), a, b)]
    return x, ps


def _coef(ps, x, kernel, scale):
    total = 0
    for e, a, b in ps:
        total += sp.integrate(e * kernel, (x, a, b))
    return sp.simplify(scale * total)


def _make_plot(x, ps, partial, a, b, title):
    def plot(periods=2, show=True, save=None):
        plt = _plt()
        A, B = float(a), float(b)
        L = B - A
        xs = np.linspace(A - (periods - 1) / 2 * L, B + (periods - 1) / 2 * L, 2000)
        fx = np.full_like(xs, np.nan)
        for e, pa, pb in ps:
            g = sp.lambdify(x, e, "numpy")
            pa, pb = float(pa), float(pb)
            xr = (xs - A) % L + A
            mask = (xr >= pa) & (xr < pb)
            fx[mask] = np.broadcast_to(g(xr[mask]), xr[mask].shape)
        sx = np.broadcast_to(sp.lambdify(x, partial, "numpy")(xs), xs.shape)
        fig, ax = plt.subplots(figsize=(7, 4.4))
        ax.plot(xs, fx, color=INK_2, linewidth=1.5, label="f(x)")
        ax.plot(xs, sx, color=ACCENT, linewidth=2, label="partial sum")
        ax.legend(frameon=False, labelcolor=INK_2)
        ax.set_xlabel(x.name)
        _style(ax)
        return _finish(fig, ax, title, None, show, save)
    return plot


def fourier_series(f, interval=("-pi", "pi"), terms=5, var="x"):
    """Full-range Fourier series over an interval of length 2L.

    f(x) ~ a₀/2 + Σ aₙ cos(nπx/L) + bₙ sin(nπx/L)
    Returns general aₙ, bₙ (n = 1, 2, …), the partial sum, and ``.plot()``.
    """
    x, ps = _pieces(f, interval, var)
    a = min(p[1] for p in ps)
    b = max(p[2] for p in ps)
    L = (b - a) / 2
    n = sp.Symbol("n", integer=True, positive=True)
    a0 = _coef(ps, x, 1, 1 / L)
    an = _coef(ps, x, sp.cos(n * sp.pi * x / L), 1 / L)
    bn = _coef(ps, x, sp.sin(n * sp.pi * x / L), 1 / L)
    partial = a0 / 2
    table = Table(["n", "aₙ", "bₙ"])
    for k in range(1, terms + 1):
        ak = _at(an, n, k, ps, x, sp.cos(k * sp.pi * x / L), 1 / L)
        bk = _at(bn, n, k, ps, x, sp.sin(k * sp.pi * x / L), 1 / L)
        table.add(k, ak, bk)
        partial += ak * sp.cos(k * sp.pi * x / L) + bk * sp.sin(k * sp.pi * x / L)
    return Result(a0=a0, an=an, bn=bn, table=table, partial_sum=partial,
                  series=a0 / 2 + sp.Sum(an * sp.cos(n * sp.pi * x / L) + bn * sp.sin(n * sp.pi * x / L), (n, 1, sp.oo)),
                  plot=_make_plot(x, ps, partial, a, b, "Fourier series"))


def _at(general, n, k, ps, x, kernel, scale):
    v = general.subs(n, k) if not isinstance(general, sp.Piecewise) else general.subs(n, k)
    v = sp.simplify(v)
    if v.has(sp.nan, sp.zoo, sp.oo) or isinstance(v, sp.Piecewise):
        v = _coef(ps, x, kernel, scale)
    return v


def half_range_series(f, L="pi", kind="sine", terms=5, var="x"):
    """Half-range sine or cosine series of f on (0, L)."""
    x, ps = _pieces(f, (0, L), var)
    Lv = max(p[2] for p in ps)
    n = sp.Symbol("n", integer=True, positive=True)
    table = Table(["n", "bₙ" if kind == "sine" else "aₙ"])
    if kind == "sine":
        bn = _coef(ps, x, sp.sin(n * sp.pi * x / Lv), 2 / Lv)
        partial = 0
        for k in range(1, terms + 1):
            bk = _at(bn, n, k, ps, x, sp.sin(k * sp.pi * x / Lv), 2 / Lv)
            table.add(k, bk)
            partial += bk * sp.sin(k * sp.pi * x / Lv)
        series = sp.Sum(bn * sp.sin(n * sp.pi * x / Lv), (n, 1, sp.oo))
        out = Result(bn=bn)
    else:
        a0 = _coef(ps, x, 1, 2 / Lv)
        an = _coef(ps, x, sp.cos(n * sp.pi * x / Lv), 2 / Lv)
        partial = a0 / 2
        for k in range(1, terms + 1):
            ak = _at(an, n, k, ps, x, sp.cos(k * sp.pi * x / Lv), 2 / Lv)
            table.add(k, ak)
            partial += ak * sp.cos(k * sp.pi * x / Lv)
        series = a0 / 2 + sp.Sum(an * sp.cos(n * sp.pi * x / Lv), (n, 1, sp.oo))
        out = Result(a0=a0, an=an)
    if kind == "sine":
        ext = [(-e.subs(x, -x), -b, -a) for e, a, b in ps] + ps
    else:
        ext = [(e.subs(x, -x), -b, -a) for e, a, b in ps] + ps
    out.update(table=table, partial_sum=partial, series=series,
               plot=_make_plot(x, ext, partial, -Lv, Lv, f"half-range {kind} series"))
    return out


def harmonic_analysis(x, y, harmonics=3, period=None, degrees=False):
    """Fourier coefficients from tabulated values (one period, equally spaced).

    a₀ = 2/N Σy,  aₖ = 2/N Σ y cos(kωx),  bₖ = 2/N Σ y sin(kωx)
    """
    xs = np.asarray([num(v) for v in x], dtype=float)
    ys = np.asarray([num(v) for v in y], dtype=float)
    if degrees:
        xs = np.radians(xs)
        period = 2 * np.pi if period is None else np.radians(num(period))
    T = num(period) if period is not None else 2 * np.pi
    if np.isclose(xs[-1] - xs[0], T):
        xs, ys = xs[:-1], ys[:-1]
    N = len(xs)
    w = 2 * np.pi / T
    a0 = 2 / N * ys.sum()
    table = Table(["k", "aₖ", "bₖ", "amplitude"])
    for k in range(1, harmonics + 1):
        ak = 2 / N * (ys * np.cos(k * w * xs)).sum()
        bk = 2 / N * (ys * np.sin(k * w * xs)).sum()
        table.add(k, round(ak, 6), round(bk, 6), round(float(np.hypot(ak, bk)), 6))
    return Result(a0=round(a0, 6), table=table, note="f(x) ≈ a₀/2 + Σ aₖ cos kωx + bₖ sin kωx")


def parseval(f, interval=("-pi", "pi"), var="x", terms=200):
    """Parseval's identity for a Fourier series: (1/L)∫f² = a₀²/2 + Σ(aₙ² + bₙ²)."""
    fs = fourier_series(f, interval, terms=1, var=var)
    x, ps = _pieces(f, interval, var)
    a = min(p[1] for p in ps)
    b = max(p[2] for p in ps)
    L = (b - a) / 2
    lhs = sp.simplify(sum(sp.integrate(e**2, (x, pa, pb)) for e, pa, pb in ps) / L)
    n = sp.Symbol("n", integer=True, positive=True)
    total = sp.Sum(sp.simplify(fs.an**2 + fs.bn**2), (n, 1, sp.oo))
    try:
        rhs = sp.simplify(fs.a0**2 / 2 + total.doit())
    except Exception:
        rhs = fs.a0**2 / 2 + total
    approx = float(fs.a0**2 / 2) + sum(float((fs.an**2 + fs.bn**2).subs(n, k)) for k in range(1, terms + 1))
    return Result(lhs=lhs, rhs=rhs, lhs_value=float(lhs), rhs_partial=approx)


# --------------------------------------------------------------------------- Fourier transforms

def fourier_transform(f, kind="complex", var="x", s="s"):
    """Fourier transform with the engineering-maths convention.

    complex: F(s) = ∫₋∞^∞ f(x) e^{isx} dx
    sine:    Fₛ(s) = ∫₀^∞ f(x) sin(sx) dx
    cosine:  F_c(s) = ∫₀^∞ f(x) cos(sx) dx
    f may be a piece list: ``fourier_transform([("1", "-a", "a")])``.
    """
    S = sp.Symbol(s, real=True)
    if isinstance(f, list):
        x, ps = _pieces(f, None, var)
    else:
        x = sym(var)
        lo = -sp.oo if kind == "complex" else 0
        ps = [(ex(f, (var,)), lo, sp.oo)]
    kernel = {"complex": sp.exp(sp.I * S * x), "sine": sp.sin(S * x), "cosine": sp.cos(S * x)}[kind]
    total = 0
    for e, a, b in ps:
        e2 = e.rewrite(sp.Piecewise) if e.has(sp.Abs) else e
        if e.has(sp.Abs) and a == -sp.oo and b == sp.oo:
            arg = e.atoms(sp.Abs).pop().args[0]
            total += sp.integrate((e.subs(sp.Abs(arg), -arg) * kernel), (x, -sp.oo, 0), conds="none")
            total += sp.integrate((e.subs(sp.Abs(arg), arg) * kernel), (x, 0, sp.oo), conds="none")
        else:
            total += sp.integrate(e2 * kernel, (x, a, b), conds="none")
    F = sp.simplify(total.rewrite(sp.sin) if kind == "complex" else total)
    return sp.simplify(F)


def inverse_fourier_transform(F, kind="complex", var="x", s="s"):
    """f(x) = 1/2π ∫ F(s) e^{−isx} ds, or (2/π)∫₀^∞ Fₛ sin(sx) ds / F_c cos(sx) ds."""
    S = sp.Symbol(s, real=True)
    x = sp.Symbol(var, real=True)
    e = ex(F, (s,)).xreplace({v: S for v in ex(F, (s,)).free_symbols if v.name == s})
    if kind == "complex":
        val = sp.integrate(e * sp.exp(-sp.I * S * x), (S, -sp.oo, sp.oo), conds="none") / (2 * sp.pi)
    else:
        k = sp.sin(S * x) if kind == "sine" else sp.cos(S * x)
        val = 2 / sp.pi * sp.integrate(e * k, (S, 0, sp.oo), conds="none")
    return sp.simplify(val)


# --------------------------------------------------------------------------- Z transform

_N = sp.Symbol("n", integer=True, nonnegative=True)
_Z = sp.Symbol("z")


def _zterm(term):
    """Z{c · nᵏ · Bⁿ · [cos|sin](αn)} via the table and (−z d/dz)ᵏ for the nᵏ factor."""
    c, g = term.as_independent(_N, as_Add=False)
    k, B, trig = 0, sp.Integer(1), None
    for fac in sp.Mul.make_args(g):
        if fac == _N:
            k += 1
        elif fac.is_Pow and fac.base == _N and fac.exp.is_Integer and fac.exp > 0:
            k += int(fac.exp)
        elif isinstance(fac, (sp.cos, sp.sin)) and trig is None:
            P = sp.Poly(sp.expand(fac.args[0]), _N) if sp.expand(fac.args[0]).is_polynomial(_N) else None
            if P is None or P.degree() != 1 or P.all_coeffs()[1] != 0:
                return None
            trig = (type(fac), P.all_coeffs()[0])
        elif isinstance(fac, sp.exp) or fac.is_Pow:
            base, expo = (sp.E, fac.args[0]) if isinstance(fac, sp.exp) else (fac.base, fac.exp)
            P = sp.Poly(sp.expand(expo), _N) if sp.expand(expo).is_polynomial(_N) else None
            if P is None or P.degree() != 1:
                return None
            alpha, beta = P.all_coeffs()
            B *= base**alpha
            c *= base**beta
        else:
            return None
    if trig is None:
        G = _Z / (_Z - B)
    else:
        kind, a = trig
        den = _Z**2 - 2 * B * _Z * sp.cos(a) + B**2
        G = _Z * (_Z - B * sp.cos(a)) / den if kind is sp.cos else B * _Z * sp.sin(a) / den
    for _ in range(k):
        G = -_Z * sp.diff(G, _Z)
    return c * G


def z_transform(f):
    """Z{f(n)} = Σₙ₌₀^∞ f(n) z⁻ⁿ. Handles sums of c·nᵏ·aⁿ, sin/cos(an), steps and deltas."""
    e = ex(f, ("n", "z"), extra={"u": sp.Heaviside, "H": sp.Heaviside,
                                   "delta": lambda a: sp.KroneckerDelta(a, 0)})
    e = e.xreplace({s: _N for s in e.free_symbols if s.name == "n"})
    e = e.subs(sp.Heaviside(_N), 1)
    return _z_of(e)


def _z_of(e):
    total = 0
    for term in sp.Add.make_args(sp.expand(e)):
        steps = [h for h in term.atoms(sp.Heaviside) if h.args[0].has(_N)]
        if steps:
            h = steps[0]
            k = -(h.args[0] - _N)
            total += _Z ** (-k) * _z_of(sp.expand((term / h).subs(_N, _N + k)))
            continue
        total += _z_simple(term)
    out = sp.factor(sp.simplify(total))
    return out if sp.count_ops(out) <= sp.count_ops(sp.simplify(total)) else sp.simplify(total)


def _z_simple(e):
    total = 0
    direct = [_zterm(t) for t in sp.Add.make_args(sp.expand(e))]
    if all(d is not None for d in direct):
        return sp.Add(*direct)
    for term in sp.Add.make_args(sp.expand(e.rewrite(sp.exp))):
        deltas = [d for d in term.atoms(sp.KroneckerDelta)]
        if deltas:
            d = deltas[0]
            shift = sp.solve(d.args[0] - d.args[1], _N)[0]
            total += (term / d).subs(_N, shift) * _Z ** (-shift)
            continue
        z = _zterm(term)
        if z is None:
            s = sp.summation(term * _Z ** (-_N), (_N, 0, sp.oo))
            z = s.args[0][0] if isinstance(s, sp.Piecewise) else s
        total += z
    return total


def inverse_z(F):
    """Inverse Z transform via residues: f(n) = Σ Res[F(z) zⁿ⁻¹] (valid for n ≥ 1;
    f(0) is computed separately as lim_{z→∞} F(z))."""
    e = ex(F, ("z", "n"))
    e = e.xreplace({s: _Z for s in e.free_symbols if s.name == "z"})
    n = sp.Symbol("n", integer=True, positive=True)
    G = sp.together(e * _Z ** (n - 1))
    den = sp.denom(sp.together(e))
    poles = sp.roots(sp.Poly(den, _Z))
    total = 0
    for p, m in poles.items():
        h = sp.simplify(G * (_Z - p) ** m)
        r = sp.diff(h, _Z, m - 1).subs(_Z, p) / sp.factorial(m - 1)
        total += r
    f = sp.simplify(total)
    f0 = sp.limit(e, _Z, sp.oo)
    return Result(f_n=f, f_0=f0, note="f(n) valid for n ≥ 1; f(0) given separately" if
                  sp.simplify(f.subs(n, 0) - f0) != 0 else "valid for n ≥ 0")

###############################################################################
# vector
###############################################################################
# Vector calculus in Cartesian x, y, z.
#
# Fields are strings like ``"[x^2 y, y z, x z]"`` or 3-tuples; scalar point functions
# are plain expressions. Curves/surfaces are parametric: ``"[cos t, sin t, t]"``.

X, Y, Z = sp.symbols("x y z")
_V = ("x", "y", "z", "t", "u", "v", "r", "theta", "phi")


def _field(F):
    comps = _vector(F, _V)
    if len(comps) == 2:
        comps.append(sp.Integer(0))
    return sp.Matrix(comps)


def _scalar(phi):
    return ex(phi, _V)


def _point(p):
    return dict(zip((X, Y, Z), (ex(c) for c in (_vector(p) if isinstance(p, str) else p))))


def grad(phi, at=None):
    """∇φ (optionally evaluated at a point)."""
    f = _scalar(phi)
    g = sp.Matrix([sp.diff(f, v) for v in (X, Y, Z)])
    return list(g.subs(_point(at))) if at is not None else list(g)


def div(F, at=None):
    F = _field(F)
    d = sp.simplify(sum(sp.diff(F[i], v) for i, v in enumerate((X, Y, Z))))
    return d.subs(_point(at)) if at is not None else d


def curl(F, at=None):
    P, Q, R = _field(F)
    c = sp.Matrix([sp.diff(R, Y) - sp.diff(Q, Z), sp.diff(P, Z) - sp.diff(R, X), sp.diff(Q, X) - sp.diff(P, Y)])
    c = c.applyfunc(sp.simplify)
    return list(c.subs(_point(at))) if at is not None else list(c)


def laplacian(phi):
    f = _scalar(phi)
    return sp.simplify(sum(sp.diff(f, v, 2) for v in (X, Y, Z)))


def directional_derivative(phi, at, direction):
    """∇φ · â at a point, along ``direction`` (a vector, need not be unit)."""
    g = sp.Matrix(grad(phi, at))
    d = sp.Matrix([ex(c) for c in (_vector(direction) if isinstance(direction, str) else direction)])
    val = sp.simplify((g.T * d)[0] / d.norm())
    return Result(gradient=list(g), value=val, maximum=sp.simplify(g.norm()),
                  max_direction=list(g))


def unit_normal(surface, at):
    """Unit normal to the surface φ(x, y, z) = c at a point."""
    g = sp.Matrix(grad(surface, at))
    return [sp.simplify(c) for c in g / g.norm()]


def angle_between_surfaces(s1, s2, at):
    n1, n2 = sp.Matrix(grad(s1, at)), sp.Matrix(grad(s2, at))
    cos_t = sp.Abs(sp.simplify((n1.T * n2)[0] / (n1.norm() * n2.norm())))   # acute angle
    return Result(cos_theta=cos_t, angle=sp.acos(cos_t), degrees=float(sp.deg(sp.acos(cos_t))))


def is_solenoidal(F):
    return sp.simplify(div(F)) == 0


def is_irrotational(F):
    return all(sp.simplify(c) == 0 for c in curl(F))


def scalar_potential(F):
    """φ with ∇φ = F for an irrotational field."""
    if not is_irrotational(F):
        raise ValueError("curl F ≠ 0, so F has no scalar potential")
    P, Q, R = _field(F)
    phi = sp.integrate(P, X)
    phi += sp.integrate(sp.simplify(Q - sp.diff(phi, Y)), Y)
    phi += sp.integrate(sp.simplify(R - sp.diff(phi, Z)), Z)
    return sp.simplify(phi)


# --------------------------------------------------------------------------- integrals

def _curve(r, var):
    t = sym(var)
    comps = _vector(r, _V)
    if len(comps) == 2:
        comps.append(sp.Integer(0))
    return t, sp.Matrix(comps)


def line_integral(F, curve, t_range, *, var="t", scalar=False):
    """∫_C F·dr along r(t), t from a to b (or ∫_C φ ds with ``scalar=True``).

    ``curve`` may be a list of (curve, (a, b)) pieces for a path made of segments.
    """
    if isinstance(curve, list):
        return sp.simplify(sum(line_integral(F, c, rng, var=var, scalar=scalar) for c, rng in curve))
    t, r = _curve(curve, var)
    a, b = (ex(v, _V) for v in t_range)
    sub = dict(zip((X, Y, Z), r))
    dr = r.diff(t)
    if scalar:
        integrand = _scalar(F).subs(sub, simultaneous=True) * sp.sqrt(sum(c**2 for c in dr))
    else:
        Fv = _field(F).subs(sub, simultaneous=True)
        integrand = (Fv.T * dr)[0]
    return sp.simplify(sp.integrate(sp.simplify(integrand), (t, a, b)))


def surface_integral(F, surface, u_range, v_range, *, vars=("u", "v"), scalar=False, flip=False):
    """Flux ∬ F·n dS over r(u, v) (normal r_u × r_v; ``flip=True`` reverses it),
    or ∬ φ dS with ``scalar=True``. Ranges are innermost-last: v may depend on u."""
    u, v = sym(vars[0]), sym(vars[1])
    comps = _vector(surface, _V)
    r = sp.Matrix(comps)
    ru, rv = r.diff(u), r.diff(v)
    n = ru.cross(rv) * (-1 if flip else 1)
    sub = dict(zip((X, Y, Z), r))
    if scalar:
        integrand = _scalar(F).subs(sub, simultaneous=True) * sp.sqrt(sp.simplify(n.dot(n)))
    else:
        integrand = (_field(F).subs(sub, simultaneous=True).T * n)[0]
    ua, ub = (ex(e, _V) for e in u_range)
    va, vb = (ex(e, _V) for e in v_range)
    return sp.simplify(sp.integrate(sp.simplify(integrand), (v, va, vb), (u, ua, ub)))


def volume_integral(f, *lims):
    return sp.simplify(sp.integrate(_scalar(f), *limits(list(lims), _V)))


# --------------------------------------------------------------------------- theorems

def green(P, Q, region):
    """Verify Green's theorem: ∮(P dx + Q dy) = ∬(∂Q/∂x − ∂P/∂y) dx dy.

    ``region``: type-I limits ``[("y", g1(x), g2(x)), ("x", a, b)]``; the boundary is
    built automatically and traversed anticlockwise.
    """
    (y, g1, g2), (x, a, b) = limits(region, _V)
    p, q = _scalar(P), _scalar(Q)
    double = sp.simplify(sp.integrate(sp.diff(q, X) - sp.diff(p, Y), (Y, g1, g2), (X, a, b)))
    t = sp.Symbol("t")
    pieces = [
        (sp.Matrix([t, g1.subs(X, t), 0]), (a, b)),                 # lower curve, left → right
        (sp.Matrix([b, t, 0]), (g1.subs(X, b), g2.subs(X, b))),     # right edge, up
        (sp.Matrix([t, g2.subs(X, t), 0]), (b, a)),                 # upper curve, right → left
        (sp.Matrix([a, t, 0]), (g2.subs(X, a), g1.subs(X, a))),     # left edge, down
    ]
    Fv = sp.Matrix([p, q, 0])
    line = 0
    for r, (ta, tb) in pieces:
        sub = dict(zip((X, Y, Z), r))
        line += sp.integrate(sp.simplify((Fv.subs(sub, simultaneous=True).T * r.diff(t))[0]), (t, ta, tb))
    line = sp.simplify(line)
    return Result(line_integral=line, double_integral=double, verified=sp.simplify(line - double) == 0)


def _shape_surfaces(shape):
    """Closed surfaces as (r(u,v), u-range, v-range, flip) patches with outward normals."""
    kind = shape[0]
    u, v = sp.symbols("u v")
    if kind == "box":
        (x0, x1), (y0, y1), (z0, z1) = [tuple(ex(c) for c in rng) for rng in shape[1:4]]
        return [
            (sp.Matrix([x1, u, v]), (y0, y1), (z0, z1), False), (sp.Matrix([x0, u, v]), (y0, y1), (z0, z1), True),
            (sp.Matrix([v, y1, u]), (z0, z1), (x0, x1), False), (sp.Matrix([v, y0, u]), (z0, z1), (x0, x1), True),
            (sp.Matrix([u, v, z1]), (x0, x1), (y0, y1), False), (sp.Matrix([u, v, z0]), (x0, x1), (y0, y1), True),
        ]
    if kind == "sphere":
        a = ex(shape[1])
        return [(sp.Matrix([a * sp.sin(u) * sp.cos(v), a * sp.sin(u) * sp.sin(v), a * sp.cos(u)]),
                 (0, sp.pi), (0, 2 * sp.pi), False)]
    if kind == "cylinder":
        a, h = ex(shape[1]), ex(shape[2])
        return [(sp.Matrix([a * sp.cos(u), a * sp.sin(u), v]), (0, 2 * sp.pi), (0, h), False),
                (sp.Matrix([u * sp.cos(v), u * sp.sin(v), h]), (0, a), (0, 2 * sp.pi), False),
                (sp.Matrix([u * sp.cos(v), u * sp.sin(v), 0]), (0, a), (0, 2 * sp.pi), True)]
    raise ValueError("shape must be ('box', (x0,x1), (y0,y1), (z0,z1)), ('sphere', a) or ('cylinder', a, h)")


def _volume(shape, f):
    kind = shape[0]
    if kind == "box":
        (x0, x1), (y0, y1), (z0, z1) = [tuple(ex(c) for c in rng) for rng in shape[1:4]]
        return sp.integrate(f, (X, x0, x1), (Y, y0, y1), (Z, z0, z1))
    r, th, ph = sp.symbols("r theta phi", nonnegative=True)
    if kind == "sphere":
        a = ex(shape[1])
        g = f.subs({X: r * sp.sin(th) * sp.cos(ph), Y: r * sp.sin(th) * sp.sin(ph), Z: r * sp.cos(th)},
                   simultaneous=True)
        return sp.integrate(g * r**2 * sp.sin(th), (r, 0, a), (th, 0, sp.pi), (ph, 0, 2 * sp.pi))
    a, h = ex(shape[1]), ex(shape[2])
    g = f.subs({X: r * sp.cos(th), Y: r * sp.sin(th)}, simultaneous=True)
    return sp.integrate(g * r, (r, 0, a), (th, 0, 2 * sp.pi), (Z, 0, h))


def gauss(F, shape):
    """Verify the divergence theorem: ∯ F·n dS = ∭ ∇·F dV.

    shape: ``("box", (0, 1), (0, 1), (0, 1))``, ``("sphere", a)`` or ``("cylinder", a, h)``.
    """
    Fv = _field(F)
    u, v = sp.symbols("u v")
    flux = 0
    faces = []
    for r, ur, vr, flip in _shape_surfaces(shape):
        n = r.diff(u).cross(r.diff(v)) * (-1 if flip else 1)
        integrand = sp.simplify((Fv.subs(dict(zip((X, Y, Z), r)), simultaneous=True).T * n)[0])
        val = sp.simplify(sp.integrate(integrand, (u, *ur), (v, *vr)))
        faces.append(val)
        flux += val
    vol = sp.simplify(_volume(shape, div(F)))
    return Result(divergence=div(F), volume_integral=vol, surface_integral=sp.simplify(flux),
                  faces=faces, verified=sp.simplify(vol - flux) == 0)


def stokes(F, surface, u_range, v_range, boundary, *, vars=("u", "v"), flip=False):
    """Verify Stokes: ∮ F·dr = ∬ (∇×F)·n dS.

    surface: r(u, v) with ranges; boundary: list of (r(t), (a, b)) pieces oriented
    consistently with the normal (right-hand rule).
    ``stokes("[y, z, x]", "[sin u cos v, sin u sin v, cos u]", (0, "pi/2"), (0, "2pi"),
             [("[cos t, sin t, 0]", (0, "2pi"))])``
    """
    c = curl(F)
    cs = f"[{c[0]}, {c[1]}, {c[2]}]"
    surf = surface_integral(cs, surface, u_range, v_range, vars=vars, flip=flip)
    line = line_integral(F, boundary, None) if isinstance(boundary, list) else None
    return Result(curl=c, surface_integral=surf, line_integral=line,
                  verified=sp.simplify(surf - line) == 0)

###############################################################################
# complex_analysis
###############################################################################
# Complex variables: analyticity (CR equations), harmonic functions, Milne-Thomson,
# bilinear maps, contour integrals, Taylor/Laurent series, singularities, residues and
# real integrals by residues.
#
# ``i`` and ``j`` both mean √−1 here; ``z = x + iy``.

_cx, _cy = sp.symbols("x y", real=True)
_cz = sp.Symbol("z")
_cr, _cth = sp.symbols("r theta", positive=True)
_EXTRA = {"i": sp.I, "j": sp.I, "I": sp.I, "re": sp.re, "im": sp.im, "Re": sp.re, "Im": sp.im,
          "arg": sp.arg}


def _c(e, vars=("z",)):
    out = ex(e, vars + ("x", "y", "r", "theta"), extra=_EXTRA)
    reps = {}
    for s in out.free_symbols:
        if s.name == "x":
            reps[s] = _cx
        elif s.name == "y":
            reps[s] = _cy
        elif s.name == "z":
            reps[s] = _cz
        elif s.name == "r":
            reps[s] = _cr
        elif s.name == "theta":
            reps[s] = _cth
    return out.xreplace(reps)


def _uv(f):
    w = sp.expand_complex(sp.expand(_c(f).subs(_cz, _cx + sp.I * _cy)))
    return sp.simplify(sp.re(w)), sp.simplify(sp.im(w))


def cauchy_riemann(f=None, *, u=None, v=None, polar=False):
    """Check the Cauchy–Riemann equations.

    ``cauchy_riemann("z^2 + 3z")`` splits f into u + iv first; or pass ``u=`` and ``v=``.
    polar=True uses u(r, θ), v(r, θ): uᵣ = (1/r)v_θ, vᵣ = −(1/r)u_θ.
    """
    if polar:
        U, V = _c(u), _c(v)
        e1 = sp.simplify(sp.diff(U, _cr) - sp.diff(V, _cth) / _cr)
        e2 = sp.simplify(sp.diff(V, _cr) + sp.diff(U, _cth) / _cr)
        ok = e1 == 0 and e2 == 0
        out = Result(u=U, v=V, u_r=sp.diff(U, _cr), v_theta_over_r=sp.simplify(sp.diff(V, _cth) / _cr),
                     v_r=sp.diff(V, _cr), minus_u_theta_over_r=sp.simplify(-sp.diff(U, _cth) / _cr),
                     cr_satisfied=ok)
        if ok:
            out["derivative"] = sp.simplify(sp.exp(-sp.I * _cth) * (sp.diff(U, _cr) + sp.I * sp.diff(V, _cr)))
        return out
    if f is not None:
        U, V = _uv(f)
    else:
        U, V = _c(u), _c(v)
    ux, uy, vx, vy = (sp.simplify(sp.diff(a, b)) for a, b in ((U, _cx), (U, _cy), (V, _cx), (V, _cy)))
    e1, e2 = sp.simplify(ux - vy), sp.simplify(uy + vx)
    ok = e1 == 0 and e2 == 0
    out = Result(u=U, v=V, u_x=ux, v_y=vy, u_y=uy, minus_v_x=sp.simplify(-vx),
                 cr_satisfied=ok, analytic=ok and all(d.is_finite is not False for d in (ux, uy, vx, vy)))
    if not ok:
        pts = sp.solve([e1, e2], [_cx, _cy], dict=True)
        if pts:
            out["cr_hold_only_at"] = pts
    else:
        out["derivative"] = sp.simplify((ux + sp.I * vx).subs({_cx: _cz, _cy: 0}))
    return out


def is_harmonic(u, polar=False):
    U = _c(u)
    if polar:
        lap = sp.diff(U, _cr, 2) + sp.diff(U, _cr) / _cr + sp.diff(U, _cth, 2) / _cr**2
    else:
        lap = sp.diff(U, _cx, 2) + sp.diff(U, _cy, 2)
    return sp.simplify(lap) == 0


def harmonic_conjugate(u):
    """v with u + iv analytic (vₓ = −u_y, v_y = uₓ)."""
    U = _c(u)
    if not is_harmonic(U):
        raise ValueError("u isn't harmonic, so it has no harmonic conjugate")
    v = sp.integrate(sp.diff(U, _cx), _cy)
    v += sp.integrate(sp.simplify(-sp.diff(U, _cy) - sp.diff(v, _cx)), _cx)
    return sp.simplify(v)


def milne_thomson(u=None, v=None):
    """Analytic f(z) from its real part u (or imaginary part v) — Milne-Thomson's method.

    f'(z) = uₓ(z, 0) − i u_y(z, 0)   or   f'(z) = v_y(z, 0) + i vₓ(z, 0)
    """
    if u is not None:
        U = _c(u)
        fp = (sp.diff(U, _cx) - sp.I * sp.diff(U, _cy)).subs({_cx: _cz, _cy: 0})
    elif v is not None:
        V = _c(v)
        fp = (sp.diff(V, _cy) + sp.I * sp.diff(V, _cx)).subs({_cx: _cz, _cy: 0})
    else:
        raise ValueError("give u= or v=")
    f = sp.simplify(sp.integrate(sp.simplify(fp), _cz))
    return Result(f_prime=sp.simplify(fp), f=f, note="f(z) + C (C real if u given, imaginary if v given)")


# --------------------------------------------------------------------------- bilinear maps

def _cross(w, a, b, c):
    """Cross-ratio (w − a)(b − c)/((w − c)(b − a)) with ∞ handled."""
    oo = sp.oo
    if a == oo:
        return (b - c) / (w - c)
    if b == oo:
        return (w - a) / (w - c)
    if c == oo:
        return (w - a) / (b - a)
    return (w - a) * (b - c) / ((w - c) * (b - a))


def bilinear(z_points, w_points):
    """Möbius map w = (az + b)/(cz + d) sending z₁, z₂, z₃ to w₁, w₂, w₃ (use "oo" for ∞)."""
    zs = [_c(p) for p in z_points]
    ws = [_c(p) for p in w_points]
    w = sp.Symbol("w")
    eq = sp.Eq(_cross(w, *ws), _cross(_cz, *zs))
    sol = sp.solve(eq, w)[0]
    sol = sp.simplify(sp.factor(sol))
    num_, den = sp.fraction(sp.together(sol))
    return Result(map=sp.Eq(w, sol), a_b_c_d=(sp.Poly(num_, _cz).all_coeffs() if num_.has(_cz) else [0, num_],
                                                sp.Poly(den, _cz).all_coeffs() if den.has(_cz) else [0, den]),
                  fixed_points=fixed_points(sol))


def fixed_points(mapping):
    """Invariant points of w = f(z): solutions of f(z) = z."""
    f = _c(mapping) if isinstance(mapping, str) else mapping
    return sp.solve(sp.numer(sp.together(f - _cz)), _cz)


def conformal_plot(mapping, x_range=(-2, 2), y_range=(-2, 2), lines=11, show=True, save=None):
    """Images of the grid lines x = const and y = const under w = f(z)."""
    f = sp.lambdify(_cz, _c(mapping), "numpy")
    plt = _plt()
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4.8))
    ts = np.linspace(0, 1, 400)
    for k, c in enumerate(np.linspace(*x_range, lines)):
        zs = c + 1j * (y_range[0] + ts * (y_range[1] - y_range[0]))
        a1.plot(zs.real, zs.imag, color=ACCENT, lw=1)
        with np.errstate(all="ignore"):
            ws = f(zs) * np.ones_like(zs)
        a2.plot(ws.real, ws.imag, color=ACCENT, lw=1)
    for c in np.linspace(*y_range, lines):
        zs = (x_range[0] + ts * (x_range[1] - x_range[0])) + 1j * c
        a1.plot(zs.real, zs.imag, color=INK_2, lw=1)
        with np.errstate(all="ignore"):
            ws = f(zs) * np.ones_like(zs)
        a2.plot(ws.real, ws.imag, color=INK_2, lw=1)
    for a, t in ((a1, "z-plane"), (a2, "w-plane")):
        a.set_aspect("equal", adjustable="datalim")
        a.set_title(t, color=INK_2, fontsize=10)
        _style(a)
    return _finish(fig, a2, f"w = {sp.sstr(_c(mapping))}", None, show, save)


# --------------------------------------------------------------------------- singularities, residues

def _poles(f):
    f = sp.together(f)
    den = sp.denom(f)
    out = {}
    if den.is_polynomial(_cz):
        for p, m in sp.roots(sp.Poly(den, _cz)).items():
            out[p] = m
    else:
        for p in sp.solve(den, _cz):
            out[p] = 1
    return out


def singularities(f):
    """Isolated singularities with their type (pole of order m, removable, essential)."""
    F = _c(f)
    table = Table(["point", "type", "residue"])
    found = {}
    for p, m in _poles(F).items():
        g = sp.simplify(F * (_cz - p) ** m)
        lim = sp.limit(g, _cz, p)
        if lim == 0:   # numerator also vanishes — lower order / removable
            order = 0
            for k in range(m, 0, -1):
                if sp.limit(sp.simplify(F * (_cz - p) ** k), _cz, p) not in (0, sp.oo, -sp.oo, sp.zoo):
                    order = k
                    break
            kind = "removable" if order == 0 else f"pole of order {order}"
        else:
            kind = f"pole of order {m}" if m > 1 else "simple pole"
        found[p] = kind
    for e in F.atoms(sp.exp, sp.sin, sp.cos):
        arg = e.args[0]
        for p in sp.solve(sp.denom(sp.together(arg)), _cz):
            found.setdefault(p, "essential singularity")
    for p, kind in found.items():
        res = residue(F, p) if kind != "removable" else 0
        table.add(p, kind, res)
    return table


def residue(f, at):
    """Residue of f at z = at (formula for poles, Laurent coefficient otherwise)."""
    F = _c(f)
    a = _c(at) if isinstance(at, str) else sp.sympify(at)
    try:
        return sp.simplify(sp.residue(F, _cz, a))
    except NotImplementedError:   # essential singularity: coefficient of 1/(z − a)
        w = sp.Symbol("w")
        G = sp.series(F.subs(_cz, a + 1 / w), w, 0, 4).removeO()
        return sp.simplify(G.coeff(w, 1))


def residues(f):
    return {p: residue(f, p) for p in _poles(_c(f))}


def laurent(f, about=0, n=4, annulus=None):
    """Taylor/Laurent expansion about ``about``.

    Without ``annulus``: the expansion valid near the point (0 < |z − a| < R).
    With ``annulus=(r1, r2)``: partial fractions + geometric series, valid in r1 < |z − a| < r2
    (for rational f), e.g. ``laurent("1/((z-1)(z-2))", 0, annulus=(1, 2))``.
    """
    F = _c(f)
    a = _c(about) if isinstance(about, str) else sp.sympify(about)
    if annulus is None:
        s = sp.series(F, _cz, a, n).removeO()
        return Result(series=s, valid="near the point (0 < |z − a| < R)")
    r1, r2 = (num(v) for v in annulus)
    w = sp.Symbol("w")
    G = sp.apart(F.subs(_cz, w + a), w)
    total = 0
    for term in sp.Add.make_args(G):
        c, den = sp.fraction(sp.together(term))
        if not den.has(w):
            total += term
            continue
        roots = sp.roots(sp.Poly(den, w))
        (b, k), = roots.items()
        lead = sp.Poly(den, w).LC()
        c = c / lead
        if abs(complex(b)) <= r1:          # |w| > |b|: expand in powers of 1/w
            for m in range(n):
                total += c * sp.binomial(k + m - 1, m) * b**m * w ** (-k - m)
        else:                               # |w| < |b|: expand in powers of w
            for m in range(n):
                total += c * (-b) ** (-k) * sp.binomial(k + m - 1, m) * (w / b) ** m
    total = sp.expand(total.subs(w, _cz - a))
    return Result(series=total, valid=f"{annulus[0]} < |z − {a}| < {annulus[1]}")


def contour_integral(f, contour, t_range=(0, "2pi"), var="t"):
    """∮ f(z) dz along a parametric contour z(t), e.g. ``"2 e^(i t)"`` or ``"t + i t^2"``."""
    t = sp.Symbol(var, real=True)
    F = _c(f)
    zt = ex(contour, (var,), extra=_EXTRA).xreplace({s: t for s in ex(contour, (var,), extra=_EXTRA).free_symbols if s.name == var})
    a, b = (ex(v) for v in t_range)
    integrand = sp.simplify(F.subs(_cz, zt) * sp.diff(zt, t))
    if integrand.has(sp.conjugate, sp.re, sp.im, sp.Abs):
        integrand = sp.simplify(sp.expand_complex(integrand))
    val = sp.integrate(integrand, (t, a, b))
    if isinstance(val, sp.Integral):
        val = sp.N(val)
    return sp.simplify(val)


def residue_integral(f, center=0, radius=1):
    """∮_{|z − c| = R} f(z) dz = 2πi Σ residues inside (Cauchy's residue theorem)."""
    F = _c(f)
    c = _c(center) if isinstance(center, str) else sp.sympify(center)
    R = num(radius)
    inside, table = [], Table(["singularity", "inside?", "residue"])
    for p in _poles(F):
        ins = abs(complex(sp.N(p - c))) < R
        res = residue(F, p)
        table.add(p, ins, res)
        if ins:
            inside.append(res)
    return Result(table=table, value=sp.simplify(2 * sp.pi * sp.I * sum(inside)))


def real_integral(f, kind="auto", var="x"):
    """Real definite integrals by residues.

    kind="trig":     ∫₀^{2π} F(cos θ, sin θ) dθ  (z = e^{iθ}, unit circle)
    kind="infinite": ∫₋∞^∞ P(x)/Q(x) [cos mx | sin mx] dx  (upper half-plane)
    """
    if kind == "auto":
        kind = "trig" if "theta" in str(f) else "infinite"
    if kind == "trig":
        e = ex(f, ("theta",), extra=_EXTRA)
        T = next((s for s in e.free_symbols if s.name == "theta"), sp.Symbol("theta"))
        g = e.subs({sp.cos(T): (_cz + 1 / _cz) / 2, sp.sin(T): (_cz - 1 / _cz) / (2 * sp.I)})
        g = sp.simplify(g.rewrite(sp.exp).subs(sp.exp(sp.I * T), _cz) if g.has(T) else g)
        g = sp.simplify(g / (sp.I * _cz))
        out = residue_integral(g, 0, 1)
        return Result(integrand_in_z=g, table=out.table, value=sp.simplify(out.value))
    e = ex(f, (var,), extra=_EXTRA)
    X = next((s for s in e.free_symbols if s.name == var), sp.Symbol(var))
    trig = [a for a in e.atoms(sp.cos, sp.sin)]
    if trig:
        tf = trig[0]
        m = sp.simplify(tf.args[0] / X)
        base = sp.simplify(e / tf)
        g = base.subs(X, _cz) * sp.exp(sp.I * m * _cz)
    else:
        g = e.subs(X, _cz)
    table = Table(["pole", "in upper half?", "residue"])
    total = 0
    for p in _poles(g):
        up = complex(sp.N(p)).imag > 0
        res = residue(g, p)
        table.add(p, up, res if up else "")
        if up:
            total += res
    val = sp.simplify(2 * sp.pi * sp.I * total)
    if trig:
        val = sp.simplify(sp.re(val) if isinstance(trig[0], sp.cos) else sp.im(val))
    return Result(table=table, value=val)

###############################################################################
# pde_tools
###############################################################################
# First-order PDE toolkit in the classical p, q, r, s, t notation
# (p = ∂z/∂x, q = ∂z/∂y, r = ∂²z/∂x², s = ∂²z/∂x∂y, t = ∂²z/∂y²).
#
# * form_pde: eliminate arbitrary constants or arbitrary functions
# * lagrange: Pp + Qq = R by the auxiliary equations dx/P = dy/Q = dz/R
# * charpit: non-linear f(x, y, z, p, q) = 0 — standard forms I–IV + Charpit's equations

x, y, z = sp.symbols("x y z")
p, q, r, s, t = sp.symbols("p q r s t")
_NOTE = "p = ∂z/∂x, q = ∂z/∂y, r = ∂²z/∂x², s = ∂²z/∂x∂y, t = ∂²z/∂y²"


def _bind(e):
    names = {"x": x, "y": y, "z": z, "p": p, "q": q, "r": r, "s": s, "t": t}
    return e.xreplace({v: names[v.name] for v in e.free_symbols if v.name in names})


def _D(e, wrt, apps):
    """Total derivative treating z, p, q and arbitrary-function values as chained."""
    out = sp.diff(e, wrt)
    out += sp.diff(e, z) * (p if wrt == x else q)
    out += sp.diff(e, p) * (r if wrt == x else s)
    out += sp.diff(e, q) * (s if wrt == x else t)
    for Fs, g in apps:
        dg = sp.diff(g, wrt)
        for k in range(len(Fs) - 1):
            out += sp.diff(e, Fs[k]) * Fs[k + 1] * dg
    return out


def form_pde(relation, constants=None, functions=None):
    """Form the PDE by eliminating arbitrary constants or functions.

    >>> form_pde("z = (x - a)^2 + (y - b)^2")          # constants a, b
    >>> form_pde("z = f(x^2 - y^2)")                    # one arbitrary function
    >>> form_pde("z = f(x + a y) + g(x - a y)")         # two functions -> 2nd order
    >>> form_pde("f(x^2 + y^2, z - x y) = 0")           # φ(u, v) = 0 -> Pp + Qq = R
    """
    text = normalize(relation)
    if functions is None:
        functions = [n for n in re.findall(r"([A-Za-z]\w*)\s*\(", text)
                     if n not in FUNCTIONS and n not in ("x", "y", "z")]
    functions = list(dict.fromkeys(functions))
    e = _bind(ex(text, ("x", "y", "z"), functions=functions))

    # φ(u, v) = 0 with a two-argument arbitrary function
    two_arg = [a for a in e.atoms(sp.core.function.AppliedUndef) if len(a.args) == 2]
    if two_arg:
        u, v = two_arg[0].args
        J = lambda a, b: sp.Matrix([[sp.diff(u, a), sp.diff(u, b)], [sp.diff(v, a), sp.diff(v, b)]]).det()
        P, Q, R = sp.simplify(J(y, z)), sp.simplify(J(z, x)), sp.simplify(J(x, y))
        return Result(pde=_tidy_eq(sp.primitive(sp.expand(P * p + Q * q - R))[1]), order=1,
                      P=P, Q=Q, R=R, notation=_NOTE)

    apps, reps = [], {}
    for k, a in enumerate(sorted(e.atoms(sp.core.function.AppliedUndef), key=str)):
        Fs = sp.symbols(f"_F{k}_0:4")
        apps.append((Fs, a.args[0]))
        reps[a] = Fs[0]
    E0 = e.xreplace(reps)
    if constants is None:
        constants = [] if apps else sorted((v for v in E0.free_symbols if v not in (x, y, z)
                                             and not v.name.startswith("_F")), key=lambda v: v.name)
    else:
        names = [c.strip() for c in (constants.split(",") if isinstance(constants, str) else constants)]
        constants = [v for v in E0.free_symbols if v.name in names]

    Ex, Ey = _D(E0, x, apps), _D(E0, y, apps)
    levels = [[E0], [Ex, Ey], [_D(Ex, x, apps), _D(Ex, y, apps), _D(Ey, y, apps)]]
    for order in (1, 2):
        eqs = [sp.expand(e_) for lvl in levels[:order + 1] for e_ in lvl]
        unknowns = list(constants) + [F for Fs, _ in apps for F in Fs
                                      if any(eq.has(F) for eq in eqs)]
        pde = _eliminate(eqs, unknowns)
        if pde is not None:
            pde = sp.factor(sp.simplify(pde))
            pde = pde.as_independent(x, y, z, p, q, r, s, t, as_Add=False)[1] if pde.is_Mul else pde
            zs = sp.solve(pde, z) if pde.has(z) and sp.degree(pde, z) == 1 else []
            if zs and not sp.denom(sp.together(zs[0])).has(x, y, p, q, r, s, t):
                eq = sp.Eq(z, sp.expand(zs[0]))
            else:
                num_ = sp.expand(sp.numer(sp.together(pde)))
                num_ = sp.primitive(num_)[1] if num_.is_Add else num_
                eq = _tidy_eq(num_)
            return Result(pde=eq, order=order, eliminated=[str(u) for u in constants] + functions,
                          notation=_NOTE)
    raise ValueError("couldn't eliminate everything up to second order")


def _tidy_eq(e):
    """Write a first/second-order PDE with the derivative terms on the left."""
    terms = sp.Add.make_args(sp.expand(e))
    lhs = sp.Add(*[t_ for t_ in terms if t_.has(p, q, r, s, t)])
    rhs = -sp.Add(*[t_ for t_ in terms if not t_.has(p, q, r, s, t)])
    if lhs.could_extract_minus_sign():
        lhs, rhs = -lhs, -rhs
    return sp.Eq(lhs, rhs)


def _eliminate(eqs, unknowns):
    if not unknowns:
        return None
    try:
        A, b = sp.linear_eq_to_matrix(eqs, unknowns)
        linear = not any(A[i, j].has(*unknowns) for i in range(A.rows) for j in range(A.cols))
    except Exception:
        linear = False
    if linear:
        best = None
        for w in A.T.nullspace():
            cand = sp.simplify((w.T * b)[0])
            if cand != 0 and not cand.has(*unknowns):
                if best is None or sp.count_ops(cand) < sp.count_ops(best):
                    best = cand
        return best
    # non-linear in the constants: solve a subset, substitute into the rest
    k = len(unknowns)
    for subset in itertools.combinations(range(1, len(eqs)), k):
        sols = sp.solve([eqs[i] for i in subset], unknowns, dict=True)
        for sol in sols:
            for j, eq in enumerate(eqs):
                if j in subset:
                    continue
                cand = sp.simplify(eq.subs(sol))
                if cand != 0 and not cand.has(*unknowns):
                    return sp.numer(sp.together(cand))
    return None


# --------------------------------------------------------------------------- Lagrange

def lagrange(P, Q, R):
    """Lagrange's linear PDE Pp + Qq = R via dx/P = dy/Q = dz/R.

    Tries the three pairs, then substitutes a found integral into the remaining
    pairs, then the multipliers (1,1,1), (x,y,z), (1/x,1/y,1/z), (yz, zx, xy).
    """
    P, Q, R = (_bind(ex(e, ("x", "y", "z"))) for e in (P, Q, R))
    integrals = []
    pairs = [((x, P), (y, Q), z), ((x, P), (z, R), y), ((y, Q), (z, R), x)]
    for (a, A), (b, B), other in pairs:
        ratio = sp.simplify(B / A)
        if not ratio.has(other):
            u = _pair_integral(a, b, ratio)
            if u is not None and not any(sp.simplify(u - w) == 0 for w in integrals):
                integrals.append(u)
    if len(integrals) < 2:
        for l, m, n in [(1, 1, 1), (x, y, z), (1 / x, 1 / y, 1 / z), (y * z, z * x, x * y)]:
            if sp.simplify(l * P + m * Q + n * R) == 0:
                u = _tidy_integral(sp.integrate(l, x) + sp.integrate(m, y) + sp.integrate(n, z))
                if not any(_dependent(u, w) for w in integrals):
                    integrals.append(u)
            if len(integrals) >= 2:
                break
    if len(integrals) == 1:   # use u = c1 to reduce another pair
        c1 = sp.Symbol("c1")
        u = integrals[0]
        for (a, A), (b, B), other in pairs:
            ratio = sp.simplify(B / A)
            if not ratio.has(other):
                continue
            sol = sp.solve(sp.Eq(u, c1), other)
            if not sol:
                continue
            red = sp.simplify(ratio.subs(other, sol[0]))
            if red.has(other):
                continue
            v = _pair_integral(a, b, red)
            if v is not None:
                integrals.append(sp.simplify(v.subs(c1, u)))
                break
    out = Result(auxiliary=f"dx/({sp.sstr(P)}) = dy/({sp.sstr(Q)}) = dz/({sp.sstr(R)})",
                 integrals=[sp.Eq(w, sp.Symbol(f"c{i + 1}")) for i, w in enumerate(integrals[:2])])
    if len(integrals) >= 2:
        out["general_solution"] = f"φ({sp.sstr(integrals[0])}, {sp.sstr(integrals[1])}) = 0"
    else:
        out["note"] = "found fewer than two independent integrals — try other multipliers by hand"
    return out


def _dependent(u, w):
    J = sp.Matrix([[sp.diff(u, v) for v in (x, y, z)], [sp.diff(w, v) for v in (x, y, z)]])
    return all(sp.simplify(m) == 0 for m in [J[:, [0, 1]].det(), J[:, [0, 2]].det(), J[:, [1, 2]].det()])


def _pair_integral(a, b, ratio):
    """Integral of db/da = ratio(a, b) written as u(a, b) = const."""
    F = sp.Function("F")
    try:
        sol = sp.dsolve(sp.Eq(F(a).diff(a), ratio.subs(b, F(a))), F(a))
    except Exception:
        return None
    sol = sol[0] if isinstance(sol, list) else sol
    C = [c for c in sol.free_symbols if c.name == "C1"]
    if not C:
        return None
    if sol.lhs == F(a):
        cs = sp.solve(sp.Eq(b, sol.rhs.subs(F(a), b)), C[0], check=False)
    else:
        cs = sp.solve(sol.subs(F(a), b), C[0], check=False)
    if not cs:
        return None
    return _tidy_integral(cs[0])


def _tidy_integral(u):
    """log(xyz) → xyz, e^u → u, x²/2 + y²/2 → x² + y²."""
    u = sp.logcombine(sp.simplify(u), force=True)
    if isinstance(u, sp.log):
        u = u.args[0]
    if isinstance(u, sp.exp):
        u = u.args[0]
    u = sp.simplify(u)
    coeff, rest = u.as_coeff_Mul()
    if coeff.is_number and coeff != 0 and rest != 1:
        u = rest
    if u.is_Add:
        u = sp.primitive(sp.expand(u))[1]
    return u


# --------------------------------------------------------------------------- Charpit

def charpit(f):
    """Complete integral of a non-linear first-order PDE f(x, y, z, p, q) = 0.

    Recognises the standard forms
      I    f(p, q) = 0                 → z = ax + by + c,  f(a, b) = 0
      II   f(z, p, q) = 0              → z = φ(x + ay)
      III  f₁(x, p) = f₂(y, q)          → p = φ(x, a), q = ψ(y, a)
      IV   z = px + qy + g(p, q)        → z = ax + by + g(a, b)   (Clairaut)
    and always returns Charpit's auxiliary equations.
    """
    F = _bind(ex(f, ("x", "y", "z", "p", "q")))
    a, b, c = sp.symbols("a b c")
    fx, fy, fz, fp, fq = (sp.diff(F, v) for v in (x, y, z, p, q))
    aux = (f"dp/({sp.sstr(sp.simplify(fx + p * fz))}) = dq/({sp.sstr(sp.simplify(fy + q * fz))}) = "
           f"dz/({sp.sstr(sp.simplify(-p * fp - q * fq))}) = dx/({sp.sstr(sp.simplify(-fp))}) = "
           f"dy/({sp.sstr(sp.simplify(-fq))})")
    out = Result(charpit_equations=aux)
    free = F.free_symbols
    # IV: Clairaut
    zs = sp.solve(F, z) if F.has(z) else []
    if zs and sp.simplify(zs[0] - p * x - q * y).free_symbols <= {p, q} | (free - {x, y, z, p, q}):
        g = sp.simplify(zs[0] - p * x - q * y)
        out.update(form="IV (Clairaut)", complete_integral=sp.Eq(z, a * x + b * y + g.subs({p: a, q: b})))
        return out
    # I: f(p, q) = 0
    if not (free & {x, y, z}):
        bs = sp.solve(F.subs({p: a, q: b}), b)
        out.update(form="I: f(p, q) = 0", complete_integral=[sp.Eq(z, a * x + bb * y + c) for bb in bs])
        return out
    # II: f(z, p, q) = 0  — put q = a p, u = x + a y, p = dz/du
    if not (free & {x, y}):
        u = sp.Symbol("u")
        Zf = sp.Function("z")(u)
        ode = F.subs({p: Zf.diff(u), q: a * Zf.diff(u), z: Zf})
        try:
            sol = sp.dsolve(ode, Zf)
            sols = sol if isinstance(sol, list) else [sol]
            if len(sols) > 1 and all(si.lhs == Zf for si in sols):
                sq = {sp.simplify(si.rhs**2) for si in sols}
                if len(sq) <= 2:   # ± branches of a square root: give z² = … once
                    E = sp.factor(sp.simplify(sols[0].rhs**2))
                    out.update(form="II: f(z, p, q) = 0 (u = x + a y)",
                               complete_integral=sp.Eq(z**2, E.subs(u, x + a * y)))
                    return out
            out.update(form="II: f(z, p, q) = 0 (u = x + a y)",
                       complete_integral=[sp.Eq(si.lhs.subs(u, x + a * y), si.rhs.subs(u, x + a * y))
                                          if si.lhs != Zf else sp.Eq(z, si.rhs.subs(u, x + a * y))
                                          for si in sols])
        except Exception as exc:
            out.update(form="II: f(z, p, q) = 0", note=f"ODE in u = x + a y not solved: {exc}")
        return out
    # III: separable f1(x, p) = f2(y, q)
    if not F.has(z):
        for lhs_part in (F,):
            terms = sp.Add.make_args(sp.expand(lhs_part))
            xp = sp.Add(*[t_ for t_ in terms if not (t_.has(y) or t_.has(q))])
            yq = sp.Add(*[t_ for t_ in terms if t_.has(y) or t_.has(q)])
            if not (xp.has(y) or xp.has(q) or yq.has(x) or yq.has(p)):
                ps = sp.solve(sp.Eq(xp, a), p)
                qs = sp.solve(sp.Eq(-yq, a), q)
                if ps and qs:
                    zexpr = sp.integrate(ps[0], x) + sp.integrate(qs[0], y) + b
                    out.update(form="III: f₁(x, p) = f₂(y, q)", p=ps[0], q=qs[0],
                               complete_integral=sp.Eq(z, sp.simplify(zexpr)))
                    return out
    out["note"] = "not a standard form — integrate Charpit's equations above"
    return out

###############################################################################
# numerical
###############################################################################
# Numerical methods with the iteration tables you'd write in an exam.
#
# Roots: bisection, regula_falsi, newton_raphson, secant, fixed_point
# Interpolation: difference_table, newton_forward, newton_backward, lagrange_interpolation,
#                divided_difference
# Calculus: derivative_from_table, trapezoidal, simpson_13, simpson_38
# ODEs (dy/dx = f(x, y)): taylor_method, euler, modified_euler, rk4, milne, adams_bashforth

_X = sp.Symbol("x")


def _f1(f):
    e = ex(f)
    v = free_var(e)
    return e, v, sp.lambdify(v, e, "math")


def _done(err, tol):
    return err is not None and err < tol


# --------------------------------------------------------------------------- roots

def bisection(f, a, b, tol=1e-6, max_iter=60):
    e, v, F = _f1(f)
    a, b = num(a), num(b)
    if F(a) * F(b) > 0:
        raise ValueError(f"f({a}) and f({b}) have the same sign — no bracketed root")
    table = Table(["n", "a", "b", "c = (a+b)/2", "f(c)"])
    c = a
    for n in range(1, max_iter + 1):
        c = (a + b) / 2
        fc = F(c)
        table.add(n, a, b, c, fc)
        if fc == 0 or (b - a) / 2 < tol:
            break
        if F(a) * fc < 0:
            b = c
        else:
            a = c
    return Result(root=c, iterations=len(table), table=table)


def regula_falsi(f, a, b, tol=1e-6, max_iter=60):
    e, v, F = _f1(f)
    a, b = num(a), num(b)
    if F(a) * F(b) > 0:
        raise ValueError("no sign change on [a, b]")
    table = Table(["n", "a", "b", "c", "f(c)"])
    c_old = None
    for n in range(1, max_iter + 1):
        c = (a * F(b) - b * F(a)) / (F(b) - F(a))
        fc = F(c)
        table.add(n, a, b, c, fc)
        if abs(fc) < tol or (c_old is not None and abs(c - c_old) < tol):
            break
        if F(a) * fc < 0:
            b = c
        else:
            a = c
        c_old = c
    return Result(root=c, iterations=len(table), table=table)


def newton_raphson(f, x0, tol=1e-8, max_iter=50):
    e, v, F = _f1(f)
    d = sp.diff(e, v)
    D = sp.lambdify(v, d, "math")
    x = num(x0)
    table = Table(["n", "xₙ", "f(xₙ)", "f'(xₙ)", "xₙ₊₁"])
    for n in range(max_iter):
        fx, dx = F(x), D(x)
        if dx == 0:
            raise ZeroDivisionError(f"f'(x) = 0 at x = {x}")
        x1 = x - fx / dx
        table.add(n, x, fx, dx, x1)
        if abs(x1 - x) < tol:
            x = x1
            break
        x = x1
    return Result(root=x, formula=f"xₙ₊₁ = xₙ − ({sp.sstr(e)})/({sp.sstr(d)})", table=table)


def secant(f, x0, x1, tol=1e-8, max_iter=50):
    e, v, F = _f1(f)
    a, b = num(x0), num(x1)
    table = Table(["n", "xₙ₋₁", "xₙ", "xₙ₊₁"])
    for n in range(1, max_iter + 1):
        c = b - F(b) * (b - a) / (F(b) - F(a))
        table.add(n, a, b, c)
        if abs(c - b) < tol:
            b = c
            break
        a, b = b, c
    return Result(root=b, table=table)


def fixed_point(g, x0, tol=1e-8, max_iter=100):
    """Iteration xₙ₊₁ = g(xₙ) (write f(x) = 0 as x = g(x) with |g'(x)| < 1)."""
    e, v, G = _f1(g)
    x = num(x0)
    dg = abs(float(sp.diff(e, v).subs(v, x)))
    table = Table(["n", "xₙ", "g(xₙ)"])
    for n in range(max_iter):
        x1 = G(x)
        table.add(n, x, x1)
        if abs(x1 - x) < tol:
            x = x1
            break
        x = x1
    return Result(root=x, g_prime_at_x0=dg, converges_locally=dg < 1, table=table)


# --------------------------------------------------------------------------- interpolation

def _xy(x, y):
    return [sp.nsimplify(v) if isinstance(v, float) else sp.sympify(v) for v in x], \
           [sp.nsimplify(v, rational=True) if isinstance(v, float) else sp.sympify(v) for v in y]


def difference_table(x, y, kind="forward"):
    """Forward (Δ) or backward (∇) difference table."""
    xs, ys = _xy(x, y)
    n = len(ys)
    cols = [ys]
    for k in range(1, n):
        prev = cols[-1]
        cols.append([prev[i + 1] - prev[i] for i in range(len(prev) - 1)])
    sym = "Δ" if kind == "forward" else "∇"
    table = Table(["x", "y"] + [f"{sym}{'^' + str(k) if k > 1 else ''}y" for k in range(1, n)])
    for i in range(n):
        row = [xs[i], ys[i]]
        for k in range(1, n):
            j = i if kind == "forward" else i - k
            row.append(cols[k][j] if 0 <= j < len(cols[k]) else None)
        table.add(*row)
    return Result(table=table, differences=cols)


def _uniform(xs):
    h = xs[1] - xs[0]
    if any(sp.simplify(xs[i + 1] - xs[i] - h) != 0 for i in range(len(xs) - 1)):
        raise ValueError("x values must be equally spaced (use lagrange_interpolation or divided_difference)")
    return h


def newton_forward(x, y, at=None):
    """Newton's forward interpolation: y = y₀ + pΔy₀ + p(p−1)/2! Δ²y₀ + …, p = (x − x₀)/h."""
    xs, ys = _xy(x, y)
    h = _uniform(xs)
    d = difference_table(xs, ys).differences
    P = sp.Symbol("p")
    poly, term = 0, 1
    for k in range(len(xs)):
        poly += term * d[k][0] / sp.factorial(k)
        term *= (P - k)
    px = sp.expand(poly.subs(P, (_X - xs[0]) / h))
    out = Result(polynomial=px, p=f"p = (x − {xs[0]})/{h}")
    if at is not None:
        out["value"] = px.subs(_X, sp.nsimplify(at))
        out["value_float"] = float(out["value"])
    return out


def newton_backward(x, y, at=None):
    """Newton's backward interpolation about the last point, p = (x − xₙ)/h."""
    xs, ys = _xy(x, y)
    h = _uniform(xs)
    d = difference_table(xs, ys).differences
    P = sp.Symbol("p")
    poly, term = 0, 1
    for k in range(len(xs)):
        poly += term * d[k][-1] / sp.factorial(k)
        term *= (P + k)
    px = sp.expand(poly.subs(P, (_X - xs[-1]) / h))
    out = Result(polynomial=px, p=f"p = (x − {xs[-1]})/{h}")
    if at is not None:
        out["value"] = px.subs(_X, sp.nsimplify(at))
        out["value_float"] = float(out["value"])
    return out


def lagrange_interpolation(x, y, at=None):
    xs, ys = _xy(x, y)
    poly = 0
    for i, (xi, yi) in enumerate(zip(xs, ys)):
        L = 1
        for j, xj in enumerate(xs):
            if j != i:
                L *= (_X - xj) / (xi - xj)
        poly += yi * L
    poly = sp.expand(poly)
    out = Result(polynomial=poly)
    if at is not None:
        out["value"] = poly.subs(_X, sp.nsimplify(at))
        out["value_float"] = float(out["value"])
    return out


def divided_difference(x, y, at=None):
    """Newton's divided-difference interpolation (unequal intervals)."""
    xs, ys = _xy(x, y)
    n = len(xs)
    cols = [ys]
    for k in range(1, n):
        prev = cols[-1]
        cols.append([(prev[i + 1] - prev[i]) / (xs[i + k] - xs[i]) for i in range(n - k)])
    table = Table(["x", "y"] + [f"Δ{k}" for k in range(1, n)])
    for i in range(n):
        table.add(xs[i], ys[i], *[cols[k][i] if i < len(cols[k]) else None for k in range(1, n)])
    poly, term = 0, 1
    for k in range(n):
        poly += cols[k][0] * term
        term *= (_X - xs[k])
    poly = sp.expand(poly)
    out = Result(table=table, polynomial=poly)
    if at is not None:
        out["value"] = poly.subs(_X, sp.nsimplify(at))
        out["value_float"] = float(out["value"])
    return out


def derivative_from_table(x, y, at, order=1):
    """dy/dx (or d²y/dx²) from tabulated values: differentiate the interpolating
    polynomial (Newton forward near the start, backward near the end)."""
    xs, _ = _xy(x, y)
    a = sp.nsimplify(at)
    near_start = abs(float(a - xs[0])) <= abs(float(a - xs[-1]))
    poly = (newton_forward if near_start else newton_backward)(x, y).polynomial
    val = sp.diff(poly, _X, order).subs(_X, a)
    return Result(value=val, value_float=float(val), using="Newton forward" if near_start else "Newton backward")


# --------------------------------------------------------------------------- integration

def _samples(f, a, b, n):
    if isinstance(f, (list, tuple)) and len(f) == 2 and isinstance(f[0], (list, tuple)):
        xs, ys = np.asarray(f[0], float), np.asarray(f[1], float)
        return xs, ys, None
    e, v, F = _f1(f)
    xs = np.linspace(num(a), num(b), n + 1)
    return xs, np.array([F(t) for t in xs]), (e, v)


def _report(val, sym_info, a, b, rule, h, n):
    out = Result(value=val, rule=rule, h=h, n=n)
    if sym_info is not None:
        e, v = sym_info
        try:
            exact = float(sp.integrate(e, (v, ex(a), ex(b))))
            out["exact"] = exact
            out["error"] = abs(exact - val)
        except Exception:
            pass
    return out


def trapezoidal(f, a=None, b=None, n=6):
    """h/2 [y₀ + 2(y₁ + … + yₙ₋₁) + yₙ]. ``f`` is a function, or ``(xs, ys)`` from a table."""
    xs, ys, info = _samples(f, a, b, n)
    h = xs[1] - xs[0]
    val = h / 2 * (ys[0] + 2 * ys[1:-1].sum() + ys[-1])
    return _report(float(val), info, a, b, "trapezoidal", h, len(xs) - 1)


def simpson_13(f, a=None, b=None, n=6):
    """h/3 [y₀ + 4(odd) + 2(even) + yₙ]; n must be even."""
    xs, ys, info = _samples(f, a, b, n)
    m = len(xs) - 1
    if m % 2:
        raise ValueError("Simpson's 1/3 rule needs an even number of intervals")
    h = xs[1] - xs[0]
    val = h / 3 * (ys[0] + 4 * ys[1:-1:2].sum() + 2 * ys[2:-1:2].sum() + ys[-1])
    return _report(float(val), info, a, b, "Simpson 1/3", h, m)


def simpson_38(f, a=None, b=None, n=6):
    """3h/8 [y₀ + 3(y₁ + y₂ + y₄ + …) + 2(y₃ + y₆ + …) + yₙ]; n a multiple of 3."""
    xs, ys, info = _samples(f, a, b, n)
    m = len(xs) - 1
    if m % 3:
        raise ValueError("Simpson's 3/8 rule needs the number of intervals to be a multiple of 3")
    h = xs[1] - xs[0]
    inner = ys[1:-1]
    idx = np.arange(1, m)
    val = 3 * h / 8 * (ys[0] + 3 * inner[idx % 3 != 0].sum() + 2 * inner[idx % 3 == 0].sum() + ys[-1])
    return _report(float(val), info, a, b, "Simpson 3/8", h, m)


# --------------------------------------------------------------------------- ODEs

def _ode(f):
    e = ex(f, ("x", "y"))
    xs = next((s for s in e.free_symbols if s.name == "x"), sp.Symbol("x"))
    ys = next((s for s in e.free_symbols if s.name == "y"), sp.Symbol("y"))
    return e, xs, ys, sp.lambdify((xs, ys), e, "math")


def _exact(f, x0, y0):
    """Closed-form solution for comparison, when SymPy finds one quickly."""
    try:
        e, xs, ys, _ = _ode(f)
        Y = sp.Function("Y")
        sol = sp.dsolve(sp.Eq(Y(xs).diff(xs), e.subs(ys, Y(xs))), Y(xs), ics={Y(num(x0)): num(y0)})
        return sp.lambdify(xs, sol.rhs, "math")
    except Exception:
        return None


def taylor_method(f, x0, y0, h, steps=1, order=4):
    """Taylor series method: y(x+h) = y + h y' + h²/2! y'' + … (derivatives by implicit differentiation)."""
    e, xs, ys, _ = _ode(f)
    derivs = [e]
    for _ in range(order - 1):
        d = derivs[-1]
        derivs.append(sp.simplify(sp.diff(d, xs) + sp.diff(d, ys) * e))
    fns = [sp.lambdify((xs, ys), d, "math") for d in derivs]
    x, y = num(x0), num(y0)
    table = Table(["n", "x", "y"] + [f"y{chr(39) * (k + 1)}" for k in range(order)])
    for n in range(steps):
        ds = [g(x, y) for g in fns]
        table.add(n, x, y, *ds)
        y = y + sum(h ** (k + 1) / math.factorial(k + 1) * ds[k] for k in range(order))
        x = x + h
    table.add(steps, x, y, *[None] * order)
    return Result(y=y, x=x, derivatives=derivs, table=table)


def _run(stepper, f, x0, y0, h, steps, cols):
    e, xs, ys, F = _ode(f)
    exact = _exact(f, x0, y0)
    x, y = num(x0), num(y0)
    table = Table(["n", "x", "y"] + cols + (["exact"] if exact else []))
    for n in range(steps):
        extra, y1 = stepper(F, x, y, h)
        table.add(n, x, y, *extra, *([exact(x)] if exact else []))
        x, y = x + h, y1
    table.add(steps, x, y, *[None] * len(cols), *([exact(x)] if exact else []))
    return Result(x=x, y=y, table=table)


def euler(f, x0, y0, h, steps):
    """Euler: yₙ₊₁ = yₙ + h f(xₙ, yₙ)."""
    return _run(lambda F, x, y, h: ([F(x, y)], y + h * F(x, y)), f, x0, y0, h, steps, ["f(x,y)"])


def modified_euler(f, x0, y0, h, steps, corrections=1):
    """Heun / modified Euler: predictor y* = y + h f, corrector y + h/2 [f(x,y) + f(x+h, y*)]."""
    def step(F, x, y, h):
        yp = y + h * F(x, y)
        yc = yp
        for _ in range(corrections):
            yc = y + h / 2 * (F(x, y) + F(x + h, yc))
        return [yp, yc], yc
    return _run(step, f, x0, y0, h, steps, ["predictor", "corrector"])


def rk4(f, x0, y0, h, steps):
    """Fourth-order Runge–Kutta with k₁…k₄ in the table."""
    def step(F, x, y, h):
        k1 = h * F(x, y)
        k2 = h * F(x + h / 2, y + k1 / 2)
        k3 = h * F(x + h / 2, y + k2 / 2)
        k4 = h * F(x + h, y + k3)
        return [k1, k2, k3, k4], y + (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return _run(step, f, x0, y0, h, steps, ["k1", "k2", "k3", "k4"])


def _start(f, x0, y0, h, given):
    """Four starting values: given ones, else RK4."""
    if given is not None:
        ys = [num(v) for v in given]
    else:
        r = rk4(f, x0, y0, h, 3)
        ys = [row[2] for row in r.table.rows[:4]]
    return [num(x0) + k * h for k in range(4)], ys


def milne(f, x0, y0, h, steps=1, start=None, corrections=1):
    """Milne predictor–corrector.

    P: yₙ₊₁ = yₙ₋₃ + 4h/3 (2fₙ − fₙ₋₁ + 2fₙ₋₂)
    C: yₙ₊₁ = yₙ₋₁ + h/3 (fₙ₋₁ + 4fₙ + fₙ₊₁)
    ``start``: y₀…y₃ if given in the problem (else computed by RK4).
    """
    e, xs, ys_, F = _ode(f)
    X, Y = _start(f, x0, y0, h, start)
    table = Table(["n", "x", "predicted", "corrected"])
    for _ in range(steps):
        fs = [F(a, b) for a, b in zip(X[-4:], Y[-4:])]
        xn1 = X[-1] + h
        yp = Y[-4] + 4 * h / 3 * (2 * fs[3] - fs[2] + 2 * fs[1])
        yc = yp
        for _ in range(corrections):
            yc = Y[-2] + h / 3 * (fs[2] + 4 * fs[3] + F(xn1, yc))
        table.add(len(X), xn1, yp, yc)
        X.append(xn1)
        Y.append(yc)
    return Result(x=X[-1], y=Y[-1], starting_values=list(zip(X[:4], Y[:4])), table=table)


def adams_bashforth(f, x0, y0, h, steps=1, start=None, corrections=1):
    """Adams–Bashforth predictor with Adams–Moulton corrector (4th order).

    P: yₙ₊₁ = yₙ + h/24 (55fₙ − 59fₙ₋₁ + 37fₙ₋₂ − 9fₙ₋₃)
    C: yₙ₊₁ = yₙ + h/24 (9fₙ₊₁ + 19fₙ − 5fₙ₋₁ + fₙ₋₂)
    """
    e, xs, ys_, F = _ode(f)
    X, Y = _start(f, x0, y0, h, start)
    table = Table(["n", "x", "predicted", "corrected"])
    for _ in range(steps):
        fs = [F(a, b) for a, b in zip(X[-4:], Y[-4:])]
        xn1 = X[-1] + h
        yp = Y[-1] + h / 24 * (55 * fs[3] - 59 * fs[2] + 37 * fs[1] - 9 * fs[0])
        yc = yp
        for _ in range(corrections):
            yc = Y[-1] + h / 24 * (9 * F(xn1, yc) + 19 * fs[3] - 5 * fs[2] + fs[1])
        table.add(len(X), xn1, yp, yc)
        X.append(xn1)
        Y.append(yc)
    return Result(x=X[-1], y=Y[-1], starting_values=list(zip(X[:4], Y[:4])), table=table)

###############################################################################
# probability
###############################################################################
# Probability: Bayes, random variables from a pmf/pdf, standard distributions,
# joint distributions, correlation and regression, random processes.

_PX = sp.Symbol("x", real=True)
_PT = sp.Symbol("t", real=True)


def _real_symbols(e, names=("x", "y", "t", "tau")):
    reps = {s: sp.Symbol(s.name, real=True) for s in e.free_symbols if s.name in names}
    return e.xreplace(reps)


def bayes(priors, likelihoods, names=None):
    """P(Aᵢ | B) = P(Aᵢ) P(B | Aᵢ) / Σⱼ P(Aⱼ) P(B | Aⱼ)."""
    P = [sp.nsimplify(p) for p in priors]
    L = [sp.nsimplify(l) for l in likelihoods]
    names = names or [f"A{i + 1}" for i in range(len(P))]
    total = sum(p * l for p, l in zip(P, L))
    table = Table(["event", "P(A)", "P(B|A)", "P(A)P(B|A)", "P(A|B)"])
    post = {}
    for n, p, l in zip(names, P, L):
        post[n] = p * l / total
        table.add(n, p, l, p * l, post[n])
    return Result(total_probability=total, posteriors=post, table=table)


# --------------------------------------------------------------------------- random variables

class _RV(Result):
    def prob(self, a=None, b=None):
        return self["_prob"](a, b)


def discrete_rv(pmf, values=None):
    """Discrete RV from ``{x: P(x)}`` (probabilities may contain one unknown k) or
    a formula with ``values``: ``discrete_rv("k x^2", values=[1, 2, 3])``."""
    if isinstance(pmf, dict):
        xs = [sp.nsimplify(v) for v in pmf]
        ps = [ex(p) if isinstance(p, str) else sp.nsimplify(p) for p in pmf.values()]
    else:
        e = _real_symbols(ex(pmf))
        xs = [sp.nsimplify(v) for v in values]
        ps = [e.subs(_PX, v) for v in xs]
    unknowns = set().union(*[sp.sympify(p).free_symbols for p in ps])
    k = None
    if unknowns:
        sols = [s_ for s_ in sp.solve(sum(ps) - 1, list(unknowns)) if not isinstance(s_, dict)]
        sols = [s_ for s_ in sols if all(sp.sympify(p).subs(list(unknowns)[0], s_) >= 0 for p in ps)]
        k = sols[0]
        ps = [sp.sympify(p).subs(list(unknowns)[0], k) for p in ps]
    t = sp.Symbol("t")
    mean = sum(x * p for x, p in zip(xs, ps))
    ex2 = sum(x**2 * p for x, p in zip(xs, ps))
    var = sp.simplify(ex2 - mean**2)
    cdf, acc = [], 0
    table = Table(["x", "P(X = x)", "F(x)"])
    for x, p in zip(xs, ps):
        acc += p
        cdf.append(acc)
        table.add(x, p, acc)

    def prob(a=None, b=None):
        lo = -sp.oo if a is None else sp.nsimplify(a)
        hi = sp.oo if b is None else sp.nsimplify(b)
        return sum(p for x, p in zip(xs, ps) if lo <= x <= hi)

    out = _RV(**({"k": k} if k is not None else {}), table=table, mean=sp.simplify(mean),
              variance=var, sd=sp.sqrt(var),
              mgf=sp.simplify(sum(p * sp.exp(t * x) for x, p in zip(xs, ps))),
              _prob=prob, _values=xs, _probs=ps)
    out["moment"] = lambda r, about=0: sp.simplify(sum((x - about) ** r * p for x, p in zip(xs, ps)))
    return out


def continuous_rv(pdf, support=(0, 1)):
    """Continuous RV from a pdf on an interval (may contain one constant k), or a list of
    pieces ``[(expr, a, b), ...]``. Gives k, mean, variance, cdf, mgf, moments, probabilities."""
    pieces = pdf if isinstance(pdf, list) else [(pdf, *support)]
    pieces = [(_real_symbols(ex(e)), ex(a), ex(b)) for e, a, b in pieces]
    unknowns = set().union(*[e.free_symbols - {_PX} for e, _, _ in pieces])
    total = sum(sp.integrate(e, (_PX, a, b)) for e, a, b in pieces)
    k = None
    if unknowns:
        u = sorted(unknowns, key=lambda s_: s_.name)[0]
        k = sp.solve(sp.Eq(total, 1), u)[0]
        pieces = [(e.subs(u, k), a, b) for e, a, b in pieces]
    E = lambda g, **kw: sp.simplify(sum(sp.integrate(g * e, (_PX, a, b), **kw) for e, a, b in pieces))
    mean = E(_PX)
    var = sp.simplify(E(_PX**2) - mean**2)
    t = sp.Symbol("t")
    cdf_pieces, acc = [], 0
    s_ = sp.Symbol("s", real=True)
    for e, a, b in pieces:
        F = acc + sp.integrate(e.subs(_PX, s_), (s_, a, _PX))
        cdf_pieces.append((sp.simplify(F), sp.And(_PX >= a, _PX < b)))
        acc += sp.integrate(e, (_PX, a, b))
    lo, hi = pieces[0][1], pieces[-1][2]
    cdf = sp.Piecewise((0, _PX < lo), *cdf_pieces, (1, True))

    def prob(a=None, b=None):
        A = lo if a is None else ex(a)
        B = hi if b is None else ex(b)
        tot = 0
        for e, pa, pb in pieces:
            l, r = sp.Max(A, pa), sp.Min(B, pb)
            if (r - l).is_number and r <= l:
                continue
            tot += sp.integrate(e, (_PX, l, r))
        return sp.simplify(tot)

    try:
        mgf = sp.simplify(E(sp.exp(t * _PX), conds="none"))
    except Exception:
        mgf = None
    out = _RV(**({"k": k} if k is not None else {}),
              pdf=sp.Piecewise(*[(e, sp.And(_PX >= a, _PX <= b)) for e, a, b in pieces], (0, True)),
              mean=mean, variance=var, sd=sp.sqrt(var), cdf=cdf, mgf=mgf, _prob=prob)
    out["moment"] = lambda r, about=0: E((_PX - about) ** r)
    return out


# --------------------------------------------------------------------------- standard distributions

class Distribution(Result):
    def pmf(self, k):
        return self["_rv"].pmf(num(k))

    def pdf(self, x):
        return self["_rv"].pdf(num(x))

    def cdf(self, x):
        return float(self["_rv"].cdf(num(x)))

    def prob(self, a=None, b=None):
        """P(a ≤ X ≤ b) (inclusive for discrete)."""
        rv = self["_rv"]
        discrete = hasattr(rv.dist, "pmf")
        lo = -np.inf if a is None else num(a)
        hi = np.inf if b is None else num(b)
        if discrete:
            return float(rv.cdf(hi) - rv.cdf(np.ceil(lo) - 1))
        return float(rv.cdf(hi) - rv.cdf(lo))

    def plot(self, show=True, save=None):
        rv = self["_rv"]
        plt = _plt()
        fig, ax = plt.subplots(figsize=(7, 4.2))
        if hasattr(rv.dist, "pmf"):
            lo, hi = rv.ppf(0.0005), rv.ppf(0.9995)
            ks = np.arange(int(max(lo, 0)), int(hi) + 1)
            ax.bar(ks, rv.pmf(ks), color=ACCENT, width=0.7)
            ax.set_ylabel("P(X = k)")
        else:
            lo, hi = rv.ppf(0.001), rv.ppf(0.999)
            xs = np.linspace(lo, hi, 400)
            ax.plot(xs, rv.pdf(xs), color=ACCENT, linewidth=2)
            ax.set_ylabel("f(x)")
        _style(ax)
        return _finish(fig, ax, self["name"], None, show, save)


def _dist(name, rv, mean, var, mgf, formula):
    return Distribution(name=name, formula=formula, mean=sp.simplify(mean), variance=sp.simplify(var),
                        mgf=sp.simplify(mgf), _rv=rv)


def binomial(n, p):
    from scipy import stats
    n_, p_ = sp.nsimplify(n), sp.nsimplify(p)
    t = sp.Symbol("t")
    return _dist(f"Binomial(n={n}, p={p})", stats.binom(int(n), float(p)), n_ * p_, n_ * p_ * (1 - p_),
                 (1 - p_ + p_ * sp.exp(t)) ** n_, "P(X = k) = C(n,k) pᵏ (1−p)ⁿ⁻ᵏ")


def poisson(lam):
    from scipy import stats
    l = sp.nsimplify(lam)
    t = sp.Symbol("t")
    return _dist(f"Poisson(λ={lam})", stats.poisson(float(lam)), l, l, sp.exp(l * (sp.exp(t) - 1)),
                 "P(X = k) = e^(−λ) λᵏ / k!")


def normal(mu=0, sigma=1):
    from scipy import stats
    m, s_ = sp.nsimplify(mu), sp.nsimplify(sigma)
    t = sp.Symbol("t")
    d = _dist(f"Normal(μ={mu}, σ={sigma})", stats.norm(float(mu), float(sigma)), m, s_**2,
              sp.exp(m * t + s_**2 * t**2 / 2), "f(x) = e^(−(x−μ)²/2σ²) / (σ√(2π))")
    d["z"] = lambda x: (num(x) - float(mu)) / float(sigma)
    return d


def exponential(lam):
    from scipy import stats
    l = sp.nsimplify(lam)
    t = sp.Symbol("t")
    return _dist(f"Exponential(λ={lam})", stats.expon(scale=1 / float(lam)), 1 / l, 1 / l**2,
                 l / (l - t), "f(x) = λ e^(−λx), x ≥ 0")


def uniform(a, b):
    from scipy import stats
    A, B = sp.nsimplify(a), sp.nsimplify(b)
    t = sp.Symbol("t")
    return _dist(f"Uniform({a}, {b})", stats.uniform(float(a), float(b) - float(a)), (A + B) / 2,
                 (B - A) ** 2 / 12, (sp.exp(B * t) - sp.exp(A * t)) / (t * (B - A)), "f(x) = 1/(b − a)")


# --------------------------------------------------------------------------- joint

def joint_discrete(table, x_values, y_values):
    """Joint pmf from a table (rows = x values, columns = y values); may contain k."""
    P = sp.Matrix([[ex(c) if isinstance(c, str) else sp.nsimplify(c) for c in row] for row in table])
    unknowns = set().union(*[c.free_symbols for c in P])
    out = Result()
    if unknowns:
        u = list(unknowns)[0]
        k = sp.solve(sum(P) - 1, u)[0]
        P = P.subs(u, k)
        out["k"] = k
    xs = [sp.nsimplify(v) for v in x_values]
    ys = [sp.nsimplify(v) for v in y_values]
    px = [sum(P[i, :]) for i in range(len(xs))]
    py = [sum(P[:, j]) for j in range(len(ys))]
    EX = sum(x * p for x, p in zip(xs, px))
    EY = sum(y * p for y, p in zip(ys, py))
    EXY = sum(xs[i] * ys[j] * P[i, j] for i in range(len(xs)) for j in range(len(ys)))
    VX = sum(x**2 * p for x, p in zip(xs, px)) - EX**2
    VY = sum(y**2 * p for y, p in zip(ys, py)) - EY**2
    cov = EXY - EX * EY
    indep = all(sp.simplify(P[i, j] - px[i] * py[j]) == 0 for i in range(len(xs)) for j in range(len(ys)))
    out.update(joint=P, marginal_x=dict(zip(xs, px)), marginal_y=dict(zip(ys, py)), E_X=EX, E_Y=EY,
               E_XY=EXY, var_X=VX, var_Y=VY, covariance=cov,
               correlation=sp.simplify(cov / sp.sqrt(VX * VY)) if VX * VY != 0 else None,
               independent=indep)
    return out


def joint_continuous(pdf, x_range, y_range):
    """Joint pdf f(x, y) on a region (y-limits may depend on x). May contain one constant k."""
    x, y = sp.symbols("x y", real=True)
    f = _real_symbols(ex(pdf))
    xa, xb = (_real_symbols(ex(v)) for v in x_range)
    ya, yb = (_real_symbols(ex(v)) for v in y_range)
    I = lambda g: sp.simplify(sp.integrate(g * f, (y, ya, yb), (x, xa, xb)))
    out = Result()
    unknowns = f.free_symbols - {x, y}
    if unknowns:
        u = sorted(unknowns, key=lambda s_: s_.name)[0]
        k = sp.solve(sp.Eq(I(1), 1), u)[0]
        f = f.subs(u, k)
        out["k"] = k
    fx = sp.simplify(sp.integrate(f, (y, ya, yb)))
    rect = not (ya.has(x) or yb.has(x))
    fy = sp.simplify(sp.integrate(f, (x, xa, xb))) if rect else "region isn't rectangular — integrate over x for each y"
    EX, EY, EXY = I(x), I(y), I(x * y)
    VX, VY = sp.simplify(I(x**2) - EX**2), sp.simplify(I(y**2) - EY**2)
    cov = sp.simplify(EXY - EX * EY)
    out.update(marginal_x=fx, marginal_y=fy, conditional_y_given_x=sp.simplify(f / fx),
               E_X=EX, E_Y=EY, E_XY=EXY, var_X=VX, var_Y=VY, covariance=cov,
               correlation=sp.simplify(cov / sp.sqrt(VX * VY)),
               independent=rect and not isinstance(fy, str) and sp.simplify(f - fx * fy) == 0)
    return out


# --------------------------------------------------------------------------- correlation, regression

def correlation(x, y):
    xs, ys = np.asarray(x, float), np.asarray(y, float)
    return float(np.corrcoef(xs, ys)[0, 1])


def regression(x, y):
    """Karl Pearson's r and both regression lines (y on x, x on y)."""
    xs, ys = np.asarray(x, float), np.asarray(y, float)
    mx, my = xs.mean(), ys.mean()
    sxy = ((xs - mx) * (ys - my)).sum()
    sxx, syy = ((xs - mx) ** 2).sum(), ((ys - my) ** 2).sum()
    byx, bxy = sxy / sxx, sxy / syy
    r = sxy / np.sqrt(sxx * syy)
    X_, Y_ = sp.symbols("x y")
    return Result(r=float(r), mean_x=float(mx), mean_y=float(my), b_yx=float(byx), b_xy=float(bxy),
                  y_on_x=sp.Eq(Y_, sp.Float(byx, 6) * X_ + sp.Float(my - byx * mx, 6)),
                  x_on_y=sp.Eq(X_, sp.Float(bxy, 6) * Y_ + sp.Float(mx - bxy * my, 6)),
                  check="r² = b_yx · b_xy")


def rank_correlation(x, y):
    """Spearman's rank correlation (average ranks for ties)."""
    from scipy.stats import rankdata
    rx, ry = rankdata(x), rankdata(y)
    d2 = float(((rx - ry) ** 2).sum())
    n = len(rx)
    return Result(ranks_x=list(rx), ranks_y=list(ry), sum_d2=d2,
                  rho=float(np.corrcoef(rx, ry)[0, 1]),
                  formula_value=1 - 6 * d2 / (n * (n**2 - 1)))


# --------------------------------------------------------------------------- random processes

def random_process(expr, random_vars, pdfs=None):
    """Mean, autocorrelation and wide-sense stationarity of X(t) = g(t, θ, …).

    random_vars: ``{"theta": ("uniform", 0, "2pi")}`` or ``{"A": ("pdf", "1/2", -1, 1)}``.
    ``random_process("A cos(w t + theta)", {"theta": ("uniform", 0, "2pi")})``
    """
    tau = sp.Symbol("tau", real=True)
    t1 = sp.Symbol("t", real=True)
    g = _real_symbols(ex(expr, ("t", "theta", "phi", "A", "B")))
    def expect(h):
        for name, spec in random_vars.items():
            v = next((s_ for s_ in h.free_symbols if s_.name == name), sp.Symbol(name))
            kind = spec[0]
            if kind == "uniform":
                a, b = ex(spec[1]), ex(spec[2])
                h = sp.integrate(h / (b - a), (v, a, b))
            else:
                dens, a, b = ex(spec[1]), ex(spec[2]), ex(spec[3])
                h = sp.integrate(h * dens.subs(sp.Symbol("x"), v), (v, a, b))
        return sp.simplify(h)
    mean = expect(g)
    R = expect(g * g.subs(t1, t1 + tau))
    R = sp.simplify(sp.trigsimp(R))
    wss = not mean.has(t1) and not R.has(t1)
    out = Result(mean=mean, autocorrelation=R, wide_sense_stationary=wss)
    if wss:
        out["power"] = sp.simplify(R.subs(tau, 0))
        out["psd"] = psd(R)
    return out


def psd(R):
    """S(ω) = ∫ R(τ) e^{−iωτ} dτ. Cosines become delta pairs, e^{−a|τ|} → 2a/(a² + ω²)."""
    tau = next((s_ for s_ in sp.sympify(R).free_symbols if s_.name == "tau"), sp.Symbol("tau", real=True))
    w = sp.Symbol("omega", real=True)
    out = 0
    for term in sp.Add.make_args(sp.expand(sp.sympify(R).rewrite(sp.exp))):
        c, g = term.as_independent(tau, as_Add=False)
        if g == 1:
            out += 2 * sp.pi * c * sp.DiracDelta(w)
            continue
        if isinstance(g, sp.exp):
            a = sp.simplify(g.args[0] / tau)
            if not a.has(tau) and (sp.I * a).is_real:   # e^{i b τ}
                b = sp.simplify(a / sp.I)
                out += 2 * sp.pi * c * sp.DiracDelta(w - b)
                continue
        out += sp.integrate(term * sp.exp(-sp.I * w * tau), (tau, -sp.oo, sp.oo), conds="none")
    return sp.simplify(out)


def white_noise(N0="N0"):
    tau = sp.Symbol("tau", real=True)
    n0 = ex(N0)
    return Result(autocorrelation=n0 / 2 * sp.DiracDelta(tau), psd=n0 / 2,
                  note="flat PSD at all frequencies; samples at different times are uncorrelated")

###############################################################################
# stats
###############################################################################
# Statistical inference: sampling distributions, confidence intervals and the
# z, t, χ² and F tests. Every test returns the statistic, critical value, p-value and
# the decision in words.
#
# alternative: "two-sided" (≠), "greater" (>), "less" (<).

def _decide(stat, dist, alternative, alpha, df=None):
    if alternative == "two-sided":
        crit = dist.ppf(1 - alpha / 2)
        p = 2 * (1 - dist.cdf(abs(stat)))
        reject = abs(stat) > crit
        crit_txt = f"±{crit:.4f}"
    elif alternative == "greater":
        crit = dist.ppf(1 - alpha)
        p = 1 - dist.cdf(stat)
        reject = stat > crit
        crit_txt = f"{crit:.4f}"
    elif alternative == "less":
        crit = dist.ppf(alpha)
        p = dist.cdf(stat)
        reject = stat < crit
        crit_txt = f"{crit:.4f}"
    else:
        raise ValueError("alternative must be 'two-sided', 'greater' or 'less'")
    out = Result(statistic=float(stat), critical=crit_txt, p_value=float(p),
                 decision=("reject H₀" if reject else "fail to reject H₀") + f" at α = {alpha}")
    if df is not None:
        out["df"] = df
    return out


def _summ(data):
    a = np.asarray(data, float)
    return a.mean(), a.std(ddof=1), len(a)


def describe(data):
    a = np.asarray(data, float)
    return Result(n=len(a), mean=float(a.mean()), median=float(np.median(a)),
                  sd_sample=float(a.std(ddof=1)), sd_population=float(a.std()),
                  variance_sample=float(a.var(ddof=1)), min=float(a.min()), max=float(a.max()))


def sampling_mean(mu, sigma, n, a=None, b=None):
    """Central limit theorem: X̄ ~ N(μ, σ/√n); optionally P(a < X̄ < b)."""
    se = sigma / np.sqrt(n)
    out = Result(mean=mu, standard_error=float(se))
    if a is not None or b is not None:
        lo = -np.inf if a is None else (a - mu) / se
        hi = np.inf if b is None else (b - mu) / se
        out["probability"] = float(st.norm.cdf(hi) - st.norm.cdf(lo))
    return out


def ci_mean(data=None, *, mean=None, sd=None, n=None, conf=0.95, sigma_known=None):
    """Confidence interval for μ (z if σ known or n ≥ 30, else t)."""
    if data is not None:
        mean, sd, n = _summ(data)
    use_z = sigma_known if sigma_known is not None else n >= 30
    q = st.norm.ppf((1 + conf) / 2) if use_z else st.t.ppf((1 + conf) / 2, n - 1)
    half = q * sd / np.sqrt(n)
    return Result(interval=(float(mean - half), float(mean + half)), margin=float(half),
                  using=("z" if use_z else f"t (df = {n - 1})"), critical=float(q))


def ci_proportion(x, n, conf=0.95):
    p = x / n
    q = st.norm.ppf((1 + conf) / 2)
    half = q * np.sqrt(p * (1 - p) / n)
    return Result(p_hat=p, interval=(float(p - half), float(p + half)), margin=float(half))


def z_test(data=None, mu0=0, *, mean=None, sigma=None, n=None, alternative="two-sided", alpha=0.05):
    """Large-sample / known-σ test for one mean: z = (x̄ − μ₀)/(σ/√n)."""
    if data is not None:
        mean, s, n = _summ(data)
        sigma = sigma or s
    z = (mean - mu0) / (sigma / np.sqrt(n))
    return _decide(z, st.norm, alternative, alpha)


def z_test_two(mean1, sd1, n1, mean2, sd2, n2, alternative="two-sided", alpha=0.05, delta=0):
    """Difference of two means (large samples)."""
    z = (mean1 - mean2 - delta) / np.sqrt(sd1**2 / n1 + sd2**2 / n2)
    return _decide(z, st.norm, alternative, alpha)


def z_test_proportion(x, n, p0, alternative="two-sided", alpha=0.05):
    p = x / n
    z = (p - p0) / np.sqrt(p0 * (1 - p0) / n)
    return _decide(z, st.norm, alternative, alpha)


def z_test_two_proportions(x1, n1, x2, n2, alternative="two-sided", alpha=0.05):
    p1, p2 = x1 / n1, x2 / n2
    P = (x1 + x2) / (n1 + n2)
    z = (p1 - p2) / np.sqrt(P * (1 - P) * (1 / n1 + 1 / n2))
    return _decide(z, st.norm, alternative, alpha)


def t_test(data=None, mu0=0, *, mean=None, sd=None, n=None, alternative="two-sided", alpha=0.05):
    """Student's t for one mean (small samples): t = (x̄ − μ₀)/(s/√n), df = n − 1."""
    if data is not None:
        mean, sd, n = _summ(data)
    t = (mean - mu0) / (sd / np.sqrt(n))
    return _decide(t, st.t(n - 1), alternative, alpha, df=n - 1)


def t_test_two(x, y, alternative="two-sided", alpha=0.05):
    """Two independent samples, pooled variance; df = n₁ + n₂ − 2."""
    m1, s1, n1 = _summ(x)
    m2, s2, n2 = _summ(y)
    sp2 = ((n1 - 1) * s1**2 + (n2 - 1) * s2**2) / (n1 + n2 - 2)
    t = (m1 - m2) / np.sqrt(sp2 * (1 / n1 + 1 / n2))
    out = _decide(t, st.t(n1 + n2 - 2), alternative, alpha, df=n1 + n2 - 2)
    out["pooled_sd"] = float(np.sqrt(sp2))
    return out


def t_test_paired(before, after, alternative="two-sided", alpha=0.05):
    d = np.asarray(after, float) - np.asarray(before, float)
    return t_test(d, 0, alternative=alternative, alpha=alpha)


def chi2_goodness(observed, expected=None, probs=None, alpha=0.05, params_estimated=0):
    """χ² goodness of fit; df = k − 1 − (number of estimated parameters)."""
    O = np.asarray(observed, float)
    if expected is None:
        probs = np.full(len(O), 1 / len(O)) if probs is None else np.asarray(probs, float)
        E = O.sum() * probs
    else:
        E = np.asarray(expected, float)
    chi = ((O - E) ** 2 / E).sum()
    df = len(O) - 1 - params_estimated
    table = Table(["O", "E", "(O−E)²/E"], [[o, round(e, 4), round((o - e) ** 2 / e, 4)] for o, e in zip(O, E)])
    out = _decide(chi, st.chi2(df), "greater", alpha, df=df)
    out["table"] = table
    return out


def chi2_independence(table, alpha=0.05, yates=False):
    """χ² test of independence for a contingency table; df = (r − 1)(c − 1)."""
    O = np.asarray(table, float)
    chi, p, df, E = st.chi2_contingency(O, correction=yates)
    out = _decide(chi, st.chi2(df), "greater", alpha, df=int(df))
    out["expected"] = np.round(E, 4).tolist()
    return out


def f_test(x=None, y=None, *, s1=None, n1=None, s2=None, n2=None, alpha=0.05):
    """F = s₁²/s₂² (larger variance on top) for equality of two variances."""
    if x is not None:
        _, s1, n1 = _summ(x)
        _, s2, n2 = _summ(y)
    if s1**2 < s2**2:
        s1, n1, s2, n2 = s2, n2, s1, n1
    F = s1**2 / s2**2
    out = _decide(F, st.f(n1 - 1, n2 - 1), "greater", alpha, df=(n1 - 1, n2 - 1))
    return out

###############################################################################
# markov
###############################################################################
# Markov chains (transition matrices, Chapman–Kolmogorov, steady state, classification)
# and M/M/1 queues.

class MarkovChain:
    """Discrete-time Markov chain.

    >>> mc = MarkovChain("0 2/3 1/3; 1/2 0 1/2; 1/2 1/2 0")
    >>> mc.steady_state(); mc.n_step(2); mc.distribution("1 0 0", 3); mc.classify()
    """

    def __init__(self, P, states=None):
        self.P = matrix(P)
        n = self.P.shape[0]
        if self.P.shape != (n, n):
            raise ValueError("transition matrix must be square")
        for i in range(n):
            if sp.simplify(sum(self.P[i, :]) - 1) != 0:
                raise ValueError(f"row {i + 1} sums to {sum(self.P[i, :])}, not 1")
        self.states = list(states) if states else [str(i + 1) for i in range(n)]

    def __repr__(self):
        return f"MarkovChain(states={self.states})\n" + sp.pretty(self.P, use_unicode=True)

    def n_step(self, n):
        """P⁽ⁿ⁾ = Pⁿ (Chapman–Kolmogorov: P⁽ᵐ⁺ⁿ⁾ = P⁽ᵐ⁾P⁽ⁿ⁾)."""
        return self.P ** n

    def chapman_kolmogorov(self, m, n):
        return Result(P_m_plus_n=self.P ** (m + n), product=self.P ** m * self.P ** n,
                      equal=(self.P ** (m + n) - self.P ** m * self.P ** n).is_zero_matrix)

    def distribution(self, initial, n):
        """State probabilities after n steps: p⁽ⁿ⁾ = p⁽⁰⁾ Pⁿ."""
        p0 = matrix(initial)
        p0 = p0.reshape(1, len(p0))
        return list(p0 * self.P ** n)

    def steady_state(self):
        """π with πP = π, Σπ = 1."""
        n = self.P.shape[0]
        pi = sp.symbols(f"pi1:{n + 1}")
        v = sp.Matrix([pi])
        eqs = list(v * self.P - v) + [sum(pi) - 1]
        sol = sp.solve(eqs, pi, dict=True)
        if not sol:
            raise ValueError("no unique stationary distribution")
        return dict(zip(self.states, [sp.simplify(sol[0].get(p, p)) for p in pi]))

    def _graph(self):
        G = nx.DiGraph()
        n = self.P.shape[0]
        G.add_nodes_from(range(n))
        G.add_edges_from((i, j) for i in range(n) for j in range(n) if self.P[i, j] != 0)
        return G

    def is_irreducible(self):
        return nx.is_strongly_connected(self._graph())

    def period(self, state=0):
        """gcd of return times to a state (1 = aperiodic)."""
        i = self.states.index(str(state)) if not isinstance(state, int) else state
        G = self._graph()
        lengths, frontier = set(), {i}
        n = self.P.shape[0]
        for step in range(1, 2 * n * n + 1):
            frontier = {k for j in frontier for k in G.successors(j)}
            if i in frontier:
                lengths.add(step)
        return math.gcd(*lengths) if lengths else 0

    def absorbing_states(self):
        return [self.states[i] for i in range(self.P.shape[0]) if self.P[i, i] == 1]

    def classify(self):
        """Communicating classes; recurrent vs transient; periods; ergodicity."""
        G = self._graph()
        cond = nx.condensation(G)
        table = Table(["class", "type", "period"])
        for c in nx.topological_sort(cond):
            members = sorted(cond.nodes[c]["members"])
            closed = cond.out_degree(c) == 0
            table.add("{" + ", ".join(self.states[m] for m in members) + "}",
                      "recurrent (closed)" if closed else "transient", self.period(members[0]))
        irreducible = self.is_irreducible()
        aperiodic = irreducible and self.period(0) == 1
        return Result(table=table, irreducible=irreducible, aperiodic=aperiodic,
                      ergodic=irreducible and aperiodic, absorbing=self.absorbing_states())

    def plot(self, show=True, save=None):
        plt = _plt()
        G = self._graph()
        fig, ax = plt.subplots(figsize=(6, 5))
        pos = nx.circular_layout(G)
        nx.draw_networkx_nodes(G, pos, ax=ax, node_color=ACCENT, node_size=900)
        nx.draw_networkx_labels(G, pos, ax=ax, labels={i: s for i, s in enumerate(self.states)},
                                font_color="white")
        nx.draw_networkx_edges(G, pos, ax=ax, arrows=True, connectionstyle="arc3,rad=0.15",
                               node_size=900, edge_color="#666666")
        nx.draw_networkx_edge_labels(G, pos, ax=ax, edge_labels={(i, j): sp.sstr(self.P[i, j]) for i, j in G.edges},
                                     font_size=8, label_pos=0.3, font_color=INK)
        ax.axis("off")
        return _finish(fig, ax, "transition diagram", None, show, save)


def mm1(arrival_rate, service_rate):
    """M/M/1 queue: ρ = λ/μ, Ls, Lq, Ws, Wq and probabilities (needs λ < μ)."""
    lam, mu = sp.nsimplify(arrival_rate), sp.nsimplify(service_rate)
    if lam >= mu:
        raise ValueError("λ ≥ μ: the queue grows without bound (no steady state)")
    rho = lam / mu
    n, k, t = sp.symbols("n k t")   # plain symbols, so .subs("n", 3) works
    return Result(
        rho=rho, P0=1 - rho,
        Ls=lam / (mu - lam), Lq=lam**2 / (mu * (mu - lam)),
        Ws=1 / (mu - lam), Wq=lam / (mu * (mu - lam)),
        Pn=(1 - rho) * rho**n, P_at_least_k=rho**k,
        P_wait_in_system_gt_t=sp.exp(-(mu - lam) * t),
        P_wait_in_queue_gt_t=rho * sp.exp(-(mu - lam) * t),
        units="L in customers, W in the time unit of the rates",
    )

###############################################################################
# discrete
###############################################################################
# Discrete mathematics: propositional & predicate logic, sets, relations, posets and
# lattices, combinatorics and recurrence relations.
#
# Logic accepts ~ ! ¬ not | & ∧ and | | ∨ or | ^ ⊕ xor | -> → => implies | <-> ↔ iff,
# constants T/F/1/0.

# --------------------------------------------------------------------------- propositional logic

_TOK = re.compile(r"\s*(<->|<=>|↔|->|=>|→|&&|\|\||[~!¬&∧|∨^⊕()]|[A-Za-z_]\w*|[01])")
_KIND = {"~": "NOT", "!": "NOT", "¬": "NOT", "not": "NOT",
         "&": "AND", "&&": "AND", "∧": "AND", "and": "AND",
         "|": "OR", "||": "OR", "∨": "OR", "or": "OR",
         "^": "XOR", "⊕": "XOR", "xor": "XOR",
         "->": "IMP", "=>": "IMP", "→": "IMP", "implies": "IMP",
         "<->": "IFF", "<=>": "IFF", "↔": "IFF", "iff": "IFF",
         "(": "(", ")": ")"}


class _LogicParser:
    def __init__(self, text):
        pos, toks = 0, []
        text = text.strip()
        while pos < len(text):
            m = _TOK.match(text, pos)
            if not m:
                raise ValueError(f"can't read logic near {text[pos:]!r}")
            toks.append(m.group(1))
            pos = m.end()
        self.toks, self.i = toks, 0
        self.subs = []

    def peek(self):
        return _KIND.get(self.toks[self.i], "ATOM") if self.i < len(self.toks) else None

    def take(self):
        t = self.toks[self.i]
        self.i += 1
        return t

    def note(self, e):
        if not isinstance(e, sp.Symbol) and e not in self.subs:
            self.subs.append(e)
        return e

    def parse(self):
        e = self.iff()
        if self.i != len(self.toks):
            raise ValueError(f"unexpected {self.toks[self.i]!r}")
        return e

    def iff(self):
        e = self.imp()
        while self.peek() == "IFF":
            self.take()
            e = self.note(_boolalg.Equivalent(e, self.imp(), evaluate=False))
        return e

    def imp(self):
        e = self.or_()
        if self.peek() == "IMP":
            self.take()
            e = self.note(_boolalg.Implies(e, self.imp(), evaluate=False))
        return e

    def or_(self):
        e = self.xor()
        while self.peek() == "OR":
            self.take()
            e = self.note(_boolalg.Or(e, self.xor(), evaluate=False))
        return e

    def xor(self):
        e = self.and_()
        while self.peek() == "XOR":
            self.take()
            e = self.note(_boolalg.Xor(e, self.and_(), evaluate=False))
        return e

    def and_(self):
        e = self.not_()
        while self.peek() == "AND":
            self.take()
            e = self.note(_boolalg.And(e, self.not_(), evaluate=False))
        return e

    def not_(self):
        if self.peek() == "NOT":
            self.take()
            return self.note(_boolalg.Not(self.not_()))
        return self.atom()

    def atom(self):
        t = self.take()
        if t == "(":
            e = self.iff()
            if self.take() != ")":
                raise ValueError("missing ')'")
            return e
        if t in ("T", "True", "1"):
            return _boolalg.true
        if t in ("F", "False", "0"):
            return _boolalg.false
        return sp.Symbol(t)


def logic(text):
    """Parse a propositional formula into a SymPy boolean expression."""
    return text if isinstance(text, _boolalg.Boolean) else _LogicParser(text).parse()


def lstr(e):
    """Textbook notation: ¬ ∧ ∨ → ↔ ⊕."""
    def wrap(a):
        return lstr(a) if isinstance(a, (sp.Symbol, _boolalg.Not, _boolalg.BooleanTrue, _boolalg.BooleanFalse)) else f"({lstr(a)})"
    if isinstance(e, sp.Symbol):
        return e.name
    if e is _boolalg.true:
        return "T"
    if e is _boolalg.false:
        return "F"
    if isinstance(e, _boolalg.Not):
        return "¬" + wrap(e.args[0])
    op = {_boolalg.And: " ∧ ", _boolalg.Or: " ∨ ", _boolalg.Implies: " → ", _boolalg.Equivalent: " ↔ ", _boolalg.Xor: " ⊕ "}[type(e)]
    return op.join(wrap(a) for a in e.args)


def _vars(*es):
    return sorted(set().union(*[e.free_symbols for e in es]), key=lambda s: s.name)


def truth_table(expr, subformulas=True):
    """Truth table (T before F, as in textbooks), with a column per sub-formula."""
    p = _LogicParser(expr) if isinstance(expr, str) else None
    e = p.parse() if p else expr
    cols = (p.subs if p and subformulas else [e])
    if e not in cols:
        cols.append(e)
    vs = _vars(e)
    table = Table([v.name for v in vs] + [lstr(c) for c in cols])
    for vals in itertools.product([True, False], repeat=len(vs)):
        env = dict(zip(vs, vals))
        row = ["T" if v else "F" for v in vals]
        row += ["T" if bool(c.subs(env)) else "F" for c in cols]
        table.add(*row)
    return table


def classify(expr):
    e = logic(expr)
    if satisfiable(_boolalg.Not(e)) is False:
        return "tautology"
    if satisfiable(e) is False:
        return "contradiction"
    return "contingency"


def equivalent(a, b):
    A, Bx = logic(a), logic(b)
    return classify(_boolalg.Equivalent(A, Bx)) == "tautology"


def cnf(expr):
    return lstr(_boolalg.to_cnf(logic(expr), simplify=True))


def dnf(expr):
    return lstr(_boolalg.to_dnf(logic(expr), simplify=True))


def simplify_logic(expr):
    return lstr(_boolalg.simplify_logic(logic(expr)))


def valid_argument(premises, conclusion):
    """Is (P₁ ∧ … ∧ Pₙ) → C a tautology? Gives a counterexample row if not."""
    Ps = [logic(p) for p in premises]
    C = logic(conclusion)
    ce = satisfiable(_boolalg.And(*Ps, _boolalg.Not(C)))
    return Result(valid=ce is False,
                  counterexample=None if ce is False else {k.name: v for k, v in ce.items()})


def quantified(statement, domain):
    """Evaluate a quantified statement over a finite domain.

    ``quantified("forall x exists y: x + y == 0", range(-3, 4))`` — the body is a
    Python-style condition (==, <, and, or, not, %, abs, ...).
    """
    m = re.match(r"\s*((?:(?:forall|∀|exists|∃)\s*[A-Za-z_]\w*\s*[,:.]?\s*)+)(.*)$", statement)
    if not m:
        raise ValueError("start with quantifiers, e.g. 'forall x exists y: ...'")
    quants = re.findall(r"(forall|∀|exists|∃)\s*([A-Za-z_]\w*)", m.group(1))
    body = re.sub(r"(?<![<>=!])=(?!=)", "==", m.group(2))
    code = compile(body, "<quantified>", "eval")
    safe = {"abs": abs, "min": min, "max": max, "math": math, "__builtins__": {}}
    dom = list(domain)

    def ev(i, env):
        if i == len(quants):
            return bool(eval(code, safe, env))
        q, v = quants[i]
        results = (ev(i + 1, {**env, v: d}) for d in dom)
        return all(results) if q in ("forall", "∀") else any(results)

    return ev(0, {})


# --------------------------------------------------------------------------- sets

def power_set(s):
    s = list(s)
    return [set(c) for r in range(len(s) + 1) for c in itertools.combinations(s, r)]


def cartesian(*sets):
    """A × B × …, as a sorted list (so the output is the same on every run)."""
    return sorted(itertools.product(*sets), key=lambda t: tuple(map(str, t)))


def inclusion_exclusion(sets):
    """|A ∪ B ∪ …| by inclusion–exclusion, term by term. ``sets``: {name: set}."""
    names = list(sets)
    table = Table(["intersection", "size", "sign"])
    total = 0
    for k in range(1, len(names) + 1):
        for combo in itertools.combinations(names, k):
            inter = set.intersection(*[set(sets[n]) for n in combo])
            sign = 1 if k % 2 else -1
            total += sign * len(inter)
            table.add(" ∩ ".join(combo), len(inter), "+" if sign > 0 else "−")
    return Result(union=total, table=table)


# --------------------------------------------------------------------------- relations

def _pairs(spec):
    if isinstance(spec, str):
        return {tuple(_atom(v) for v in m) for m in re.findall(r"\(\s*([^,()]+)\s*,\s*([^,()]+)\s*\)", spec)}
    return {tuple(p) for p in spec}


def _atom(v):
    v = v.strip()
    try:
        return int(v)
    except ValueError:
        return v


class BinaryRelation:
    """A relation R ⊆ A × A: ``BinaryRelation("{(1,1),(1,2),(2,1),(2,2),(3,3)}", {1,2,3})``."""

    def __init__(self, pairs, domain=None):
        self.pairs = _pairs(pairs)
        self.domain = sorted(set(domain) if domain is not None else
                             {a for p in self.pairs for a in p}, key=str)

    def __repr__(self):
        return "R = {" + ", ".join(f"({a}, {b})" for a, b in sorted(self.pairs, key=str)) + "}"

    def __contains__(self, pair):
        return tuple(pair) in self.pairs

    def matrix(self):
        return sp.Matrix([[int((a, b) in self.pairs) for b in self.domain] for a in self.domain])

    def is_reflexive(self):
        return all((a, a) in self.pairs for a in self.domain)

    def is_irreflexive(self):
        return all((a, a) not in self.pairs for a in self.domain)

    def is_symmetric(self):
        return all((b, a) in self.pairs for a, b in self.pairs)

    def is_antisymmetric(self):
        return all(a == b or (b, a) not in self.pairs for a, b in self.pairs)

    def is_asymmetric(self):
        return all((b, a) not in self.pairs for a, b in self.pairs)

    def is_transitive(self):
        return all((a, d) in self.pairs for a, b in self.pairs for c, d in self.pairs if b == c)

    def is_equivalence(self):
        return self.is_reflexive() and self.is_symmetric() and self.is_transitive()

    def is_partial_order(self):
        return self.is_reflexive() and self.is_antisymmetric() and self.is_transitive()

    def properties(self):
        t = Table(["property", "holds"])
        for name in ("reflexive", "irreflexive", "symmetric", "antisymmetric", "asymmetric",
                     "transitive", "equivalence", "partial_order"):
            t.add(name.replace("_", " "), getattr(self, f"is_{name}")())
        return t

    def equivalence_classes(self):
        if not self.is_equivalence():
            raise ValueError("not an equivalence relation")
        classes = []
        for a in self.domain:
            c = frozenset(b for b in self.domain if (a, b) in self.pairs)
            if c not in classes:
                classes.append(c)
        return [sorted(c, key=str) for c in classes]

    def inverse(self):
        return BinaryRelation({(b, a) for a, b in self.pairs}, self.domain)

    def compose(self, other):
        """R ∘ S = {(a, c) : (a, b) ∈ R, (b, c) ∈ S}."""
        return BinaryRelation({(a, d) for a, b in self.pairs for c, d in other.pairs if b == c},
                              sorted(set(self.domain) | set(other.domain), key=str))

    def reflexive_closure(self):
        return BinaryRelation(self.pairs | {(a, a) for a in self.domain}, self.domain)

    def symmetric_closure(self):
        return BinaryRelation(self.pairs | {(b, a) for a, b in self.pairs}, self.domain)

    def transitive_closure(self, steps=True):
        """Warshall's algorithm; ``steps=True`` returns the matrix after each pass."""
        M = self.matrix()
        n = len(self.domain)
        history = []
        for k in range(n):
            for i in range(n):
                for j in range(n):
                    if M[i, k] and M[k, j]:
                        M[i, j] = 1
            history.append((f"W{k + 1} (through {self.domain[k]})", M.copy()))
        R = BinaryRelation({(self.domain[i], self.domain[j]) for i in range(n) for j in range(n) if M[i, j]},
                           self.domain)
        if steps:
            return Result(closure=R, matrix=M, steps=Steps(history))
        return R

    def plot(self, show=True, save=None):
        import networkx as nx
        G = nx.DiGraph(list(self.pairs))
        G.add_nodes_from(self.domain)
        plt = _plt()
        fig, ax = plt.subplots(figsize=(5.5, 5))
        pos = nx.circular_layout(G)
        nx.draw_networkx(G, pos, ax=ax, node_color=ACCENT, font_color="white", edge_color="#666666",
                         node_size=700, connectionstyle="arc3,rad=0.12", arrows=True)
        ax.axis("off")
        return _finish(fig, ax, "relation digraph", None, show, save)


class Poset:
    """Partially ordered set. ``relation``: "divides", "subset", "<=", a function
    leq(a, b), or a BinaryRelation.

    >>> P = Poset([1, 2, 3, 4, 6, 12], "divides"); P.hasse(); P.is_lattice()
    """

    def __init__(self, elements, relation="divides"):
        self.elements = list(elements)
        if isinstance(relation, BinaryRelation):
            self.leq = lambda a, b: (a, b) in relation.pairs
        elif relation == "divides":
            self.leq = lambda a, b: b % a == 0
        elif relation == "subset":
            self.leq = lambda a, b: set(a) <= set(b)
        elif relation in ("<=", "≤"):
            self.leq = lambda a, b: a <= b
        elif callable(relation):
            self.leq = relation
        else:
            raise ValueError("relation must be 'divides', 'subset', '<=', a function or a BinaryRelation")
        rel = BinaryRelation({(a, b) for a in self.elements for b in self.elements if self.leq(a, b)},
                             self.elements)
        if not rel.is_partial_order():
            raise ValueError("that relation isn't a partial order on these elements")

    def _lt(self, a, b):
        return a != b and self.leq(a, b)

    def hasse_edges(self):
        """Covering pairs (a, b): a < b with nothing in between."""
        E = self.elements
        return [(a, b) for a in E for b in E
                if self._lt(a, b) and not any(self._lt(a, c) and self._lt(c, b) for c in E)]

    def minimal(self):
        return [a for a in self.elements if not any(self._lt(b, a) for b in self.elements)]

    def maximal(self):
        return [a for a in self.elements if not any(self._lt(a, b) for b in self.elements)]

    def least(self):
        m = [a for a in self.elements if all(self.leq(a, b) for b in self.elements)]
        return m[0] if m else None

    def greatest(self):
        m = [a for a in self.elements if all(self.leq(b, a) for b in self.elements)]
        return m[0] if m else None

    def upper_bounds(self, subset):
        return [u for u in self.elements if all(self.leq(s, u) for s in subset)]

    def lower_bounds(self, subset):
        return [l for l in self.elements if all(self.leq(l, s) for s in subset)]

    def lub(self, *subset):
        ub = self.upper_bounds(subset)
        least = [u for u in ub if all(self.leq(u, v) for v in ub)]
        return least[0] if least else None

    def glb(self, *subset):
        lb = self.lower_bounds(subset)
        great = [l for l in lb if all(self.leq(m, l) for m in lb)]
        return great[0] if great else None

    def is_lattice(self):
        return all(self.lub(a, b) is not None and self.glb(a, b) is not None
                   for a in self.elements for b in self.elements)

    def is_distributive(self):
        if not self.is_lattice():
            return False
        E = self.elements
        return all(self.glb(a, self.lub(b, c)) == self.lub(self.glb(a, b), self.glb(a, c))
                   for a in E for b in E for c in E)

    def complements(self):
        """Complements in a bounded lattice: a ∨ b = 1, a ∧ b = 0."""
        zero, one = self.least(), self.greatest()
        return {a: [b for b in self.elements if self.lub(a, b) == one and self.glb(a, b) == zero]
                for a in self.elements}

    def is_complemented(self):
        return self.is_lattice() and all(self.complements().values())

    def summary(self):
        return Result(hasse_edges=self.hasse_edges(), minimal=self.minimal(), maximal=self.maximal(),
                      least=self.least(), greatest=self.greatest(), lattice=self.is_lattice(),
                      distributive=self.is_distributive(), complemented=self.is_complemented())

    def plot(self, show=True, save=None):
        """Hasse diagram (levels by longest chain from a minimal element)."""
        level = {}
        for a in sorted(self.elements, key=lambda a: sum(self._lt(b, a) for b in self.elements)):
            below = [level[b] for b in self.elements if self._lt(b, a) and b in level]
            level[a] = max(below) + 1 if below else 0
        rows = {}
        for a, l in level.items():
            rows.setdefault(l, []).append(a)
        pos = {a: (i - (len(r) - 1) / 2, l) for l, r in rows.items() for i, a in enumerate(r)}
        plt = _plt()
        fig, ax = plt.subplots(figsize=(5.5, 5))
        for a, b in self.hasse_edges():
            ax.plot(*zip(pos[a], pos[b]), color=INK_2, lw=1.5, zorder=1)
        for a, (px, py) in pos.items():
            ax.scatter(px, py, s=600, color=ACCENT, zorder=2)
            ax.text(px, py, str(a) if not isinstance(a, (set, frozenset, tuple)) else "{" + ",".join(map(str, a)) + "}",
                    ha="center", va="center", color="white", fontsize=9, zorder=3)
        ax.axis("off")
        return _finish(fig, ax, "Hasse diagram", None, show, save)


# --------------------------------------------------------------------------- counting

def permutations(n, r=None, repetition=False):
    r = n if r is None else r
    return n**r if repetition else sp.factorial(n) / sp.factorial(n - r)


def combinations(n, r, repetition=False):
    return sp.binomial(n + r - 1, r) if repetition else sp.binomial(n, r)


def arrangements(word):
    """Distinct arrangements of a multiset, e.g. the letters of "MISSISSIPPI"."""
    from collections import Counter
    c = Counter(word)
    val = sp.factorial(len(word))
    for k in c.values():
        val /= sp.factorial(k)
    return Result(count=val, formula=f"{len(word)}! / " + " ".join(f"{k}!" for k in c.values() if k > 1))


def derangements(n):
    return sp.subfactorial(n)


def stirling2(n, k):
    return sp.functions.combinatorial.numbers.stirling(n, k)


def catalan(n):
    return sp.catalan(n)


def partitions(n):
    return sp.functions.combinatorial.numbers.partition(n)


def pigeonhole(items, boxes):
    """Some box must hold at least ⌈items/boxes⌉."""
    return Result(at_least=math.ceil(items / boxes), formula=f"⌈{items}/{boxes}⌉")


# --------------------------------------------------------------------------- recurrences

def _rec_text(text):
    text = re.sub(r"([A-Za-z])_\{([^}]*)\}", r"\1(\2)", text)
    text = re.sub(r"([A-Za-z])_(n|\d+)", r"\1(\2)", text)
    return text


def solve_recurrence(rec, initial=None, n="n"):
    """Solve a recurrence relation.

    ``solve_recurrence("a(n) = 5a(n-1) - 6a(n-2)", "a(0)=1, a(1)=0")``
    ``solve_recurrence("a_n = a_{n-1} + 2n", {0: 1})``
    """
    text = _rec_text(normalize(rec))
    fname = re.search(r"([A-Za-z]\w*)\s*\(\s*" + n, text).group(1)
    ctx = ctx_for((n,), functions={fname})
    lhs, rhs = split_eq(text, allow_missing=True)
    expr = to_sympy(lhs, ctx) - to_sympy(rhs, ctx)
    N = ctx.vars[n]
    a = sp.Function(fname)
    init = {}
    if initial:
        items = initial.items() if isinstance(initial, dict) else [split_eq(p) for p in split_top(_rec_text(normalize(initial)))]
        for k, v in items:
            idx = int(re.search(r"\(\s*(-?\d+)\s*\)", str(k)).group(1)) if isinstance(k, str) else int(k)
            init[a(idx)] = sp.nsimplify(v) if not isinstance(v, str) else to_sympy(v, ctx)
    sol = sp.rsolve(expr, a(N), init or None)
    out = Result(solution=sp.Eq(a(N), sp.simplify(sol)) if sol is not None else None)
    # characteristic equation for the linear constant-coefficient part
    shifts = {}
    for f in expr.atoms(sp.Function):
        if f.func == a:
            k = sp.simplify(N - f.args[0])
            if k.is_integer:
                shifts[int(k)] = sp.simplify(expr.coeff(f))
    if shifts and all(not c.has(N) for c in shifts.values()):
        r = sp.Symbol("r")
        top = max(shifts)
        ch = sum(c * r ** (top - k) for k, c in shifts.items())
        out["characteristic_equation"] = sp.Eq(sp.expand(ch), 0)
        out["roots"] = sp.roots(sp.Poly(ch, r))
    return out


def generating_function(term, n="n", x="x"):
    """Closed form of Σₙ aₙ xⁿ for aₙ given as a formula in n."""
    e = ex(term, (n, x))
    N = next((s for s in e.free_symbols if s.name == n), sp.Symbol(n))
    X = sp.Symbol(x)
    s = sp.summation(e * X**N, (N, 0, sp.oo))
    if isinstance(s, sp.Piecewise):
        s = s.args[0][0]
    return sp.simplify(s)

###############################################################################
# graphs
###############################################################################
# Graph theory on top of networkx: degrees, connectivity, Euler and Hamilton paths,
# colouring, planarity, trees and minimum spanning trees, shortest paths.
#
# Edges as a string: ``"A-B, B-C:4, C-A"`` (``:w`` = weight), or a list of tuples.

def _parse_edges(spec):
    if isinstance(spec, str):
        out = []
        for part in spec.replace(";", ",").split(","):
            part = part.strip()
            if not part:
                continue
            w = None
            if ":" in part:
                part, w = part.split(":")
                w = float(w)
            u, v = (s.strip() for s in part.replace("->", "-").split("-"))
            out.append((u, v, w))
        return out
    return [(e[0], e[1], e[2] if len(e) > 2 else None) for e in spec]


class Graph:
    def __init__(self, edges=(), *, directed=False, nodes=()):
        self.G = nx.DiGraph() if directed else nx.MultiGraph()
        self.G.add_nodes_from(nodes)
        for u, v, w in _parse_edges(edges):
            if w is None:
                self.G.add_edge(u, v)
            else:
                self.G.add_edge(u, v, weight=w)
        self.directed = directed

    @classmethod
    def from_networkx(cls, G):
        g = cls(directed=G.is_directed())
        g.G = G
        return g

    def _simple(self):
        return nx.Graph(self.G) if not self.directed else self.G

    def __repr__(self):
        return f"Graph({self.G.number_of_nodes()} vertices, {self.G.number_of_edges()} edges)"

    # ------------------------------------------------------------------ basics
    def degrees(self):
        return dict(self.G.degree())

    def summary(self):
        d = self.degrees()
        simple = self._simple()
        out = Result(vertices=self.G.number_of_nodes(), edges=self.G.number_of_edges(),
                     degrees=d, degree_sequence=sorted(d.values(), reverse=True),
                     handshake=f"Σ deg = {sum(d.values())} = 2 × {self.G.number_of_edges()}",
                     connected=self.is_connected(), bipartite=nx.is_bipartite(simple),
                     tree=self.is_tree(), planar=self.is_planar())
        return out

    def is_connected(self):
        return nx.is_weakly_connected(self.G) if self.directed else nx.is_connected(self.G)

    def components(self):
        comps = nx.weakly_connected_components(self.G) if self.directed else nx.connected_components(self.G)
        return [sorted(c, key=str) for c in comps]

    def is_tree(self):
        return (not self.directed) and nx.is_tree(self._simple()) and \
            self.G.number_of_edges() == self.G.number_of_nodes() - 1

    def is_bipartite(self):
        return nx.is_bipartite(self._simple())

    def adjacency_matrix(self):
        nodes = sorted(self.G.nodes, key=str)
        return Result(order=nodes, matrix=sp.Matrix(nx.to_numpy_array(self.G, nodelist=nodes, weight=None).astype(int)))

    def incidence_matrix(self):
        nodes = sorted(self.G.nodes, key=str)
        M = nx.incidence_matrix(self.G, nodelist=nodes, oriented=self.directed).toarray().astype(int)
        return Result(order=nodes, matrix=sp.Matrix(M))

    def complement(self):
        return Graph.from_networkx(nx.complement(self._simple()))

    def isomorphic(self, other):
        return nx.is_isomorphic(self._simple(), other._simple())

    # ------------------------------------------------------------------ Euler / Hamilton
    def euler(self):
        """Euler circuit/path: exists iff connected and 0 (circuit) or 2 (path) odd vertices."""
        odd = [v for v, d in self.G.degree() if d % 2]
        G = self.G
        if not nx.is_connected(nx.Graph(G).subgraph([v for v in G if G.degree(v) > 0])):
            return Result(type="none", reason="edges aren't all in one connected component")
        if not odd:
            circ = [u for u, v in nx.eulerian_circuit(G)] + [next(iter(nx.eulerian_circuit(G)))[0]]
            return Result(type="Euler circuit", odd_vertices=odd, walk=circ)
        if len(odd) == 2:
            path = list(nx.eulerian_path(G))
            walk = [path[0][0]] + [v for _, v in path]
            return Result(type="Euler path (not circuit)", odd_vertices=odd, walk=walk)
        return Result(type="none", odd_vertices=odd, reason=f"{len(odd)} vertices of odd degree")

    def hamiltonian(self, cycle=True):
        """Hamiltonian cycle (or path) by backtracking — fine up to ~15 vertices."""
        S = self._simple()
        nodes = list(S.nodes)
        n = len(nodes)

        def extend(path, seen):
            if len(path) == n:
                if not cycle or S.has_edge(path[-1], path[0]):
                    return path
                return None
            for v in S.neighbors(path[-1]):
                if v not in seen:
                    r = extend(path + [v], seen | {v})
                    if r:
                        return r
            return None

        starts = nodes[:1] if cycle else nodes
        for s0 in starts:
            p = extend([s0], {s0})
            if p:
                return Result(exists=True, kind="cycle" if cycle else "path", route=p + ([p[0]] if cycle else []))
        return Result(exists=False, kind="cycle" if cycle else "path")

    # ------------------------------------------------------------------ colouring, planarity
    def chromatic_number(self):
        """Exact chromatic number (backtracking) with a proper colouring."""
        S = self._simple()
        nodes = sorted(S.nodes, key=lambda v: -S.degree(v))
        for k in range(1, len(nodes) + 1):
            col = {}

            def place(i):
                if i == len(nodes):
                    return True
                v = nodes[i]
                for c in range(k):
                    if all(col.get(u) != c for u in S.neighbors(v)):
                        col[v] = c
                        if place(i + 1):
                            return True
                        del col[v]
                return False

            if place(0):
                return Result(chromatic_number=k, colouring=dict(sorted(col.items(), key=lambda kv: str(kv[0]))))
        return Result(chromatic_number=0, colouring={})

    def chromatic_polynomial(self):
        lam = sp.Symbol("lamda")
        P = nx.chromatic_polynomial(self._simple())
        return sp.expand(P.subs(list(P.free_symbols)[0], lam)) if P.free_symbols else P

    def is_planar(self):
        return nx.check_planarity(self._simple())[0]

    def euler_formula(self):
        """v − e + f = 2 for a connected planar graph."""
        S = self._simple()
        ok, emb = nx.check_planarity(S)
        if not ok:
            return Result(planar=False)
        v, e = S.number_of_nodes(), S.number_of_edges()
        return Result(planar=True, v=v, e=e, f=2 - v + e, check=f"{v} − {e} + {2 - v + e} = 2")

    # ------------------------------------------------------------------ trees and paths
    def mst(self, algorithm="kruskal"):
        """Minimum spanning tree with the edges in the order chosen."""
        S = nx.Graph()
        for u, v, d in self.G.edges(data=True):
            w = d.get("weight", 1)
            if not S.has_edge(u, v) or S[u][v]["weight"] > w:
                S.add_edge(u, v, weight=w)
        table = Table(["step", "edge", "weight"])
        if algorithm == "kruskal":
            edges = nx.minimum_spanning_edges(S, algorithm="kruskal", data=True)
        else:
            edges = nx.minimum_spanning_edges(S, algorithm="prim", data=True)
        total = 0
        for i, (u, v, d) in enumerate(edges, 1):
            table.add(i, f"{u}–{v}", d["weight"])
            total += d["weight"]
        return Result(algorithm=algorithm, table=table, total_weight=total)

    def shortest_path(self, source, target=None):
        """Dijkstra from a source: distances to every vertex (and the path to target)."""
        S = nx.DiGraph(self.G) if self.directed else nx.Graph(self.G)
        dist, paths = nx.single_source_dijkstra(S, source, weight=lambda u, v, d: d.get("weight", 1))
        table = Table(["vertex", "distance", "path"])
        for v in sorted(dist, key=str):
            table.add(v, dist[v], " → ".join(map(str, paths[v])))
        out = Result(table=table)
        if target is not None:
            out["distance"] = dist[target]
            out["path"] = paths[target]
        return out

    def bfs(self, start):
        return [start] + [v for _, v in nx.bfs_edges(self.G, start)]

    def dfs(self, start):
        return list(nx.dfs_preorder_nodes(self.G, start))

    def plot(self, colouring=None, show=True, save=None):
        plt = _plt()
        S = self._simple()
        fig, ax = plt.subplots(figsize=(6, 5))
        pos = nx.planar_layout(S) if self.is_planar() else nx.spring_layout(S, seed=1)
        palette = ["#257de0", "#eb6834", "#3a9e4f", "#8b5cf6", "#d63384", "#0fa3b1", "#b8860b"]
        colors = [palette[colouring[v] % len(palette)] for v in S.nodes] if colouring else ACCENT
        nx.draw_networkx(S, pos, ax=ax, node_color=colors, font_color="white", edge_color="#888888",
                         node_size=650)
        labels = {(u, v): d["weight"] for u, v, d in S.edges(data=True) if "weight" in d}
        if labels:
            nx.draw_networkx_edge_labels(S, pos, edge_labels=labels, ax=ax, font_color=INK, font_size=8)
        ax.axis("off")
        return _finish(fig, ax, repr(self), None, show, save)


def complete(n):
    return Graph.from_networkx(nx.complete_graph(n))


def cycle(n):
    return Graph.from_networkx(nx.cycle_graph(n))


def bipartite_complete(m, n):
    return Graph.from_networkx(nx.complete_bipartite_graph(m, n))

###############################################################################
# algebra
###############################################################################
# Algebraic structures on finite sets: groupoids → semigroups → monoids → groups,
# subgroups, cosets, normality; rings, integral domains, fields.
#
# Operations: a Python function f(a, b), a string in a and b such as ``"(a + b) % 6"``,
# or a Cayley table (list of rows, in the order of ``elements``).

def _op(op, elements):
    if callable(op):
        return op
    if isinstance(op, str):
        code = compile(op, "<op>", "eval")
        safe = {"__builtins__": {}, "abs": abs, "min": min, "max": max, "gcd": math.gcd}
        return lambda a, b: eval(code, safe, {"a": a, "b": b})
    table = {(a, b): op[i][j] for i, a in enumerate(elements) for j, b in enumerate(elements)}
    return lambda a, b: table[(a, b)]


class Structure:
    """A set with one binary operation. ``Structure(range(6), "(a + b) % 6")``"""

    def __init__(self, elements, op, name="∗"):
        self.elements = list(elements)
        self.f = _op(op, self.elements)
        self.name = name
        self._t = {(a, b): self.f(a, b) for a in self.elements for b in self.elements}

    def op(self, a, b):
        return self._t[(a, b)]

    def cayley_table(self):
        t = Table([self.name] + [str(e) for e in self.elements])
        for a in self.elements:
            t.add(str(a), *[str(self.op(a, b)) for b in self.elements])
        return t

    # ------------------------------------------------------------------ axioms
    def is_closed(self):
        S = set(self.elements)
        return all(v in S for v in self._t.values())

    def is_associative(self):
        E, o = self.elements, self.op
        return self.is_closed() and all(o(o(a, b), c) == o(a, o(b, c)) for a in E for b in E for c in E)

    def identity(self):
        for e in self.elements:
            if all(self.op(e, a) == a and self.op(a, e) == a for a in self.elements):
                return e
        return None

    def inverse(self, a):
        e = self.identity()
        if e is None:
            return None
        for b in self.elements:
            if self.op(a, b) == e and self.op(b, a) == e:
                return b
        return None

    def is_commutative(self):
        return all(self.op(a, b) == self.op(b, a) for a in self.elements for b in self.elements)

    def kind(self):
        if not self.is_closed():
            return "not closed (not even a groupoid)"
        if not self.is_associative():
            return "groupoid"
        if self.identity() is None:
            return "semigroup"
        if any(self.inverse(a) is None for a in self.elements):
            return "monoid"
        return "abelian group" if self.is_commutative() else "group"

    def check(self):
        e = self.identity()
        return Result(closure=self.is_closed(), associative=self.is_associative(), identity=e,
                      inverses={a: self.inverse(a) for a in self.elements} if e is not None else None,
                      commutative=self.is_commutative(), kind=self.kind())

    # ------------------------------------------------------------------ group theory
    def order(self, a=None):
        """Order of the group, or of an element (smallest n with aⁿ = e)."""
        if a is None:
            return len(self.elements)
        e, x, n = self.identity(), a, 1
        while x != e:
            x = self.op(x, a)
            n += 1
            if n > len(self.elements):
                return None
        return n

    def generated(self, gens):
        """Subgroup generated by the given elements."""
        H = {self.identity(), *gens}
        while True:
            new = {self.op(a, b) for a in H for b in H} | H
            if new == H:
                return sorted(H, key=str)
            H = new

    def generators(self):
        return [a for a in self.elements if self.order(a) == len(self.elements)]

    def is_cyclic(self):
        return bool(self.generators())

    def subgroups(self):
        """All subgroups (generated by one or two elements — complete for small groups)."""
        found = set()
        for a in self.elements:
            found.add(frozenset(self.generated([a])))
        for a, b in itertools.combinations(self.elements, 2):
            found.add(frozenset(self.generated([a, b])))
        return sorted((sorted(h, key=str) for h in found), key=lambda h: (len(h), str(h)))

    def cosets(self, H, side="left"):
        H = list(H)
        seen, out = set(), []
        for a in self.elements:
            c = frozenset(self.op(a, h) if side == "left" else self.op(h, a) for h in H)
            if c not in seen:
                seen.add(c)
                out.append(sorted(c, key=str))
        return out

    def is_subgroup(self, H):
        H = set(H)
        return all(self.op(a, self.inverse(b)) in H for a in H for b in H)

    def is_normal(self, H):
        H = set(H)
        return all(self.op(self.op(g, h), self.inverse(g)) in H for g in self.elements for h in H)

    def element_orders(self):
        return {a: self.order(a) for a in self.elements}


def Zn(n):
    """(Zₙ, +ₙ)"""
    return Structure(range(n), lambda a, b: (a + b) % n, name="+")


def Un(n):
    """Units mod n under ×ₙ (the group U(n))."""
    return Structure([a for a in range(1, n) if math.gcd(a, n) == 1], lambda a, b: (a * b) % n, name="×")


def symmetric_group(n):
    """Sₙ as permutation tuples under composition (σ∘τ)(i) = σ(τ(i))."""
    perms = list(itertools.permutations(range(1, n + 1)))
    return Structure(perms, lambda s, t: tuple(s[t[i] - 1] for i in range(n)), name="∘")


class Ring:
    """A set with + and ×. ``Ring(range(6), "(a + b) % 6", "(a * b) % 6")``"""

    def __init__(self, elements, add, mul):
        self.elements = list(elements)
        self.add = Structure(self.elements, add, "+")
        self.mul = Structure(self.elements, mul, "×")

    def check(self):
        A, M, E = self.add, self.mul, self.elements
        add_group = A.kind() == "abelian group"
        mul_semi = M.is_closed() and M.is_associative()
        distrib = all(M.op(a, A.op(b, c)) == A.op(M.op(a, b), M.op(a, c)) and
                      M.op(A.op(b, c), a) == A.op(M.op(b, a), M.op(c, a)) for a in E for b in E for c in E)
        ring = add_group and mul_semi and distrib
        zero = A.identity()
        one = M.identity()
        zero_divisors = sorted({a for a in E for b in E if a != zero and b != zero and M.op(a, b) == zero}, key=str)
        units = [a for a in E if one is not None and any(M.op(a, b) == one and M.op(b, a) == one for b in E)]
        commutative = M.is_commutative()
        domain = ring and commutative and one is not None and not zero_divisors
        field = ring and commutative and one is not None and len(units) == len(E) - 1
        kind = ("field" if field else "integral domain" if domain else
                "commutative ring with unity" if ring and commutative and one is not None else
                "ring with unity" if ring and one is not None else "commutative ring" if ring and commutative
                else "ring" if ring else "not a ring")
        return Result(additive_abelian_group=add_group, multiplicative_semigroup=mul_semi,
                      distributive=distrib, zero=zero, unity=one, commutative=commutative,
                      zero_divisors=zero_divisors, units=units, kind=kind)


def Zn_ring(n):
    return Ring(range(n), lambda a, b: (a + b) % n, lambda a, b: (a * b) % n)

###############################################################################
# numbertheory
###############################################################################
# Number theory with worked steps: Euclid, extended Euclid, modular inverse and
# exponentiation, linear congruences, CRT, Euler φ, Fermat/Euler, orders, primitive
# roots, and RSA.

def gcd(a, b):
    """Euclid's algorithm: a = q·b + r until r = 0."""
    table = Table(["a", "b", "q", "r"])
    x, y = abs(a), abs(b)
    while y:
        q, r = divmod(x, y)
        table.add(x, y, q, r)
        x, y = y, r
    return Result(gcd=x, table=table)


def extended_gcd(a, b):
    """gcd(a, b) = s·a + t·b (Bézout coefficients) with the table of sᵢ, tᵢ."""
    table = Table(["q", "r", "s", "t"])
    r0, r1, s0, s1, t0, t1 = a, b, 1, 0, 0, 1
    table.add("", r0, s0, t0)
    table.add("", r1, s1, t1)
    while r1:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
        t0, t1 = t1, t0 - q * t1
        table.add(q, r1, s1, t1)
    return Result(gcd=r0, s=s0, t=t0, identity=f"{r0} = ({s0})·{a} + ({t0})·{b}", table=table)


def lcm(*nums):
    return math.lcm(*nums)


def mod_inverse(a, m):
    e = extended_gcd(a, m)
    if e.gcd != 1:
        raise ValueError(f"gcd({a}, {m}) = {e.gcd} ≠ 1 — no inverse")
    return Result(inverse=e.s % m, check=f"{a}·{e.s % m} ≡ 1 (mod {m})", via=e.identity)


def mod_pow(a, e, m):
    """Square-and-multiply for aᵉ mod m."""
    table = Table(["bit", "square", "result"])
    result, base = 1, a % m
    for bit in bin(e)[2:]:
        result = (result * result) % m
        sq = result
        if bit == "1":
            result = (result * base) % m
        table.add(bit, sq, result)
    return Result(value=result, binary_exponent=bin(e)[2:], table=table)


def solve_congruence(a, b, m):
    """ax ≡ b (mod m): solvable iff d = gcd(a, m) | b; then d solutions mod m."""
    d = math.gcd(a, m)
    if b % d:
        return Result(solvable=False, reason=f"gcd({a}, {m}) = {d} doesn't divide {b}")
    a1, b1, m1 = a // d, b // d, m // d
    x0 = (pow(a1, -1, m1) * b1) % m1 if m1 > 1 else 0
    return Result(solvable=True, gcd=d, solutions=[x0 + k * m1 for k in range(d)], modulus=m)


def crt(remainders, moduli):
    """Chinese remainder theorem: x ≡ aᵢ (mod mᵢ), pairwise coprime moduli."""
    for i in range(len(moduli)):
        for j in range(i + 1, len(moduli)):
            if math.gcd(moduli[i], moduli[j]) != 1:
                raise ValueError("moduli must be pairwise coprime")
    M = math.prod(moduli)
    table = Table(["aᵢ", "mᵢ", "Mᵢ = M/mᵢ", "yᵢ = Mᵢ⁻¹ mod mᵢ", "aᵢMᵢyᵢ"])
    x = 0
    for a, m in zip(remainders, moduli):
        Mi = M // m
        yi = pow(Mi, -1, m)
        table.add(a, m, Mi, yi, a * Mi * yi)
        x += a * Mi * yi
    return Result(x=x % M, modulus=M, table=table, general=f"x ≡ {x % M} (mod {M})")


def phi(n):
    """Euler's totient via φ(n) = n Π(1 − 1/p)."""
    f = sp.factorint(n)
    val = sp.totient(n)
    formula = f"{n}·" + "·".join(f"(1 − 1/{p})" for p in f)
    return Result(value=val, factorisation=f, formula=formula)


def is_prime(n):
    return sp.isprime(n)


def factorize(n):
    return sp.factorint(n)


def fermat(a, p):
    """Fermat's little theorem: a^(p−1) ≡ 1 (mod p) for prime p, p ∤ a."""
    return Result(prime=sp.isprime(p), value=pow(a, p - 1, p), holds=pow(a, p - 1, p) == 1)


def euler_theorem(a, n):
    t = int(sp.totient(n))
    return Result(phi=t, value=pow(a, t, n), holds=math.gcd(a, n) == 1 and pow(a, t, n) == 1)


def order(a, n):
    """Multiplicative order of a mod n."""
    return sp.n_order(a, n)


def primitive_roots(n):
    t = int(sp.totient(n))
    return [g for g in range(1, n) if math.gcd(g, n) == 1 and sp.n_order(g, n) == t]


def rsa_keygen(p, q, e=None):
    """RSA keys from primes p, q: n = pq, φ = (p−1)(q−1), e coprime to φ, d = e⁻¹ mod φ."""
    if not (sp.isprime(p) and sp.isprime(q)):
        raise ValueError("p and q must be prime")
    n, ph = p * q, (p - 1) * (q - 1)
    if e is None:
        e = next(k for k in (65537, 17, 7, 5, 3) if k < ph and math.gcd(k, ph) == 1)
    if math.gcd(e, ph) != 1:
        raise ValueError(f"gcd(e, φ) = {math.gcd(e, ph)} ≠ 1")
    d = pow(e, -1, ph)
    return Result(n=n, phi=ph, e=e, d=d, public_key=(e, n), private_key=(d, n))


def rsa_encrypt(message, e, n):
    """c = mᵉ mod n. ``message`` is a number < n, or text (encrypted character by character)."""
    if isinstance(message, str):
        return [pow(ord(ch), e, n) for ch in message]
    return pow(message, e, n)


def rsa_decrypt(cipher, d, n):
    """m = cᵈ mod n (a list decrypts back to text)."""
    if isinstance(cipher, (list, tuple)):
        return "".join(chr(pow(c, d, n)) for c in cipher)
    return pow(cipher, d, n)

###############################################################################
# optimize
###############################################################################
# Linear programming: the simplex method (Big-M for ≥ and = constraints) with every
# tableau, and the graphical method for two variables.
#
# >>> simplex("3x + 5y", ["x <= 4", "2y <= 12", "3x + 2y <= 18"])
# >>> simplex("2x + 3y", ["x + y >= 5", "x + 3y >= 9"], maximize=False)

M = sp.Symbol("M", positive=True)


def _key(e):
    """Order expressions a·M + b by (a, b) — M is 'very large'."""
    e = sp.expand(e)
    return (float(e.coeff(M)), float(e.subs(M, 0)))


def _parse_lp(objective, constraints, variables):
    obj = ex(objective)
    cons = []
    for c in constraints:
        s = normalize(c).replace("≤", "<=").replace("≥", ">=")
        m = re.match(r"(.+?)(<=|>=|=|<|>)(.+)", s)
        if not m:
            raise ValueError(f"can't read constraint {c!r}")
        lhs, op, rhs = m.groups()
        op = {"<": "<=", ">": ">="}.get(op, op)
        cons.append((ex(lhs) - ex(rhs), op))
    allsyms = set(obj.free_symbols).union(*[e.free_symbols for e, _ in cons])
    if variables:
        names = variables.replace(",", " ").split() if isinstance(variables, str) else list(variables)
        byname = {s.name: s for s in allsyms}
        vs = [byname[n] for n in names]
    else:
        order = {"x": 0, "y": 1, "z": 2}
        vs = sorted(allsyms, key=lambda s: (order.get(s.name, 9), s.name))
    rows = []
    for e, op in cons:
        coeffs = [sp.nsimplify(e.coeff(v)) for v in vs]
        b = sp.nsimplify(-e.subs({v: 0 for v in vs}))
        if b < 0:
            coeffs, b = [-c for c in coeffs], -b
            op = {"<=": ">=", ">=": "<=", "=": "="}[op]
        rows.append((coeffs, op, b))
    return vs, [sp.nsimplify(obj.coeff(v)) for v in vs], rows


def simplex(objective, constraints, maximize=True, variables=None, max_iter=25):
    """Simplex method (Big-M). Variables are ≥ 0. Returns the optimum and every tableau."""
    vs, c, rows = _parse_lp(objective, constraints, variables)
    sign = 1 if maximize else -1
    names = [v.name for v in vs]
    cost = [sign * ci for ci in c]
    m = len(rows)
    basis = []
    extra = []
    for i, (coeffs, op, b) in enumerate(rows):
        extra.append(op)
    n_slack = sum(1 for op in extra if op == "<=")
    n_surplus = sum(1 for op in extra if op == ">=")
    n_art = sum(1 for op in extra if op in (">=", "="))
    snames = [f"s{k + 1}" for k in range(n_slack + n_surplus)]
    anames = [f"A{k + 1}" for k in range(n_art)]
    cols = names + snames + anames
    C = cost + [0] * len(snames) + [-M] * len(anames)
    si = ai = 0
    T = []
    bvec = []
    for coeffs, op, b in rows:
        row = list(coeffs) + [0] * (len(snames) + len(anames))
        if op == "<=":
            row[len(names) + si] = 1
            basis.append(len(names) + si)
            si += 1
        elif op == ">=":
            row[len(names) + si] = -1
            si += 1
            row[len(names) + len(snames) + ai] = 1
            basis.append(len(names) + len(snames) + ai)
            ai += 1
        else:
            row[len(names) + len(snames) + ai] = 1
            basis.append(len(names) + len(snames) + ai)
            ai += 1
        T.append(row)
        bvec.append(b)
    T = sp.Matrix(T)
    bvec = sp.Matrix(bvec)
    tableaux = []
    status = "optimal"
    for it in range(max_iter):
        CB = [C[j] for j in basis]
        Z = [sp.expand(sum(CB[i] * T[i, j] for i in range(m))) for j in range(len(cols))]
        delta = [sp.expand(C[j] - Z[j]) for j in range(len(cols))]
        zval = sp.expand(sum(CB[i] * bvec[i] for i in range(m)))
        enter = max(range(len(cols)), key=lambda j: _key(delta[j]))
        tab = Table(["basis", "C_B", "b"] + cols + ["ratio"], title=f"Tableau {it + 1}")
        ratios = []
        for i in range(m):
            a = T[i, enter]
            ratios.append(bvec[i] / a if a > 0 else None)
        done = _key(delta[enter])[0] <= 0 and (_key(delta[enter])[0] < 0 or _key(delta[enter])[1] <= 0)
        for i in range(m):
            tab.add(cols[basis[i]], CB[i], bvec[i], *list(T.row(i)), None if done else ratios[i])
        tab.add("Cj − Zj", "", f"Z = {sp.sstr(zval)}", *delta, None)
        tableaux.append(tab)
        if done:
            break
        if all(r is None for r in ratios):
            status = "unbounded"
            break
        leave = min((i for i in range(m) if ratios[i] is not None), key=lambda i: ratios[i])
        piv = T[leave, enter]
        T[leave, :] = T[leave, :] / piv
        bvec[leave] = bvec[leave] / piv
        for i in range(m):
            if i != leave and T[i, enter] != 0:
                f = T[i, enter]
                T[i, :] = T[i, :] - f * T[leave, :]
                bvec[i] = bvec[i] - f * bvec[leave]
        basis[leave] = enter
    sol = {n: 0 for n in names}
    for i, j in enumerate(basis):
        if j < len(names):
            sol[names[j]] = bvec[i]
    if status == "optimal" and any(cols[j].startswith("A") and bvec[i] != 0 for i, j in enumerate(basis)):
        status = "infeasible (an artificial variable stays positive)"
    value = sum(ci * sp.sympify(sol[n]) for ci, n in zip(c, names))
    status = _crosscheck(status, c, rows, maximize)
    if status != "optimal":
        sol, value = None, None
    out = Result(status=status, solution=sol, optimum=value,
                 sense="max" if maximize else "min", tableaux=_Tabs(tableaux))
    if status == "optimal":
        nonbasic_zero = [cols[j] for j in range(len(cols)) if j not in basis and delta[j] == 0
                         and not cols[j].startswith("A")]
        if nonbasic_zero:
            out["note"] = f"alternative optima exist (Cj − Zj = 0 for non-basic {', '.join(nonbasic_zero)})"
    return out


def _crosscheck(status, c, rows, maximize):
    """Confirm infeasible/unbounded with SciPy (Big-M alone can't always tell them apart)."""
    try:
        from scipy.optimize import linprog
        A_ub, b_ub, A_eq, b_eq = [], [], [], []
        for coeffs, op, b in rows:
            row = [float(v) for v in coeffs]
            if op == "<=":
                A_ub.append(row); b_ub.append(float(b))
            elif op == ">=":
                A_ub.append([-v for v in row]); b_ub.append(-float(b))
            else:
                A_eq.append(row); b_eq.append(float(b))
        res = linprog([-float(v) if maximize else float(v) for v in c], A_ub=A_ub or None,
                      b_ub=b_ub or None, A_eq=A_eq or None, b_eq=b_eq or None, method="highs")
        return {0: status, 2: "infeasible", 3: "unbounded"}.get(res.status, status)
    except Exception:
        return status


class _Tabs(list):
    def __repr__(self):
        return "\n\n".join(repr(t) for t in self)


def lp_graphical(objective, constraints, maximize=True, variables=None, plot=True, show=True, save=None):
    """Graphical method (two variables): corner points of the feasible region and the optimum."""
    vs, c, rows = _parse_lp(objective, constraints, variables)
    if len(vs) != 2:
        raise ValueError("the graphical method needs exactly two variables")
    lines = [(r[0], r[2]) for r in rows] + [([1, 0], 0), ([0, 1], 0)]
    pts = set()
    for (a1, b1), (a2, b2) in itertools.combinations(lines, 2):
        Mx = sp.Matrix([a1, a2])
        if Mx.det() != 0:
            p = Mx.solve(sp.Matrix([b1, b2]))
            pts.add((p[0], p[1]))

    def feasible(p):
        if p[0] < 0 or p[1] < 0:
            return False
        for coeffs, op, b in rows:
            v = coeffs[0] * p[0] + coeffs[1] * p[1]
            if (op == "<=" and v > b) or (op == ">=" and v < b) or (op == "=" and v != b):
                return False
        return True

    corners = sorted((p for p in pts if feasible(p)), key=lambda p: (float(p[0]), float(p[1])))
    table = Table([f"({vs[0].name}, {vs[1].name})", "Z"])
    vals = []
    for p in corners:
        z = c[0] * p[0] + c[1] * p[1]
        vals.append((z, p))
        table.add(f"({sp.sstr(p[0])}, {sp.sstr(p[1])})", z)
    if not vals:
        return Result(status="infeasible", table=table)
    best = (max if maximize else min)(vals, key=lambda zp: float(zp[0]))
    out = Result(table=table, optimum=best[0], at={vs[0].name: best[1][0], vs[1].name: best[1][1]},
                 note="if the region is unbounded, check the objective doesn't improve without limit")
    if plot:
        plt = _plt()
        fig, ax = plt.subplots(figsize=(6.4, 5.2))
        hi = max([float(max(p)) for p in corners] + [1]) * 1.3
        xs = np.linspace(0, hi, 400)
        for coeffs, op, b in rows:
            a1, a2 = float(coeffs[0]), float(coeffs[1])
            if a2 != 0:
                ax.plot(xs, (float(b) - a1 * xs) / a2, color=INK_2, lw=1)
            else:
                ax.axvline(float(b) / a1, color=INK_2, lw=1)
        from scipy.spatial import ConvexHull
        P = np.array([[float(p[0]), float(p[1])] for p in corners])
        if len(P) >= 3:
            hull = ConvexHull(P)
            ax.fill(P[hull.vertices, 0], P[hull.vertices, 1], color=ACCENT, alpha=0.2)
        ax.scatter(P[:, 0], P[:, 1], color=ACCENT, s=50, zorder=3)
        bx, by = float(best[1][0]), float(best[1][1])
        ax.scatter([bx], [by], color=ACCENT, s=140, edgecolor="white", linewidth=2, zorder=4)
        ax.set_xlim(0, hi)
        ax.set_ylim(0, hi)
        ax.set_xlabel(vs[0].name)
        ax.set_ylabel(vs[1].name)
        _style(ax)
        _finish(fig, ax, f"{'max' if maximize else 'min'} Z = {sp.sstr(ex(objective))}", None, show, save)
    return out

###############################################################################
# advanced
###############################################################################
# Calculus of variations, tensor analysis, finite elements / Galerkin, and boundary-value
# problems with special functions (Legendre, Bessel, Sturm–Liouville).

# --------------------------------------------------------------------------- variations

def euler_lagrange(F, func="y", var="x", bcs=None, constraint=None):
    """Extremals of ∫ F(x, y, y′, …) dx.

    ``euler_lagrange("sqrt(1 + y'^2)", bcs="y(0)=0, y(1)=1")`` → straight line.
    ``constraint="y"`` adds λ·G for isoperimetric problems (∫G dx fixed).
    """
    p = parse_text(F, func=func, vars=[var])
    L = p.lhs - p.rhs
    f, x = p.func, p.vars[0]
    lam = sp.Symbol("lamda")
    if constraint is not None:
        g = parse_text(constraint, func=func, vars=[var]) if "'" in constraint else None
        G = (g.lhs - g.rhs) if g else ex(constraint, (var,)).subs(sp.Symbol(func), f)
        G = G.xreplace({s: f for s in G.free_symbols if s.name == func})
        L = L + lam * G
    eq = sp.euler_equations(L, f, x)[0]
    eq = sp.Eq(sp.simplify(eq.lhs), 0)
    ode = ODE(eq.lhs, sp.Integer(0), f, (x,), name="euler_lagrange", ctx=p.ctx)
    out = Result(lagrangian=L, euler_lagrange_equation=eq)
    Y0, Y1 = sp.Dummy(), sp.Dummy()
    explicit_x = L.subs(f.diff(x), Y1).subs(f, Y0).has(x)
    if not explicit_x:
        yp = f.diff(x)
        out["beltrami_first_integral"] = sp.Eq(sp.simplify(L - yp * sp.diff(L, yp)), sp.Symbol("C"))
    try:
        out["extremal"] = ode.solution(ics=bcs) if bcs else ode.solution()
    except Exception as exc:
        out["extremal"] = f"not solved symbolically: {exc}"
    return out


# --------------------------------------------------------------------------- tensors

class Metric:
    """Riemannian metric gᵢⱼ in given coordinates.

    >>> m = Metric("1 0; 0 r^2", "r theta")       # plane polar
    >>> m.christoffel(); m.geodesic_equations(); m.ricci_scalar()
    """

    def __init__(self, g, coords):
        self.coords = syms(coords)
        names = tuple(c.name for c in self.coords)
        self.g = matrix(g, names + ("x", "y", "z", "t")) if not isinstance(g, sp.MatrixBase) else g
        self.g = self.g.xreplace({s: c for s in self.g.free_symbols for c in self.coords if s.name == c.name})
        self.n = len(self.coords)
        self.ginv = sp.simplify(self.g.inv())

    def line_element(self):
        d = [sp.Symbol(f"d{c.name}") for c in self.coords]
        return sp.Eq(sp.Symbol("ds") ** 2, sp.simplify(sum(self.g[i, j] * d[i] * d[j]
                                                        for i in range(self.n) for j in range(self.n))))

    def christoffel(self, kind=2):
        """Non-zero Christoffel symbols: Γⁱⱼₖ (kind 2) or [ij, k] (kind 1)."""
        g, x, n = self.g, self.coords, self.n
        first = {(i, j, k): sp.simplify((sp.diff(g[i, k], x[j]) + sp.diff(g[j, k], x[i]) - sp.diff(g[i, j], x[k])) / 2)
                 for i in range(n) for j in range(n) for k in range(n)}
        if kind == 1:
            return {f"[{x[i]}{x[j]}, {x[k]}]": v for (i, j, k), v in first.items() if v != 0 and i <= j}
        second = {}
        for i in range(n):
            for j in range(n):
                for k in range(j, n):
                    v = sp.simplify(sum(self.ginv[i, l] * first[(j, k, l)] for l in range(n)))
                    if v != 0:
                        second[f"Γ^{x[i]}_{x[j]}{x[k]}"] = v
        return second

    def _Gamma(self):
        g, x, n = self.g, self.coords, self.n
        return [[[sp.simplify(sum(self.ginv[i, l] * (sp.diff(g[l, j], x[k]) + sp.diff(g[l, k], x[j]) - sp.diff(g[j, k], x[l]))
                                  for l in range(n)) / 2) for k in range(n)] for j in range(n)] for i in range(n)]

    def geodesic_equations(self, param="s"):
        s_ = sp.Symbol(param)
        X = [sp.Function(c.name)(s_) for c in self.coords]
        G = self._Gamma()
        sub = dict(zip(self.coords, X))
        eqs = []
        for i in range(self.n):
            e = X[i].diff(s_, 2) + sum(G[i][j][k].subs(sub) * X[j].diff(s_) * X[k].diff(s_)
                                       for j in range(self.n) for k in range(self.n))
            eqs.append(sp.Eq(sp.simplify(e), 0))
        return eqs

    def riemann(self):
        """Non-zero components Rⁱⱼₖₗ."""
        G, x, n = self._Gamma(), self.coords, self.n
        out = {}
        for i in range(n):
            for j in range(n):
                for k in range(n):
                    for l in range(k + 1, n):
                        v = sp.diff(G[i][j][l], x[k]) - sp.diff(G[i][j][k], x[l])
                        v += sum(G[i][k][m] * G[m][j][l] - G[i][l][m] * G[m][j][k] for m in range(n))
                        v = sp.simplify(v)
                        v = min(v, sp.trigsimp(sp.expand_trig(v)), key=sp.count_ops)
                        if v != 0:
                            out[f"R^{x[i]}_{x[j]}{x[k]}{x[l]}"] = v
        return out

    def ricci(self):
        G, x, n = self._Gamma(), self.coords, self.n
        R = sp.zeros(n)
        for j in range(n):
            for l in range(n):
                v = 0
                for i in range(n):
                    v += sp.diff(G[i][j][l], x[i]) - sp.diff(G[i][j][i], x[l])
                    v += sum(G[i][i][m] * G[m][j][l] - G[i][l][m] * G[m][j][i] for m in range(n))
                R[j, l] = sp.simplify(v)
        return R

    def ricci_scalar(self):
        R = self.ricci()
        return sp.simplify(sum(self.ginv[i, j] * R[i, j] for i in range(self.n) for j in range(self.n)))

    def transform_vector(self, components, new_coords, old_in_new, kind="contravariant"):
        """Components of a vector in new coordinates: Āⁱ = ∂x̄ⁱ/∂xʲ Aʲ (contravariant) or
        Āᵢ = ∂xʲ/∂x̄ⁱ Aⱼ (covariant). ``old_in_new`` expresses old coordinates in the new ones."""
        new = syms(new_coords)
        old_exprs = [ex(e, tuple(c.name for c in new)) for e in old_in_new]
        J = sp.Matrix([[sp.diff(o, nv) for nv in new] for o in old_exprs])   # ∂x/∂x̄
        A = sp.Matrix([ex(c) for c in components]).subs(dict(zip(self.coords, old_exprs)))
        res = J.inv() * A if kind == "contravariant" else J.T * A
        return [sp.simplify(c) for c in res]


def metric_from_embedding(embedding, coords):
    """gᵢⱼ = Σₐ ∂Xᵃ/∂uⁱ ∂Xᵃ/∂uʲ for a surface/space given as X(u), e.g. the sphere
    ``metric_from_embedding(["a sin(theta) cos(phi)", "a sin(theta) sin(phi)", "a cos(theta)"], "theta phi")``."""
    u = syms(coords)
    X = [ex(e, tuple(c.name for c in u)) for e in embedding]
    X = [e.xreplace({s: c for s in e.free_symbols for c in u if s.name == c.name}) for e in X]
    g = sp.Matrix(len(u), len(u), lambda i, j: sp.simplify(sum(sp.diff(Xa, u[i]) * sp.diff(Xa, u[j]) for Xa in X)))
    return Metric(g, coords)


# --------------------------------------------------------------------------- FEM / Galerkin

def fem_1d(p="1", q="0", f="1", domain=(0, 1), bc=(0, 0), elements=4):
    """Linear finite elements for −(p u′)′ + q u = f on [a, b] with u(a), u(b) given.

    Element stiffness kᵉᵢⱼ = ∫ (p φᵢ′φⱼ′ + q φᵢφⱼ) dx and load fᵉᵢ = ∫ f φᵢ dx are integrated
    exactly; the global K, F, nodal values and (when SymPy finds it) the exact solution are returned.
    """
    x = sp.Symbol("x")
    P, Q, Fx = (ex(e).xreplace({s: x for s in ex(e).free_symbols if s.name == "x"}) for e in (p, q, f))
    a, b = (sp.nsimplify(num(v)) for v in domain)
    N = elements
    nodes = [a + (b - a) * sp.Rational(i, N) for i in range(N + 1)]
    K = sp.zeros(N + 1)
    Fv = sp.zeros(N + 1, 1)
    for e in range(N):
        x0, x1 = nodes[e], nodes[e + 1]
        h = x1 - x0
        phi = [(x1 - x) / h, (x - x0) / h]
        for i in range(2):
            Fv[e + i] += sp.integrate(Fx * phi[i], (x, x0, x1))
            for j in range(2):
                K[e + i, e + j] += sp.integrate(P * sp.diff(phi[i], x) * sp.diff(phi[j], x) + Q * phi[i] * phi[j],
                                                (x, x0, x1))
    ua, ub = sp.nsimplify(bc[0]), sp.nsimplify(bc[1])
    Kr = K[1:N, 1:N]
    Fr = Fv[1:N, :] - K[1:N, 0] * ua - K[1:N, N] * ub
    u_inner = Kr.LUsolve(Fr) if N > 1 else sp.Matrix([])
    U = [ua] + [sp.simplify(v) for v in u_inner] + [ub]
    table = Table(["node", "x", "u (FEM)"])
    exact = None
    try:
        y = sp.Function("u")
        sol = sp.dsolve(-sp.diff(P * y(x).diff(x), x) + Q * y(x) - Fx, y(x), ics={y(a): ua, y(b): ub})
        exact = sp.simplify(sol.rhs)
        table = Table(["node", "x", "u (FEM)", "u (exact)"])
    except Exception:
        pass
    def show(v):
        v = sp.nsimplify(v) if v.is_Float else v
        if v.is_Rational and v.q <= 1000:
            return v
        return round(float(sp.N(v)), 8)
    for i, (xi, ui) in enumerate(zip(nodes, U)):
        row = [i, xi, show(sp.sympify(ui))]
        if exact is not None:
            row.append(show(sp.simplify(exact.subs(x, xi))))
        table.add(*row)
    return Result(stiffness=K, load=list(Fv), table=table, nodal_values=U, exact=exact)


def galerkin(ode, basis, interval=(0, 1), var="x"):
    """Galerkin's method: u ≈ Σ cᵢφᵢ with ∫ R φᵢ dx = 0 (basis already satisfies the BCs).

    ``galerkin("y'' + y + x = 0", ["x(1-x)", "x^2(1-x)"])``
    """
    p = parse_text(ode, vars=[var])
    f, x = p.func, p.vars[0]
    phis = [ex(b, (var,)).xreplace({s: x for s in ex(b, (var,)).free_symbols if s.name == var}) for b in basis]
    cs = sp.symbols(f"c1:{len(phis) + 1}")
    u = sum(c * ph for c, ph in zip(cs, phis))
    R = (p.lhs - p.rhs).subs(f, u).doit()
    a, b = (ex(v) for v in interval)
    eqs = [sp.integrate(sp.expand(R * ph), (x, a, b)) for ph in phis]
    sol = sp.solve(eqs, cs, dict=True)[0]
    approx = sp.simplify(u.subs(sol))
    out = Result(coefficients={str(k): v for k, v in sol.items()}, approximation=approx)
    try:
        y = sp.Function(f.func.__name__)
        bcs = {y(a): approx.subs(x, a), y(b): approx.subs(x, b)}
        exact = sp.dsolve(sp.Eq(p.lhs, p.rhs), f, ics=bcs).rhs
        mid = (a + b) / 2
        out.update(exact=sp.simplify(exact), at_midpoint=(float(approx.subs(x, mid)), float(exact.subs(x, mid))))
    except Exception:
        pass
    return out


# --------------------------------------------------------------------------- special functions

def legendre(n):
    """Pₙ(x): polynomial, Rodrigues' formula check, orthogonality norm 2/(2n+1)."""
    x = sp.Symbol("x")
    P = sp.expand(sp.legendre(n, x))
    rod = sp.expand(sp.diff((x**2 - 1) ** n, x, n) / (2**n * sp.factorial(n)))
    return Result(polynomial=P, rodrigues_matches=sp.simplify(P - rod) == 0,
                  norm=sp.integrate(P**2, (x, -1, 1)), ode=f"(1 − x²)y'' − 2xy' + {n * (n + 1)}y = 0")


def legendre_series(f, terms=4):
    """f(x) ≈ Σ cₙ Pₙ(x) on [−1, 1], cₙ = (2n+1)/2 ∫ f Pₙ dx."""
    x = sp.Symbol("x")
    e = ex(f, ("x",)).xreplace({s: x for s in ex(f, ("x",)).free_symbols if s.name == "x"})
    cs = [sp.simplify(sp.Rational(2 * k + 1, 2) * sp.integrate(e * sp.legendre(k, x), (x, -1, 1))) for k in range(terms)]
    return Result(coefficients=cs, series=sum(c * sp.Symbol(f"P{k}") for k, c in enumerate(cs)),
                  polynomial=sp.expand(sum(c * sp.legendre(k, x) for k, c in enumerate(cs))))


def bessel(n, terms=4):
    """Jₙ(x): power series, closed form for half-integer order, and recurrence checks."""
    x = sp.Symbol("x", positive=True)
    nu = sp.nsimplify(n)
    k = sp.Symbol("k", integer=True, nonnegative=True)
    series = sum((-1) ** j / (sp.factorial(j) * sp.gamma(nu + j + 1)) * (x / 2) ** (2 * j + nu) for j in range(terms))
    out = Result(series=sp.simplify(series), general=sp.Sum((-1) ** k / (sp.factorial(k) * sp.gamma(nu + k + 1)) * (x / 2) ** (2 * k + nu), (k, 0, sp.oo)),
                 ode=f"x²y'' + xy' + (x² − {nu**2})y = 0")
    if (2 * nu).is_integer and not nu.is_integer:
        out["closed_form"] = sp.simplify(sp.expand_func(sp.besselj(nu, x)))
    J = sp.besselj
    rec1 = sp.simplify(sp.N((J(nu - 1, 2.3) + J(nu + 1, 2.3)) - (2 * nu / 2.3) * J(nu, 2.3)))
    out["recurrence_J(n-1)+J(n+1)=(2n/x)J(n)"] = abs(complex(rec1)) < 1e-10
    return out


def sturm_liouville(p="1", q="0", w="1", interval=(0, "pi"), bc="dirichlet", modes=5, N=600):
    """Eigenvalues/eigenfunctions of −(p y′)′ + q y = λ w y with Dirichlet or Neumann ends,
    by finite differences (symmetric generalised eigenproblem)."""
    from scipy.linalg import eigh
    xs_ = sp.Symbol("x")
    fp, fq, fw = (sp.lambdify(xs_, ex(e).xreplace({s: xs_ for s in ex(e).free_symbols if s.name == "x"}), "numpy")
                  for e in (p, q, w))
    a, b = (num(v) for v in interval)
    x = np.linspace(a, b, N + 2)
    h = x[1] - x[0]
    xm = (x[:-1] + x[1:]) / 2
    pm = np.broadcast_to(fp(xm), xm.shape).astype(float)
    qv = np.broadcast_to(fq(x), x.shape).astype(float)
    wv = np.broadcast_to(fw(x), x.shape).astype(float)
    if bc == "dirichlet":
        idx = np.arange(1, N + 1)
    else:
        idx = np.arange(0, N + 2)
    n = len(idx)
    A = np.zeros((n, n))
    for r, i in enumerate(idx):
        left = pm[i - 1] if i > 0 else 0.0
        right = pm[i] if i < len(pm) else 0.0
        A[r, r] = (left + right) / h**2 + qv[i]
        if r > 0:
            A[r, r - 1] = -left / h**2
        if r < n - 1:
            A[r, r + 1] = -right / h**2
    Bm = np.diag(wv[idx])
    vals, vecs = eigh(A, Bm)
    order = np.argsort(vals)[:modes]
    lam = vals[order]
    funcs = []
    for j in order:
        y = np.zeros_like(x)
        y[idx] = vecs[:, j]
        y /= np.sqrt(np.trapezoid(wv * y**2, x))
        if y[np.argmax(np.abs(y))] < 0:
            y = -y
        funcs.append(y)
    table = Table(["n", "λₙ (numerical)"], [[k + 1, round(float(v), 6)] for k, v in enumerate(lam)])

    def plot(show=True, save=None):
        import matplotlib
        plt = _plt()
        fig, ax = plt.subplots(figsize=(7, 4.4))
        ramp = matplotlib.colormaps["Blues"](np.linspace(0.4, 1.0, len(funcs)))
        for k, (c, y) in enumerate(zip(ramp, funcs)):
            ax.plot(x, y, color=c, lw=2, label=f"λ{k + 1} = {lam[k]:.4g}")
        ax.legend(frameon=False, fontsize=9)
        ax.set_xlabel("x")
        _style(ax)
        return _finish(fig, ax, "Sturm–Liouville eigenfunctions", None, show, save)

    return Result(table=table, eigenvalues=[float(v) for v in lam], x=x, eigenfunctions=funcs, plot=plot)

###############################################################################
# toolkit namespaces: lb.linalg, lb.complex, ... (also importable: lovebomb.linalg)
###############################################################################

def _toolkit(name, doc, members):
    mod = _types.ModuleType(f"lovebomb.{name}", doc)
    for key, obj in members.items():
        if inspect.isfunction(obj):
            obj = _friendly(obj, f"lb.{name}.{key}")
        elif isinstance(obj, type) and not issubclass(obj, (dict, BaseException)):
            _attr_hint(obj)
        setattr(mod, key, obj)
    mod.__all__ = list(members)
    mod.__getattr__ = _module_getattr(name, list(members))
    _sys.modules[mod.__name__] = mod
    return mod

linalg = _toolkit('linalg', 'Matrices, linear systems, eigen-stuff, quadratic forms, vector & inner-product spaces.\n\nMatrices can be given as ``"1 2 3; 4 5 6"``, ``"[[1,2],[3,4]]"``, nested lists or SymPy.\nEverything is exact (fractions, surds) unless you pass floats.', {"matrix": matrix, "rank": rank, "echelon": echelon, "rref": rref, "normal_form": normal_form, "solve_system": solve_system, "inverse": inverse, "eigen": eigen, "cayley_hamilton": cayley_hamilton, "diagonalize": diagonalize, "quadratic_form": quadratic_form, "is_independent": is_independent, "basis": basis, "coordinates": coordinates, "gram_schmidt": gram_schmidt, "inner": inner, "norm": norm, "projection": projection, "null_space": null_space, "column_space": column_space, "row_space": row_space, "Steps": Steps})
calculus = _toolkit('calculus', 'Differential & integral calculus: MVTs, series, curvature, partial derivatives,\nextrema, improper/multiple integrals, change of order and of variables, and\napplications (area, volume, centre of gravity, moment of inertia).\n\nFunctions take strings ("x^2 sin x"), Fn objects or SymPy expressions.\nIntegration limits are tuples ``(var, lower, upper)``, innermost first (SymPy order):\n``integral("x y", ("y", 0, "x"), ("x", 0, 1))``.', {"rolle": rolle, "lagrange_mvt": lagrange_mvt, "cauchy_mvt": cauchy_mvt, "taylor": taylor, "maclaurin": maclaurin, "curvature": curvature, "evolute": evolute, "involute": involute, "total_derivative": total_derivative, "implicit_derivative": implicit_derivative, "euler_homogeneous": euler_homogeneous, "jacobian": jacobian, "extrema": extrema, "lagrange_multipliers": lagrange_multipliers, "integral": integral, "improper": improper, "beta": beta, "gamma": gamma, "wallis": wallis, "change_order": change_order, "change_variables": change_variables, "area": area, "volume": volume, "mass": mass, "centroid": centroid, "moment_of_inertia": moment_of_inertia})
transforms = _toolkit('transforms', 'Laplace, Fourier (series and transforms) and Z transforms.\n\nLaplace inputs may use ``u(t - a)`` / ``H(t - a)`` for the unit step and\n``delta(t - a)`` for the Dirac delta. Piecewise functions are lists of\n``(expression, a, b)`` pieces: ``[("x", "-pi", 0), ("pi - x", 0, "pi")]``.', {"laplace": laplace, "inverse_laplace": inverse_laplace, "laplace_periodic": laplace_periodic, "convolution": convolution, "solve_laplace": solve_laplace, "fourier_series": fourier_series, "half_range_series": half_range_series, "harmonic_analysis": harmonic_analysis, "parseval": parseval, "fourier_transform": fourier_transform, "inverse_fourier_transform": inverse_fourier_transform, "z_transform": z_transform, "inverse_z": inverse_z})
vector = _toolkit('vector', 'Vector calculus in Cartesian x, y, z.\n\nFields are strings like ``"[x^2 y, y z, x z]"`` or 3-tuples; scalar point functions\nare plain expressions. Curves/surfaces are parametric: ``"[cos t, sin t, t]"``.', {"grad": grad, "div": div, "curl": curl, "laplacian": laplacian, "directional_derivative": directional_derivative, "unit_normal": unit_normal, "angle_between_surfaces": angle_between_surfaces, "is_solenoidal": is_solenoidal, "is_irrotational": is_irrotational, "scalar_potential": scalar_potential, "line_integral": line_integral, "surface_integral": surface_integral, "volume_integral": volume_integral, "green": green, "stokes": stokes, "gauss": gauss, "X": X, "Y": Y, "Z": Z})
complex_analysis = _toolkit('complex_analysis', 'Complex variables: analyticity (CR equations), harmonic functions, Milne-Thomson,\nbilinear maps, contour integrals, Taylor/Laurent series, singularities, residues and\nreal integrals by residues.\n\n``i`` and ``j`` both mean √−1 here; ``z = x + iy``.', {"cauchy_riemann": cauchy_riemann, "is_harmonic": is_harmonic, "harmonic_conjugate": harmonic_conjugate, "milne_thomson": milne_thomson, "bilinear": bilinear, "fixed_points": fixed_points, "contour_integral": contour_integral, "singularities": singularities, "residue": residue, "residues": residues, "laurent": laurent, "residue_integral": residue_integral, "real_integral": real_integral, "conformal_plot": conformal_plot, "x": _cx, "y": _cy, "z": _cz, "r": _cr, "th": _cth})
pde_tools = _toolkit('pde_tools', "First-order PDE toolkit in the classical p, q, r, s, t notation\n(p = ∂z/∂x, q = ∂z/∂y, r = ∂²z/∂x², s = ∂²z/∂x∂y, t = ∂²z/∂y²).\n\n* form_pde: eliminate arbitrary constants or arbitrary functions\n* lagrange: Pp + Qq = R by the auxiliary equations dx/P = dy/Q = dz/R\n* charpit: non-linear f(x, y, z, p, q) = 0 — standard forms I–IV + Charpit's equations", {"form_pde": form_pde, "lagrange": lagrange, "charpit": charpit, "x": x, "y": y, "z": z, "p": p, "q": q, "r": r, "s": s, "t": t})
numerical = _toolkit('numerical', "Numerical methods with the iteration tables you'd write in an exam.\n\nRoots: bisection, regula_falsi, newton_raphson, secant, fixed_point\nInterpolation: difference_table, newton_forward, newton_backward, lagrange_interpolation,\n               divided_difference\nCalculus: derivative_from_table, trapezoidal, simpson_13, simpson_38\nODEs (dy/dx = f(x, y)): taylor_method, euler, modified_euler, rk4, milne, adams_bashforth", {"bisection": bisection, "regula_falsi": regula_falsi, "newton_raphson": newton_raphson, "secant": secant, "fixed_point": fixed_point, "difference_table": difference_table, "newton_forward": newton_forward, "newton_backward": newton_backward, "lagrange_interpolation": lagrange_interpolation, "divided_difference": divided_difference, "derivative_from_table": derivative_from_table, "trapezoidal": trapezoidal, "simpson_13": simpson_13, "simpson_38": simpson_38, "taylor_method": taylor_method, "euler": euler, "modified_euler": modified_euler, "rk4": rk4, "milne": milne, "adams_bashforth": adams_bashforth})
probability = _toolkit('probability', 'Probability: Bayes, random variables from a pmf/pdf, standard distributions,\njoint distributions, correlation and regression, random processes.', {"bayes": bayes, "discrete_rv": discrete_rv, "continuous_rv": continuous_rv, "binomial": binomial, "poisson": poisson, "normal": normal, "exponential": exponential, "uniform": uniform, "joint_discrete": joint_discrete, "joint_continuous": joint_continuous, "correlation": correlation, "regression": regression, "rank_correlation": rank_correlation, "random_process": random_process, "white_noise": white_noise, "X": _PX, "T": _PT, "Distribution": Distribution, "psd": psd})
stats = _toolkit('stats', 'Statistical inference: sampling distributions, confidence intervals and the\nz, t, χ² and F tests. Every test returns the statistic, critical value, p-value and\nthe decision in words.\n\nalternative: "two-sided" (≠), "greater" (>), "less" (<).', {"describe": describe, "sampling_mean": sampling_mean, "ci_mean": ci_mean, "ci_proportion": ci_proportion, "z_test": z_test, "z_test_two": z_test_two, "z_test_proportion": z_test_proportion, "z_test_two_proportions": z_test_two_proportions, "t_test": t_test, "t_test_two": t_test_two, "t_test_paired": t_test_paired, "chi2_goodness": chi2_goodness, "chi2_independence": chi2_independence, "f_test": f_test})
markov = _toolkit('markov', 'Markov chains (transition matrices, Chapman–Kolmogorov, steady state, classification)\nand M/M/1 queues.', {"MarkovChain": MarkovChain, "mm1": mm1})
discrete = _toolkit('discrete', 'Discrete mathematics: propositional & predicate logic, sets, relations, posets and\nlattices, combinatorics and recurrence relations.\n\nLogic accepts ~ ! ¬ not | & ∧ and | | ∨ or | ^ ⊕ xor | -> → => implies | <-> ↔ iff,\nconstants T/F/1/0.', {"logic": logic, "truth_table": truth_table, "classify": classify, "equivalent": equivalent, "cnf": cnf, "dnf": dnf, "simplify_logic": simplify_logic, "valid_argument": valid_argument, "quantified": quantified, "power_set": power_set, "cartesian": cartesian, "inclusion_exclusion": inclusion_exclusion, "BinaryRelation": BinaryRelation, "Poset": Poset, "permutations": permutations, "combinations": combinations, "arrangements": arrangements, "derangements": derangements, "stirling2": stirling2, "catalan": catalan, "partitions": partitions, "pigeonhole": pigeonhole, "solve_recurrence": solve_recurrence, "generating_function": generating_function, "lstr": lstr})
graphs = _toolkit('graphs', 'Graph theory on top of networkx: degrees, connectivity, Euler and Hamilton paths,\ncolouring, planarity, trees and minimum spanning trees, shortest paths.\n\nEdges as a string: ``"A-B, B-C:4, C-A"`` (``:w`` = weight), or a list of tuples.', {"Graph": Graph, "complete": complete, "cycle": cycle, "bipartite_complete": bipartite_complete})
algebra = _toolkit('algebra', 'Algebraic structures on finite sets: groupoids → semigroups → monoids → groups,\nsubgroups, cosets, normality; rings, integral domains, fields.\n\nOperations: a Python function f(a, b), a string in a and b such as ``"(a + b) % 6"``,\nor a Cayley table (list of rows, in the order of ``elements``).', {"Structure": Structure, "Ring": Ring, "Zn": Zn, "Un": Un, "symmetric_group": symmetric_group, "Zn_ring": Zn_ring})
numbertheory = _toolkit('numbertheory', 'Number theory with worked steps: Euclid, extended Euclid, modular inverse and\nexponentiation, linear congruences, CRT, Euler φ, Fermat/Euler, orders, primitive\nroots, and RSA.', {"gcd": gcd, "extended_gcd": extended_gcd, "lcm": lcm, "mod_inverse": mod_inverse, "mod_pow": mod_pow, "solve_congruence": solve_congruence, "crt": crt, "phi": phi, "is_prime": is_prime, "factorize": factorize, "fermat": fermat, "euler_theorem": euler_theorem, "order": order, "primitive_roots": primitive_roots, "rsa_keygen": rsa_keygen, "rsa_encrypt": rsa_encrypt, "rsa_decrypt": rsa_decrypt})
optimize = _toolkit('optimize', 'Linear programming: the simplex method (Big-M for ≥ and = constraints) with every\ntableau, and the graphical method for two variables.\n\n>>> simplex("3x + 5y", ["x <= 4", "2y <= 12", "3x + 2y <= 18"])\n>>> simplex("2x + 3y", ["x + y >= 5", "x + 3y >= 9"], maximize=False)', {"simplex": simplex, "lp_graphical": lp_graphical, "M": M})
advanced = _toolkit('advanced', 'Calculus of variations, tensor analysis, finite elements / Galerkin, and boundary-value\nproblems with special functions (Legendre, Bessel, Sturm–Liouville).', {"euler_lagrange": euler_lagrange, "Metric": Metric, "metric_from_embedding": metric_from_embedding, "fem_1d": fem_1d, "galerkin": galerkin, "legendre": legendre, "legendre_series": legendre_series, "bessel": bessel, "sturm_liouville": sturm_liouville})

_ALIASES = {'complex': 'complex_analysis', 'numeric': 'numerical', 'nt': 'numbertheory', 'lp': 'optimize', 'prob': 'probability'}

