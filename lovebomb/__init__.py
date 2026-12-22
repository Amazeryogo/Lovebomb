"""lovebomb — type maths and engineering problems as strings; get answers that print, solve and plot.

    import lovebomb as lb

    f = lb.parse("f(x, y) = x y + 6 x")              # functions, ODEs, PDEs from plain text
    lb.parse("y'' + 3y' + 2y = sin x").solution()

    c = lb.circuits.Circuit('''
        V1 1 0 10
        R1 1 2 2k
        C1 2 0 1u
    ''')
    c.dc().V("2")                                     # node voltage
    lb.control.TF("10/(s(s+2)(s+5))").margins()
    lb.mechanics.Beam("6 m").point("10 kN", at="2 m").udl("4 kN/m").solve()

    lb.find("fin")                                    # where is the function for …?
    lb.value("4.7 kΩ"), lb.value("5 m"), lb.const.k_B

Maths toolkits:       linalg, calculus, transforms, vector, complex (complex_analysis), pde_tools,
                      numerical, probability, stats, markov, discrete, graphs, algebra, numbertheory,
                      optimize, advanced
Engineering/science:  circuits, control, electronics, signals, em, power, mechanics, thermal, civil,
                      chemical, chemistry, biology, earth, computing, quantum, classical, statmech,
                      solidstate, optics, atomic, relativity, mathphys, astro
Finance:              finance

The code lives in ``_maths.py`` (parsing, Fn/ODE/PDE objects and the maths toolkits), ``_engineering.py``
(the science and engineering toolkits built on it) and ``_finance.py`` (financial mathematics).
"""
from __future__ import annotations

import inspect as _inspect
import re as _re
import sys as _sys

from . import _engineering, _maths
from . import _finance  # noqa: F401  (adds the finance toolkit to _engineering.TOOLKITS)
from ._maths import (ODE, PDE, Fn, InputError, display, ODESystem, ParseError, Relation, Result, Table, define, defined,
                     forget, load, loads, orthogonal_trajectories, parse, plot, save, system)
from ._engineering import (Formula, FormulaSet, Quantity, UnitError, const, formula, formula_constants,
                           load_formulas, in_units, j, phasor, polar, s, t, w)
from ._engineering import _public_value as value
from ._latex import from_latex
from ._ocr import Equation, Equations, read_equations

MATHS_TOOLKITS = ['linalg', 'calculus', 'transforms', 'vector', 'complex_analysis', 'pde_tools', 'numerical',
                  'probability', 'stats', 'markov', 'discrete', 'graphs', 'algebra', 'numbertheory',
                  'optimize', 'advanced']
SCIENCE_TOOLKITS = list(_engineering.TOOLKITS)
TOOLKITS = MATHS_TOOLKITS + SCIENCE_TOOLKITS

for _name in MATHS_TOOLKITS:
    globals()[_name] = getattr(_maths, _name)
for _name in SCIENCE_TOOLKITS:
    globals()[_name] = getattr(_engineering, _name)
for _cls in (Fn, Relation, ODE, PDE, ODESystem, Table):
    _maths._attr_hint(_cls)

_ALIASES = dict(_maths._ALIASES)          # lb.complex → complex_analysis, lb.nt → numbertheory, …
for _alias, _target in _ALIASES.items():
    _sys.modules[f"{__name__}.{_alias}"] = globals()[_target]


def __getattr__(name):                    # lb.complex without shadowing the builtin complex()
    if name in _ALIASES:
        return globals()[_ALIASES[name]]
    raise AttributeError(f"module 'lovebomb' has no attribute {name!r}. "
                         f"Try lb.find({name!r}) to search every toolkit.")


def find(query, limit=15):
    """Search every toolkit for a function by name or description.

        lb.find("fin")              # → thermal.fin, …
        lb.find("bearing capacity")
        lb.find("eigen")

    Returns a Table of toolkit.name and the first line of its docstring; words in the query are
    matched against names and docstrings (all words must appear somewhere).
    """
    words = [w_ for w_ in _re.split(r"[\s_]+", str(query).lower()) if w_]
    hits = []
    for tk in TOOLKITS:
        mod = globals()[tk]
        for name in mod.__all__:
            obj = getattr(mod, name)
            if not callable(obj):
                continue
            doc = _inspect.getdoc(obj) or ""
            name_l, doc_l = name.lower(), doc.lower()
            if not all(w_ in name_l or w_ in tk or _re.search(r"\b" + _re.escape(w_), doc_l) for w_ in words):
                continue
            score = sum(3 if w_ == name_l else 2 if w_ in name_l else 1 for w_ in words)
            first = doc.strip().splitlines()[0] if doc.strip() else ""
            hits.append((-score, f"{tk}.{name}", first[:90]))
    hits.sort()
    if not hits:
        return f"nothing matches {query!r}; try a shorter word, or browse lb.TOOLKITS"
    return Table(["function", "what it does"], [[h[1], h[2]] for h in hits[:limit]])


__all__ = ["parse", "plot", "from_latex", "read_equations", "Equation", "Equations", "define", "defined", "forget", "load", "loads", "save", "system",
           "orthogonal_trajectories", "Fn", "Relation", "ODE", "PDE", "ODESystem", "InputError", "ParseError", "UnitError",
           "Result", "Table", "value", "in_units", "phasor", "polar", "const", "s", "t", "w", "j", "find",
           "display", "formula", "load_formulas", "formula_constants", "Formula", "Quantity", "TOOLKITS"] + TOOLKITS


def __dir__():
    return sorted(__all__ + list(_ALIASES))


__version__ = "0.2.0"
