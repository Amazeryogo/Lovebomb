"""lovebomb science and engineering toolkits, built on the maths core in _maths.py.

Every toolkit turns a syllabus topic into calls that parse strings with lovebomb, solve with SymPy/SymPy's
ODE and transform machinery (through the maths core), and return printable Result/Table objects and plots in
the maths core's house style.

    import lovebomb as lb

    c = lb.circuits.Circuit('''
        V1 1 0 10
        R1 1 2 2k
        C1 2 0 1u
    ''')
    c.transient("V(2)")                       # 10 − 10 e^(−500 t)
    lb.control.TF("10/(s(s+2)(s+5))").margins()
    lb.mechanics.Beam(6).point(10, 2).udl(4).solve()

Toolkits: circuits, electronics, control, signals, em, power, mechanics, thermal, civil, chemical,
chemistry, biology, earth, computing, quantum, classical, statmech, solidstate, optics, atomic,
relativity, mathphys. Shared helpers: value (engineering numbers: '4.7k', '2.2u', '230∠-30'),
phasor, polar, vector, const (CODATA constants), s, t, w (= ω), j.

Everything lives in this one file. Sections, in order (search for the banner, e.g. "# circuits"):
    core, control, circuits, electronics, signals, em, power, mechanics, thermal, civil, chemical, chemistry, biology, earth, computing, quantum, classical, statmech, solidstate, optics, atomic, relativity, mathphys,
    then the toolkit namespaces.
"""
from __future__ import annotations

import sys as _sys
import types as _types
import cmath
import heapq
import inspect
import itertools
import math
import re
import struct

import numpy as np
import sympy as sp


###############################################################################
# core (shared helpers)
###############################################################################
# Shared pieces: maths-core bridge, physical constants, engineering values, phasors.

from . import _maths as sf
from ._maths import ACCENT, INK, INK_2, Fn, InputError, Result, Table, _finish, _plt, _style, ex  # noqa: F401

s = sp.Symbol("s")                    # Laplace variable
t = sp.Symbol("t", positive=True)     # time (positive, as in lb.transforms)
w = sp.Symbol("omega", positive=True)
j = sp.I


class _Constants:
    """CODATA values in SI units. ``const.h``, ``const.k_B``, …"""

    h = 6.62607015e-34          # Planck, J s
    hbar = 1.054571817e-34      # J s
    q = 1.602176634e-19         # elementary charge, C
    e = q
    m_e = 9.1093837015e-31      # electron mass, kg
    m_p = 1.67262192369e-27     # proton mass, kg
    m_n = 1.67492749804e-27     # neutron mass, kg
    k_B = 1.380649e-23          # Boltzmann, J/K
    c = 299792458.0             # speed of light, m/s
    eps0 = 8.8541878128e-12     # F/m
    mu0 = 1.25663706212e-6      # H/m
    N_A = 6.02214076e23         # 1/mol
    F = 96485.33212             # Faraday, C/mol
    R = 8.314462618             # gas constant, J/(mol K)
    sigma = 5.670374419e-8      # Stefan–Boltzmann, W/(m² K⁴)
    g = 9.80665                 # m/s²
    eV = 1.602176634e-19        # J
    G = 6.67430e-11             # gravitational constant, m³/(kg s²)
    sigma_T = 6.6524587321e-29  # Thomson cross-section, m²
    a0 = 5.29177210903e-11      # Bohr radius, m
    M_sun = 1.98847e30          # kg
    R_sun = 6.957e8             # m
    L_sun = 3.828e26            # W
    M_earth = 5.9722e24         # kg
    R_earth = 6.3781e6          # m
    AU = 149597870700.0         # m
    pc = 3.0856775814913673e16  # parsec, m
    ly = 9460730472580800.0     # light year, m
    yr = 31557600.0             # Julian year, s

    def __repr__(self):
        names = [n for n in dir(self) if not n.startswith("_")]
        return "\n".join(f"{n:8} = {getattr(self, n):.10g}" for n in names)


const = _Constants()

# --------------------------------------------------------------------------- units
# value() reads numbers the way people write them on paper: "4.7 kΩ", "100nF", "18 kN/m^3", "5 m",
# "25 °C", "1.2 AU", "30°". Everything comes back in SI base units (exact where possible), except the
# library-wide conventions: angles stay in degrees, speeds in rpm stay in rpm, dB and per-unit stay as given.

_DIM_NAMES = ("m", "kg", "s", "A", "K", "mol", "cd")
_LONG_PREFIX = {"yotta": 24, "zetta": 21, "exa": 18, "peta": 15, "tera": 12, "giga": 9, "mega": 6, "kilo": 3,
                "hecto": 2, "deca": 1, "deci": -1, "centi": -2, "milli": -3, "micro": -6, "nano": -9,
                "pico": -12, "femto": -15, "atto": -18}
_PREFIX = {"Y": 24, "Z": 21, "E": 18, "P": 15, "T": 12, "G": 9, "M": 6, "k": 3, "h": 2, "da": 1,
           "d": -1, "c": -2, "m": -3, "u": -6, "µ": -6, "μ": -6, "n": -9, "p": -12, "f": -15, "a": -18}


def _dim(**kw):
    return tuple(kw.get(n, 0) for n in _DIM_NAMES)


_D0 = _dim()
_R = sp.Rational
# name: (factor to SI, dimension, prefixable)
_UNITS = {
    "m": (1, _dim(m=1), True), "g": (_R(1, 1000), _dim(kg=1), True), "sec": (1, _dim(s=1), False),
    "s": (1, _dim(s=1), True), "A": (1, _dim(A=1), True), "K": (1, _dim(K=1), True),
    "mol": (1, _dim(mol=1), True), "cd": (1, _dim(cd=1), False),
    "N": (1, _dim(kg=1, m=1, s=-2), True), "Pa": (1, _dim(kg=1, m=-1, s=-2), True),
    "J": (1, _dim(kg=1, m=2, s=-2), True), "W": (1, _dim(kg=1, m=2, s=-3), True),
    "C": (1, _dim(A=1, s=1), True), "V": (1, _dim(kg=1, m=2, s=-3, A=-1), True),
    "F": (1, _dim(kg=-1, m=-2, s=4, A=2), True), "H": (1, _dim(kg=1, m=2, s=-2, A=-2), True),
    "Ω": (1, _dim(kg=1, m=2, s=-3, A=-2), True), "ohm": (1, _dim(kg=1, m=2, s=-3, A=-2), True),
    "ohms": (1, _dim(kg=1, m=2, s=-3, A=-2), True), "S": (1, _dim(kg=-1, m=-2, s=3, A=2), True),
    "Hz": (1, _dim(s=-1), True), "T": (1, _dim(kg=1, s=-2, A=-1), True), "Wb": (1, _dim(kg=1, m=2, s=-2, A=-1), True),
    "VA": (1, _dim(kg=1, m=2, s=-3), True), "VAR": (1, _dim(kg=1, m=2, s=-3), True),
    "var": (1, _dim(kg=1, m=2, s=-3), True), "Wh": (3600, _dim(kg=1, m=2, s=-2), True),
    "L": (_R(1, 1000), _dim(m=3), True), "l": (_R(1, 1000), _dim(m=3), True),
    "bar": (100000, _dim(kg=1, m=-1, s=-2), True), "atm": (101325, _dim(kg=1, m=-1, s=-2), False),
    "mmHg": (_R("133.322387415"), _dim(kg=1, m=-1, s=-2), False), "psi": (_R("6894.757293168"), _dim(kg=1, m=-1, s=-2), True),
    "eV": (_R("1.602176634e-19"), _dim(kg=1, m=2, s=-2), True), "cal": (_R("4.184"), _dim(kg=1, m=2, s=-2), True),
    "BTU": (_R("1055.05585262"), _dim(kg=1, m=2, s=-2), False),
    "min": (60, _dim(s=1), False), "h": (3600, _dim(s=1), False), "hr": (3600, _dim(s=1), False), "hrs": (3600, _dim(s=1), False),
    "day": (86400, _dim(s=1), False), "days": (86400, _dim(s=1), False),
    "yr": (_R("31557600"), _dim(s=1), True), "year": (_R("31557600"), _dim(s=1), False),
    "years": (_R("31557600"), _dim(s=1), False),
    "t": (1000, _dim(kg=1), True), "tonne": (1000, _dim(kg=1), False),
    "ft": (_R("0.3048"), _dim(m=1), False), "in": (_R("0.0254"), _dim(m=1), False),
    "mi": (_R("1609.344"), _dim(m=1), False), "lb": (_R("0.45359237"), _dim(kg=1), False),
    "lbf": (_R("4.4482216152605"), _dim(kg=1, m=1, s=-2), False), "Å": (_R(1, 10**10), _dim(m=1), False),
    "AU": (_R("149597870700"), _dim(m=1), False), "au": (_R("149597870700"), _dim(m=1), False),
    "ly": (_R("9460730472580800"), _dim(m=1), True), "pc": (_R("3.0856775814913673e16"), _dim(m=1), True),
    "M_sun": (_R("1.98847e30"), _dim(kg=1), False), "Msun": (_R("1.98847e30"), _dim(kg=1), False),
    "R_sun": (_R("6.957e8"), _dim(m=1), False), "Rsun": (_R("6.957e8"), _dim(m=1), False),
    "L_sun": (_R("3.828e26"), _dim(kg=1, m=2, s=-3), False), "Lsun": (_R("3.828e26"), _dim(kg=1, m=2, s=-3), False),
    "M_earth": (_R("5.9722e24"), _dim(kg=1), False), "R_earth": (_R("6.3781e6"), _dim(m=1), False),
    "M_jup": (_R("1.89813e27"), _dim(kg=1), False), "R_jup": (_R("7.1492e7"), _dim(m=1), False),
    "Jy": (_R(1, 10**26), _dim(kg=1, s=-2), True),
    "metre": (1, _dim(m=1), True), "metres": (1, _dim(m=1), True), "meter": (1, _dim(m=1), True),
    "meters": (1, _dim(m=1), True), "second": (1, _dim(s=1), True), "seconds": (1, _dim(s=1), True),
    "gram": (_R(1, 1000), _dim(kg=1), True), "grams": (_R(1, 1000), _dim(kg=1), True),
    "newton": (1, _dim(kg=1, m=1, s=-2), True), "newtons": (1, _dim(kg=1, m=1, s=-2), True),
    "pascal": (1, _dim(kg=1, m=-1, s=-2), True), "joule": (1, _dim(kg=1, m=2, s=-2), True),
    "joules": (1, _dim(kg=1, m=2, s=-2), True), "watt": (1, _dim(kg=1, m=2, s=-3), True),
    "watts": (1, _dim(kg=1, m=2, s=-3), True), "volt": (1, _dim(kg=1, m=2, s=-3, A=-1), True),
    "volts": (1, _dim(kg=1, m=2, s=-3, A=-1), True), "amp": (1, _dim(A=1), True), "amps": (1, _dim(A=1), True),
    "ampere": (1, _dim(A=1), True), "kelvin": (1, _dim(K=1), False), "hour": (3600, _dim(s=1), False),
    "hours": (3600, _dim(s=1), False), "minute": (60, _dim(s=1), False), "minutes": (60, _dim(s=1), False),
    "litre": (_R(1, 1000), _dim(m=3), True), "litres": (_R(1, 1000), _dim(m=3), True),
    "liter": (_R(1, 1000), _dim(m=3), True), "liters": (_R(1, 1000), _dim(m=3), True),
    "M": (1000, _dim(mol=1, m=-3), False),          # molar (mol/L); only after a space, see below
    # library conventions: kept as written
    "deg": (1, _D0, False), "°": (1, _D0, False), "rad": (180 / sp.pi, _D0, False), "rpm": (1, _D0, False),
    "arcmin": (_R(1, 60), _D0, False), "arcsec": (_R(1, 3600), _D0, False), "mas": (_R(1, 3600000), _D0, False),
    "%": (_R(1, 100), _D0, False), "dB": (1, _D0, False), "pu": (1, _D0, False), "p.u.": (1, _D0, False),
}
_UNIT_SYMBOLS = {"Ω": "Ω", "ohm": "Ω", "°": "°", "µ": "µ"}
_QUANTITY = {
    _dim(m=1): "a length", _dim(kg=1): "a mass", _dim(s=1): "a time", _dim(A=1): "a current",
    _dim(K=1): "a temperature", _dim(mol=1): "an amount of substance", _dim(kg=1, m=1, s=-2): "a force",
    _dim(kg=1, m=-1, s=-2): "a pressure or stress", _dim(kg=1, m=2, s=-2): "an energy",
    _dim(kg=1, m=2, s=-3): "a power", _dim(kg=1, m=2, s=-3, A=-1): "a voltage",
    _dim(kg=1, m=2, s=-3, A=-2): "a resistance", _dim(kg=-1, m=-2, s=4, A=2): "a capacitance",
    _dim(kg=1, m=2, s=-2, A=-2): "an inductance", _dim(s=-1): "a frequency", _dim(m=2): "an area",
    _dim(m=3): "a volume", _dim(m=1, s=-1): "a speed", _dim(m=1, s=-2): "an acceleration",
    _dim(kg=1, m=-3): "a density", _dim(kg=1, m=-2, s=-2): "a unit weight (force per volume)",
    _dim(kg=1, s=-2): "a force per length", _dim(mol=1, m=-3): "a concentration", _D0: "a plain number",
}

_NUMBER = re.compile(r"^\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)(\s*)(.*?)\s*$")
_LONE_PREFIX = {"k": 3, "c": -2, "u": -6, "µ": -6, "μ": -6, "n": -9, "p": -12, "f": -15, "G": 9,
                "meg": 6, "MEG": 6, "Meg": 6}
_AMBIGUOUS = {
    "m": "'{n}m' is ambiguous: 'm' can be milli or metres. Write '{n} m' for metres, or give the full unit "
         "for milli ('{n} mm', '{n} mA', '{n} mH', …) or '{n}e-3'.",
    "M": "'{n}M' is ambiguous: 'M' can be mega or molar. Write '{n} meg' / '{n}e6' or the full unit "
         "('{n} MHz', '{n} MPa', '{n} MΩ'); for molar write '{n} mol/L'.",
    "K": "'{n}K' is ambiguous: capital K is kelvin, but '4.7K' on a schematic means kilo. Write '{n}k' for kilo "
         "or '{n} K' (with a space) for kelvin.",
    "T": "'{n}T' is ambiguous: 'T' can be tera or tesla. Write '{n} T' (with a space) for tesla or '{n}e12'.",
}


class UnitError(InputError):
    """A unit in an input string could not be understood or doesn't fit the quantity."""


def _unit_atom(tok):
    """'kN' → (1000, dim of force). Exact unit names win over prefix + unit ('min' is minutes)."""
    if tok in _UNITS:
        f, d, _ = _UNITS[tok]
        return sp.sympify(f), d
    for pre, e10 in _LONG_PREFIX.items():
        rest = tok[len(pre):]
        if tok.startswith(pre) and rest in _UNITS and _UNITS[rest][2]:
            return sp.sympify(_UNITS[rest][0]) * sp.Integer(10) ** e10, _UNITS[rest][1]
    for plen in (2, 1):
        pre, rest = tok[:plen], tok[plen:]
        if pre in _PREFIX and rest in _UNITS and _UNITS[rest][2]:
            f, d, _ = _UNITS[rest]
            return sp.sympify(f) * sp.Integer(10) ** _PREFIX[pre], d
    return None


def _unit_names():
    return list(_UNITS) + [p + u for u in ("m", "g", "s", "N", "Pa", "J", "W", "V", "A", "Hz", "Ω", "F", "H", "L", "Wh")
                           for p in ("k", "M", "G", "m", "u", "n", "c")]


def _unit_suggest(tok):
    import difflib
    names = _unit_names()
    exact = [n for n in names if n.lower() == tok.lower()]
    near = exact or difflib.get_close_matches(tok, names, n=3, cutoff=0.6)
    return f" Did you mean {' or '.join(repr(n) for n in near)}?" if near else ""


def _parse_unit(text):
    """'kN/m^2', 'W/(m K)', 'm s^-1', 'kg·m²' → (factor, dimension). Raises UnitError."""
    src = (text.replace("²", "^2").replace("³", "^3").replace("⁻¹", "^-1").replace("·", " ")
           .replace("*", " ").replace("−", "-").replace("ohms", "ohm"))
    toks = re.findall(r"\(|\)|/|\^\s*-?\d+|[^\s()/^]+", src)
    pos = [0]

    def atom():
        if pos[0] >= len(toks):
            raise UnitError(f"unit {text!r} ends too early")
        tok = toks[pos[0]]
        pos[0] += 1
        if tok == "(":
            f, d = group()
            if pos[0] >= len(toks) or toks[pos[0]] != ")":
                raise UnitError(f"missing ')' in unit {text!r}")
            pos[0] += 1
        else:
            m = re.fullmatch(r"([^\d^-]+?)(-?\d+)?", tok)          # 'm2' = 'm^2', 's-1' = 's^-1'
            name, power = (m.group(1), m.group(2)) if m else (tok, None)
            got = _unit_atom(name)
            if got is None:
                raise UnitError(f"unknown unit {name!r} in {text!r}.{_unit_suggest(name)}")
            f, d = got
            if power:
                f, d = f ** int(power), tuple(x * int(power) for x in d)
        if pos[0] < len(toks) and toks[pos[0]].startswith("^"):
            p = int(toks[pos[0]][1:].strip())
            pos[0] += 1
            f, d = f ** p, tuple(x * p for x in d)
        return f, d

    def group():
        f, d = sp.Integer(1), _D0
        sign = 1
        while pos[0] < len(toks) and toks[pos[0]] != ")":
            if toks[pos[0]] == "/":
                if sign == -1:          # 'W/m/K' = W/(m K)
                    pass
                sign = -1
                pos[0] += 1
                continue
            af, ad = atom()
            f, d = (f * af, tuple(a + b for a, b in zip(d, ad))) if sign == 1 else \
                   (f / af, tuple(a - b for a, b in zip(d, ad)))
        return f, d

    f, d = group()
    if pos[0] != len(toks):
        raise UnitError(f"unbalanced ')' in unit {text!r}")
    return f, d


def _near_unit(word):
    import difflib
    names = _unit_names()
    return word.lower() in {n.lower() for n in names} or bool(difflib.get_close_matches(word, names, n=1, cutoff=0.75))


def _looks_like_unit(rest):
    """'Mpa', 'kN/mm2', 'meters' look like a mistyped unit; 'a', 'pi', 'x y', 'sin x' look like maths."""
    import difflib
    if re.search(r"[+=]|\b(pi|e|j|i|sqrt|sin|cos|tan|exp|log|ln)\b", rest):
        return False
    atoms = re.findall(r"[A-Za-zΩµμ°Å_%]+", rest)
    if "/" in rest or "^" in rest:
        # 'kN/mm2' or 'kN/mmm': unit-shaped; 'a^2 hbar^2 x^2/m': maths (a, x aren't units)
        return all(_unit_atom(a_) is not None or (len(a_) > 1 and _near_unit(a_)) for a_ in atoms) and \
            any(_unit_atom(a_) is None for a_ in atoms)
    words = rest.split()
    if any(len(w_) == 1 for w_ in words):
        return False
    names = _unit_names()
    lower = {n.lower() for n in names}
    return any(w_.lower() in lower or difflib.get_close_matches(w_, names, n=1, cutoff=0.75) for w_ in words)


def _quantity(d):
    if d in _QUANTITY:
        return _QUANTITY[d]
    parts = [f"{n}^{p}" if p != 1 else n for n, p in zip(_DIM_NAMES, d) if p]
    return "a quantity in " + " ".join(parts)


def _to_unit(number, unit_text, target):
    """number × unit_text expressed in the target unit (e.g. '°C', 'kN/m^3'); checks the dimension."""
    t_text = target.strip()
    if unit_text.strip() in ("°C", "degC", "°F", "degF") or t_text in ("°C", "degC", "°F", "degF"):
        k = _temperature_K(number, unit_text.strip() or t_text)
        if t_text in ("°C", "degC"):
            return k - _R("273.15")
        if t_text in ("°F", "degF"):
            return (k - _R("273.15")) * _R(9, 5) + 32
        tf, td = _parse_unit(t_text)
        if td != _dim(K=1):
            raise UnitError(f"expected {_quantity(td)} ({target}) but got a temperature")
        return k / tf
    if not unit_text.strip():
        return number                     # a plain number is taken to be in the expected unit already
    f, d = _parse_unit(unit_text)
    tf, td = _parse_unit(t_text)
    if d != td:
        raise UnitError(f"expected {_quantity(td)} (like {target!r}) but {number} {unit_text} is {_quantity(d)}")
    return number * f / tf


def _temperature_K(number, unit):
    if unit in ("°C", "degC"):
        return number + _R("273.15")
    if unit in ("°F", "degF"):
        return (number - 32) * _R(5, 9) + _R("273.15")
    f, d = _parse_unit(unit)
    if d != _dim(K=1):
        raise UnitError(f"expected a temperature but got {_quantity(d)} ({unit})")
    return number * f


def value(v, vars=("s", "t", "omega", "x", "y", "z"), unit=None, name=None):
    """Read a number the way you'd write it: SI prefixes and units, phasors, or an expression.

        value("4.7 kΩ")   → 4700          value("100nF")    → 1/10000000
        value("18 kN/m^3") → 18000         value("5 m")      → 5
        value("2 mm")     → 1/500         value("25 °C")    → 5963/20  (kelvin)
        value("1.2 AU")   → metres        value("30°")      → 30 (angles stay in degrees)
        value("4.7k")     → 4700          value("2.2u")     → 11/5000000   (engineering shorthand)
        value("230∠-30")  → phasor        value("1/(s C)")  → expression

    Results are in SI base units. ``unit="kN/m^3"`` asks for the value in that unit instead (and checks
    that the input is the same kind of quantity); plain numbers are then assumed to be in that unit.
    Ambiguous shorthand such as '5m' (milli or metres?) or '4.7K' (kilo or kelvin?) raises an error
    that says how to write it.
    """
    label = f"{name} = " if name else ""
    if isinstance(v, Quantity):
        try:
            return v._in(unit) if unit else v.si
        except UnitError as err:
            raise UnitError(f"{label}{err}") from None
    if isinstance(v, sp.Basic):
        return v
    if isinstance(v, bool):
        return sp.Integer(int(v))
    if isinstance(v, (int, float, complex)):
        return sp.nsimplify(v, rational=True) if isinstance(v, float) else sp.sympify(v)
    if v is None:
        raise InputError(f"{label}None: a value is missing")
    text = str(v).strip()
    if not text:
        raise InputError(f"{label}'': empty string where a number was expected")
    if "∠" in text or ("<" in text and not text.startswith("<")):
        return phasor(text)
    m = _NUMBER.match(text)
    if m and not re.match(r"[A-Za-zΩµμ°Å%_]", m.group(3).strip() or "x"):
        m = None                                                    # '1/(s C)', '2^n', '3+4j': an expression
    if m:
        num, gap, rest = sp.Rational(m.group(1)), m.group(2), m.group(3).strip()
        if not rest:
            return _to_unit(num, "", unit) if unit else num
        if not gap and rest in _AMBIGUOUS:
            raise UnitError(label + _AMBIGUOUS[rest].format(n=m.group(1)))
        if not gap and rest == "M":
            raise UnitError(label + _AMBIGUOUS["M"].format(n=m.group(1)))
        if rest in _LONE_PREFIX:                                    # '4.7k', '2.2u', '1meg'
            num = num * sp.Integer(10) ** _LONE_PREFIX[rest]
            return _to_unit(num, "", unit) if unit else num
        if gap and rest == "M" and unit is None:
            raise UnitError(label + _AMBIGUOUS["M"].format(n=m.group(1)))
        if rest in vars and rest not in ("s",) or (rest == "s" and "s" in vars and not gap):
            return _bind(ex(text, vars, extra={"j": sp.I, "u": sp.Heaviside, "delta": sp.DiracDelta}))
        if rest in ("°C", "degC", "°F", "degF"):
            if unit:
                return _to_unit(num, rest, unit)
            return _temperature_K(num, rest)
        if rest == "rad" and unit is None:
            return num * 180 / sp.pi
        try:
            f, d = _parse_unit(rest)
        except UnitError as err:
            if _looks_like_unit(rest):
                raise UnitError(f"{label}{text!r}: {err}") from None
            try:
                return _bind(ex(text, vars, extra={"j": sp.I, "u": sp.Heaviside, "delta": sp.DiracDelta}))
            except Exception:
                raise UnitError(f"{label}{text!r}: {err}") from None
        if unit:
            return _to_unit(num, rest, unit)
        return num * f
    try:
        return _bind(ex(text, vars, extra={"j": sp.I, "u": sp.Heaviside, "delta": sp.DiracDelta}))
    except InputError as err:
        raise type(err)(f"{label}{err}") from None


sf._VALUE[0] = value


def in_units(v, unit):
    """Convert a value with units to the given unit: in_units("3 ft", "m") → 0.9144, in_units("1 atm", "kPa")."""
    return value(v, unit=unit)


# --------------------------------------------------------------------------- quantities
# lb.value("5 mm") returns a Quantity: a number that keeps its unit, so arithmetic is checked.
# 5 mm + 2 cm = 25 mm, (3 m)/(2 s) = 1.5 m/s, but 5 K + 5 mm raises an error naming both.
# Toolkit functions take Quantities wherever they take numbers (they receive the SI value).

_TEMPERATURE_UNITS = ("°C", "degC", "°F", "degF")


def _unit_factor(u):
    """(factor to SI, dimension) of a unit text, including °C/°F (as kelvin-sized steps)."""
    if u in ("°C", "degC"):
        return sp.Integer(1), _dim(K=1)
    if u in ("°F", "degF"):
        return _R(5, 9), _dim(K=1)
    return _parse_unit(u)


class Quantity:
    """A value with a unit. Arithmetic checks dimensions; .to("mm") changes the unit it's shown in.

        L = lb.value("5 mm") + lb.value("2 cm")      # 25 mm
        v = lb.value("100 m") / lb.value("9.58 s")   # 10.4384 m/s
        v.to("km/h")                                  # 37.5783 km/h
        lb.value("5 K") + lb.value("5 mm")           # UnitError: can't add a temperature and a length

    q.si is the exact value in SI units, float(q) the same as a float, q.dim its dimension.
    """

    __slots__ = ("si", "dim", "unit")

    def __init__(self, si, dim, unit=None):
        self.si = sp.sympify(si)
        self.dim = tuple(sp.Rational(x) for x in dim)
        self.unit = unit if unit is not None else _dims_text_si(self.dim)

    # ---------------------------------------------------------------- conversion
    def _in(self, unit):
        """The number this quantity is in another unit (checks it's the same kind of quantity)."""
        u = unit.strip()
        f, d = _unit_factor(u)
        if d != self.dim:
            raise UnitError(f"can't express {self} ({_quantity(self.dim)}) in {u} ({_quantity(d)})")
        if u in ("°C", "degC"):
            return self.si - _R("273.15")
        if u in ("°F", "degF"):
            return (self.si - _R("273.15")) * _R(9, 5) + 32
        return self.si / f

    def to(self, unit):
        """The same quantity shown in another unit: lb.value("1 atm").to("kPa") → 101.325 kPa."""
        self._in(unit)
        return Quantity(self.si, self.dim, unit.strip())

    def value_in(self, unit):
        """Just the number, in the given unit: lb.value("2 ft").value_in("mm") → 609.6."""
        return self._in(unit)

    @property
    def magnitude(self):
        """The number in the unit it's shown in."""
        return self._in(self.unit) if self.unit else self.si

    def __float__(self):
        return float(self.si)

    def __complex__(self):
        return complex(sp.N(self.si))

    def _sympy_(self):
        return self.si

    # ---------------------------------------------------------------- arithmetic
    @staticmethod
    def _lift(o):
        if isinstance(o, Quantity):
            return o
        if isinstance(o, str):
            o = _public_value(o)
            return o if isinstance(o, Quantity) else Quantity(o, _D0, "")
        return Quantity(sp.sympify(o), _D0, "")

    def _same_kind(self, o, verb):
        if self.dim != o.dim:
            a = f"{self} ({_quantity(self.dim)})"
            b = f"{o} ({_quantity(o.dim)})" if o.unit or o.dim != _D0 else f"{o.magnitude} (a plain number)"
            raise UnitError(f"can't {verb} {a} and {b}: they're different kinds of quantity")

    def __add__(self, o):
        o = self._lift(o)
        self._same_kind(o, "add")
        if self.unit in _TEMPERATURE_UNITS and o.unit in _TEMPERATURE_UNITS:
            raise UnitError(f"adding two temperatures on the {self.unit} scale ({self} + {o}) is ambiguous: "
                            f"for a temperature change write it in K ('5 K'), or convert both with .to('K')")
        return Quantity(self.si + o.si, self.dim, self.unit)

    def __radd__(self, o):
        return self._lift(o).__add__(self)

    def __sub__(self, o):
        o = self._lift(o)
        self._same_kind(o, "subtract")
        return Quantity(self.si - o.si, self.dim, self.unit)

    def __rsub__(self, o):
        return self._lift(o).__sub__(self)

    def __neg__(self):
        return Quantity(-self.si, self.dim, self.unit)

    def __pos__(self):
        return self

    def __abs__(self):
        return Quantity(abs(self.si), self.dim, self.unit)

    def __mul__(self, o):
        if not isinstance(o, (Quantity, str)):
            return Quantity(self.si * sp.sympify(o), self.dim, self.unit if self.unit not in _TEMPERATURE_UNITS else None)
        o = self._lift(o)
        d = tuple(a + b for a, b in zip(self.dim, o.dim))
        return Quantity(self.si * o.si, d) if d != _D0 else self.si * o.si

    def __rmul__(self, o):
        return self.__mul__(o)

    def __truediv__(self, o):
        if not isinstance(o, (Quantity, str)):
            return Quantity(self.si / sp.sympify(o), self.dim, self.unit if self.unit not in _TEMPERATURE_UNITS else None)
        o = self._lift(o)
        d = tuple(a - b for a, b in zip(self.dim, o.dim))
        return Quantity(self.si / o.si, d) if d != _D0 else self.si / o.si

    def __rtruediv__(self, o):
        return self._lift(o).__truediv__(self)

    def __pow__(self, p):
        if isinstance(p, Quantity):
            if p.dim != _D0:
                raise UnitError(f"can't raise to the power of {p}: an exponent has to be a plain number")
            p = p.si
        p = sp.nsimplify(p)
        return Quantity(self.si ** p, tuple(x * p for x in self.dim))

    def sqrt(self):
        return self ** sp.Rational(1, 2)

    # ---------------------------------------------------------------- comparison
    def _cmp(self, o, verb):
        o = self._lift(o)
        self._same_kind(o, verb)
        return float(self.si), float(o.si)

    def __lt__(self, o):
        a, b = self._cmp(o, "compare")
        return a < b

    def __le__(self, o):
        a, b = self._cmp(o, "compare")
        return a <= b

    def __gt__(self, o):
        a, b = self._cmp(o, "compare")
        return a > b

    def __ge__(self, o):
        a, b = self._cmp(o, "compare")
        return a >= b

    def __eq__(self, o):
        if isinstance(o, Quantity):
            return self.dim == o.dim and sp.simplify(self.si - o.si) == 0
        try:                                  # a plain number compares with the SI value
            return bool(sp.simplify(self.si - sp.sympify(o)) == 0)
        except (sp.SympifyError, TypeError):
            return NotImplemented

    def __hash__(self):
        return hash((self.si, self.dim))

    # ---------------------------------------------------------------- display
    def __repr__(self):
        m = self.magnitude
        try:
            num = sf._dec(m) if not (isinstance(m, sp.Basic) and m.free_symbols) else sp.sstr(m)
        except (TypeError, ValueError):
            num = sp.sstr(m)
        if not self.unit:
            return num
        return f"{num}{'' if self.unit in ('°', '%') else ' '}{self.unit}"

    __str__ = __repr__

    def _repr_latex_(self):
        return f"${sp.latex(sp.N(self.magnitude, 6))}\\ \\mathrm{{{self.unit}}}$"


def _dims_text_si(d):
    """The tidiest SI name for a dimension: 'N', 'J', 'm/s', 'kg/m^3' …"""
    return _dims_text(d) if d != _D0 else ""


def _public_value(v, vars=("s", "t", "omega", "x", "y", "z"), unit=None, name=None):
    """Read a number the way you'd write it. With a unit you get a Quantity that keeps it:

        lb.value("5 mm")                    # 5 mm     (a Quantity; .si = 1/200 m)
        lb.value("5 mm") + lb.value("2 cm") # 25 mm
        lb.value("5 K") + lb.value("5 mm")  # UnitError: different kinds of quantity
        lb.value("18 kN/m^3").to("N/m^3")   # 18000 N/m^3
        lb.value("4.7k"), lb.value("2.2u")  # 4700, 11/5000000   (shorthand: plain numbers)
        lb.value("30°")                     # 30  (angles are plain numbers in degrees)
        lb.value("300 K", unit="°C")        # 26.85  (a plain number in the unit you ask for)
        lb.value("1/(s C)")                 # expressions stay SymPy expressions

    Ambiguous shorthand such as '5m' (milli or metres?) or '4.7K' (kilo or kelvin?) raises an error that
    says how to write it. Every toolkit function accepts Quantities (and strings with units) as inputs.
    """
    if isinstance(v, Quantity):
        return v._in(unit) if unit else v
    if unit is not None or not isinstance(v, str):
        return value(v, vars=vars, unit=unit, name=name)
    si = value(v, vars=vars, name=name)               # all the checking and error messages
    m = _NUMBER.match(v.strip())
    if not m or not re.match(r"[A-Za-zΩµμ°Å%_]", m.group(3).strip() or "x"):
        return si
    rest, gap = m.group(3).strip(), m.group(2)
    if rest in _LONE_PREFIX or (rest in vars and not (gap and rest == "s")):
        return si
    if rest in _TEMPERATURE_UNITS:
        return Quantity(si, _dim(K=1), rest)
    try:
        f, d = _parse_unit(rest)
    except UnitError:
        return si                                       # it was maths after all ('2 pi', '3 x')
    if d == _D0:
        return si                                       # degrees, %, rpm, dB: plain numbers by convention
    return Quantity(si, d, rest)


_public_value.__name__ = _public_value.__qualname__ = "value"



def vector(v, vars=("x", "y", "z", "t", "r", "theta", "phi")):
    """'[x^2 y, E0 cos(w t - k z), 0]' or a sequence → list of SymPy expressions (t bound to lovebomb's t)."""
    if isinstance(v, sp.MatrixBase):
        return list(v)
    if isinstance(v, str):
        items = sf._vector(v, vars)
    else:
        items = [value(c) if isinstance(c, str) else sp.sympify(c) for c in v]
    return [_bind(sp.sympify(c)) for c in items]


def _bind(e):
    """Swap parsed s, t, omega for lovebomb's own symbols so results combine."""
    reps = {}
    for sym in e.free_symbols:
        if sym.name == "s":
            reps[sym] = s
        elif sym.name == "t":
            reps[sym] = t
        elif sym.name in ("omega", "w"):
            reps[sym] = w if sym.name == "omega" else sym
    return e.xreplace(reps)


def phasor(text):
    """'230∠-30' or '230<-30' (degrees) → complex SymPy number."""
    if isinstance(text, (int, float, complex, sp.Basic)):
        return sp.nsimplify(text) if isinstance(text, float) else sp.sympify(text)
    m = re.fullmatch(r"\s*([^∠<]+)\s*[∠<]\s*([^∠<]+?)\s*(deg|°|rad)?\s*", str(text))
    if not m:
        return value(text)
    mag = value(m.group(1))
    ang = value(m.group(2))
    rad = ang if m.group(3) == "rad" else ang * sp.pi / 180
    return sp.nsimplify(mag) * (sp.cos(rad) + sp.I * sp.sin(rad))


def polar(z, digits=4):
    """Complex → '12.5∠-36.87°'."""
    c = complex(sp.N(z))
    mag, ang = abs(c), math.degrees(cmath.phase(c))
    return f"{mag:.{digits}g}∠{ang:.{digits}g}°"


def fl(x, digits=6):
    """Round a SymPy/NumPy number for display."""
    try:
        c = complex(sp.N(x))
    except TypeError:
        return x
    if abs(c.imag) < 1e-12 * max(1, abs(c.real)):
        return float(f"{c.real:.{digits}g}")
    return complex(float(f"{c.real:.{digits}g}"), float(f"{c.imag:.{digits}g}"))


def fn(name, vars, expr):
    """A lovebomb Fn (plottable, callable) without registering it in sf.defined."""
    if isinstance(vars, (str, sp.Symbol)):
        vars = [vars]
    syms = [v if isinstance(v, sp.Symbol) else _sym_for(v, expr) for v in vars]
    return Fn(name, syms, expr)


def _sym_for(name, expr):
    for sym in expr.free_symbols:
        if sym.name == name:
            return sym
    return sp.Symbol(name)


def plot_xy(xs, ys_list, labels=None, xlabel="x", ylabel="y", title="", show=True, save=None,
            logx=False, ax=None, styles=None):
    """Simple line plot in the maths core's house style."""
    plt = _plt()
    fig, ax = (ax.figure, ax) if ax is not None else plt.subplots(figsize=(7, 4.2))
    colors = [ACCENT, "#eb6834", "#3a9e4f", "#8b5cf6", "#d63384", "#0fa3b1"]
    for i, ys in enumerate(ys_list):
        kw = dict(color=colors[i % len(colors)], linewidth=2)
        if styles and i < len(styles):
            kw.update(styles[i])
        ax.plot(xs, ys, label=labels[i] if labels else None, **kw)
    if logx:
        ax.set_xscale("log")
    if labels and len(ys_list) > 1:
        ax.legend(frameon=False, fontsize=9, labelcolor=INK_2)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    _style(ax)
    return _finish(fig, ax, title, None, show, save)


def lam(expr, *syms):
    return sp.lambdify(syms, expr, "numpy")

###############################################################################
# control
###############################################################################
# Control systems: transfer functions, time response and specifications, steady-state error,
# Routh–Hurwitz (special cases, K range), root locus, Bode/Nyquist/polar with margins,
# Mason's gain formula, PID and lead/lag design, state space (e^{At}, controllability,
# observability, pole placement, observers, Lyapunov) and describing functions.

def _control_sv(x):
    """Anything → SymPy expression in lovebomb's s."""
    e = value(x) if not isinstance(x, sp.Basic) else x
    return e.xreplace({q: s for q in e.free_symbols if q.name == "s"})


def _tv(e):
    return e.xreplace({q: t for q in e.free_symbols if q.name == "t"})


def _poly(e):
    return sp.Poly(sp.expand(e), s)


def _poles(d):
    """Roots of a real polynomial in s as [(root, multiplicity)] in the current mpmath precision.

    Real roots are exactly real, complex ones are given once (Im > 0), and roots that agree to about
    1e-6 are merged into one repeated root, as rounded coefficients split them.
    """
    import mpmath as mp
    found = []
    for q, m in d.sqf_list()[1]:
        k = 0
        while q.eval(0) == 0:                      # a pole at the origin is exactly 0
            q, k = sp.quo(q, sp.Poly(s, s)), k + 1
        found += [(mp.mpf(0), m)] * k
        if q.degree() < 1:
            continue
        cs = [mp.mpf(c.p) / c.q for c in q.monic().all_coeffs()]
        n = len(cs) - 1
        size = mp.root(abs(cs[-1]), n)             # solve with roots of size ~1 whatever the time scale
        zs = mp.polyroots([c / size ** i for i, c in enumerate(cs)], maxsteps=500, extraprec=200)
        zs = sorted(zs, key=lambda z: abs(mp.im(z)))
        real = q.count_roots()
        found += [(mp.re(z) * size, m) for z in zs[:real]]
        for z in zs[real:]:
            if mp.im(z) > 0:
                re_ = mp.re(z) if abs(mp.re(z)) > mp.mpf(10) ** -25 * abs(z) else mp.mpf(0)
                found.append((mp.mpc(re_, mp.im(z)) * size, m))
    merged = []
    for z, m in found:
        if mp.im(z) and abs(mp.im(z)) < 1e-6 * abs(z):
            z, m = mp.re(z), 2 * m
        for i, (z2, m2) in enumerate(merged):
            if abs(z - z2) < 1e-6 * max(abs(z), abs(z2)):
                merged[i] = ((z * m + z2 * m2) / (m + m2), m + m2)
                break
        else:
            merged.append((z, m))
    return merged


def _numeric_ilaplace(n, d):
    """Inverse Laplace of n(s)/d(s) by partial fractions at numeric poles, to 8 digits, in real form."""
    import mpmath as mp

    def rational(c):                               # floats by their shortest decimal; π, √2 to 40 digits
        return c if c.is_Rational else sp.nsimplify(c, rational=True) if c.is_Float else sp.Rational(str(c.evalf(40)))
    n, d = (sp.Poly([rational(c) for c in _poly(e).all_coeffs()], s) for e in (n, d))
    n = n.rem(d)                                   # a polynomial part is only impulses at t = 0
    with mp.workdps(50):
        half = _poles(d)
        poles = half + [(mp.conj(z), m) for z, m in half if mp.im(z)]
        gap = min((abs(z - z2) / max(abs(z), abs(z2)) for i, (z, _) in enumerate(poles)
                   for z2, _ in poles[:i]), default=1)
        # terms from close poles nearly cancel, so they need more digits
        dig = 8 if gap > 0.01 else min(17, 8 + int(mp.ceil(-mp.log10(gap))))
        num = [mp.mpf(c.p) / c.q for c in (c / d.LC() for c in n.all_coeffs())]

        def fl_(v):
            return sp.Float(mp.nstr(v, dig + 3), dig)
        out = 0
        for z, m in half:
            g, cs = [], num                        # Taylor series of (s − z)^m n/d about s = z
            for _ in range(m):
                rem = [mp.mpc(0)]
                for c in cs:
                    rem.append(rem[-1] * z + c)
                g.append(rem[-1])
                cs = rem[1:-1]
            for z2, m2 in poles:
                for _ in range(m2 if z2 != z else 0):
                    for k in range(m):
                        g[k] = (g[k] - (g[k - 1] if k else 0)) / (z - z2)
            for k, c in enumerate(g):
                r = m - 1 - k
                c = c / mp.factorial(r)
                env = t ** r * sp.exp(fl_(mp.re(z)) * t) if mp.re(z) else t ** r
                if not mp.im(z):
                    out += fl_(mp.re(c)) * env if c else 0
                    continue
                w = fl_(mp.im(z)) * t
                tiny = mp.mpf(10) ** -25 * abs(c)
                cosine, sine = (fl_(2 * v) if abs(v) > tiny else 0 for v in (mp.re(c), mp.im(c)))
                out += env * (cosine * sp.cos(w) - sine * sp.sin(w))
    return sp.sympify(out)


def ilaplace(F):
    """Inverse Laplace: exact through the maths core when the denominator splits into ≤ quadratic factors,
    otherwise a numeric partial-fraction expansion (real form)."""
    F = sp.cancel(_control_sv(F))
    if F == 0:
        return sp.Integer(0)
    if F.free_symbols - {s} or not F.is_rational_function(s):
        return _tv(sf.transforms.inverse_laplace(F))
    n, d = sp.fraction(F)
    if all(sp.degree(f, s) <= 2 for f, _ in sp.factor_list(d)[1]):
        return _tv(sf.transforms.inverse_laplace(F))
    return _numeric_ilaplace(n, d)


class TF:
    """A transfer function G(s).

    >>> G = TF("10/(s(s+2)(s+5))")
    >>> G.poles, G.zeros, G.type
    >>> G.feedback().step()            # closed-loop unit-step response
    >>> G.routh(), G.bode(), G.margins(), G.root_locus()
    """

    def __init__(self, G, den=None):
        if den is not None:
            num = G
            G = _from_coeffs(num) / _from_coeffs(den)
        self.expr = sp.cancel(_control_sv(G)) if not _control_sv(G).has(sp.exp) else _control_sv(G)

    # ----------------------------------------------------------------- structure
    @property
    def num(self):
        return sp.fraction(sp.together(self.expr))[0]

    @property
    def den(self):
        return sp.fraction(sp.together(self.expr))[1]

    @property
    def params(self):
        return sorted(self.expr.free_symbols - {s}, key=lambda q: q.name)

    def _roots(self, poly):
        if poly.free_symbols - {s}:
            return sp.roots(sp.Poly(poly, s))
        P = _poly(poly)
        if P.degree() <= 0:
            return {}
        rs = sp.roots(P)
        if sum(rs.values()) == P.degree() and all(len(str(r)) < 40 for r in rs):
            return rs
        return {sp.Float(sp.re(r), 6) + sp.I * sp.Float(sp.im(r), 6): 1 for r in P.nroots()}

    @property
    def poles(self):
        return _expand_roots(self._roots(self.den))

    @property
    def zeros(self):
        return _expand_roots(self._roots(self.num))

    @property
    def gain(self):
        return sp.simplify(_poly(self.num).LC() / _poly(self.den).LC())

    @property
    def order(self):
        return sp.degree(self.den, s)

    @property
    def type(self):
        """System type: number of open-loop poles at the origin."""
        d = _poly(self.den)
        k = 0
        while d.eval(0) == 0:
            d = sp.Poly(sp.quo(d.as_expr(), s), s)
            k += 1
        return k

    @property
    def dc_gain(self):
        return sp.limit(self.expr, s, 0)

    @property
    def stable(self):
        return all(complex(sp.N(p)).real < 0 for p in self.poles)

    def characteristic(self):
        """1 + G(s) = 0 numerator: the closed-loop characteristic polynomial (unity feedback)."""
        return sp.expand(self.num + self.den)

    def __call__(self, x):
        return sp.simplify(self.expr.subs(s, value(x) if isinstance(x, str) else x))

    def subs(self, *a, **kw):
        if kw:
            a = ({next(q for q in self.expr.free_symbols if q.name == k): v for k, v in kw.items()},)
        return TF(self.expr.subs(*a))

    def __repr__(self):
        return f"G(s) = {sp.sstr(sp.factor(self.expr)).replace('**', '^')}"

    def _repr_latex_(self):
        return f"$G(s) = {sp.latex(sp.factor(self.expr))}$"

    # ----------------------------------------------------------------- algebra
    def __mul__(self, other):
        return TF(self.expr * _tfexpr(other))

    __rmul__ = __mul__

    def __add__(self, other):
        return TF(self.expr + _tfexpr(other))

    __radd__ = __add__

    def __truediv__(self, other):
        return TF(self.expr / _tfexpr(other))

    def __neg__(self):
        return TF(-self.expr)

    def feedback(self, H=1, sign=-1):
        """Closed loop G/(1 ∓ GH) (negative feedback by default)."""
        Hx = _tfexpr(H)
        return TF(sp.cancel(self.expr / (1 - sign * self.expr * Hx)))

    # ----------------------------------------------------------------- time response
    def response(self, u="1", *, laplace_input=False):
        """y(t) for input u(t) (string in t), zero initial conditions."""
        U = _control_sv(u) if laplace_input else _control_bind_s(sf.transforms.laplace(_tv(value(u)))) if value(u) != 0 else 0
        return ilaplace(self.expr * U)

    def step(self):
        return self.response("1")

    def impulse(self):
        return ilaplace(self.expr)

    def ramp(self):
        return self.response("t")

    def plot_step(self, t_end=None, show=True, save=None, title=None, ax=None):
        y = self.step()
        T = t_end or _settle_guess(self)
        xs = np.linspace(0, float(T), 600)
        f = sp.lambdify(t, y, "numpy")
        with np.errstate(all="ignore"):
            ys = np.broadcast_to(np.real(f(xs)), xs.shape)
        return plot_xy(xs, [ys], xlabel="t (s)", ylabel="y(t)", title=title or f"Step response of {self}",
                       show=show, save=save, ax=ax)

    def specs(self, tol=0.02):
        """Step-response specifications. Exact formulas for a standard 2nd-order system,
        numeric values from the actual response otherwise."""
        out = Result()
        d = _poly(self.den)
        if d.degree() == 2 and _poly(self.num).degree() == 0 and not self.params:
            a2, a1, a0 = d.all_coeffs()
            wn = sp.sqrt(a0 / a2)
            z = sp.simplify(a1 / a2 / (2 * wn))
            out.update(omega_n=sp.simplify(wn), zeta=z,
                       damping="underdamped" if z < 1 else "critically damped" if z == 1 else "overdamped")
            if z < 1:
                wd = wn * sp.sqrt(1 - z ** 2)
                th = sp.acos(z)
                out.update(omega_d=sp.simplify(wd), t_r=fl((sp.pi - th) / wd), t_p=fl(sp.pi / wd),
                           Mp_percent=fl(100 * sp.exp(-z * sp.pi / sp.sqrt(1 - z ** 2))),
                           t_s_2pct=fl(4 / (z * wn)), t_s_5pct=fl(3 / (z * wn)))
        y = self.step()
        yinf = sp.limit(self.expr, s, 0)
        try:
            yinf_f = float(yinf)
        except TypeError:
            return out
        T = _settle_guess(self) * 2
        xs = np.linspace(0, T, 20001)
        f = sp.lambdify(t, y, "numpy")
        ys = np.real(np.broadcast_to(f(xs), xs.shape)).astype(float)
        if yinf_f != 0:
            i10 = np.argmax(ys >= 0.1 * yinf_f)
            i90 = np.argmax(ys >= 0.9 * yinf_f)
            ip = int(np.argmax(ys))
            outside = np.where(np.abs(ys - yinf_f) > tol * abs(yinf_f))[0]
            ts = xs[outside[-1] + 1] if len(outside) and outside[-1] + 1 < len(xs) else 0.0
            out.update(final_value=fl(yinf), rise_time_10_90=fl(xs[i90] - xs[i10]),
                       peak_time=fl(xs[ip]) if ys[ip] > yinf_f * 1.0001 else None,
                       overshoot_percent=fl(max(0.0, (ys[ip] - yinf_f) / yinf_f * 100)),
                       settling_time=fl(ts))
        return out

    def steady_state_errors(self):
        """Static error constants and e_ss for unit step/ramp/parabola (unity feedback, G open loop)."""
        G = self.expr
        Kp = sp.limit(G, s, 0)
        Kv = sp.limit(s * G, s, 0)
        Ka = sp.limit(s ** 2 * G, s, 0)
        return Result(type=self.type, Kp=Kp, Kv=Kv, Ka=Ka,
                      e_step=sp.simplify(1 / (1 + Kp)), e_ramp=sp.simplify(1 / Kv) if Kv != 0 else sp.oo,
                      e_parabola=sp.simplify(1 / Ka) if Ka != 0 else sp.oo)

    # ----------------------------------------------------------------- Routh
    def routh(self, closed_loop=True):
        """Routh array of the closed-loop characteristic equation 1 + G = 0
        (or of the denominator itself with closed_loop=False)."""
        q = self.characteristic() if closed_loop else self.den
        return routh(q)

    # ----------------------------------------------------------------- root locus
    def root_locus(self, plot=True, k_max=None, show=True, save=None):
        """Root-locus construction rules for 1 + K G(s) = 0, with a numeric plot."""
        N, D = _poly(self.num), _poly(self.den)
        n, m = D.degree(), N.degree()
        ps, zs = self.poles, self.zeros
        cen = sp.nsimplify(sp.simplify((sum(ps) - sum(zs)) / (n - m))) if n > m else None
        angles = [sp.Rational(180 * (2 * q + 1), n - m) for q in range(n - m)] if n > m else []
        K = sp.Symbol("K", positive=True)
        dK = sp.numer(sp.together(sp.diff(-D.as_expr() / N.as_expr(), s)))
        brk = []
        for r in sp.Poly(dK, s).nroots() if sp.degree(dK, s) > 0 else []:
            if abs(sp.im(r)) < 1e-9:
                kval = -D.as_expr().subs(s, sp.re(r)) / N.as_expr().subs(s, sp.re(r))
                if kval > 0:
                    brk.append((fl(sp.re(r), 5), fl(kval, 5)))
        ra = routh(sp.expand(D.as_expr() + K * N.as_expr()))
        out = Result(poles=ps, zeros=zs, branches=n, centroid=cen, asymptote_angles_deg=angles,
                     breakaway=brk or None, jw_crossing=ra.get("marginal"))
        dep = []
        for p in ps:
            if abs(complex(sp.N(p)).imag) > 1e-9:
                pc = complex(sp.N(p))
                ang = sum(math.degrees(np.angle(pc - complex(sp.N(z)))) for z in zs) \
                    - sum(math.degrees(np.angle(pc - complex(sp.N(q)))) for q in ps if q != p)
                dep.append((p, fl((180 + ang + 180) % 360 - 180, 5)))
        if dep:
            out["departure_angles_deg"] = dep
        if plot:
            self._plot_locus(k_max, show, save)
        return out

    def _plot_locus(self, k_max, show, save):
        plt = _plt()
        N = np.array([float(c) for c in _poly(self.num).all_coeffs()])
        D = np.array([float(c) for c in _poly(self.den).all_coeffs()])
        k_max = k_max or 10 ** 3 * max(1.0, abs(float(D[-1])) + 1)
        ks = np.concatenate([[0], np.logspace(-4, np.log10(k_max), 2500)])
        prev = None
        traces = []
        for k in ks:
            poly = np.polyadd(D, k * N)
            r = np.roots(poly)
            if prev is not None:   # keep branches continuous
                order = []
                rem = list(r)
                for p in prev:
                    i = int(np.argmin([abs(p - q) for q in rem]))
                    order.append(rem.pop(i))
                r = np.array(order)
            traces.append(r)
            prev = r
        tr = np.array(traces)
        fig, ax = plt.subplots(figsize=(6.4, 5))
        for b in range(tr.shape[1]):
            ax.plot(tr[:, b].real, tr[:, b].imag, color=ACCENT, linewidth=2)
        pc = np.roots(D)
        zc = np.roots(N) if len(N) > 1 else []
        ax.plot(pc.real, pc.imag, "x", color=INK, markersize=9, mew=2, label="poles")
        if len(zc):
            ax.plot(np.real(zc), np.imag(zc), "o", mfc="white", mec=INK, markersize=8, mew=1.6, label="zeros")
        ax.axhline(0, color=INK_2, lw=0.8)
        ax.axvline(0, color=INK_2, lw=0.8)
        pts = np.concatenate([pc, np.asarray(zc, dtype=complex)])
        cx = float(np.mean(pc.real))
        R = max(2.0, 2.2 * float(np.max(np.abs(pts - cx))))
        ax.set_xlim(cx - R, max(cx + R, R * 0.4))
        ax.set_ylim(-R, R)
        ax.set_xlabel("Re s")
        ax.set_ylabel("Im s")
        ax.legend(frameon=False, fontsize=9, labelcolor=INK_2)
        _style(ax)
        return _finish(fig, ax, f"Root locus of {self}", None, show, save)

    # ----------------------------------------------------------------- frequency response
    def freq(self, omega):
        """G(jω): magnitude, dB and phase (degrees) at a frequency."""
        z = complex(sp.N(self.expr.subs(s, sp.I * value(omega))))
        return Result(G=fl(z), magnitude=fl(abs(z)), dB=fl(20 * math.log10(abs(z))), phase_deg=fl(math.degrees(np.angle(z))))

    def _num_fn(self):
        return sp.lambdify(s, self.expr, "numpy")

    def _w_range(self):
        cs = [abs(complex(sp.N(p))) for p in self.poles + self.zeros if abs(complex(sp.N(p))) > 1e-9]
        lo = min(cs) / 100 if cs else 0.01
        hi = max(cs) * 100 if cs else 100
        return lo, hi

    def _phase(self, ws):
        f = self._num_fn()
        G = f(1j * ws)
        ph = np.degrees(np.unwrap(np.angle(G)))
        # anchor the unwrapped phase with the low-frequency asymptote −90°·type
        target = -90 * self.type + (180 if float(sp.N(sp.limit(self.expr * s ** self.type, s, 0))) < 0 else 0)
        ph += 360 * round((target - ph[0]) / 360)
        return G, ph

    def margins(self):
        """Gain/phase crossover frequencies, gain margin (dB) and phase margin (degrees)."""
        lo, hi = self._w_range()
        ws = np.logspace(np.log10(lo) - 1, np.log10(hi) + 1, 20000)
        G, ph = self._phase(ws)
        mag = np.abs(G)
        out = Result()
        gc = np.where(np.diff(np.sign(mag - 1)) != 0)[0]
        pc = np.where(np.diff(np.sign(ph + 180)) != 0)[0]
        if len(gc):
            wgc = _interp_log(ws, mag - 1, gc[0])
            phg = float(np.interp(math.log(wgc), np.log(ws), ph))
            out.update(omega_gc=fl(wgc, 5), PM_deg=fl(180 + phg, 5))
        else:
            out.update(omega_gc=None, PM_deg=math.inf)
        if len(pc):
            wpc = _interp_log(ws, ph + 180, pc[0])
            mg = abs(self._num_fn()(1j * wpc))
            out.update(omega_pc=fl(wpc, 5), GM_dB=fl(-20 * math.log10(mg), 5), GM=fl(1 / mg, 5))
        else:
            out.update(omega_pc=None, GM_dB=math.inf)
        pm, gm = out.PM_deg, out.GM_dB
        out["closed_loop"] = "stable" if (pm > 0 and gm > 0) else "unstable" if (pm < 0 or gm < 0) else "marginal"
        return out

    def bode(self, w=None, show=True, save=None, title=None):
        """Bode magnitude (dB) and phase (degrees) plots."""
        plt = _plt()
        lo, hi = (float(value(w[0])), float(value(w[1]))) if w else self._w_range()
        ws = np.logspace(np.log10(lo), np.log10(hi), 1200)
        G, ph = self._phase(ws)
        fig, (a1, a2) = plt.subplots(2, 1, figsize=(7, 5.6), sharex=True)
        a1.semilogx(ws, 20 * np.log10(np.abs(G)), color=ACCENT, lw=2)
        a2.semilogx(ws, ph, color=ACCENT, lw=2)
        a1.axhline(0, color=INK_2, lw=0.8, ls="--")
        a2.axhline(-180, color=INK_2, lw=0.8, ls="--")
        a1.set_ylabel("|G| (dB)")
        a2.set_ylabel("phase (°)")
        a2.set_xlabel("ω (rad/s)")
        _style(a1)
        _style(a2)
        a1.set_title(title or f"Bode plot of {self}", color=INK, fontsize=11, pad=12)
        fig.tight_layout()
        if save:
            fig.savefig(save, dpi=150, bbox_inches="tight")
        if show:
            plt.show()
        return fig, (a1, a2)

    def corner_frequencies(self):
        """Corner (break) frequencies from the real/complex poles and zeros."""
        rows = []
        for kind, rs in (("pole", self.poles), ("zero", self.zeros)):
            for r in rs:
                c = complex(sp.N(r))
                if abs(c) > 1e-12 and c.imag >= -1e-12:
                    rows.append([kind, r, fl(abs(c)), "−20 dB/dec" if kind == "pole" else "+20 dB/dec"])
        return Table(["type", "at", "ω_c", "slope change"], sorted(rows, key=lambda r: r[2]))

    def nyquist(self, show=True, save=None, plot=True):
        """Nyquist plot and the criterion Z = N + P (N = clockwise encirclements of −1)."""
        f = self._num_fn()
        eps = 1e-6
        lo, hi = self._w_range()
        wpos = np.logspace(np.log10(lo) - 3, np.log10(hi) + 3, 40000)
        ws = np.concatenate([-wpos[::-1], wpos])
        G = f(eps + 1j * ws)
        ang = np.unwrap(np.angle(G + 1))
        # close the contour through the large semicircle (G → const there for proper G)
        Nccw = (ang[-1] - ang[0]) / (2 * math.pi)
        poles_on_axis = [p for p in self.poles if abs(complex(sp.N(p)).real) < 1e-12]
        for p in poles_on_axis:   # the small right-hand indentation adds a −π·(multiplicity) swing
            pass
        P = sum(1 for p in self.poles if complex(sp.N(p)).real > 1e-12)
        N_cw = -round(Nccw)
        Z = N_cw + P
        out = Result(P_open_loop_RHP=P, N_clockwise=N_cw, Z_closed_loop_RHP=Z,
                     closed_loop="stable" if Z == 0 else f"unstable ({Z} RHP poles)")
        if plot:
            plt = _plt()
            fig, ax = plt.subplots(figsize=(6, 5))
            Gp = f(1j * wpos)
            lim = 10 * max(1, abs(f(1j * hi)), *(abs(complex(sp.N(self.expr.subs(s, 0)))) for _ in [0] if self.type == 0))
            Gc = np.where(np.abs(Gp) > lim, np.nan, Gp)
            ax.plot(Gc.real, Gc.imag, color=ACCENT, lw=2, label="ω > 0")
            ax.plot(Gc.real, -Gc.imag, color=ACCENT, lw=1.4, ls="--", label="ω < 0")
            ax.plot([-1], [0], "+", color=INK, markersize=12, mew=2)
            ax.set_xlabel("Re G(jω)")
            ax.set_ylabel("Im G(jω)")
            ax.legend(frameon=False, fontsize=9, labelcolor=INK_2)
            _style(ax)
            _finish(fig, ax, f"Nyquist plot of {self}", None, show, save)
        return out

    def polar_plot(self, show=True, save=None):
        """Polar plot (ω from 0 to ∞)."""
        f = self._num_fn()
        lo, hi = self._w_range()
        ws = np.logspace(np.log10(lo), np.log10(hi) + 2, 4000)
        G = f(1j * ws)
        lim = 20 * max(1.0, float(np.nanmedian(np.abs(G))))
        G = np.where(np.abs(G) > lim, np.nan, G)
        return plot_xy(G.real, [G.imag], xlabel="Re", ylabel="Im", title=f"Polar plot of {self}", show=show, save=save)

    def pzmap(self, show=True, save=None):
        plt = _plt()
        fig, ax = plt.subplots(figsize=(5.5, 4.5))
        pc = [complex(sp.N(p)) for p in self.poles]
        zc = [complex(sp.N(z)) for z in self.zeros]
        ax.plot([p.real for p in pc], [p.imag for p in pc], "x", color=ACCENT, markersize=10, mew=2, label="poles")
        if zc:
            ax.plot([z.real for z in zc], [z.imag for z in zc], "o", mfc="white", mec=ACCENT, markersize=9, mew=1.8, label="zeros")
        ax.axhline(0, color=INK_2, lw=0.8)
        ax.axvline(0, color=INK_2, lw=0.8)
        ax.set_xlabel("σ")
        ax.set_ylabel("jω")
        ax.legend(frameon=False, fontsize=9, labelcolor=INK_2)
        _style(ax)
        return _finish(fig, ax, f"Pole–zero map of {self}", None, show, save)

    # ----------------------------------------------------------------- state space
    def ss(self, form="controllable"):
        """State-space realisation (controllable or observable canonical form)."""
        n_, d_ = _poly(self.num), _poly(self.den)
        a = [c / d_.LC() for c in d_.all_coeffs()]
        b = [c / d_.LC() for c in n_.all_coeffs()]
        n = len(a) - 1
        b = [0] * (n + 1 - len(b)) + b
        D = b[0]
        bb = [b[i] - D * a[i] for i in range(n + 1)]    # strictly proper part
        A = sp.zeros(n, n)
        for i in range(n - 1):
            A[i, i + 1] = 1
        for k in range(n):
            A[n - 1, k] = -a[n - k]
        B = sp.zeros(n, 1)
        B[n - 1] = 1
        C = sp.Matrix([[bb[n - k] for k in range(n)]])
        ss_ = StateSpace(A, B, C, sp.Matrix([[D]]))
        return ss_ if form == "controllable" else StateSpace(A.T, C.T, B.T, sp.Matrix([[D]]))


def _interp_log(ws, y, i):
    x0, x1 = math.log(ws[i]), math.log(ws[i + 1])
    y0, y1 = y[i], y[i + 1]
    return math.exp(x0 - y0 * (x1 - x0) / (y1 - y0))


def _expand_roots(rs):
    out = []
    for r, m in rs.items():
        out += [sp.nsimplify(r) if not isinstance(r, sp.Float) and r.is_number and len(str(sp.nsimplify(r))) < len(str(r)) else r] * m
    return sorted(out, key=lambda z: (float(sp.re(sp.N(z))), float(sp.im(sp.N(z)))))


def _from_coeffs(c):
    if isinstance(c, (list, tuple)):
        return sum(value(x) * s ** (len(c) - 1 - i) for i, x in enumerate(c))
    return _control_sv(c)


def _tfexpr(o):
    return o.expr if isinstance(o, TF) else _control_sv(o)


def _control_bind_s(e):
    return e.xreplace({q: s for q in e.free_symbols if q.name == "s"})


def _settle_guess(G):
    try:
        ps = [complex(sp.N(p)) for p in G.poles]
    except TypeError:
        return 10.0
    re_ = [abs(p.real) for p in ps if p.real < -1e-9]
    if not re_:
        return 10.0
    return 6 / min(re_)


# --------------------------------------------------------------------------- Routh–Hurwitz

def routh(poly):
    """Routh array with both special cases (zero first element → ε, zero row → auxiliary
    polynomial), sign changes, and for one symbolic gain the stable range / marginal value."""
    P = _control_sv(poly)
    P = sp.Poly(sp.expand(P), s)
    co = P.all_coeffs()
    n = P.degree()
    eps = sp.Symbol("ε", positive=True)
    width = n // 2 + 1
    rows = [co[0::2] + [0] * (width - len(co[0::2])), co[1::2] + [0] * (width - len(co[1::2]))]
    notes, aux = [], None
    for r in range(2, n + 1):
        a, b = rows[r - 2], rows[r - 1]
        if all(sp.simplify(x) == 0 for x in b):
            order = n - (r - 2)
            A = sum(a[i] * s ** (order - 2 * i) for i in range(width) if order - 2 * i >= 0)
            aux = sp.expand(A)
            dA = sp.Poly(sp.diff(aux, s), s).all_coeffs()[::2]
            b = dA + [0] * (width - len(dA))
            rows[r - 1] = b
            notes.append(f"row s^{n - r + 1} was all zeros → replaced by d/ds of A(s) = {sp.sstr(aux).replace('**', '^')}")
        if sp.simplify(b[0]) == 0:
            b = [eps] + b[1:]
            rows[r - 1] = b
            notes.append(f"zero first element in row s^{n - r + 1} → ε")
        new = [sp.simplify((b[0] * a[i + 1] - a[0] * b[i + 1]) / b[0]) for i in range(width - 1)] + [0]
        rows.append(new)
    first = [sp.limit(rw[0], eps, 0, "+") if rw[0].has(eps) else rw[0] for rw in rows[:n + 1]]
    table = Table(["power"] + [f"c{i + 1}" for i in range(width)],
                  [[f"s^{n - i}"] + [sp.simplify(x) for x in rw] for i, rw in enumerate(rows[:n + 1])],
                  title="Routh array")
    out = Result(array=table, first_column=first)
    if notes:
        out["notes"] = notes
    params = sorted(P.free_symbols - {s} if hasattr(P, "free_symbols") else set(), key=lambda q: q.name)
    params = [q for q in sp.Poly(P.as_expr(), s).free_symbols if q != s]
    if not params:
        signs = [sp.sign(sp.N(x)) for x in first if sp.N(x) != 0]
        changes = sum(1 for x, y in zip(signs, signs[1:]) if x != y)
        out["sign_changes"] = changes
        out["rhp_roots"] = changes
        if aux is not None:
            jw = [r for r in sp.roots(sp.Poly(aux, s)) if sp.re(r) == 0]
            out["jw_axis_roots"] = jw
            out["verdict"] = "marginally stable" if changes == 0 and jw else "unstable"
        else:
            out["verdict"] = "stable" if changes == 0 else "unstable"
        return out
    if len(params) == 1:
        K = params[0]
        Kr = sp.Symbol(K.name, real=True)
        conds = [sp.simplify(x.subs(K, Kr)) for x in first]
        conds = [c > 0 for c in conds if c.has(Kr)] + [sp.Gt(c, 0) for c in conds if not c.has(Kr)]
        try:
            rng = sp.reduce_inequalities([c for c in conds if c is not sp.true], Kr)
        except (NotImplementedError, TypeError):
            rng = conds
        out["stable_for"] = rng
        mk = []
        for x in first:
            if x.has(K):
                for k0 in sp.solve(sp.numer(sp.together(x)), K):
                    if k0.is_real and k0 > 0:
                        mk.append(k0)
        if mk:
            kmar = min(mk)
            out["K_marginal"] = kmar
            Psub = sp.Poly(P.as_expr().subs(K, kmar), s)
            rs = [r for r in sp.roots(Psub) if sp.re(r) == 0 and sp.im(r) > 0]
            if rs:
                out["omega_oscillation"] = sp.im(rs[0])
                out["marginal"] = Result(K=kmar, omega=sp.im(rs[0]))
    return out


# --------------------------------------------------------------------------- Mason

def mason(edges, source, sink):
    """Mason's gain formula on a signal-flow graph.

    ``edges``: list of (from, to, gain) — gains may be strings ('G1', '-H2', '1/s').
    """
    import networkx as nx
    Gx = nx.MultiDiGraph()
    gains = {}
    for k, (a, b, g) in enumerate(edges):
        Gx.add_edge(str(a), str(b), key=k)
        gains[k] = _gainval(g)

    def path_gain(nodes):
        tot = 1
        for a, b in zip(nodes, nodes[1:]):
            tot *= sum(gains[k] for k in Gx[a][b])
        return tot

    order = {}
    for a, b, _ in edges:
        order.setdefault(str(a), len(order))
        order.setdefault(str(b), len(order))
    paths = sorted(nx.all_simple_paths(nx.DiGraph(Gx), str(source), str(sink)), key=lambda p: [order[v] for v in p])

    def canon(c):                      # start each loop at its earliest node, for a stable order
        k = min(range(len(c)), key=lambda i: order[c[i]])
        return c[k:] + c[:k]
    loops = sorted((canon(c) for c in nx.simple_cycles(nx.DiGraph(Gx))), key=lambda c: (len(c), [order[v] for v in c]))
    lg = [sp.simplify(path_gain(c + [c[0]])) for c in loops]
    ln = [set(c) for c in loops]

    def delta(exclude=frozenset()):
        idx = [i for i in range(len(loops)) if not (ln[i] & exclude)]
        D = 1
        for r in range(1, len(idx) + 1):
            tot = 0
            for combo in itertools.combinations(idx, r):
                if all(not (ln[a] & ln[b]) for a, b in itertools.combinations(combo, 2)):
                    tot += sp.prod([lg[i] for i in combo])
            if tot == 0 and r > 1:
                break
            D += (-1) ** r * tot
        return sp.simplify(D)

    D = delta()
    rows, T = [], 0
    for p in paths:
        Pk = sp.simplify(path_gain(p))
        Dk = delta(frozenset(p))
        T += Pk * Dk
        rows.append(["→".join(p), Pk, Dk])
    nt = []
    for a, b in itertools.combinations(range(len(loops)), 2):
        if not (ln[a] & ln[b]):
            nt.append(("→".join(loops[a]), "→".join(loops[b])))
    return Result(forward_paths=Table(["path", "P_k", "Δ_k"], rows),
                  loops=Table(["loop", "gain"], [["→".join(c + [c[0]]), g] for c, g in zip(loops, lg)]),
                  non_touching_pairs=nt or None, Delta=D, transfer=sp.factor(sp.simplify(T / D)))


def _gainval(g):
    return _control_sv(g) if isinstance(g, str) else sp.sympify(g)


def block_reduce(forward, feedback=1, sign=-1):
    """Single loop: C/R = G/(1 ∓ GH)."""
    G, H = _tfexpr(forward if not isinstance(forward, str) else TF(forward)), _tfexpr(feedback)
    return TF(sp.cancel(G / (1 - sign * G * H)))


# --------------------------------------------------------------------------- controllers

def pid(Kp=0, Ki=0, Kd=0):
    """PID controller K_p + K_i/s + K_d s."""
    return TF(value(Kp) + value(Ki) / s + value(Kd) * s)


def ziegler_nichols(Ku=None, Pu=None, L=None, T=None, K=1):
    """Ziegler–Nichols tuning from the ultimate gain/period (closed-loop method) or from the
    process reaction curve (K, dead time L, time constant T)."""
    rows = []
    if Ku is not None:
        Ku_, Pu_ = value(Ku), value(Pu)
        rows = [["P", fl(Ku_ / 2), None, None],
                ["PI", fl(0.45 * Ku_), fl(Pu_ / 1.2), None],
                ["PID", fl(0.6 * Ku_), fl(Pu_ / 2), fl(Pu_ / 8)]]
    else:
        L_, T_, K_ = value(L), value(T), value(K)
        rows = [["P", fl(T_ / (K_ * L_)), None, None],
                ["PI", fl(0.9 * T_ / (K_ * L_)), fl(L_ / 0.3), None],
                ["PID", fl(1.2 * T_ / (K_ * L_)), fl(2 * L_), fl(0.5 * L_)]]
    return Table(["controller", "K_p", "T_i", "T_d"], rows, title="Ziegler–Nichols settings")


def ultimate_gain(G):
    """K_u and P_u from Routh (marginal stability of 1 + K G = 0) — feed to ziegler_nichols."""
    K = sp.Symbol("K", positive=True)
    G = G if isinstance(G, TF) else TF(G)
    r = routh(sp.expand(G.den + K * G.num))
    if "marginal" not in r:
        return Result(K_u=None, note="no finite ultimate gain")
    Ku, wu = r.marginal.K, r.marginal.omega
    return Result(K_u=Ku, omega_u=wu, P_u=sp.simplify(2 * sp.pi / wu))


def lead_design(G, pm, Kv=None, extra=5):
    """Bode lead-compensator design: gain for K_v, then α and T for the required phase margin."""
    G = G if isinstance(G, TF) else TF(G)
    Kc = 1
    if Kv is not None:
        kv_now = sp.limit(s * G.expr, s, 0)
        Kc = sp.nsimplify(value(Kv) / kv_now)
    GK = G * Kc
    m = GK.margins()
    phi = math.radians(float(value(pm)) - float(m.PM_deg) + extra)
    if phi <= 0:
        return Result(K=Kc, note="phase margin already met", margins=m)
    if phi >= math.radians(75):
        return Result(K=Kc, note="more than ~75° of lead needed — use two stages")
    alpha = (1 - math.sin(phi)) / (1 + math.sin(phi))
    target = -10 * math.log10(1 / alpha)        # |KG| at the new crossover
    f = GK._num_fn()
    lo, hi = GK._w_range()
    ws = np.logspace(np.log10(lo) - 1, np.log10(hi) + 1, 20000)
    mag = 20 * np.log10(np.abs(f(1j * ws)))
    i = int(np.argmax(mag < target))
    wm = ws[i]
    T_ = 1 / (wm * math.sqrt(alpha))
    comp = TF(Kc * (T_ * s + 1) / (alpha * T_ * s + 1))
    new = comp * G
    return Result(K=Kc, phi_m_deg=fl(math.degrees(phi)), alpha=fl(alpha), T=fl(T_), omega_m=fl(wm),
                  compensator=comp, new_margins=new.margins())


# --------------------------------------------------------------------------- state space

class StateSpace:
    """ẋ = A x + B u, y = C x + D u.

    >>> sys = StateSpace("0 1; -2 -3", "0; 1", "1 0")
    >>> sys.tf(), sys.stm(), sys.controllability(), sys.place([-4, -5])
    """

    def __init__(self, A, B, C=None, D=None):
        self.A = _mat(A)
        self.B = _mat(B) if B is not None else sp.zeros(self.A.rows, 1)
        if self.B.rows != self.A.rows:
            self.B = self.B.T
        self.C = _mat(C) if C is not None else sp.eye(self.A.rows)
        self.D = _mat(D) if D is not None else sp.zeros(self.C.rows, self.B.cols)

    @property
    def n(self):
        return self.A.rows

    def __repr__(self):
        return repr(Result(A=self.A, B=self.B, C=self.C, D=self.D))

    def characteristic(self):
        return sp.factor((s * sp.eye(self.n) - self.A).det())

    @property
    def eigenvalues(self):
        return _expand_roots(sp.roots(sp.Poly(self.characteristic(), s)))

    @property
    def stable(self):
        return all(complex(sp.N(e)).real < 0 for e in self.eigenvalues)

    def resolvent(self):
        """(sI − A)⁻¹."""
        return (s * sp.eye(self.n) - self.A).inv().applyfunc(lambda e: sp.factor(sp.cancel(e)))

    def tf(self):
        """G(s) = C (sI − A)⁻¹ B + D (a TF for SISO, a matrix otherwise)."""
        G = (self.C * self.resolvent() * self.B + self.D).applyfunc(lambda e: sp.factor(sp.cancel(e)))
        return TF(G[0, 0]) if G.shape == (1, 1) else G

    def stm(self):
        """State-transition matrix e^{At} = L⁻¹{(sI − A)⁻¹}."""
        return self.resolvent().applyfunc(lambda e: sp.expand(ilaplace(e)))

    def response(self, u="1", x0=None):
        """x(t) and y(t): X(s) = (sI − A)⁻¹ (x₀ + B U(s))."""
        x0 = _mat(x0) if x0 is not None else sp.zeros(self.n, 1)
        if x0.cols != 1:
            x0 = x0.T
        uu = value(u)
        U = _control_bind_s(sf.transforms.laplace(_tv(uu))) if uu != 0 else 0
        X = self.resolvent() * (x0 + self.B * U)
        x = X.applyfunc(lambda e: sp.expand(ilaplace(sp.cancel(e))))
        y = (self.C * x + self.D * _tv(uu)).applyfunc(sp.simplify)
        return Result(x=x, y=y)

    def controllability(self):
        M = sp.Matrix.hstack(*[self.A ** k * self.B for k in range(self.n)])
        r = M.rank()
        return Result(matrix=M, rank=r, controllable=r == self.n)

    def observability(self):
        M = sp.Matrix.vstack(*[self.C * self.A ** k for k in range(self.n)])
        r = M.rank()
        return Result(matrix=M, rank=r, observable=r == self.n)

    def place(self, poles):
        """State feedback u = −K x by Ackermann's formula: K = [0 … 1] M_c⁻¹ φ(A)."""
        ps = [value(p) for p in poles]
        phi = sp.expand(sp.prod([s - p for p in ps]))
        co = sp.Poly(phi, s).all_coeffs()
        phiA = sp.zeros(self.n)
        for i, c in enumerate(co):
            phiA += c * self.A ** (self.n - i)
        Mc = self.controllability().matrix
        e = sp.zeros(1, self.n)
        e[self.n - 1] = 1
        K = (e * Mc.inv() * phiA).applyfunc(sp.simplify)
        return Result(K=K, desired=sp.factor(phi), closed_loop_A=self.A - self.B * K)

    def observer(self, poles):
        """Full-order observer gain L (Ackermann on the dual): eig(A − L C) = poles."""
        dual = StateSpace(self.A.T, self.C.T)
        K = dual.place(poles).K
        L = K.T
        return Result(L=L, observer_A=self.A - L * self.C)

    def canonical(self, form="diagonal"):
        """Diagonal / Jordan form via a modal matrix (lb.linalg / SymPy)."""
        P, J = self.A.jordan_form()
        Pi = P.inv()
        return Result(P=P, J=J, B=Pi * self.B, C=self.C * P)

    def discretize(self, T):
        """Zero-order-hold discretisation: Φ = e^{AT}, Γ = ∫₀ᵀ e^{Aτ} dτ B."""
        Tt = value(T)
        E = self.stm()
        tau = sp.Symbol("tau", positive=True)
        Phi = E.subs(t, Tt).applyfunc(sp.simplify)
        Gam = (E.subs(t, tau).applyfunc(lambda e: sp.integrate(e, (tau, 0, Tt))) * self.B).applyfunc(sp.simplify)
        return Result(Phi=Phi, Gamma=Gam)


def _mat(M):
    if M is None:
        return None
    if isinstance(M, sp.MatrixBase):
        return sp.Matrix(M)
    m = sf.linalg.matrix(M)
    return m.applyfunc(lambda e: e.xreplace({q: s for q in e.free_symbols if q.name == "s"}))


def lyapunov(A, Q=None):
    """Solve AᵀP + PA = −Q; the origin is asymptotically stable iff P is positive definite."""
    A = _mat(A)
    n = A.rows
    Q = _mat(Q) if Q is not None else sp.eye(n)
    ps = sp.symbols(f"p0:{n * n}")
    P = sp.Matrix(n, n, ps)
    P = (P + P.T) / 2
    eqs = list(A.T * P + P * A + Q)
    sol = sp.solve(eqs, ps, dict=True)
    Ps = P.subs(sol[0]).applyfunc(sp.simplify)
    minors = [Ps[:k, :k].det() for k in range(1, n + 1)]
    return Result(P=Ps, leading_minors=minors, positive_definite=all(m > 0 for m in minors),
                  verdict="asymptotically stable" if all(m > 0 for m in minors) else "not asymptotically stable")


def describing_function(kind, M=1, D=None, k=1):
    """Describing function N(X) of common nonlinearities (X = input amplitude).

    kind: 'relay' (±M), 'relay_dead_zone' (±M beyond ±D), 'saturation' (slope k, limit at ±D),
    'dead_zone' (slope k beyond ±D), 'hysteresis' (relay ±M with hysteresis ±D).
    """
    X = sp.Symbol("X", positive=True)
    Mv = value(M)
    if kind == "relay":
        N = 4 * Mv / (sp.pi * X)
    elif kind == "relay_dead_zone":
        Dv = value(D)
        N = 4 * Mv / (sp.pi * X) * sp.sqrt(1 - (Dv / X) ** 2)
    elif kind in ("saturation", "dead_zone"):
        Dv, kv = value(D), value(k)
        a = sp.asin(Dv / X)
        sat = 2 * kv / sp.pi * (a + Dv / X * sp.sqrt(1 - (Dv / X) ** 2))
        N = sat if kind == "saturation" else kv - sat
    elif kind == "hysteresis":
        Dv = value(D)
        N = 4 * Mv / (sp.pi * X) * (sp.sqrt(1 - (Dv / X) ** 2) - sp.I * Dv / X)
    else:
        raise ValueError(kind)
    return Result(N=sp.simplify(N), valid_for=f"X > {D}" if D is not None else "X > 0",
                  minus_one_over_N=sp.simplify(-1 / N))


def limit_cycle(G, kind="relay", **kw):
    """Predict a limit cycle where G(jω) = −1/N(X) (real-valued N)."""
    G = G if isinstance(G, TF) else TF(G)
    N = describing_function(kind, **kw).N
    x = sp.Symbol("omega", positive=True)
    Gj = sp.expand_complex(G.expr.subs(s, sp.I * x))
    wpc = [r for r in sp.solve(sp.im(Gj), x) if r.is_positive]
    if not wpc:
        return Result(limit_cycle=None)
    w0 = wpc[0]
    g0 = sp.simplify(sp.re(Gj).subs(x, w0))
    X = sp.Symbol("X", positive=True)
    sol = [r for r in sp.solve(sp.Eq(g0, -1 / N), X) if r.is_positive]
    return Result(omega=w0, G_at_crossing=g0, amplitude=sol[0] if sol else None)

###############################################################################
# circuits
###############################################################################
# Circuits: SPICE-style netlists solved by modified nodal analysis (DC, AC phasors, Laplace),
# network theorems, graph-theoretic loop analysis, two-ports, Foster/Cauer synthesis,
# bridges, three-phase and power-factor work.
#
# A netlist is one element per line (``*`` / ``#`` start a comment, ground is ``0`` or ``gnd``)::
#
#     R1 1 2 10k          resistor            C1 2 0 1u ic=5      capacitor (+ initial voltage)
#     L1 2 3 10m ic=0.2   inductor (+ initial current a→b)       K1 L1 L2 0.9   coupling
#     V1 1 0 12           voltage source (+ at the first node)    I1 0 2 2m      current 0 → 2 through it
#     E1 a b c d 10       VCVS  V(a,b) = 10 V(c,d)                G1 a b c d gm  VCCS  a → b
#     F1 a b V1 50        CCCS  50·I(V1)                          H1 a b V1 1k   CCVS
#     OA1 p n out         ideal op-amp (V+ = V−, no input current)
#
# Values take engineering suffixes (10k, 4.7u, 1M = mega, 5m = milli), symbols (R, gm) and,
# for sources, expressions in t (``10 e^(-2t)``) or phasors (``230∠-30``).

GROUND = {"0", "gnd", "GND", "ground"}
_TWO_TERMINAL = set("RLCVI")


class _Sv:
    """A source value already in the s-domain (used for unit test sources)."""

    def __init__(self, expr):
        self.expr = sp.sympify(expr)


class Element:
    """One netlist line."""

    def __init__(self, name, kind, nodes, val=None, ctrl=None, ic=None, raw=""):
        self.name, self.kind, self.nodes = name, kind, tuple(nodes)
        self.raw_value = val
        self.ctrl, self.ic, self.raw = ctrl, ic, raw

    @property
    def value(self):
        return value(self.raw_value)

    def __repr__(self):
        return self.raw or f"{self.name} {' '.join(self.nodes)} {self.raw_value}"


def _kind(name):
    u = name.upper()
    if u.startswith("OA") or u[0] == "U":
        return "OA"
    if u[0] not in "RLCVIEGFHK":
        raise InputError(f"unknown element {name!r}: the first letter sets the type — R resistor, L inductor, "
                         f"C capacitor, V/I independent sources, E/G/F/H controlled sources, K coupling, "
                         f"U or OA op-amp")
    return u[0]


_NETLIST_HELP = {"R": "R1 1 2 1k", "L": "L1 1 2 10m", "C": "C1 2 0 1u", "V": "V1 1 0 10", "I": "I1 0 1 2m",
                 "E": "E1 3 0 1 2 10   (out+ out- in+ in- gain)", "G": "G1 3 0 1 2 0.5",
                 "F": "F1 3 0 V1 2   (out+ out- controlling-source gain)", "H": "H1 3 0 V1 100",
                 "K": "K1 L1 L2 0.9", "OA": "U1 in+ in- out"}


_SPICE_NUM = r"^([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)"


def _spice_value(v):
    """Netlist values follow SPICE habits: '4.7K' is kilo and '10m' is milli (no kelvins or metres in a
    netlist). 'M' is refused: SPICE reads it as milli, most people mean mega."""
    v = v.strip()
    m = re.match(_SPICE_NUM + r"M$", v)
    if m:
        raise UnitError(f"'{v}': in SPICE 'M' means milli, but most people mean mega. Write "
                        f"'{m.group(1)}meg' for mega or '{m.group(1)}m' for milli.")
    v = re.sub(_SPICE_NUM + r"K$", r"\1k", v)
    return re.sub(_SPICE_NUM + r"m$", r"\1e-3", v)


def _parse_line(line):
    raw = line.strip()
    toks = raw.split()
    opts = {}
    while toks and "=" in toks[-1]:
        k, v = toks.pop().split("=", 1)
        opts[k.lower()] = v
    name = toks[0]
    kind = _kind(name)
    need = {"OA": 4, "E": 6, "G": 6, "F": 5, "H": 5, "K": 4}.get(kind, 4)
    if len(toks) < need:
        what = "a value" if kind in "RLC" and len(toks) == 3 else "more fields"
        raise InputError(f"{raw!r}: {name} needs {what}. Write it like: {_NETLIST_HELP[kind]}")
    if kind in _TWO_TERMINAL:
        nodes, rest = toks[1:3], toks[3:]
        if nodes[0] == nodes[1]:
            raise InputError(f"{raw!r}: both ends of {name} are on node {nodes[0]}, so it does nothing")
        try:
            val = _spice_value(" ".join(rest))
            x = value(val)
        except InputError as err:
            raise type(err)(f"{raw!r}: {err}") from None
        if kind in "RLC" and x.is_number and x == 0:
            raise InputError(f"{raw!r}: {name} = 0. Use a wire (join the nodes) instead of a zero "
                             + {"R": "resistor", "L": "inductor", "C": "capacitor"}[kind])
        return Element(name, kind, nodes, val, ic=opts.get("ic"), raw=raw)
    if kind in "EG":
        return Element(name, kind, toks[1:5], " ".join(toks[5:]), raw=raw)
    if kind in "FH":
        return Element(name, kind, toks[1:3], " ".join(toks[4:]), ctrl=toks[3], raw=raw)
    if kind == "K":
        return Element(name, kind, (), " ".join(toks[3:]), ctrl=(toks[1], toks[2]), raw=raw)
    return Element(name, kind, toks[1:4], None, raw=raw)


class CircuitSolution(Result):
    """Node voltages and branch quantities. ``r.v("2")``, ``r.i("R1")``, ``r.p("V1")``."""

    def _nodeval(self, n):
        n = str(n)
        if n in GROUND:
            return 0
        V = self["_node"]
        if n not in V:
            raise KeyError(f"no node {n!r}; the nodes are {', '.join(map(str, V))} (and 0 = ground)")
        return V[n]

    def _elem(self, name, k):
        B = self["_branch"]
        if name not in B:
            raise KeyError(f"no element {name!r}; the elements are {', '.join(B)}")
        return B[name][k]

    def v(self, a, b=None):
        """Voltage of node a (from ground), or between nodes a and b: r.v("2"), r.v("2", "3")."""
        return sp.simplify(self._nodeval(a) - (0 if b is None else self._nodeval(b)))

    V = v

    def i(self, name):
        """Current through an element (into its first node): r.i("R1")."""
        return self._elem(name, 1)

    I = i

    def __getitem__(self, key):
        """Also reads like the printout: r["V(2)"], r["V(2,3)"], r["I(R1)"], r["P(V1)"]."""
        if isinstance(key, str):
            m = re.fullmatch(r"\s*([VIP])\s*\(\s*([^,()]+?)\s*(?:,\s*([^()]+?)\s*)?\)\s*", key, re.I)
            if m:
                kind, a, b = m.group(1).upper(), m.group(2), m.group(3)
                if kind == "V":
                    return self.v(a, b) if b or a not in self["_branch"] else self.vd(a)
                return self.i(a) if kind == "I" else self.p(a)
        return super().__getitem__(key)

    def vd(self, name):
        """Voltage across an element (first node minus second)."""
        return self._elem(name, 0)

    def p(self, name):
        """Power absorbed by an element (passive sign convention; negative = delivering)."""
        return self._elem(name, 2)

    P = p


def _show(x, mode):
    if isinstance(x, sp.Basic) and x.free_symbols:
        return sp.simplify(x)
    if mode == "ac":
        z = complex(sp.N(x))
        return polar(x) if abs(z.imag) > 1e-12 * max(1.0, abs(z.real)) else fl(z.real)
    return fl(x)


class Circuit:
    """A linear circuit from a netlist string (or a list of lines).

    >>> c = Circuit('''
    ...     V1 1 0 10
    ...     R1 1 2 2
    ...     R2 2 0 3
    ... ''')
    >>> c.dc()                       # node voltages, element V / I / P
    >>> c.thevenin("2", "0")
    """

    def __init__(self, netlist, title=None):
        lines = netlist if isinstance(netlist, (list, tuple)) else netlist.splitlines()
        self.title = title
        self.elements = []
        for ln in lines:
            ln = ln.split("//")[0].strip()
            if not ln or ln[0] in "*#;":
                continue
            self.elements.append(_parse_line(ln))
        self.byname = {e.name: e for e in self.elements}
        if len(self.byname) != len(self.elements):
            from collections import Counter as _Counter
            dup = [n for n, c in _Counter(e.name for e in self.elements).items() if c > 1]
            raise InputError(f"element names must be unique; {', '.join(dup)} appears more than once")
        if not self.elements:
            raise InputError("the netlist is empty: give one element per line, e.g. 'R1 1 0 1k'")
        nodes = []
        for e in self.elements:
            for n in e.nodes:
                if n not in GROUND and n not in nodes:
                    nodes.append(n)
        self.nodes = nodes
        self._check_connected()

    def _check_connected(self):
        """Every node needs a path to ground (node 0); otherwise its voltage is undefined."""
        all_nodes = {n for e in self.elements for n in e.nodes}
        if all_nodes and not all_nodes & GROUND:
            raise InputError("no ground node: name one node 0 (or gnd) — node voltages are measured from it")
        adj = {}
        for e in self.elements:
            ns = ["0" if n in GROUND else n for n in e.nodes]
            for a in ns:
                adj.setdefault(a, set()).update(x for x in ns if x != a)
        seen, stack = {"0"}, ["0"]
        while stack:
            for nb in adj.get(stack.pop(), ()):
                if nb not in seen:
                    seen.add(nb)
                    stack.append(nb)
        floating = [n for n in self.nodes if n not in seen]
        if floating:
            touching = sorted({e.name for e in self.elements if set(e.nodes) & set(floating)})
            raise InputError(f"node{'s' if len(floating) > 1 else ''} {', '.join(floating)} "
                             f"{'are' if len(floating) > 1 else 'is'} not connected to ground (node 0), so "
                             f"{'their voltages are' if len(floating) > 1 else 'its voltage is'} undefined. "
                             f"Check the node numbers on {', '.join(touching)}.")

    def __repr__(self):
        head = f"Circuit {self.title}\n" if self.title else "Circuit\n"
        return head + "\n".join("  " + repr(e) for e in self.elements)

    # ------------------------------------------------------------------ building
    def _source_value(self, e, mode, override):
        v = override.get(e.name, e.raw_value) if override else e.raw_value
        if isinstance(v, _Sv):
            return v.expr
        if mode == "ac":
            return phasor(v)
        x = value(v)
        if mode == "dc":
            if x.has(t) or x.has(s):
                raise ValueError(f"{e.name}: dc() needs a constant source (got {x}); use laplace()/transient()")
            return x
        # Laplace domain
        if x.has(s):
            return x
        if x.has(t):
            return _circuits_bind_s(sf.transforms.laplace(x))
        return x / s

    def _impedance(self, e, mode, om, val=None):
        v = e.value if val is None else value(val)
        if e.kind == "R":
            return v
        k = s if mode == "s" else sp.I * om if mode == "ac" else sp.Integer(0)
        if e.kind == "L":
            return k * v
        return None if k == 0 else 1 / (k * v)

    def _build(self, mode="dc", om=None, override=None, kill=(), extra=(), ics=True):
        override = override or {}
        elems = [e for e in self.elements if e.name not in kill] + list(extra)
        nodes = list(self.nodes)
        for e in extra:
            for n in e.nodes:
                if n not in GROUND and n not in nodes:
                    nodes.append(n)
        idx = {n: i for i, n in enumerate(nodes)}
        branch = [e for e in elems if e.kind in ("V", "L", "E", "H", "OA")]
        n = len(nodes)
        bidx = {e.name: n + k for k, e in enumerate(branch)}
        N = n + len(branch)
        A = sp.zeros(N, N)
        z = sp.zeros(N, 1)

        def ix(node):
            return None if node in GROUND else idx[node]

        def add(r, c, v):
            if r is not None and c is not None:
                A[r, c] += v

        def rhs(r, v):
            if r is not None:
                z[r] += v

        Lval = {}
        for e in elems:
            k = e.kind
            if k in ("R", "C"):
                a, b = map(ix, e.nodes)
                Z = self._impedance(e, mode, om, override.get(e.name))
                if Z is None:          # capacitor at DC: open
                    continue
                g = 1 / Z
                add(a, a, g); add(b, b, g); add(a, b, -g); add(b, a, -g)
                if k == "C" and mode == "s" and ics and e.ic is not None:
                    cv = e.value * value(e.ic)
                    rhs(a, cv); rhs(b, -cv)
            elif k == "L":
                a, b = map(ix, e.nodes)
                r = bidx[e.name]
                Lval[e.name] = value(override.get(e.name, e.raw_value))
                add(a, r, 1); add(b, r, -1); add(r, a, 1); add(r, b, -1)
                A[r, r] -= self._impedance(e, mode, om, override.get(e.name))
                if mode == "s" and ics and e.ic is not None:
                    z[r] -= Lval[e.name] * value(e.ic)
            elif k == "V":
                a, b = map(ix, e.nodes)
                r = bidx[e.name]
                add(a, r, 1); add(b, r, -1); add(r, a, 1); add(r, b, -1)
                z[r] = self._source_value(e, mode, override)
            elif k == "I":
                a, b = map(ix, e.nodes)
                I = sp.Integer(0) if override.get(e.name) == 0 else self._source_value(e, mode, override)
                rhs(a, -I); rhs(b, I)
            elif k == "E":
                a, b, c, d = map(ix, e.nodes)
                r = bidx[e.name]
                gain = value(override.get(e.name, e.raw_value))
                add(a, r, 1); add(b, r, -1); add(r, a, 1); add(r, b, -1); add(r, c, -gain); add(r, d, gain)
            elif k == "G":
                a, b, c, d = map(ix, e.nodes)
                gm = value(override.get(e.name, e.raw_value))
                add(a, c, gm); add(a, d, -gm); add(b, c, -gm); add(b, d, gm)
            elif k == "F":
                a, b = map(ix, e.nodes)
                kc = bidx[e.ctrl]
                gain = value(override.get(e.name, e.raw_value))
                add(a, kc, gain); add(b, kc, -gain)
            elif k == "H":
                a, b = map(ix, e.nodes)
                r, kc = bidx[e.name], bidx[e.ctrl]
                rm = value(override.get(e.name, e.raw_value))
                add(a, r, 1); add(b, r, -1); add(r, a, 1); add(r, b, -1); A[r, kc] -= rm
            elif k == "OA":
                p, m, o = map(ix, e.nodes)
                r = bidx[e.name]
                add(o, r, 1); add(r, p, 1); add(r, m, -1)
        for e in elems:
            if e.kind == "K" and mode != "dc":
                l1, l2 = e.ctrl
                M = value(e.raw_value) * sp.sqrt(Lval[l1] * Lval[l2])
                kz = s if mode == "s" else sp.I * om
                r1, r2 = bidx[l1], bidx[l2]
                A[r1, r2] -= kz * M
                A[r2, r1] -= kz * M
                if mode == "s" and ics:
                    i1, i2 = self.byname[l1].ic, self.byname[l2].ic
                    z[r1] -= M * value(i2 or 0)
                    z[r2] -= M * value(i1 or 0)
        unknowns = [f"V({nd})" for nd in nodes] + [f"I({e.name})" for e in branch]
        return A, z, unknowns, nodes, elems, bidx

    def _solve(self, mode="dc", om=None, **kw):
        A, z, unknowns, nodes, elems, bidx = self._build(mode, om, **kw)
        if A.shape[0] == 0:
            return {}, {}, elems
        try:
            x = (_solve_rational(A, z) if mode == "s" else None) or A.LUsolve(z)
        except (ValueError, ZeroDivisionError):
            sol = sp.solve(list(A * sp.Matrix(sp.symbols(f"x0:{len(unknowns)}")) - z),
                           sp.symbols(f"x0:{len(unknowns)}"), dict=True)
            if not sol:
                raise ValueError("the circuit equations are singular (floating node or source loop?)")
            x = sp.Matrix([sol[0][sp.Symbol(f"x{i}")] for i in range(len(unknowns))])
        simp = _simp_s if mode == "s" else sp.simplify
        x = x.applyfunc(simp)
        V = {nd: x[i] for i, nd in enumerate(nodes)}
        Ib = {name: x[r] for name, r in bidx.items()}
        return V, Ib, elems

    def _branch_table(self, V, Ib, elems, mode, om, override=None):
        override = override or {}

        def vn(nd):
            return sp.Integer(0) if nd in GROUND else V[nd]

        out = {}
        for e in elems:
            k = e.kind
            if k == "K":
                continue
            if k == "OA":
                out[e.name] = (vn(e.nodes[2]), -Ib[e.name], None)
                continue
            vab = sp.simplify(vn(e.nodes[0]) - vn(e.nodes[1]))
            if k in ("V", "L", "E", "H"):
                i = Ib[e.name]
            elif k in ("R", "C"):
                Z = self._impedance(e, mode, om, override.get(e.name))
                i = sp.Integer(0) if Z is None else vab / Z
                if k == "C" and mode == "s" and e.ic is not None:
                    i -= e.value * value(e.ic)
            elif k == "I":
                i = sp.Integer(0) if override.get(e.name) == 0 else self._source_value(e, mode, override)
            elif k == "G":
                c, d = e.nodes[2:]
                i = value(e.raw_value) * (vn(c) - vn(d))
            elif k == "F":
                i = value(e.raw_value) * Ib[e.ctrl]
            i = (_simp_s if mode == "s" else sp.simplify)(i)
            p = None
            if mode == "dc":
                p = sp.simplify(vab * i)
            elif mode == "ac":
                p = sp.simplify(sp.expand_complex(vab * sp.conjugate(i)))
            out[e.name] = (vab, i, p)
        return out

    def _report(self, mode, om=None, **kw):
        V, Ib, elems = self._solve(mode, om, **kw)
        br = self._branch_table(V, Ib, elems, mode, om, kw.get("override"))
        nodes = Table(["node", "V [V]" if mode != "s" else "V(s)"], [[nd, _show(v, mode)] for nd, v in V.items()])
        if mode == "s":
            cols = ["element", "V(s)", "I(s)"]
            rows = [[nm, vi[0], vi[1]] for nm, vi in br.items()]
        else:
            cols = ["element", "V [V]", "I [A]", "P [W]" if mode == "dc" else "S = V I* [VA]"]
            rows = [[nm, _show(vi[0], mode), _show(vi[1], mode),
                     "" if vi[2] is None else _show(vi[2], mode) if mode == "dc" else fl(vi[2])]
                    for nm, vi in br.items()]
        r = CircuitSolution(nodes=nodes, elements=Table(cols, rows))
        if mode == "dc":
            supplied = sum(-p for nm, (_, _, p) in br.items() if p is not None and self.byname.get(nm, None)
                           and self.byname[nm].kind in "VIEGFH")
            absorbed = sum(p for nm, (_, _, p) in br.items() if p is not None and self.byname.get(nm, None)
                           and self.byname[nm].kind in "RLC")
            r["power_balance"] = f"supplied {_show(supplied, mode)} W = absorbed {_show(absorbed, mode)} W"
        r["_node"] = {k: v for k, v in V.items()}
        r["_branch"] = br
        return r

    # ------------------------------------------------------------------ analyses
    def dc(self):
        """DC operating point (C open, L short)."""
        return self._report("dc")

    def ac(self, omega=None, f=None):
        """Phasor (sinusoidal steady-state) solution at angular frequency ω (or f in Hz).

        Source phasors are taken as RMS, so the complex power is S = V I*.
        """
        om = _omega(omega, f)
        return self._report("ac", om)

    def laplace(self):
        """s-domain solution, including initial conditions (ic=…) as sources."""
        return self._report("s")

    def equations(self, mode="dc", omega=None, f=None):
        """The MNA equations A x = z (KCL at each node + one row per voltage-defined branch)."""
        om = _omega(omega, f) if mode == "ac" else None
        A, z, unknowns, *_ = self._build(mode, om)
        xs = sp.Matrix([sp.Symbol(u) for u in unknowns])
        eqs = [sp.Eq(lhs, rhs) for lhs, rhs in zip(A * xs, z)]
        return Result(unknowns=unknowns, equations=eqs, A=A, z=z)

    def _target(self, target, V, Ib, elems, mode, om, override=None):
        tg = str(target).strip()
        m = re.fullmatch(r"([VIP])\((.+)\)", tg)
        if not m:
            return V[tg] if tg not in GROUND else sp.Integer(0)
        kind, arg = m.groups()
        parts = [p.strip() for p in arg.split(",")]
        if kind == "V" and len(parts) == 1 and parts[0] in self.byname:
            return self._branch_table(V, Ib, elems, mode, om, override)[parts[0]][0]
        if kind == "V":
            a = sp.Integer(0) if parts[0] in GROUND else V[parts[0]]
            b = sp.Integer(0) if len(parts) == 1 or parts[1] in GROUND else V[parts[1]]
            return sp.simplify(a - b)
        br = self._branch_table(V, Ib, elems, mode, om, override)[parts[0]]
        return br[1] if kind == "I" else br[2]

    def solve_for(self, target, mode="dc", omega=None, f=None):
        """One quantity: '2' / 'V(2)' / 'V(2,3)' / 'V(R1)' / 'I(L1)' / 'P(R2)'."""
        om = _omega(omega, f) if mode == "ac" else None
        V, Ib, elems = self._solve(mode, om)
        return self._target(target, V, Ib, elems, mode, om)

    def _independent(self):
        return [e for e in self.elements if e.kind in ("V", "I")]

    def _killed(self):
        return {e.name: 0 for e in self._independent()}

    def thevenin(self, a, b="0", mode="dc", omega=None, f=None):
        """Thevenin equivalent seen from terminals a–b (dependent sources handled by a test source)."""
        om = _omega(omega, f) if mode == "ac" else None
        md = mode
        V, Ib, elems = self._solve(md, om)
        voc = _diff(V, a, b)
        test = Element("I_test", "I", (b, a), _Sv(1) if md == "s" else "1")
        V2, _, _ = self._solve(md, om, override=self._killed(), extra=[test], ics=False)
        zth = _diff(V2, a, b)
        if md == "s":
            zth = _simp_s(zth)
        isc = sp.simplify(voc / zth) if zth != 0 else sp.oo
        lab = "R_th" if md == "dc" else "Z_th"
        r = Result(V_th=_show(voc, md), **{lab: _show(zth, md)}, I_N=_show(isc, md))
        r["exact"] = {"V_th": voc, lab: zth, "I_N": isc}
        return r

    def norton(self, a, b="0", **kw):
        th = self.thevenin(a, b, **kw)
        ex_ = th.exact
        z = ex_.get("R_th", ex_.get("Z_th"))
        mode = kw.get("mode", "dc")
        return Result(I_N=_show(ex_["I_N"], mode), **{"R_N" if mode == "dc" else "Z_N": _show(z, mode)})

    def max_power(self, a, b="0", mode="dc", omega=None, f=None):
        """Load for maximum power transfer and that power."""
        th = self.thevenin(a, b, mode=mode, omega=omega, f=f).exact
        vth = th["V_th"]
        if mode == "dc":
            R = th["R_th"]
            return Result(R_L=fl(R), P_max=fl(vth ** 2 / (4 * R)), rule="R_L = R_th, P = V_th²/(4R_th)")
        Z = th["Z_th"]
        Rth = sp.re(sp.expand_complex(Z))
        mag = sp.Abs(vth)
        return Result(Z_L=polar(sp.conjugate(Z)), Z_L_rect=fl(sp.conjugate(Z)),
                      P_max=fl(mag ** 2 / (4 * Rth)),
                      R_L_if_resistive=fl(sp.Abs(Z)),
                      P_if_resistive=fl(mag ** 2 * sp.Abs(Z) / sp.Abs(Z + sp.Abs(Z)) ** 2),
                      rule="Z_L = Z_th*, P = |V_th|²/(4 R_th)  (RMS phasors)")

    def superposition(self, target, mode="dc", omega=None, f=None):
        """Contribution of each independent source to one quantity."""
        om = _omega(omega, f) if mode == "ac" else None
        srcs = self._independent()
        rows, total = [], 0
        for keep in srcs:
            ov = {e.name: 0 for e in srcs if e is not keep}
            V, Ib, elems = self._solve(mode, om, override=ov, ics=False)
            val = self._target(target, V, Ib, elems, mode, om, ov)
            rows.append([keep.name, _show(val, mode)])
            total += val
        rows.append(["total", _show(sp.simplify(total), mode)])
        return Table(["source", str(target)], rows, title=f"Superposition for {target}")

    def transfer(self, out, source):
        """H(s) = out / source with every other source and initial condition set to zero → control.TF."""
        pass  # (import merged)
        ov = {e.name: 0 for e in self._independent() if e.name != source}
        ov[source] = _Sv(1)   # unit input X(s) = 1
        V, Ib, elems = self._solve("s", override=ov, ics=False)
        H = _simp_s(self._target(out, V, Ib, elems, "s", None, ov))
        return TF(H)

    def transient(self, *targets, show_s=False):
        """Time responses (t ≥ 0) by inverse Laplace of the s-domain solution.

        Sources in t are transformed, constants are steps applied at t = 0, ic= gives initial states.
        """
        V, Ib, elems = self._solve("s")
        targets = targets or tuple(f"V({n})" for n in self.nodes)
        out = Result()
        for tg in targets:
            X = _simp_s(self._target(tg, V, Ib, elems, "s", None))
            x = _tidy_response(ilaplace(X)) if X != 0 else sp.Integer(0)
            out[tg] = x
            if show_s:
                out[tg + " (s)"] = X
        return out

    def plot(self, *targets, t=None, show=True, save=None, title=None):
        """Plot transient responses: ``c.plot("V(2)", "I(L1)", t=[0, 0.05])``."""
        res = self.transient(*targets)
        T = t or [0, _time_scale(list(res.values()))]
        xs = np.linspace(float(T[0]), float(T[1]), 600)
        ys = []
        for tg in res:
            f_ = sp.lambdify(_T(), res[tg], "numpy")
            with np.errstate(all="ignore"):
                y = np.broadcast_to(np.real(f_(xs)), xs.shape)
            ys.append(y)
        return plot_xy(xs, ys, labels=list(res), xlabel="t (s)", ylabel="value",
                       title=title or "Transient response", show=show, save=save)

    def initial_conditions(self):
        """DC steady state of this circuit → {'C1': v, 'L1': i} (use for switching problems)."""
        r = self.dc()
        out = {}
        for e in self.elements:
            if e.kind == "C":
                out[e.name] = r.vd(e.name)
            elif e.kind == "L":
                out[e.name] = r.i(e.name)
        return out

    def with_ics(self, ics):
        """A copy with ic= set on capacitors/inductors (e.g. from another circuit's steady state)."""
        lines = []
        for e in self.elements:
            line = re.sub(r"\s+ic=\S+", "", e.raw)
            if e.name in ics:
                line += " ic=" + sp.sstr(sp.nsimplify(ics[e.name])).replace(" ", "")
            lines.append(line)
        return Circuit(lines, self.title)

    def two_port(self, port1, port2, mode="s", omega=None, f=None):
        """Two-port parameters between port1 = (a, b) and port2 = (c, d) with sources killed."""
        om = _omega(omega, f) if mode == "ac" else None
        unit = _Sv(1) if mode == "s" else "1"
        Z = sp.zeros(2, 2)
        ports = [tuple(map(str, port1)), tuple(map(str, port2))]
        for jdx, (pa, pb) in enumerate(ports):
            test = Element("I_tp", "I", (pb, pa), unit)
            V, _, _ = self._solve(mode, om, override=self._killed(), extra=[test], ics=False)
            for idx, (qa, qb) in enumerate(ports):
                Z[idx, jdx] = _diff(V, qa, qb)
        return TwoPort(Z=Z.applyfunc(_simp_s if mode == "s" else sp.simplify))

    # ------------------------------------------------------------------ graph theory
    def _branches(self):
        br = [e for e in self.elements if e.kind in _TWO_TERMINAL]
        if any(e.kind not in _TWO_TERMINAL for e in self.elements if e.kind != "K"):
            raise NotImplementedError("loop/cut-set analysis here covers R, L, C, V, I; "
                                      "use dc()/ac()/laplace() (MNA) for dependent sources")
        return br

    def _tree(self):
        br = self._branches()
        order = sorted(br, key=lambda e: {"V": 0, "R": 1, "L": 1, "C": 1, "I": 2}[e.kind])
        nodes = ["0"] + self.nodes
        parent = {n: n for n in nodes}

        def find(x):
            x = "0" if x in GROUND else x
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        tree, chords = [], []
        for e in order:
            ra, rb = find(e.nodes[0]), find(e.nodes[1])
            if ra != rb:
                if e.kind == "I":
                    raise ValueError(f"{e.name}: a current source ended up in the tree (cut-set of sources)")
                parent[ra] = rb
                tree.append(e)
            else:
                if e.kind == "V":
                    raise ValueError(f"{e.name}: voltage sources form a loop")
                chords.append(e)
        return br, tree, chords

    def incidence(self):
        """Reduced incidence matrix (ground row removed): +1 where a branch leaves a node."""
        br = self._branches()
        A = sp.zeros(len(self.nodes), len(br))
        for k, e in enumerate(br):
            a, b = e.nodes
            if a not in GROUND:
                A[self.nodes.index(a), k] = 1
            if b not in GROUND:
                A[self.nodes.index(b), k] = -1
        return Result(nodes=self.nodes, branches=[e.name for e in br], A=A)

    def _tree_path(self, tree, start, end):
        g = {}
        for e in tree:
            a, b = ("0" if n in GROUND else n for n in e.nodes)
            g.setdefault(a, []).append((b, e, +1))
            g.setdefault(b, []).append((a, e, -1))
        start = "0" if start in GROUND else start
        end = "0" if end in GROUND else end
        stack, seen = [(start, [])], {start}
        while stack:
            node, path = stack.pop()
            if node == end:
                return path
            for nxt, e, sgn in g.get(node, []):
                if nxt not in seen:
                    seen.add(nxt)
                    stack.append((nxt, path + [(e, sgn)]))
        raise ValueError("circuit graph is not connected")

    def tieset(self):
        """Fundamental loops (one per chord) as a tie-set matrix B."""
        br, tree, chords = self._tree()
        col = {e.name: k for k, e in enumerate(br)}
        B = sp.zeros(len(chords), len(br))
        for l, c in enumerate(chords):
            B[l, col[c.name]] = 1
            for e, sgn in self._tree_path(tree, c.nodes[1], c.nodes[0]):
                B[l, col[e.name]] = sgn
        return Result(tree=[e.name for e in tree], chords=[e.name for e in chords],
                      branches=[e.name for e in br], B=B)

    def cutset(self):
        """Fundamental cut-sets (one per twig) as a matrix Q; KCL is Q·i = 0."""
        ts = self.tieset()
        B = ts.B
        names = ts.branches
        tw = [names.index(n) for n in ts.tree]
        ch = [names.index(n) for n in ts.chords]
        Q = sp.zeros(len(tw), len(names))
        for r, k in enumerate(tw):
            Q[r, k] = 1
            for l, c in enumerate(ch):
                Q[r, c] = -B[l, k]
        return Result(tree=ts.tree, chords=ts.chords, branches=names, Q=Q, check="Q·Bᵀ = 0: " + str((Q * B.T).is_zero_matrix))

    def loop_analysis(self, mode="dc", omega=None, f=None):
        """Loop (tie-set) analysis: B Z Bᵀ I_loop = −B E, current sources as known chord loops."""
        om = _omega(omega, f) if mode == "ac" else None
        ts = self.tieset()
        br = [self.byname[n] for n in ts.branches]
        B = ts.B
        nl = B.rows
        Zd, Ed = [], []
        for e in br:
            if e.kind == "V":
                Zd.append(0)
                Ed.append(self._source_value(e, mode, {}))
            elif e.kind == "I":
                Zd.append(0)
                Ed.append(0)
            else:
                Zv = self._impedance(e, mode, om)
                if Zv is None:
                    raise ValueError("capacitor at DC is an open branch; remove it or use ac()/laplace()")
                Zd.append(Zv)
                Ed.append(0)
        Z = sp.diag(*Zd)
        E = sp.Matrix(Ed)
        Il = sp.Matrix(sp.symbols(f"I1:{nl + 1}"))
        known, eqs = {}, []
        for l, c in enumerate(ts.chords):
            e = self.byname[c]
            if e.kind == "I":
                known[Il[l]] = self._source_value(e, mode, {})
        lhs = B * Z * B.T * Il + B * E
        for l in range(nl):
            if Il[l] not in known:
                eqs.append(sp.Eq(sp.expand(lhs[l]), 0))
        unknown = [x for x in Il if x not in known]
        sol = sp.solve([q.subs(known) for q in eqs], unknown, dict=True)[0] if unknown else {}
        sol.update(known)
        loops = Table(["loop", "chord", "current"], [[str(Il[l]), ts.chords[l], _show(sp.simplify(sol[Il[l]]), mode)]
                                                     for l in range(nl)])
        ib = B.T * Il.subs(sol)
        branches = Table(["branch", "current"], [[n, _show(sp.simplify(ib[k]), mode)] for k, n in enumerate(ts.branches)])
        return Result(tree=ts.tree, chords=ts.chords, B=B, equations=eqs, loop_currents=loops, branch_currents=branches)

    def node_analysis(self, mode="dc", omega=None, f=None):
        """Classical nodal analysis Y V = J (needs V sources grounded at one end or none)."""
        return self.equations(mode, omega, f)


# --------------------------------------------------------------------------- helpers

def _T():
    return t


def _omega(omega, f):
    if f is not None:
        return 2 * sp.pi * value(f)
    if omega is None:
        return w
    return value(omega)


def _diff(V, a, b):
    va = sp.Integer(0) if str(a) in GROUND else V[str(a)]
    vb = sp.Integer(0) if str(b) in GROUND else V[str(b)]
    return sp.simplify(va - vb)


def _solve_rational(A, z):
    """x with A x = z, exactly, cancelling at every step (plain LU lets the expressions in s balloon).

    None if the entries aren't rational functions or A is singular.
    """
    from sympy.polys.matrices import DomainMatrix
    from sympy.polys.matrices.exceptions import DMNonInvertibleMatrixError
    if not all(e.is_rational_function() for e in [*A, *z]):
        return None
    dA, dz = DomainMatrix.from_Matrix(A), DomainMatrix.from_Matrix(z)
    field = dA.domain.unify(dz.domain).get_field()
    if not field.is_Exact:
        return None
    try:
        return dA.convert_to(field).lu_solve(dz.convert_to(field)).to_Matrix()
    except DMNonInvertibleMatrixError:
        return None


def _simp_s(e):
    e = sp.sympify(e)
    if e.is_rational_function(s):
        return sp.factor(sp.cancel(sp.together(e)))
    return sp.simplify(e)


def _circuits_bind_s(e):
    return e.xreplace({x: s for x in e.free_symbols if x.name == "s"})


def _bind_t(e):
    return e.xreplace({x: t for x in e.free_symbols if x.name == "t"})


def _tidy_response(x):
    """Simplify a time response, keeping it a sum of decaying terms.

    Forms such as e^(−at) sinh(bt) or (e^(15000t) − 1) e^(−20000t) are equal on paper but overflow to
    nan when evaluated, so real unequal poles are written as two exponentials.
    """
    if x.has(sp.Float):                  # numeric partial fractions are already in their final form
        return x
    if x.free_symbols - {t}:
        return sp.simplify(x)
    if x.has(sp.exp) and x.has(sp.sinh, sp.cosh):
        coeffs = {}
        for term in sp.Add.make_args(sp.expand(x.rewrite(sp.exp))):
            c, exps = term.as_independent(sp.exp)
            rate = sp.expand(sum(a.args[0] for a in sp.Mul.make_args(exps) if isinstance(a, sp.exp)))
            rest = sp.Mul(*(a for a in sp.Mul.make_args(exps) if not isinstance(a, sp.exp)))
            key = rest * sp.exp(sp.collect(rate, t))
            coeffs[key] = coeffs.get(key, 0) + c
        return sp.Add(*(sp.radsimp(c) * k for k, c in coeffs.items()))

    def grows(e):
        return any(sp.expand(a.args[0]).coeff(t).is_positive for a in e.atoms(sp.exp))
    y = sf._at_unit_rate(sp.simplify, x, t)
    return x if grows(y) and not grows(x) else y


def _time_scale(exprs):
    """A plotting window of about five slowest time constants."""
    rates, waves = [], []
    for e in exprs:
        for a in sp.preorder_traversal(e):
            if isinstance(a, sp.exp):
                c = sp.Poly(a.args[0], t).coeffs()[0] if a.args[0].is_polynomial(t) else None
                try:
                    c = complex(sp.N(c)) if c is not None else None
                except TypeError:
                    c = None
                if c and abs(c.real) > 0:
                    rates.append(abs(c.real))
            if isinstance(a, (sp.sin, sp.cos)) and a.args[0].is_polynomial(t):
                try:
                    waves.append(abs(float(sp.Poly(a.args[0], t).coeffs()[0])))
                except (TypeError, ValueError):
                    pass
    if rates:
        return 5 / min(rates)
    return 8 * np.pi / min(waves) if waves else 1.0


# --------------------------------------------------------------------------- impedances

def series(*Z):
    """Series combination ΣZ."""
    return sp.simplify(sum(value(z) for z in Z))


def parallel(*Z):
    """Parallel combination 1/Σ(1/Z)."""
    return sp.simplify(1 / sum(1 / value(z) for z in Z))


def impedance(R=0, L=0, C=None, omega=None, f=None):
    """Series R–L–C impedance at ω: R + jωL + 1/(jωC)."""
    om = _omega(omega, f)
    Z = value(R) + sp.I * om * value(L) + (0 if C is None else 1 / (sp.I * om * value(C)))
    Z = sp.simplify(sp.expand_complex(Z))
    out = Result(Z=Z)
    if not Z.free_symbols:
        out["polar"] = polar(Z)
        out["phase"] = "inductive (lagging)" if sp.im(Z) > 0 else "capacitive (leading)" if sp.im(Z) < 0 else "resistive"
    return out


def delta_to_star(Rab, Rbc, Rca):
    """Δ → Y: R_a = R_ab R_ca / ΣR, … (works for complex impedances too)."""
    a, b, c = map(value, (Rab, Rbc, Rca))
    S = a + b + c
    return Result(Ra=sp.simplify(a * c / S), Rb=sp.simplify(a * b / S), Rc=sp.simplify(b * c / S))


def star_to_delta(Ra, Rb, Rc):
    """Y → Δ: R_ab = (R_aR_b + R_bR_c + R_cR_a)/R_c, …"""
    a, b, c = map(value, (Ra, Rb, Rc))
    P = a * b + b * c + c * a
    return Result(Rab=sp.simplify(P / c), Rbc=sp.simplify(P / a), Rca=sp.simplify(P / b))


def resonance(R, L, C, kind="series"):
    """Series or parallel RLC resonance: f₀, Q, bandwidth and half-power frequencies."""
    R_, L_, C_ = map(value, (R, L, C))
    w0 = 1 / sp.sqrt(L_ * C_)
    if kind == "series":
        Q = w0 * L_ / R_
        Zmin = R_
        extra = {"Z_at_resonance": R_}
    else:
        Q = R_ * sp.sqrt(C_ / L_)
        extra = {"Z_at_resonance": R_}
    bw = w0 / Q
    w1 = sp.simplify(-bw / 2 + sp.sqrt((bw / 2) ** 2 + w0 ** 2))
    w2 = sp.simplify(bw / 2 + sp.sqrt((bw / 2) ** 2 + w0 ** 2))
    r = Result(omega0=sp.simplify(w0), f0=sp.simplify(w0 / (2 * sp.pi)), Q=sp.simplify(Q),
               bandwidth_rad=sp.simplify(bw), bandwidth_Hz=sp.simplify(bw / (2 * sp.pi)),
               omega1=w1, omega2=w2, **extra)
    if not (w0 * Q).free_symbols:
        for k in list(r):
            r[k] = fl(r[k])
    return r


def waveform(f, period=None, var="t"):
    """Average, RMS, form and peak factors of a periodic waveform.

    ``waveform("10 sin t", "2 pi")``, or pieces ``[("10 sin t", 0, "pi"), ("0", "pi", "2 pi")]``.
    """
    v = sp.Symbol(var, positive=True) if var != "t" else t
    pieces = f if isinstance(f, list) else [(f, 0, period)]
    pieces = [(sp.sympify(_bind_t(value(e))), value(a), value(b)) for e, a, b in pieces]
    T = sp.simplify(pieces[-1][2] - pieces[0][1])
    avg = sp.simplify(sum(sp.integrate(e, (v, a, b)) for e, a, b in pieces) / T)
    rms = sp.simplify(sp.sqrt(sum(sp.integrate(e ** 2, (v, a, b)) for e, a, b in pieces) / T))
    absavg = sp.simplify(sum(sp.integrate(sp.Abs(e), (v, a, b)) for e, a, b in pieces) / T)
    cands = []
    for e, a, b in pieces:
        cands += [sp.Abs(sp.maximum(e, v, sp.Interval(a, b))), sp.Abs(sp.minimum(e, v, sp.Interval(a, b)))]
    peak = max(cands, key=lambda q: float(sp.N(q)))
    ff = sp.simplify(rms / absavg) if absavg != 0 else sp.oo
    return Result(average=avg, average_rectified=absavg, rms=rms, peak=peak,
                  form_factor=ff, form_factor_value=fl(ff), peak_factor=sp.simplify(peak / rms),
                  peak_factor_value=fl(peak / rms))


# --------------------------------------------------------------------------- AC power

def complex_power(V, I, rms=True):
    """S = V I* (RMS phasors; pass rms=False for peak phasors → S = ½ V I*)."""
    Vp, Ip = phasor(V), phasor(I)
    S = sp.expand_complex(Vp * sp.conjugate(Ip) * (1 if rms else sp.Rational(1, 2)))
    P, Q = sp.re(S), sp.im(S)
    pf = P / sp.Abs(S)
    return Result(S=fl(S), S_polar=polar(S), P=fl(P), Q=fl(Q), apparent=fl(sp.Abs(S)), pf=fl(pf),
                  nature="lagging (inductive)" if Q > 0 else "leading (capacitive)" if Q < 0 else "unity")


def power_factor_correction(P, pf_old, pf_new, V, f=50):
    """Shunt capacitor to raise pf: Q_C = P (tan φ₁ − tan φ₂), C = Q_C / (ω V²)."""
    P_, V_ = value(P), value(V)
    p1, p2 = value(pf_old), value(pf_new)
    Qc = P_ * (sp.tan(sp.acos(p1)) - sp.tan(sp.acos(p2)))
    C = Qc / (2 * sp.pi * value(f) * V_ ** 2)
    return Result(Q_before=fl(P_ * sp.tan(sp.acos(p1))), Q_after=fl(P_ * sp.tan(sp.acos(p2))),
                  Q_C=fl(Qc), C=fl(C), C_uF=fl(C * 10 ** 6))


def three_phase(VL, Z, connection="star"):
    """Balanced 3-phase load: phase/line quantities and P, Q, S (VL is the RMS line voltage)."""
    VL_, Zp = value(VL), sp.expand_complex(phasor(Z))
    Zmag = sp.Abs(Zp)
    phi = sp.arg(Zp)
    if connection in ("star", "Y", "wye"):
        Vph = VL_ / sp.sqrt(3)
        Iph = Vph / Zmag
        IL = Iph
    else:
        Vph = VL_
        Iph = Vph / Zmag
        IL = sp.sqrt(3) * Iph
    P = sp.sqrt(3) * VL_ * IL * sp.cos(phi)
    Q = sp.sqrt(3) * VL_ * IL * sp.sin(phi)
    return Result(V_phase=fl(Vph), I_phase=fl(Iph), I_line=fl(IL), pf=fl(sp.cos(phi)),
                  P=fl(P), Q=fl(Q), S=fl(sp.sqrt(3) * VL_ * IL),
                  wattmeters=Result(W1=fl(VL_ * IL * sp.cos(sp.pi / 6 - phi)),
                                    W2=fl(VL_ * IL * sp.cos(sp.pi / 6 + phi))))


def two_wattmeter(W1, W2):
    """Two-wattmeter method: P = W₁ + W₂, tan φ = √3 (W₁ − W₂)/(W₁ + W₂)."""
    a, b = value(W1), value(W2)
    phi = sp.atan(sp.sqrt(3) * (a - b) / (a + b))
    return Result(P=fl(a + b), Q=fl(sp.sqrt(3) * (a - b)), phi_deg=fl(phi * 180 / sp.pi), pf=fl(sp.cos(phi)))


def unbalanced_star(Va, Vb, Vc, Za, Zb, Zc, neutral=False, Zn=0):
    """Unbalanced star load. Without a neutral the star point shifts (Millman's theorem)."""
    V = [phasor(x) for x in (Va, Vb, Vc)]
    Z = [phasor(x) for x in (Za, Zb, Zc)]
    if neutral and value(Zn) == 0:
        VN = 0
    else:
        Yn = 0 if not neutral else 1 / value(Zn)
        VN = sp.simplify(sum(v / z for v, z in zip(V, Z)) / (sum(1 / z for z in Z) + Yn))
    I = [sp.simplify(sp.expand_complex((v - VN) / z)) for v, z in zip(V, Z)]
    return Result(V_neutral_shift=polar(VN) if VN != 0 else 0,
                  currents=Table(["phase", "I", "|I|"], [[p, polar(i), fl(sp.Abs(i))] for p, i in zip("abc", I)]),
                  I_neutral=polar(sum(I)) if neutral else 0)


# --------------------------------------------------------------------------- bridges

def bridge_balance(Z1, Z2, Z3, Z4=None, unknowns=None):
    """Balance Z1·Z4 = Z2·Z3 (Z1, Z4 opposite arms). Solve for the symbols in ``unknowns``."""
    Zs = [value(z) for z in (Z1, Z2, Z3)] + ([value(Z4)] if Z4 is not None else [])
    if Z4 is None:
        return sp.simplify(Zs[1] * Zs[2] / Zs[0])
    eq = sp.expand_complex(Zs[0] * Zs[3] - Zs[1] * Zs[2])
    unk = [sp.Symbol(u, positive=True) if isinstance(u, str) else u for u in (unknowns or [])]
    unk = [next((x for x in eq.free_symbols if x.name == u.name), u) for u in unk]
    sol = sp.solve([sp.re(eq), sp.im(eq)], unk, dict=True)
    return sol[0] if sol else None


def wheatstone(P, Q, S):
    """Wheatstone: R = S·P/Q... arms P, Q (ratio) and S (standard) → unknown R = (P/Q)·S."""
    return Result(R=fl(value(P) / value(Q) * value(S)))


def maxwell(R1, R2, R3, C1=None, L2=None):
    """Maxwell bridge. Inductance–capacitance: L_x = R₂R₃C₁, R_x = R₂R₃/R₁."""
    a, b, c = map(value, (R1, R2, R3))
    if C1 is not None:
        Cv = value(C1)
        return Result(L_x=fl(b * c * Cv), R_x=fl(b * c / a))
    return Result(L_x=fl(value(L2) * c / a), R_x=fl(b * c / a))


def hay(R1, R2, R3, C1, f):
    """Hay bridge (high-Q coils): L_x = R₂R₃C₁/(1+ω²R₁²C₁²), R_x = ω²R₁R₂R₃C₁²/(1+ω²R₁²C₁²)."""
    a, b, c, C = map(value, (R1, R2, R3, C1))
    om = 2 * sp.pi * value(f)
    d = 1 + om ** 2 * a ** 2 * C ** 2
    return Result(L_x=fl(b * c * C / d), R_x=fl(om ** 2 * a * b * c * C ** 2 / d), Q=fl(1 / (om * C * a)))


def schering(C2, R3, R4, C4, f=None):
    """Schering bridge: C_x = C₂R₄/R₃, r_x = R₃C₄/C₂, D = ωC₄R₄."""
    C2_, R3_, R4_, C4_ = map(value, (C2, R3, R4, C4))
    out = Result(C_x=fl(C2_ * R4_ / R3_), r_x=fl(R3_ * C4_ / C2_))
    if f is not None:
        out["dissipation_factor"] = fl(2 * sp.pi * value(f) * C4_ * R4_)
    return out


def wien(R1, C1, R2, C2):
    """Wien bridge balance frequency f = 1/(2π√(R₁R₂C₁C₂)) and the ratio condition."""
    a, b, c, d = map(value, (R1, C1, R2, C2))
    f = 1 / (2 * sp.pi * sp.sqrt(a * b * c * d))
    return Result(f=fl(f), ratio_R3_over_R4=fl(a / c + d / b))


# --------------------------------------------------------------------------- two-ports

_V1, _I1, _V2, _I2 = sp.symbols("V1 I1 V2 I2")
_PAIRS = {  # parameter set: (dependent pair, independent pair)
    "Z": ((_V1, _V2), (_I1, _I2)),
    "Y": ((_I1, _I2), (_V1, _V2)),
    "h": ((_V1, _I2), (_I1, _V2)),
    "g": ((_I1, _V2), (_V1, _I2)),
    "T": ((_V1, _I1), (_V2, -_I2)),      # ABCD
    "Tp": ((_V2, _I2), (_V1, -_I1)),     # inverse transmission A'B'C'D'
}


class TwoPort:
    """A linear two-port from any parameter set (Z, Y, h, g, T = ABCD).

    >>> tp = TwoPort(Z="[[10, 5], [5, 20]]")
    >>> tp.Y, tp.h, tp.T, tp.reciprocal, tp.symmetric
    >>> (tp1 * tp2)  # cascade;  tp1 + tp2 (series), tp1 | tp2 (parallel)
    """

    def __init__(self, **params):
        if len(params) != 1:
            raise ValueError("give exactly one of Z=, Y=, h=, g=, T= (ABCD)")
        kind, M = next(iter(params.items()))
        kind = {"ABCD": "T", "z": "Z", "y": "Y", "H": "h", "G": "g", "abcd": "T"}.get(kind, kind)
        M = sf.linalg.matrix(M) if not isinstance(M, sp.MatrixBase) else sp.Matrix(M)
        M = M.applyfunc(lambda x: _circuits_bind_s(x) if isinstance(x, sp.Basic) else x)
        dep, ind = _PAIRS[kind]
        rel = sp.Matrix(dep) - M * sp.Matrix(ind)
        self._rel = [sp.expand(r) for r in rel]
        self._cache = {kind: M}

    def _get(self, kind):
        if kind in self._cache:
            return self._cache[kind]
        allv = [_V1, _I1, _V2, _I2]
        C = sp.Matrix(self._rel).jacobian(allv)

        def col(x):
            return C[:, allv.index(x)] if x.is_Symbol else -C[:, allv.index(-x)]

        dep, ind = _PAIRS[kind]
        Cd = sp.Matrix.hstack(*[col(d) for d in dep])
        Ci = sp.Matrix.hstack(*[col(x) for x in ind])
        if sp.simplify(Cd.det()) == 0:
            self._cache[kind] = None
            return None
        M = -Cd.inv() * Ci
        self._cache[kind] = M.applyfunc(lambda q: _simp_s(q) if q.has(s) else sp.simplify(q))
        return self._cache[kind]

    Z = property(lambda self: self._get("Z"))
    Y = property(lambda self: self._get("Y"))
    h = property(lambda self: self._get("h"))
    g = property(lambda self: self._get("g"))
    T = property(lambda self: self._get("T"))
    ABCD = T

    @property
    def reciprocal(self):
        if self.Z is not None:
            return sp.simplify(self.Z[0, 1] - self.Z[1, 0]) == 0
        return sp.simplify(self.T.det() - 1) == 0

    @property
    def symmetric(self):
        if self.Z is not None:
            return self.reciprocal and sp.simplify(self.Z[0, 0] - self.Z[1, 1]) == 0
        return sp.simplify(self.T[0, 0] - self.T[1, 1]) == 0

    def __add__(self, other):          # series–series
        return TwoPort(Z=self.Z + other.Z)

    def __or__(self, other):           # parallel–parallel
        return TwoPort(Y=self.Y + other.Y)

    def __mul__(self, other):          # cascade
        return TwoPort(T=self.T * other.T)

    def series_parallel(self, other):
        return TwoPort(h=self.h + other.h)

    def parallel_series(self, other):
        return TwoPort(g=self.g + other.g)

    def input_impedance(self, ZL):
        A, B, C, D = self.T
        Z = value(ZL)
        return sp.simplify((A * Z + B) / (C * Z + D))

    def output_impedance(self, Zs):
        A, B, C, D = self.T
        Z = value(Zs)
        return sp.simplify((D * Z + B) / (C * Z + A))

    def voltage_gain(self, ZL):
        A, B, C, D = self.T
        Z = value(ZL)
        return sp.simplify(Z / (A * Z + B))

    def image_impedances(self):
        A, B, C, D = self.T
        return Result(Zi1=sp.simplify(sp.sqrt(A * B / (C * D))), Zi2=sp.simplify(sp.sqrt(D * B / (C * A))))

    @classmethod
    def T_network(cls, Z1, Z2, Z3):
        """T: series Z1, shunt Z3, series Z2."""
        a, b, c = map(value, (Z1, Z2, Z3))
        return cls(Z=sp.Matrix([[a + c, c], [c, b + c]]))

    @classmethod
    def pi_network(cls, Y1, Y2, Y3):
        """π: shunt Y1, series Y3, shunt Y2 (admittances)."""
        a, b, c = map(value, (Y1, Y2, Y3))
        return cls(Y=sp.Matrix([[a + c, -c], [-c, b + c]]))

    def __repr__(self):
        r = Result()
        for k in ("Z", "Y", "h", "g", "T"):
            M = self._get(k)
            r[k if k != "T" else "ABCD"] = M if M is not None else "does not exist"
        r["reciprocal"] = self.reciprocal
        r["symmetric"] = self.symmetric
        return repr(r)


# --------------------------------------------------------------------------- synthesis

def _rat(F):
    F = _circuits_bind_s(value(F)) if not isinstance(F, sp.Basic) else _circuits_bind_s(F)
    return sp.cancel(sp.together(F))


def is_hurwitz(poly):
    """Strict Hurwitz test of a polynomial in s (all roots in the open left half-plane)."""
    P = sp.Poly(_rat(poly), s)
    roots = sp.Poly(P).nroots()
    ok = all(complex(r).real < 0 for r in roots)
    return Result(hurwitz=ok, roots=[fl(r) for r in roots])


def is_positive_real(F):
    """Positive-real test for a driving-point function (real-coefficient rational in s)."""
    F = _rat(F)
    n, d = sp.fraction(F)
    checks = Result()
    checks["coefficients_real_positive"] = all(c >= 0 for c in sp.Poly(n, s).all_coeffs() + sp.Poly(d, s).all_coeffs())
    checks["degree_difference_le_1"] = abs(sp.degree(n, s) - sp.degree(d, s)) <= 1
    poles = sp.roots(sp.Poly(d, s))
    zeros = sp.roots(sp.Poly(n, s))
    lhp = all(complex(sp.N(p)).real <= 1e-12 for p in list(poles) + list(zeros))
    jw = [p for p in poles if abs(complex(sp.N(p)).real) < 1e-12]
    simple = all(poles[p] == 1 for p in jw)
    res_ok = all(complex(sp.N(sp.residue(F, s, p))).real > -1e-12 for p in jw)
    x = sp.Symbol("omega", real=True)
    re_part = sp.simplify(sp.re(sp.expand_complex(F.subs(s, sp.I * x))))
    nr = sp.fraction(sp.together(re_part))[0]
    try:
        neg = [r for r in sp.Poly(sp.expand(nr), x).nroots() if abs(sp.im(r)) < 1e-9]
        rmin = min([float(re_part.subs(x, 0))] + [float(re_part.subs(x, sp.re(r) + 0.5)) for r in neg]
                   + [float(re_part.subs(x, 10 ** k)) for k in range(-3, 4)])
    except (TypeError, ValueError, sp.PolynomialError):
        rmin = 0
    checks["poles_zeros_in_closed_LHP"] = lhp
    checks["jw_poles_simple_positive_residue"] = simple and res_ok
    checks["Re F(jw) >= 0"] = rmin >= -1e-9
    checks["positive_real"] = all(v for k, v in checks.items())
    return checks


def _circuits_classify(term, step):
    """Element for one partial-fraction term of an impedance (step 'Z') or admittance ('Y')."""
    c = term
    num, den = sp.fraction(sp.together(c))
    dd = sp.degree(den, s)
    nd = sp.degree(num, s)
    if dd == 0 and nd == 1:
        k = sp.simplify(c / s)
        return [("L", k, "series")] if step == "Z" else [("C", k, "shunt")]
    if dd == 0 and nd == 0:
        return [("R", c, "series")] if step == "Z" else [("R", 1 / c, "shunt")]
    if dd == 1 and nd == 0 and den.subs(s, 0) == 0:
        k = sp.simplify(c * s)
        return [("C", 1 / k, "series")] if step == "Z" else [("L", 1 / k, "shunt")]
    pd = sp.Poly(den, s)
    if dd == 2 and pd.coeff_monomial(s) == 0 and nd == 1 and sp.Poly(num, s).coeff_monomial(1) == 0:
        a = sp.Poly(num, s).LC() / pd.LC()
        w2 = pd.coeff_monomial(1) / pd.LC()
        if step == "Z":     # a s/(s²+ω²): parallel LC tank
            return [("C", 1 / a, "tank"), ("L", a / w2, "tank")]
        return [("L", 1 / a, "series branch"), ("C", a / w2, "series branch")]
    if dd == 1 and nd == 0:
        a = sp.Poly(num, s).LC() / pd.LC()
        sig = pd.coeff_monomial(1) / pd.LC()
        if step == "Z":     # a/(s+σ): parallel RC
            return [("C", 1 / a, "parallel RC"), ("R", a / sig, "parallel RC")]
        return [("L", 1 / a, "series RL branch"), ("R", sig / a, "series RL branch")]
    if dd == 1 and nd == 1:
        a = sp.Poly(num, s).LC() / pd.LC()
        sig = pd.coeff_monomial(1) / pd.LC()
        rest = sp.simplify(c - a * s / (s + sig))
        if rest == 0:
            if step == "Z":   # a s/(s+σ): parallel RL
                return [("R", a, "parallel RL"), ("L", a / sig, "parallel RL")]
            return [("R", 1 / a, "series RC branch"), ("C", a / sig, "series RC branch")]
    raise ValueError(f"term {c} is not realisable with these canonical forms")


def _foster(F, step):
    F = _rat(F)
    parts = sp.Add.make_args(sp.apart(F, s, full=False))
    grouped = {}
    for p in parts:
        den = sp.fraction(sp.together(p))[1]
        grouped[sp.factor(den)] = grouped.get(sp.factor(den), 0) + p
    rows = []
    for den, term in grouped.items():
        term = sp.simplify(term)
        for kind, val, how in _circuits_classify(term, step):
            rows.append([sp.sstr(term).replace("**", "^"), kind, sp.simplify(val), fl(val), how])
    return Result(expansion=sp.apart(F, s),
                  elements=Table(["term", "element", "value", "≈", "connection"], rows))


def foster1(Z):
    """Foster I: partial fractions of an impedance → series chain of L, C, R and tanks."""
    r = _foster(Z, "Z")
    r["form"] = "Z(s) = k∞ s + k₀/s + Σ 2kᵢ s/(s² + ωᵢ²)  (series connection)"
    return r


def foster2(Y):
    """Foster II: partial fractions of an admittance → parallel branches."""
    r = _foster(Y, "Y")
    r["form"] = "Y(s) = k∞ s + k₀/s + Σ 2kᵢ s/(s² + ωᵢ²)  (parallel connection)"
    return r


def _cauer(F, at):
    F = _rat(F)
    rows = []
    step, k = "Z", 0
    quotients = []
    while F != 0 and k < 20:
        n, d = sp.fraction(F)
        if at == "inf":
            if sp.degree(n, s) > sp.degree(d, s):
                q = sp.limit(F / s, s, sp.oo) * s
            else:
                q = sp.limit(F, s, sp.oo)
        else:
            q0 = sp.limit(F * s, s, 0)
            q = q0 / s if q0 != 0 else sp.limit(F, s, 0)
        q = sp.simplify(q)
        if q == 0:
            F = sp.cancel(1 / F)
            step = "Y" if step == "Z" else "Z"
            continue
        quotients.append(q)
        for kind, val, how in _circuits_classify(q, step):
            rows.append([k + 1, step, sp.sstr(q).replace("**", "^"), kind, sp.simplify(val), fl(val),
                         "series arm" if step == "Z" else "shunt arm"])
        F = sp.cancel(sp.together(F - q))
        if F == 0:
            break
        F = sp.cancel(1 / F)
        step = "Y" if step == "Z" else "Z"
        k += 1
    return Result(continued_fraction=_cf_text(quotients),
                  elements=Table(["step", "removed from", "term", "element", "value", "≈", "position"], rows))


def _cf_text(qs):
    txt = ""
    for q in reversed(qs):
        qs_ = sp.sstr(q).replace("**", "^")
        txt = qs_ if not txt else f"{qs_} + 1/({txt})"
    return txt


def cauer1(Z):
    """Cauer I (ladder): continued fraction about s = ∞ (series L / shunt C for LC networks)."""
    r = _cauer(Z, "inf")
    r["form"] = "repeatedly remove the pole at infinity, invert"
    return r


def cauer2(Z):
    """Cauer II (ladder): continued fraction about s = 0 (series C / shunt L for LC networks)."""
    r = _cauer(Z, "zero")
    r["form"] = "repeatedly remove the pole at s = 0, invert"
    return r


def network_function(H, plot=False, show=True, save=None):
    """Poles, zeros and gain of a network function, with an optional pole–zero plot."""
    H = _rat(H)
    n, d = sp.fraction(H)
    zs, ps = sp.roots(sp.Poly(n, s)), sp.roots(sp.Poly(d, s))
    k = sp.Poly(n, s).LC() / sp.Poly(d, s).LC()
    r = Result(H=sp.factor(H), zeros=_rootlist(zs), poles=_rootlist(ps), gain=k)
    if plot:
        pass  # (import merged)
        TF(H).pzmap(show=show, save=save)
    return r


def _rootlist(rs):
    out = []
    for r_, m in rs.items():
        out += [sp.simplify(r_)] * m
    return out

###############################################################################
# electronics
###############################################################################
# Electronics: diodes and load lines, rectifiers and filters, Zener regulation, BJT/MOSFET bias
# (BJTs solved as netlists with the large-signal model), small-signal and h-parameter amplifiers,
# op-amp stages, oscillators derived from the Barkhausen criterion, power amplifiers, 555 timers,
# feedback, digital logic (Quine–McCluskey with steps, number codes, counter design) and data converters.

# --------------------------------------------------------------------------- diodes

def thermal_voltage(T=300):
    """V_T = kT/q."""
    return fl(const.k_B * float(value(T)) / const.q)


def diode(V=None, I=None, Is="1e-14", n=1, T=300):
    """Shockley equation I = I_s (e^{V/(n V_T)} − 1); give V or I."""
    VT = thermal_voltage(T)
    Is_ = float(value(Is))
    if V is not None:
        Vv = float(value(V))
        Id = Is_ * (math.exp(Vv / (n * VT)) - 1)
        return Result(I=fl(Id), r_d=fl(n * VT / (Id + Is_)), V_T=VT)
    Iv = float(value(I))
    Vd = n * VT * math.log(Iv / Is_ + 1)
    return Result(V=fl(Vd), r_d=fl(n * VT / Iv), V_T=VT)


def diode_circuit(Vs, R, Is="1e-14", n=1, T=300, model="exponential", Von=0.7, plot=False, show=True, save=None):
    """Series source–resistor–diode: operating point by Newton–Raphson on the exponential model
    (lb.numerical), or the constant-drop model; with an optional load-line plot."""
    Vs_, R_ = float(value(Vs)), float(value(R))
    VT = thermal_voltage(T)
    Is_ = float(value(Is))
    if model == "constant":
        Id = max(0.0, (Vs_ - float(value(Von))) / R_)
        return Result(I=fl(Id), V_D=fl(float(value(Von)) if Id > 0 else Vs_), model="constant drop")
    x = sp.Symbol("x")
    f = Vs_ - R_ * Is_ * (sp.exp(x / (n * VT)) - 1) - x
    guess = min(Vs_, n * VT * math.log(max(Vs_, 1e-9) / (R_ * Is_) + 1))   # assumes I ≈ V_s/R
    nr = sf.numerical.newton_raphson(f, guess)
    Vd = float(nr.root)
    Id = (Vs_ - Vd) / R_
    out = Result(V_D=fl(Vd), I=fl(Id), iterations=nr.table)
    if plot:
        vs = np.linspace(0, min(Vs_, Vd * 1.25), 400)
        idl = Is_ * (np.exp(vs / (n * VT)) - 1)
        idl = np.where(idl > 1.6 * Vs_ / R_, np.nan, idl)
        plot_xy(vs, [idl, (Vs_ - vs) / R_], labels=["diode", "load line"], xlabel="V_D (V)", ylabel="I (A)",
                title="Diode load line", show=show, save=save)
    return out


def rectifier(Vm, RL, kind="half", f=50, C=None, Vd=0, Rf=0):
    """Rectifier figures of merit by integrating the output over a period (lb.calculus).

    kind: 'half', 'full' (centre-tap) or 'bridge'. With C: capacitor-filter ripple.
    """
    Vm_, RL_ = value(Vm), value(RL)
    th = sp.Symbol("theta", positive=True)
    Vp = Vm_ - (2 if kind == "bridge" else 1) * value(Vd)
    i_peak = Vp / (RL_ + value(Rf))
    i = i_peak * sp.sin(th)
    if kind == "half":
        Idc = sp.integrate(i, (th, 0, sp.pi)) / (2 * sp.pi)
        Irms = sp.sqrt(sp.integrate(i ** 2, (th, 0, sp.pi)) / (2 * sp.pi))
        PIV = Vm_
        fr = value(f)
    else:
        Idc = sp.integrate(i, (th, 0, sp.pi)) / sp.pi
        Irms = sp.sqrt(sp.integrate(i ** 2, (th, 0, sp.pi)) / sp.pi)
        PIV = 2 * Vm_ if kind == "full" else Vm_
        fr = 2 * value(f)
    Idc, Irms = sp.simplify(Idc), sp.simplify(Irms)
    Vdc = Idc * RL_
    gamma = sp.sqrt((Irms / Idc) ** 2 - 1)
    Pdc = Idc ** 2 * RL_
    Pac = Irms ** 2 * (RL_ + value(Rf))
    out = Result(I_dc=fl(Idc), V_dc=fl(Vdc), I_rms=fl(Irms), ripple_factor=fl(gamma),
                 efficiency_percent=fl(100 * Pdc / Pac), form_factor=fl(Irms / Idc), PIV=fl(PIV),
                 ripple_frequency=fl(fr))
    if kind == "half":
        out["TUF"] = 0.287
    elif kind == "full":
        out["TUF"] = 0.693
    else:
        out["TUF"] = 0.812
    if C is not None:
        Cv = value(C)
        Vr = Vp / (fr * RL_ * Cv)
        out["filter"] = Result(V_ripple_pp=fl(Vr), V_dc=fl(Vp - Vr / 2),
                               ripple_factor=fl(1 / (2 * sp.sqrt(3) * fr * RL_ * Cv)))
    return out


def zener_regulator(Vin, Vz, R=None, RL=None, Iz_min=0, Pz_max=None, IL=None):
    """Shunt Zener regulator: currents for given R/RL, or the allowed series-R range.

    Vin may be a (min, max) pair; give RL (or IL range) to size R.
    """
    Vz_ = value(Vz)
    Vin_ = [value(v) for v in Vin] if isinstance(Vin, (list, tuple)) else [value(Vin)] * 2
    if R is not None and RL is not None:
        R_, RL_ = value(R), value(RL)
        if Vin_[0] * RL_ / (R_ + RL_) < Vz_:
            return Result(regulating=False, V_L=fl(Vin_[0] * RL_ / (R_ + RL_)))
        rows = []
        for v in sorted(set(Vin_)):
            Is = (v - Vz_) / R_
            ILv = Vz_ / RL_
            Iz = Is - ILv
            rows.append([fl(v), fl(Is), fl(ILv), fl(Iz), fl(Iz * Vz_)])
        return Result(regulating=True, V_L=fl(Vz_), table=Table(["V_in", "I_s", "I_L", "I_Z", "P_Z"], rows))
    ILmax = value(IL[1]) if isinstance(IL, (list, tuple)) else (value(IL) if IL is not None else Vz_ / value(RL))
    ILmin = value(IL[0]) if isinstance(IL, (list, tuple)) else ILmax
    Izmax = value(Pz_max) / Vz_ if Pz_max is not None else None
    Rmax = (Vin_[0] - Vz_) / (value(Iz_min) + ILmax)
    out = Result(R_max=fl(Rmax))
    if Izmax is not None:
        out["R_min"] = fl((Vin_[1] - Vz_) / (Izmax + ILmin))
    return out


# --------------------------------------------------------------------------- transistors

def _expand_bjt(netlist, beta_default=100, vbe_default="0.7"):
    lines, devs = [], []
    for ln in netlist.strip().splitlines():
        ln = ln.strip()
        if ln[:1].upper() == "Q":
            toks = ln.split()
            name, c, b, e = toks[:4]
            opts = dict(o.split("=") for o in toks[4:] if "=" in o)
            beta = opts.get("beta", str(beta_default))
            vbe = opts.get("vbe", vbe_default)
            pnp = opts.get("type", "npn").lower() == "pnp"
            ib = f"VBE_{name}"
            if pnp:
                lines += [f"{ib} {e} {b} {vbe}", f"F_{name} {e} {c} {ib} {beta}"]
            else:
                lines += [f"{ib} {b} {e} {vbe}", f"F_{name} {c} {e} {ib} {beta}"]
            devs.append((name, c, b, e, value(beta), pnp))
        elif ln and ln[0] not in "*#":
            lines.append(ln)
    return lines, devs


def bjt_dc(netlist, beta=100, VBE="0.7", VCEsat="0.2"):
    """DC bias of BJT circuits written as netlists with ``Q1 c b e beta=100`` lines.

    Each BJT becomes V_BE + CCCS β·I_B (active model) and the circuit is solved by MNA;
    a transistor found with V_CE < V_CE(sat) is flagged saturated.
    """
    lines, devs = _expand_bjt(netlist, beta, VBE)
    c = Circuit(lines)
    r = c.dc()
    rows = []
    for name, cn, bn, en, b_, pnp in devs:
        IB = r.i(f"VBE_{name}")
        IC = b_ * IB
        VCE = r.v(cn, en) if not pnp else r.v(en, cn)
        region = "active" if VCE > value(VCEsat) and IB > 0 else ("cut-off" if IB <= 0 else "saturation")
        rows.append([name, fl(IB), fl(IC), fl(IC + IB), fl(VCE), region])
    out = Result(transistors=Table(["Q", "I_B", "I_C", "I_E", "V_CE", "region"], rows), nodes=r.nodes)
    return out


def bjt_bias(kind, VCC, RC=0, RE=0, RB=None, R1=None, R2=None, beta=100, VBE=0.7):
    """Classic bias circuits (fixed, emitter, divider, collector-feedback) with stability factor S."""
    b = value(beta)
    vbe = value(VBE)
    VCC_, RC_, RE_ = value(VCC), value(RC), value(RE)
    if kind == "fixed":
        IB = (VCC_ - vbe) / value(RB)
        S = 1 + b
    elif kind == "emitter":
        IB = (VCC_ - vbe) / (value(RB) + (1 + b) * RE_)
        RB_ = value(RB)
        S = (1 + b) * (1 + RB_ / RE_) / (1 + b + RB_ / RE_) if RE_ else 1 + b
    elif kind == "divider":
        R1_, R2_ = value(R1), value(R2)
        VTH = VCC_ * R2_ / (R1_ + R2_)
        RTH = R1_ * R2_ / (R1_ + R2_)
        IB = (VTH - vbe) / (RTH + (1 + b) * RE_)
        S = (1 + b) * (1 + RTH / RE_) / (1 + b + RTH / RE_)
    elif kind == "collector_feedback":
        RB_ = value(RB)
        IB = (VCC_ - vbe) / (RB_ + (1 + b) * (RC_ + RE_))
        S = (1 + b) / (1 + b * (RC_ + RE_) / (RC_ + RE_ + RB_))
    else:
        raise ValueError(kind)
    IC = b * IB
    IE = IB + IC
    VCE = VCC_ - IC * RC_ - IE * RE_ if kind != "collector_feedback" else VCC_ - IE * (RC_ + RE_)
    region = "active" if VCE > 0.2 else "saturation"
    out = Result(I_B=fl(IB), I_C=fl(IC), I_E=fl(IE), V_CE=fl(VCE), region=region, stability_S=fl(S))
    if region == "saturation":
        out["I_C_sat"] = fl((VCC_ - 0.2) / (RC_ + RE_))
    return out


def hybrid_pi(IC, beta=100, VA=None, T=300):
    """Small-signal parameters: g_m = I_C/V_T, r_π = β/g_m, r_o = V_A/I_C."""
    VT = thermal_voltage(T)
    IC_ = float(value(IC))
    gm = IC_ / VT
    out = Result(gm=fl(gm), r_pi=fl(float(value(beta)) / gm), r_e=fl(VT / IC_))
    if VA is not None:
        out["r_o"] = fl(float(value(VA)) / IC_)
    return out


def h_amplifier(hie, hfe, RL, hre=0, hoe=0, Rs=0, config="CE"):
    """Exact h-parameter amplifier analysis (any configuration's h-parameters)."""
    hi, hf, hr, ho = map(value, (hie, hfe, hre, hoe))
    RL_, Rs_ = value(RL), value(Rs)
    AI = -hf / (1 + ho * RL_)
    Ri = hi + hr * AI * RL_
    Av = AI * RL_ / Ri
    Yo = ho - hf * hr / (hi + Rs_)
    out = Result(A_I=fl(AI), R_i=fl(Ri), A_V=fl(Av), Y_o=fl(Yo), R_o=fl(1 / Yo) if Yo != 0 else sp.oo)
    if Rs_:
        out["A_VS"] = fl(Av * Ri / (Ri + Rs_))
    return out


def ce_amplifier(RC, RL=None, beta=100, IC=None, rpi=None, RE=0, RB=None, ro=None, Rs=0):
    """Common-emitter voltage gain, input and output resistance (hybrid-π, optional unbypassed RE)."""
    b = value(beta)
    if rpi is None:
        rpi = hybrid_pi(IC, b).r_pi
    rpi_, RE_ = value(rpi), value(RE)
    Rload = value(RC) if RL is None else value(RC) * value(RL) / (value(RC) + value(RL))
    if ro is not None:
        Rload = Rload * value(ro) / (Rload + value(ro))
    Rin_b = rpi_ + (1 + b) * RE_
    Rin = Rin_b if RB is None else Rin_b * value(RB) / (Rin_b + value(RB))
    Av = -b * Rload / Rin_b
    out = Result(A_v=fl(Av), R_in=fl(Rin), R_out=fl(value(RC)), A_v_dB=fl(20 * sp.log(abs(Av), 10)))
    if Rs:
        out["A_vs"] = fl(Av * Rin / (Rin + value(Rs)))
    return out


def mosfet_bias(VDD, RD, RS=0, R1=None, R2=None, VG=None, Kn="1e-3", Vt=1, lam=0):
    """Enhancement n-MOSFET in saturation: I_D = K_n (V_GS − V_t)² solved with the source resistor."""
    VDD_, RD_, RS_ = value(VDD), value(RD), value(RS)
    K, Vt_ = value(Kn), value(Vt)
    VG_ = value(VG) if VG is not None else VDD_ * value(R2) / (value(R1) + value(R2))
    vgs = sp.Symbol("V_GS", real=True)
    sols = [r for r in sp.solve(sp.Eq((VG_ - vgs) / RS_ if RS_ else 0, K * (vgs - Vt_) ** 2) if RS_ else sp.Eq(vgs, VG_), vgs)
            if r.is_real and r > Vt_]
    VGS = sols[0]
    ID = K * (VGS - Vt_) ** 2
    VDS = VDD_ - ID * (RD_ + RS_)
    region = "saturation" if VDS >= VGS - Vt_ else "triode (recompute with the triode law)"
    return Result(V_G=fl(VG_), V_GS=fl(VGS), I_D=fl(ID), V_DS=fl(VDS), gm=fl(2 * K * (VGS - Vt_)), region=region)


def jfet_bias(IDSS, VP, RS, VG=0, VDD=None, RD=None):
    """Self/divider-biased JFET: Shockley I_D = I_DSS (1 − V_GS/V_P)² with V_GS = V_G − I_D R_S."""
    I0, Vp, RS_, VG_ = map(value, (IDSS, VP, RS, VG))
    ID = sp.Symbol("I_D", positive=True)
    sols = sp.solve(sp.Eq(ID, I0 * (1 - (VG_ - ID * RS_) / Vp) ** 2), ID)
    good = [x for x in sols if x.is_real and 0 < x < I0 and ((VG_ - x * RS_) / Vp) <= 1]
    IDv = good[0]
    VGS = VG_ - IDv * RS_
    out = Result(I_D=fl(IDv), V_GS=fl(VGS), gm=fl(2 * I0 / abs(Vp) * (1 - VGS / Vp)))
    if VDD is not None:
        out["V_DS"] = fl(value(VDD) - IDv * (value(RD) + RS_))
    return out


# --------------------------------------------------------------------------- op-amps

def opamp(kind, **v):
    """Ideal op-amp stages. kind: inverting, noninverting, follower, summing, difference,
    integrator, differentiator, instrumentation, log, antilog.

    ``opamp("inverting", Rf="10k", R1="1k")`` → gain; integrator/differentiator return a TF.
    """
    g = {k: value(x) if not isinstance(x, (list, tuple)) else [value(y) for y in x] for k, x in v.items()}
    if kind == "inverting":
        return Result(gain=-g["Rf"] / g["R1"], R_in=g["R1"])
    if kind == "noninverting":
        return Result(gain=1 + g["Rf"] / g["R1"], R_in=sp.oo)
    if kind == "follower":
        return Result(gain=1)
    if kind == "summing":
        Rf, Rs = g["Rf"], g["R"]
        V = g.get("V", [sp.Symbol(f"V{i + 1}") for i in range(len(Rs))])
        return Result(Vout=sp.simplify(-sum(Rf / r * x for r, x in zip(Rs, V))))
    if kind == "difference":
        R1, R2, R3, R4 = g["R1"], g["R2"], g.get("R3", g["R1"]), g.get("R4", g["R2"])
        V1, V2 = sp.symbols("V1 V2")
        Vo = sp.simplify(-R2 / R1 * V1 + (1 + R2 / R1) * R4 / (R3 + R4) * V2)
        return Result(Vout=Vo, CMRR="∞ when R2/R1 = R4/R3")
    if kind == "integrator":
        H = TF(-1 / (s * g["R"] * g["C"]))
        out = Result(H=H, Vout="−(1/RC)∫ v_in dt")
        if "vin" in v:
            out["vout"] = H.response(v["vin"])
        return out
    if kind == "differentiator":
        H = TF(-s * g["R"] * g["C"])
        out = Result(H=H, Vout="−RC dv_in/dt")
        if "vin" in v:
            x = sf.ex(v["vin"]) if isinstance(v["vin"], str) else v["vin"]
            x = x.xreplace({q: t for q in x.free_symbols if q.name == "t"})
            out["vout"] = sp.simplify(-g["R"] * g["C"] * sp.diff(x, t))
        return out
    if kind == "instrumentation":
        R1, R2, R3, Rg = g["R1"], g["R2"], g["R3"], g["Rg"]
        return Result(gain=sp.simplify((1 + 2 * R1 / Rg) * R3 / R2))
    if kind == "log":
        return Result(Vout="−V_T ln(v_in/(R I_s))")
    if kind == "antilog":
        return Result(Vout="−R I_s e^{v_in/V_T}")
    raise ValueError(kind)


def opamp_specs(A0=None, f_unity=None, gain=None, SR=None, Vp=None, f=None, CMRR=None, Ad=None, Acm=None):
    """Gain-bandwidth, closed-loop bandwidth, slew-rate limited full-power bandwidth, CMRR."""
    out = Result()
    if f_unity is not None and gain is not None:
        out["closed_loop_bandwidth"] = fl(value(f_unity) / value(gain))
    if SR is not None and Vp is not None:
        out["full_power_bandwidth"] = fl(value(SR) / (2 * sp.pi * value(Vp)))
    if SR is not None and f is not None:
        out["max_undistorted_Vp"] = fl(value(SR) / (2 * sp.pi * value(f)))
    if Ad is not None and Acm is not None:
        out["CMRR"] = fl(value(Ad) / value(Acm))
        out["CMRR_dB"] = fl(20 * sp.log(value(Ad) / value(Acm), 10))
    return out


# --------------------------------------------------------------------------- oscillators

def _barkhausen(netlist, out, src):
    H = Circuit(netlist).transfer(out, src).expr
    x = sp.Symbol("omega", positive=True)
    Hj = sp.expand_complex(sp.together(H.subs(s, sp.I * x)))
    num, den = sp.fraction(sp.together(Hj))
    # phase of β(jω) is 0 or 180° where Im β = 0
    im = sp.im(sp.expand_complex(num * sp.conjugate(den)))
    ws = [r for r in sp.solve(sp.numer(sp.together(im)), x) if r.is_positive]
    w0 = ws[0]
    beta = sp.simplify(H.subs(s, sp.I * w0))
    return H, w0, beta


def phase_shift_oscillator(R="R", C="C"):
    """RC phase-shift oscillator: β(s) of the 3-section ladder from a netlist, then Barkhausen
    → ω₀ = 1/(√6 RC), |β| = 1/29 so the amplifier needs |A| ≥ 29."""
    net = f"""
    V1 in 0 1
    C1 in 1 {C}
    R1 1 0 {R}
    C2 1 2 {C}
    R2 2 0 {R}
    C3 2 3 {C}
    R3 3 0 {R}
    """
    H, w0, beta = _barkhausen(net, "V(3)", "V1")
    return Result(beta=sp.factor(H), omega0=w0, f0=sp.simplify(w0 / (2 * sp.pi)), beta_at_f0=beta,
                  required_gain=sp.simplify(-1 / beta))


def wien_oscillator(R="R", C="C"):
    """Wien-bridge oscillator: series RC + parallel RC feedback → ω₀ = 1/RC, β = 1/3, A ≥ 3."""
    net = f"""
    V1 in 0 1
    R1 in 1 {R}
    C1 1 2 {C}
    R2 2 0 {R}
    C2 2 0 {C}
    """
    H, w0, beta = _barkhausen(net, "V(2)", "V1")
    return Result(beta=sp.factor(H), omega0=w0, f0=sp.simplify(w0 / (2 * sp.pi)), beta_at_f0=beta,
                  required_gain=sp.simplify(1 / beta))


def lc_oscillator(kind, L=None, C=None, L1=None, L2=None, C1=None, C2=None, M=0):
    """Colpitts / Hartley / Clapp frequency and the feedback-ratio gain condition."""
    if kind == "colpitts":
        c1, c2 = value(C1), value(C2)
        Ceq = c1 * c2 / (c1 + c2)
        f0 = 1 / (2 * sp.pi * sp.sqrt(value(L) * Ceq))
        return Result(f0=fl(f0), C_eq=fl(Ceq), min_gain=fl(c2 / c1))
    if kind == "hartley":
        l1, l2 = value(L1), value(L2)
        Leq = l1 + l2 + 2 * value(M)
        f0 = 1 / (2 * sp.pi * sp.sqrt(Leq * value(C)))
        return Result(f0=fl(f0), L_eq=fl(Leq), min_gain=fl((l1 + value(M)) / (l2 + value(M))))
    if kind == "clapp":
        c1, c2, c3 = value(C1), value(C2), value(C)
        Ceq = 1 / (1 / c1 + 1 / c2 + 1 / c3)
        return Result(f0=fl(1 / (2 * sp.pi * sp.sqrt(value(L) * Ceq))), C_eq=fl(Ceq))
    raise ValueError(kind)


def _electronics_crystal(L, C, Cm, R=0):
    """Quartz crystal: series and parallel resonant frequencies."""
    L_, C_, Cm_ = map(value, (L, C, Cm))
    fs = 1 / (2 * sp.pi * sp.sqrt(L_ * C_))
    fp = 1 / (2 * sp.pi * sp.sqrt(L_ * C_ * Cm_ / (C_ + Cm_)))
    out = Result(f_series=fl(fs), f_parallel=fl(fp))
    if R:
        out["Q"] = fl(2 * sp.pi * fs * L_ / value(R))
    return out


# --------------------------------------------------------------------------- power amps, timers, feedback

def power_amplifier(kind, VCC, RL=None, Vp=None, n=None):
    """Efficiency by integrating supply and load power over a cycle.

    kind: 'A' (series-fed resistive load), 'A_transformer', 'B' (push-pull), 'AB' ≈ B.
    """
    VCC_ = value(VCC)
    th = sp.Symbol("theta", positive=True)
    Vp_ = value(Vp) if Vp is not None else None
    if kind == "A":
        RL_ = value(RL)
        Vp_ = Vp_ if Vp_ is not None else VCC_ / 2
        ICQ = VCC_ / (2 * RL_)
        Pin = VCC_ * ICQ
        Pout = Vp_ ** 2 / (2 * RL_)
    elif kind == "A_transformer":
        RL_ = value(RL) * (value(n) ** 2 if n else 1)
        Vp_ = Vp_ if Vp_ is not None else VCC_
        ICQ = VCC_ / RL_
        Pin = VCC_ * ICQ
        Pout = Vp_ ** 2 / (2 * RL_)
    elif kind in ("B", "AB"):
        RL_ = value(RL)
        Vp_ = Vp_ if Vp_ is not None else VCC_
        Ip = Vp_ / RL_
        Pin = 2 * VCC_ * sp.integrate(Ip * sp.sin(th), (th, 0, sp.pi)) / (2 * sp.pi)
        Pout = Vp_ ** 2 / (2 * RL_)
        Pd_max = 2 * VCC_ ** 2 / (sp.pi ** 2 * RL_)
    else:
        raise ValueError(kind)
    out = Result(P_in=fl(Pin), P_out=fl(Pout), efficiency_percent=fl(100 * Pout / Pin), P_dissipated=fl(Pin - Pout))
    if kind in ("B", "AB"):
        out["max_dissipation_total"] = fl(Pd_max)
        out["max_efficiency_percent"] = fl(100 * sp.pi / 4)
    return out


def timer555(mode="astable", RA=None, RB=None, C=None, R=None):
    """555 timer: astable f, duty cycle; monostable pulse width."""
    if mode == "astable":
        RA_, RB_, C_ = map(value, (RA, RB, C))
        th = sp.log(2) * (RA_ + RB_) * C_
        tl = sp.log(2) * RB_ * C_
        return Result(t_high=fl(th), t_low=fl(tl), period=fl(th + tl), f=fl(1 / (th + tl)),
                      duty_percent=fl(100 * th / (th + tl)))
    R_, C_ = value(R), value(C)
    return Result(pulse_width=fl(sp.log(3) * R_ * C_))


def feedback_amp(A, beta, f_H=None, f_L=None, topology=None):
    """Negative feedback: A_f = A/(1 + Aβ), desensitivity, bandwidth and impedance changes."""
    A_, b = value(A), value(beta)
    D = 1 + A_ * b
    out = Result(A_f=fl(A_ / D), desensitivity=fl(D), loop_gain=fl(A_ * b), D_dB=fl(20 * sp.log(D, 10)))
    if f_H is not None:
        out["f_H_feedback"] = fl(value(f_H) * D)
    if f_L is not None:
        out["f_L_feedback"] = fl(value(f_L) / D)
    effects = {"voltage-series": ("R_i × D", "R_o / D"), "voltage-shunt": ("R_i / D", "R_o / D"),
               "current-series": ("R_i × D", "R_o × D"), "current-shunt": ("R_i / D", "R_o × D")}
    if topology:
        out["R_in"], out["R_out"] = effects[topology]
    return out


def cutoff(R, C):
    """RC corner f = 1/(2πRC) (coupling/bypass capacitors, Miller poles)."""
    return fl(1 / (2 * sp.pi * value(R) * value(C)))


def _electronics_miller(C, gain):
    """Miller capacitances: C_in = C(1 − A_v), C_out = C(1 − 1/A_v)."""
    C_, A = value(C), value(gain)
    return Result(C_in=fl(C_ * (1 - A)), C_out=fl(C_ * (1 - 1 / A)))


# --------------------------------------------------------------------------- digital logic

def _bits(n, k):
    return format(n, f"0{k}b")


def quine_mccluskey(minterms, nvars=None, dont_cares=(), names=None):
    """Minimal sum of products with all the Quine–McCluskey steps: grouping by number of 1s,
    combining rounds, prime implicants, the PI chart and essential prime implicants."""
    mins = sorted(set(minterms))
    dc = sorted(set(dont_cares))
    k = nvars or max(1, max(mins + dc + [1]).bit_length())
    names = names or list("ABCDEFGH"[:k])
    terms = {(_bits(m, k),): None for m in mins + dc}
    cur = {_bits(m, k): {m} for m in mins + dc}
    rounds = []
    primes = {}
    rnd = 0
    while cur:
        groups = {}
        for imp, cov in cur.items():
            groups.setdefault(imp.count("1"), []).append(imp)
        rnd += 1
        rounds += [[rnd, g, imp, ",".join(map(str, sorted(cur[imp])))] for g in sorted(groups) for imp in sorted(groups[g])]
        nxt, used = {}, set()
        for g in sorted(groups):
            for a in groups.get(g, []):
                for b in groups.get(g + 1, []):
                    diff = [i for i in range(k) if a[i] != b[i]]
                    if len(diff) == 1 and "-" not in (a[diff[0]], b[diff[0]]):
                        c = a[:diff[0]] + "-" + a[diff[0] + 1:]
                        nxt[c] = cur[a] | cur[b]
                        used |= {a, b}
        for imp, cov in cur.items():
            if imp not in used:
                primes[imp] = cov
        cur = nxt
    # prime implicant chart (minterms only)
    chart = Table(["PI", "term"] + [str(m) for m in mins],
                  [[p, _term(p, names)] + ["×" if m in cov else "" for m in mins] for p, cov in primes.items()])
    essential = []
    for m in mins:
        cov = [p for p, c in primes.items() if m in c]
        if len(cov) == 1 and cov[0] not in essential:
            essential.append(cov[0])
    covered = set().union(*(primes[p] for p in essential)) if essential else set()
    left = [m for m in mins if m not in covered]
    chosen = list(essential)
    if left:   # Petrick: smallest set of remaining PIs covering the rest
        cand = [p for p in primes if p not in essential]
        best = None
        for r in range(1, len(cand) + 1):
            for combo in itertools.combinations(cand, r):
                if set(left) <= set().union(*(primes[p] for p in combo)):
                    cost = sum(len(p) - p.count("-") for p in combo)
                    if best is None or cost < best[0]:
                        best = (cost, combo)
            if best:
                break
        chosen += list(best[1])
    sop = " + ".join(_term(p, names) for p in chosen) or "0"
    return Result(rounds=Table(["round", "ones", "implicant", "covers"], rounds), prime_implicants=[_term(p, names) for p in primes], chart=chart,
                  essential=[_term(p, names) for p in essential], minimal_SOP=sop)


def _term(p, names):
    lits = [(n if b == "1" else n + "'") for n, b in zip(names, p) if b != "-"]
    return "".join(lits) or "1"


def kmap(minterms, nvars=None, dont_cares=(), names=None, pos=False, plot=False, show=True, save=None):
    """Karnaugh-map minimisation (via Quine–McCluskey); pos=True gives the minimal POS."""
    k = nvars or max(1, max(list(minterms) + list(dont_cares) + [1]).bit_length())
    names = names or list("ABCDEFGH"[:k])
    if pos:
        zeros = [m for m in range(2 ** k) if m not in minterms and m not in dont_cares]
        r = quine_mccluskey(zeros, k, dont_cares, names)
        terms = r.minimal_SOP.split(" + ")
        pos_ = "".join("(" + " + ".join(_neg_lit(l) for l in _lits(tm)) + ")" for tm in terms)
        out = Result(minimal_POS=pos_)
    else:
        r = quine_mccluskey(minterms, k, dont_cares, names)
        out = Result(minimal_SOP=r.minimal_SOP, essential=r.essential)
    if plot and k in (2, 3, 4):
        _draw_kmap(minterms, dont_cares, k, names, show, save)
    return out


def _lits(term):
    return re.findall(r"[A-Z]'?", term)


def _neg_lit(l):
    return l[0] if l.endswith("'") else l + "'"


def _draw_kmap(mins, dcs, k, names, show, save):
    plt = _plt()
    gray = [0, 1, 3, 2]
    rb = {2: 1, 3: 1, 4: 2}[k]
    cb = k - rb
    rows = gray[: 2 ** rb]
    cols = gray[: 2 ** cb]
    fig, ax = plt.subplots(figsize=(1.1 * len(cols) + 1.2, 1.0 * len(rows) + 1.2))
    for i, r in enumerate(rows):
        for j, c in enumerate(cols):
            m = (r << cb) | c
            v = "1" if m in mins else "X" if m in dcs else "0"
            ax.add_patch(plt.Rectangle((j, -i - 1), 1, 1, fill=v == "1", color="#cfe2fb" if v == "1" else "white",
                                       ec=INK_2, lw=0.8))
            ax.text(j + 0.5, -i - 0.5, v, ha="center", va="center", fontsize=13)
            ax.text(j + 0.92, -i - 0.92, str(m), ha="right", va="bottom", fontsize=7, color=INK_2)
    for j, c in enumerate(cols):
        ax.text(j + 0.5, 0.25, _bits(c, cb), ha="center", fontsize=9, color=INK_2)
    for i, r in enumerate(rows):
        ax.text(-0.25, -i - 0.5, _bits(r, rb), ha="right", va="center", fontsize=9, color=INK_2)
    ax.text(-0.25, 0.25, "".join(names[:rb]) + "\\" + "".join(names[rb:]), ha="right", fontsize=9, color=INK_2)
    ax.set_xlim(-1, len(cols))
    ax.set_ylim(-len(rows), 0.8)
    ax.axis("off")
    return _finish(fig, ax, "Karnaugh map", None, show, save)


def convert(number, from_base=10, to_base=2, frac_digits=8):
    """Base conversion (including fractions): ``convert("10110.101", 2, 10)``."""
    s_ = str(number).strip().lower()
    neg = s_.startswith("-")
    s_ = s_.lstrip("-")
    ip, _, fp = s_.partition(".")
    val = sp.Integer(int(ip or "0", from_base))
    for i, ch in enumerate(fp):
        val += sp.Rational(int(ch, from_base), from_base ** (i + 1))
    ipart = int(sp.floor(val))
    frac = val - ipart
    digits = "0123456789abcdefghijklmnopqrstuvwxyz"
    out = ""
    n = ipart
    while n:
        out = digits[n % to_base] + out
        n //= to_base
    out = out or "0"
    if frac:
        out += "."
        for _ in range(frac_digits):
            frac *= to_base
            d = int(sp.floor(frac))
            out += digits[d]
            frac -= d
            if frac == 0:
                break
    return ("-" if neg else "") + out.upper()


def twos_complement(n, bits=8):
    """Two's-complement bit pattern of an integer (or value of a bit pattern if a string)."""
    if isinstance(n, str):
        v = int(n, 2)
        return v - (1 << len(n)) if n[0] == "1" else v
    return format(n & ((1 << bits) - 1), f"0{bits}b")


def gray(n, bits=None, decode=False):
    """Binary ↔ Gray code."""
    if decode:
        g = int(n, 2) if isinstance(n, str) else n
        b = 0
        while g:
            b ^= g
            g >>= 1
        return format(b, f"0{bits or 1}b")
    v = int(n, 2) if isinstance(n, str) else n
    return format(v ^ (v >> 1), f"0{bits or max(1, v.bit_length())}b")


def bcd(n):
    """Decimal → 8421 BCD."""
    return " ".join(format(int(d), "04b") for d in str(n))


def hamming(data=None, received=None, parity="even"):
    """Hamming code: encode data bits, or locate and correct a single-bit error in a codeword."""
    if data is not None:
        d = [int(b) for b in str(data)]
        m = len(d)
        r = 0
        while 2 ** r < m + r + 1:
            r += 1
        n = m + r
        code = [0] * (n + 1)
        it = iter(d)
        for i in range(1, n + 1):
            if i & (i - 1):
                code[i] = next(it)
        for p in range(r):
            pos = 1 << p
            x = sum(code[i] for i in range(1, n + 1) if i & pos and i != pos) % 2
            code[pos] = x if parity == "even" else 1 - x
        return Result(codeword="".join(map(str, code[1:])), parity_bits=r,
                      positions="parity at " + ", ".join(str(1 << p) for p in range(r)))
    c = [0] + [int(b) for b in str(received)]
    n = len(c) - 1
    syn = 0
    p = 0
    while (1 << p) <= n:
        pos = 1 << p
        x = sum(c[i] for i in range(1, n + 1) if i & pos) % 2
        if (x != 0) if parity == "even" else (x != 1):
            syn |= pos
        p += 1
    fixed = c[:]
    if syn and syn <= n:
        fixed[syn] ^= 1
    return Result(syndrome=syn, error_position=syn or None, corrected="".join(map(str, fixed[1:])))


_EXCITE = {
    "JK": lambda q, n: (("1" if n else "0") if not q else "X", "X" if not q else ("0" if n else "1")),
    "D": lambda q, n: (str(n),),
    "T": lambda q, n: (str(q ^ n),),
    "SR": lambda q, n: (("1", "0") if (not q and n) else ("0", "1") if (q and not n) else ("0", "X") if not q else ("X", "0")),
}
_INPUTS = {"JK": ("J", "K"), "D": ("D",), "T": ("T",), "SR": ("S", "R")}


def counter_design(sequence, ff="JK", bits=None):
    """Synchronous counter for a state sequence: excitation table and minimised flip-flop inputs
    (unused states as don't-cares)."""
    seq = list(sequence)
    k = bits or max(1, max(seq).bit_length())
    names = [f"Q{k - 1 - i}" for i in range(k)]
    nxt = {a: b for a, b in zip(seq, seq[1:] + seq[:1])}
    unused = [m for m in range(2 ** k) if m not in nxt]
    rows = []
    eqs = Result()
    cols = {}
    for st in range(2 ** k):
        if st not in nxt:
            continue
        ns = nxt[st]
        row = [_bits(st, k), _bits(ns, k)]
        for b in range(k):
            q = (st >> (k - 1 - b)) & 1
            n = (ns >> (k - 1 - b)) & 1
            ex_ = _EXCITE[ff](q, n)
            for inp, val in zip(_INPUTS[ff], ex_):
                cols.setdefault(f"{inp}{k - 1 - b}", {})[st] = val
                row.append(val)
        rows.append(row)
    header = ["present", "next"] + [f"{inp}{k - 1 - b}" for b in range(k) for inp in _INPUTS[ff]]
    for name, colmap in cols.items():
        ones = [m for m, v in colmap.items() if v == "1"]
        dcs = [m for m, v in colmap.items() if v == "X"] + unused
        eqs[name] = quine_mccluskey(ones, k, dcs, names).minimal_SOP if ones else "0"
    return Result(excitation=Table(header, rows), inputs=eqs, unused_states=unused or None)


def adc_dac(bits, Vref, code=None, Vin=None, fs=None):
    """Resolution, LSB, quantisation error, ideal SNR = 6.02N + 1.76 dB; DAC output for a code,
    ADC code for an input."""
    N = int(bits)
    Vr = value(Vref)
    lsb = Vr / 2 ** N
    out = Result(levels=2 ** N, LSB=fl(lsb), resolution_percent=fl(100 / (2 ** N - 1)),
                 max_quantisation_error=fl(lsb / 2), SNR_dB=fl(6.02 * N + 1.76))
    if code is not None:
        c = int(code, 2) if isinstance(code, str) else int(code)
        out["V_out"] = fl(c * lsb)
    if Vin is not None:
        c = int(sp.floor(value(Vin) / lsb))
        out["code"] = format(min(c, 2 ** N - 1), f"0{N}b")
    if fs is not None:
        out["bit_rate"] = fl(N * value(fs))
    return out


def r2r_dac(bits, Vref, code, Rf=None, R=None):
    """R-2R ladder (inverting summer): V_o = −V_ref (R_f/R) Σ bᵢ/2^{i+1}."""
    b = [int(c) for c in str(code)]
    ratio = value(Rf) / value(R) if Rf is not None else 1
    Vo = -value(Vref) * ratio * sum(bi * sp.Rational(1, 2 ** (i + 1)) for i, bi in enumerate(b))
    return Result(V_out=Vo, V_out_value=fl(Vo))

###############################################################################
# signals
###############################################################################
# Signals & systems, DSP and communications: energy/power, system properties, convolution
# (continuous and discrete), Fourier series/transform, sampling and aliasing, z-domain systems,
# DFT/FFT with steps, FIR window and IIR (Butterworth/Chebyshev, bilinear, impulse invariance)
# design, AM/FM/PCM, digital-modulation error rates, information theory, noise, antennas
# and wireless link budgets.

_signals_n = sp.Symbol("n", integer=True)
z = sp.Symbol("z")
om = sp.Symbol("omega", real=True)


_STEP = {"u": sp.Heaviside, "delta": sp.DiracDelta}
tr = sp.Symbol("t", real=True)      # two-sided time for signal analysis


def _t(e, real=False):
    e = sf.ex(e, ("t",), extra=_STEP) if isinstance(e, str) else sp.sympify(e)
    return e.xreplace({q: tr if real else t for q in e.free_symbols if q.name == "t"})


def _n(e):
    e = sf.ex(e.replace("[", "(").replace("]", ")"), ("n",), extra=_STEP) if isinstance(e, str) else sp.sympify(e)
    return e.xreplace({q: _signals_n for q in e.free_symbols if q.name == "n"})


def _z(e):
    e = sf.ex(e, ("z",)) if isinstance(e, str) else sp.sympify(e)
    return e.xreplace({q: z for q in e.free_symbols if q.name == "z"})


# --------------------------------------------------------------------------- signals

def energy_power(x, discrete=False):
    """Energy E = ∫|x|² and power P = lim (1/2T)∫|x|² → energy signal, power signal or neither."""
    T = sp.Symbol("T", positive=True)
    N = sp.Symbol("N", positive=True, integer=True)
    if discrete:
        xx = _n(x)
        E = sp.summation(sp.Abs(xx) ** 2, (_signals_n, -sp.oo, sp.oo))
        P = sp.limit(sp.summation(sp.Abs(xx) ** 2, (_signals_n, -N, N)) / (2 * N + 1), N, sp.oo)
    else:
        xx = _t(x, real=True)
        sq = sp.expand(xx * sp.conjugate(xx)).replace(lambda q: isinstance(q, sp.Pow) and isinstance(q.base, sp.Heaviside), lambda q: q.base)
        E = sp.integrate(sq, (tr, -sp.oo, sp.oo))
        P = sp.limit(sp.integrate(sq, (tr, -T, T)) / (2 * T), T, sp.oo)
    E, P = sp.simplify(E), sp.simplify(P)
    kind = "energy signal" if E.is_finite and E != 0 else "power signal" if (P.is_finite and P != 0) else "neither"
    return Result(energy=E, power=P, kind=kind)


def system_properties(rule):
    """Linearity, time invariance, causality and memory of y = T{x}, checked symbolically.

    ``system_properties("y(t) = t x(t)")``, ``system_properties("y[n] = x[n] + x[n-1]")``.
    """
    discrete = "[" in rule
    rhs = rule.split("=", 1)[1]
    var = _signals_n if discrete else sp.Symbol("t", real=True)
    vname = "n" if discrete else "t"
    txt = rhs.replace("[", "(").replace("]", ")") if discrete else rhs
    e = sf.ex(txt, (vname,), functions=("x",))
    e = e.xreplace({q: var for q in e.free_symbols if q.name == vname})
    X = sp.Function("x")
    a, b, t0 = sp.symbols("a b t_0", real=True)
    x1, x2 = sp.Function("x1"), sp.Function("x2")

    def apply(f):
        return e.replace(X, f)

    lin = sp.simplify(apply(sp.Lambda(var, a * x1(var) + b * x2(var))) - a * apply(x1) - b * apply(x2)) == 0
    shifted_in = apply(sp.Lambda(var, X(var - t0)))
    shifted_out = e.subs(var, var - t0)
    ti = sp.simplify(shifted_in - shifted_out) == 0
    args = [c.args[0] for c in e.atoms(sp.Function) if c.func == X]
    causal = all(_never_future(arg, var) for arg in args)
    memoryless = all(sp.simplify(arg - var) == 0 for arg in args)
    return Result(system=rule, linear=lin, time_invariant=ti, causal=causal, memoryless=memoryless,
                  note="stability needs the impulse response: use stability(h)")


def _never_future(arg, var):
    d = sp.simplify(arg - var)
    if not d.has(var):
        return bool(d <= 0)
    return False


def stability(h, discrete=False):
    """BIBO stability: ∫|h(t)| dt (or Σ|h[n]|) finite."""
    if discrete:
        hh = _n(h)
        S = sp.summation(sp.Abs(hh), (_signals_n, -sp.oo, sp.oo))
    else:
        hh = _t(h, real=True)
        S = sp.integrate(sp.Abs(hh), (tr, -sp.oo, sp.oo))
    S = sp.simplify(S)
    return Result(absolute_sum=S, BIBO_stable=bool(S.is_finite))


def convolve(x, h):
    """Continuous convolution y(t) = ∫ x(τ) h(t − τ) dτ for signals written with u(t) steps."""
    X, H = _t(x, real=True), _t(h, real=True)

    def start(e):
        roots = [sp.solve(hv.args[0], tr)[0] for hv in e.atoms(sp.Heaviside)]
        if not roots:
            raise ValueError("write both signals with unit steps u(t − a) so their start is known")
        return min(roots)

    ax, ah = start(X), start(H)
    Xc = sp.expand(X.subs(tr, tr + ax)).xreplace({tr: t})     # both now start at t = 0
    Hc = sp.expand(H.subs(tr, tr + ah)).xreplace({tr: t})
    Ys = sf.transforms.laplace(Xc) * sf.transforms.laplace(Hc)
    yc = sf.transforms.inverse_laplace(Ys)
    yc = yc.xreplace({q: tr for q in yc.free_symbols if q.name == "t"}) * sp.Heaviside(tr)
    y = sp.simplify(yc.subs(tr, tr - ax - ah))
    return Result(y=y, starts_at=ax + ah, method="Laplace: Y(s) = X(s)H(s) (signals shifted to start at 0)")


def convolve_discrete(x, h, nx0=0, nh0=0, circular=None):
    """Discrete (linear) convolution with the sliding table, or N-point circular convolution."""
    xv = [value(v) for v in x]
    hv = [value(v) for v in h]
    if circular:
        N = int(circular)
        xv += [0] * (N - len(xv))
        hv += [0] * (N - len(hv))
        Hm = sp.Matrix(N, N, lambda i, k: hv[(i - k) % N])
        y = list(Hm * sp.Matrix(xv))
        return Result(matrix_method=Hm, y=y)
    L = len(xv) + len(hv) - 1
    y = [sum(xv[k] * hv[m - k] for k in range(len(xv)) if 0 <= m - k < len(hv)) for m in range(L)]
    tab = Table(["n", "y[n]", "terms"], [[nx0 + nh0 + m, y[m], " + ".join(f"x[{nx0 + k}]h[{nh0 + m - k}]"
                                                                          for k in range(len(xv)) if 0 <= m - k < len(hv))]
                                          for m in range(L)])
    return Result(y=y, starts_at=nx0 + nh0, table=tab)


def fourier_series(x, period, terms=5, plot=False):
    """Trigonometric and exponential Fourier series of a periodic signal (lb.transforms)."""
    T = value(period)
    r = sf.transforms.fourier_series(x if isinstance(x, (str, list)) else sp.sstr(x), (-T / 2, T / 2) if not isinstance(x, list) else (0, T),
                                     terms=terms, var="t")
    k = sp.Symbol("k", integer=True)
    w0 = 2 * sp.pi / T
    out = Result(omega0=w0, a0=r["a0"], an=r["an"], bn=r["bn"], series=r["series"])
    out["cn"] = sp.simplify((r["an"].subs(sp.Symbol("n", positive=True, integer=True), k) if hasattr(r["an"], "subs") else r["an"]) / 2)
    if plot:
        r["plot"]()
    return out


def fourier_transform(x, inverse=False):
    """X(ω) = ∫ x(t) e^{−jωt} dt (lb.transforms, engineering convention)."""
    if inverse:
        return sf.transforms.inverse_fourier_transform(x, var="omega")
    return sf.transforms.fourier_transform(x, var="t", s="omega")


def sampling(freqs, fs=None):
    """Nyquist rate of a band-limited signal and the apparent (aliased) frequencies at f_s."""
    fs_list = [float(value(f)) for f in (freqs if isinstance(freqs, (list, tuple)) else [freqs])]
    fmax = max(fs_list)
    out = Result(f_max=fl(fmax), nyquist_rate=fl(2 * fmax), nyquist_interval=fl(1 / (2 * fmax)))
    if fs is not None:
        Fs = float(value(fs))
        rows = []
        for f in fs_list:
            fa = abs(f - Fs * round(f / Fs))
            rows.append([fl(f), fl(fa), "aliased" if abs(fa - f) > 1e-9 else "ok"])
        out["at_fs"] = Table(["f", "appears at", ""], rows)
        out["adequate"] = Fs >= 2 * fmax
    return out


# --------------------------------------------------------------------------- z-domain

def difference_equation(eq):
    """H(z) from a difference equation, poles/zeros, stability, impulse response (inverse z)."""
    lhs, rhs = eq.replace("[", "(").replace("]", ")").split("=")
    Y, X = sp.Function("y"), sp.Function("x")
    full = sf.ex(lhs, ("n",), functions=("y", "x")) - sf.ex(rhs, ("n",), functions=("y", "x"))
    full = full.xreplace({q: _signals_n for q in full.free_symbols if q.name == "n"})
    Yz, Xz = sp.symbols("Y X")
    repl = {}
    for f in full.atoms(sp.Function):
        k = sp.simplify(_signals_n - f.args[0])
        if f.func.__name__ == "y":
            repl[f] = Yz * z ** (-k)
        elif f.func.__name__ == "x":
            repl[f] = Xz * z ** (-k)
    eqz = sp.expand(full.xreplace(repl))
    H = sp.simplify(sp.solve(eqz, Yz)[0] / Xz)
    H = sp.factor(sp.nsimplify(H))
    return z_system(H)


def z_system(H):
    """Poles, zeros, ROC/stability, impulse and step responses of H(z)."""
    H = _z(H) if isinstance(H, str) else H
    num, den = sp.fraction(sp.together(H))
    zs = _roots(num)
    ps = _roots(den)
    stable = all(abs(complex(sp.N(p))) < 1 for p in ps)
    h = sf.transforms.inverse_z(sp.sstr(H))
    out = Result(H=H, zeros=zs, poles=ps, stable=stable, ROC=f"|z| > {fl(max([abs(complex(sp.N(p))) for p in ps] + [0]))} (causal)",
                 impulse_response=h["f_n"])
    nsym = next(iter(h["f_n"].free_symbols), None)
    if "f_0" in h and nsym is not None and sp.simplify(h["f_0"] - h["f_n"].subs(nsym, 0)) != 0:
        out["h0"] = h["f_0"]
    return out


def _roots(p):
    p = sp.Poly(sp.expand(p), z) if sp.expand(p).has(z) else None
    if p is None or p.degree() == 0:
        return []
    rs = sp.roots(p)
    if sum(rs.values()) < p.degree():
        return [fl(r) for r in p.nroots()]
    out = []
    for r, m in rs.items():
        out += [r] * m
    return out


def freq_response_z(H, plot=True, show=True, save=None, title=None):
    """H(e^{jω}) magnitude and phase over 0 ≤ ω ≤ π."""
    H = _z(H) if isinstance(H, str) else H
    f = sp.lambdify(z, H, "numpy")
    ws = np.linspace(1e-4, np.pi, 1024)
    Hw = f(np.exp(1j * ws))
    if plot:
        plt = _plt()
        fig, (a1, a2) = plt.subplots(2, 1, figsize=(7, 5.4), sharex=True)
        a1.plot(ws / np.pi, 20 * np.log10(np.abs(Hw) + 1e-300), color=ACCENT, lw=2)
        a2.plot(ws / np.pi, np.degrees(np.unwrap(np.angle(Hw))), color=ACCENT, lw=2)
        a1.set_ylabel("|H| (dB)")
        a2.set_ylabel("phase (°)")
        a2.set_xlabel("ω / π")
        _style(a1)
        _style(a2)
        a1.set_title(title or "Frequency response", color=INK, fontsize=11, pad=12)
        fig.tight_layout()
        if save:
            fig.savefig(save, dpi=150, bbox_inches="tight")
        if show:
            plt.show()
    return Result(dc_gain=fl(abs(Hw[0])), nyquist_gain=fl(abs(Hw[-1])))


# --------------------------------------------------------------------------- DFT / FFT

def dft(x, inverse=False):
    """N-point DFT (or IDFT) by the definition, exact, with the twiddle matrix."""
    xv = [value(v) for v in x]
    N = len(xv)
    sgn = 1 if inverse else -1
    W = sp.Matrix(N, N, lambda k, m: sp.exp(sgn * 2 * sp.pi * sp.I * k * m / N))
    X = (W * sp.Matrix(xv)) / (N if inverse else 1)
    X = [sp.nsimplify(sp.simplify(sp.expand_complex(v))) for v in X]
    tab = Table(["k", "X[k]" if not inverse else "x[n]", "|·|", "angle (°)"],
                [[k, v, fl(sp.Abs(v)), fl(sp.arg(v) * 180 / sp.pi) if v != 0 else 0] for k, v in enumerate(X)])
    return Result(X=X, table=tab, W=W.applyfunc(lambda q: sp.nsimplify(sp.expand_complex(q))))


def fft(x, steps=True):
    """Radix-2 decimation-in-time FFT: bit-reversed input and every butterfly stage."""
    xv = [complex(sp.N(value(v))) for v in x]
    N = len(xv)
    if N & (N - 1):
        raise ValueError("radix-2 FFT needs a power-of-two length (zero-pad)")
    bits = N.bit_length() - 1
    order = [int(format(i, f"0{bits}b")[::-1], 2) for i in range(N)]
    a = [xv[i] for i in order]
    stages = [["input (bit-reversed)", [fl(v, 5) for v in a]]]
    size = 2
    while size <= N:
        half = size // 2
        Wn = cmath.exp(-2j * math.pi / size)
        for start in range(0, N, size):
            for k in range(half):
                u, v = a[start + k], a[start + k + half] * Wn ** k
                a[start + k], a[start + k + half] = u + v, u - v
        stages.append([f"stage {int(math.log2(size))} (N={size})", [fl(v, 5) for v in a]])
        size *= 2
    out = Result(X=[fl(v, 6) for v in a], bit_reversed_order=order)
    if steps:
        out["stages"] = Table(["stage", "values"], stages)
        out["multiplications"] = f"{N // 2 * bits} complex (vs {N * N} for the direct DFT)"
    return out


# --------------------------------------------------------------------------- filter design

_WINDOWS = {
    "rectangular": lambda k, M: 1,
    "hanning": lambda k, M: sp.Rational(1, 2) - sp.Rational(1, 2) * sp.cos(2 * sp.pi * k / M),
    "hann": lambda k, M: sp.Rational(1, 2) - sp.Rational(1, 2) * sp.cos(2 * sp.pi * k / M),
    "hamming": lambda k, M: sp.Rational(27, 50) - sp.Rational(23, 50) * sp.cos(2 * sp.pi * k / M),
    "blackman": lambda k, M: sp.Rational(21, 50) - sp.Rational(1, 2) * sp.cos(2 * sp.pi * k / M) + sp.Rational(2, 25) * sp.cos(4 * sp.pi * k / M),
    "bartlett": lambda k, M: 1 - sp.Abs(2 * k / M - 1),
}


def fir_window(N, wc, kind="lowpass", window="hamming", wc2=None, plot=False, show=True, save=None):
    """Linear-phase FIR by windowing the ideal response (ω_c in rad/sample, e.g. 'pi/4')."""
    N = int(N)
    M = N - 1
    a = sp.Rational(M, 2)
    w1 = value(wc)
    rows, h = [], []
    for k in range(N):
        m = k - a
        if kind == "lowpass":
            hd = w1 / sp.pi if m == 0 else sp.sin(w1 * m) / (sp.pi * m)
        elif kind == "highpass":
            hd = 1 - w1 / sp.pi if m == 0 else -sp.sin(w1 * m) / (sp.pi * m)
        elif kind == "bandpass":
            w2 = value(wc2)
            hd = (w2 - w1) / sp.pi if m == 0 else (sp.sin(w2 * m) - sp.sin(w1 * m)) / (sp.pi * m)
        else:   # bandstop
            w2 = value(wc2)
            hd = 1 - (w2 - w1) / sp.pi if m == 0 else (sp.sin(w1 * m) - sp.sin(w2 * m)) / (sp.pi * m)
        wn = _WINDOWS[window](k, M) if M else 1
        hk = sp.nsimplify(sp.simplify(hd * wn))
        h.append(hk)
        rows.append([k, fl(hd), fl(wn), fl(hk)])
    H = sum(hk * z ** (-k) for k, hk in enumerate(h))
    out = Result(h=[fl(x) for x in h], table=Table(["n", "h_d[n]", "w[n]", "h[n]"], rows), H=H,
                 symmetric=all(sp.simplify(h[k] - h[M - k]) == 0 for k in range(N)))
    if plot:
        freq_response_z(H, show=show, save=save, title=f"{window} window FIR, N = {N}")
    return out


def butterworth(order=None, wc=1, Ap=None, As=None, wp=None, ws=None):
    """Butterworth design: order and cut-off from specs (dB at passband/stopband edges) and the
    analog H(s) with poles on a circle."""
    if order is None:
        Ap_, As_, wp_, ws_ = (float(value(v)) for v in (Ap, As, wp, ws))
        Nf = math.log10((10 ** (As_ / 10) - 1) / (10 ** (Ap_ / 10) - 1)) / (2 * math.log10(ws_ / wp_))
        N = math.ceil(Nf)
        wc_ = wp_ / (10 ** (Ap_ / 10) - 1) ** (1 / (2 * N))
        extra = {"N_exact": fl(Nf)}
    else:
        N, wc_ = int(order), value(wc)
        extra = {}
    poles = [wc_ * sp.exp(sp.I * sp.pi * (2 * k + N + 1) / (2 * N)) for k in range(N)]
    den = sp.expand(sp.prod([s - p for p in poles]))
    den = sp.nsimplify(sp.expand_complex(den), tolerance=1e-10, rational=False) if isinstance(wc_, float) else sp.simplify(sp.expand_complex(den))
    Hs = sp.simplify(wc_ ** N / den)
    return Result(N=N, omega_c=fl(wc_), **extra, poles=[sp.simplify(sp.expand_complex(p)) if not isinstance(wc_, float) else fl(p) for p in poles],
                  H=TF(Hs))


def chebyshev1(Ap, As, wp, ws):
    """Chebyshev type I: order N = ⌈cosh⁻¹(√((10^{As/10}−1)/(10^{Ap/10}−1))) / cosh⁻¹(ωs/ωp)⌉, ε, poles."""
    Ap_, As_, wp_, ws_ = (float(value(v)) for v in (Ap, As, wp, ws))
    eps = math.sqrt(10 ** (Ap_ / 10) - 1)
    Nf = math.acosh(math.sqrt((10 ** (As_ / 10) - 1)) / eps) / math.acosh(ws_ / wp_)
    N = math.ceil(Nf)
    mu = (1 / N) * math.asinh(1 / eps)
    poles = []
    for k in range(1, N + 1):
        th = (2 * k - 1) * math.pi / (2 * N)
        poles.append(complex(-wp_ * math.sinh(mu) * math.sin(th), wp_ * math.cosh(mu) * math.cos(th)))
    den = np.real(np.poly(poles))
    K = den[-1] if N % 2 else den[-1] / math.sqrt(1 + eps ** 2)
    Hs = sp.nsimplify(K, rational=False) / sum(sp.Float(c, 8) * s ** (N - i) for i, c in enumerate(den))
    return Result(N=N, N_exact=fl(Nf), epsilon=fl(eps), poles=[fl(p, 5) for p in poles], H=TF(Hs))


def bilinear(Hs, T=1, prewarp=None):
    """Bilinear transform s = (2/T)(z − 1)/(z + 1), optionally prewarped at ω (analog ω = (2/T)tan(ωT/2))."""
    H = Hs.expr if isinstance(Hs, TF) else value(Hs)
    H = H.xreplace({q: s for q in H.free_symbols if q.name == "s"})
    T_ = value(T)
    k = 2 / T_
    if prewarp is not None:
        wd = value(prewarp)
        k = wd / sp.tan(wd * T_ / 2)
    Hz = sp.factor(sp.simplify(H.subs(s, k * (z - 1) / (z + 1))))
    return Result(H_z=Hz, mapping=f"s = {sp.sstr(k)}(z − 1)/(z + 1)")


def impulse_invariance(Hs, T=1):
    """Impulse invariance: each A/(s − p) ↦ T·A/(1 − e^{pT} z⁻¹) (T-scaled convention)."""
    H = Hs.expr if isinstance(Hs, TF) else value(Hs)
    H = H.xreplace({q: s for q in H.free_symbols if q.name == "s"})
    T_ = value(T)
    terms = sp.Add.make_args(sp.apart(H, s, full=True).doit())
    Hz = 0
    for term in terms:
        num, den = sp.fraction(sp.together(term))
        p = sp.solve(den, s)[0]
        A = sp.simplify(num / sp.diff(den, s))
        Hz += T_ * A * z / (z - sp.exp(p * T_))
    return Result(H_z=Hz, combined=sp.factor(sp.together(Hz)))


# --------------------------------------------------------------------------- analog modulation

def am(mu, Ac=1, fc=None, fm=None, Pc=None, R=1):
    """AM (DSB-FC): power split, efficiency, bandwidth; µ may be a list (multi-tone)."""
    mus = [value(m) for m in mu] if isinstance(mu, (list, tuple)) else [value(mu)]
    mt2 = sum(m ** 2 for m in mus)
    Pc_ = value(Pc) if Pc is not None else value(Ac) ** 2 / (2 * value(R))
    Pt = Pc_ * (1 + mt2 / 2)
    out = Result(mu_total=fl(sp.sqrt(mt2)), P_carrier=fl(Pc_), P_sidebands=fl(Pc_ * mt2 / 2), P_total=fl(Pt),
                 efficiency_percent=fl(100 * mt2 / (2 + mt2)),
                 I_ratio=fl(sp.sqrt(1 + mt2 / 2)))
    if fm is not None:
        fms = fm if isinstance(fm, (list, tuple)) else [fm]
        out["bandwidth"] = fl(2 * max(value(f) for f in fms))
        if fc is not None:
            out["sidebands"] = [fl(value(fc) - value(fms[0])), fl(value(fc) + value(fms[0]))]
    out["DSB_SC_saving_percent"] = fl(100 * (Pt - Pc_ * mt2 / 2) / Pt)
    out["SSB_saving_percent"] = fl(100 * (Pt - Pc_ * mt2 / 4) / Pt)
    return out


def fm(delta_f=None, fm_=None, beta=None, Ac=1, kf=None, Am=None, terms=None):
    """FM: modulation index, Carson bandwidth and the Bessel sideband amplitudes Jₙ(β)."""
    from scipy.special import jv
    if beta is None:
        df = value(delta_f) if delta_f is not None else value(kf) * value(Am)
        beta = df / value(fm_)
    b = float(value(beta))
    out = Result(beta=fl(b))
    if fm_ is not None:
        out["carson_bandwidth"] = fl(2 * (b + 1) * float(value(fm_)))
    K = terms or int(b + 3)
    rows = [[k, fl(jv(k, b), 5), fl(float(value(Ac)) * jv(k, b), 5)] for k in range(K + 1)]
    out["sidebands"] = Table(["n", "J_n(β)", "amplitude"], rows)
    sig = [k for k in range(K + 1) if abs(jv(k, b)) >= 0.01]
    out["significant_sidebands"] = max(sig) if sig else 0
    out["power_check"] = fl(jv(0, b) ** 2 + 2 * sum(jv(k, b) ** 2 for k in range(1, 40)))
    return out


def pcm(bits=None, fs=None, fm_=None, levels=None, SQNR_dB=None, Vpp=None):
    """PCM: bits per sample, bit rate, minimum bandwidth, step size, SQNR ≈ 6.02n + 1.76 dB."""
    if bits is None and levels is not None:
        bits = math.ceil(math.log2(int(value(levels))))
    if bits is None and SQNR_dB is not None:
        bits = math.ceil((float(value(SQNR_dB)) - 1.76) / 6.02)
    nb = int(bits)
    fs_ = float(value(fs)) if fs is not None else 2 * float(value(fm_))
    out = Result(bits=nb, levels=2 ** nb, sampling_rate=fl(fs_), bit_rate=fl(nb * fs_),
                 min_bandwidth=fl(nb * fs_ / 2), SQNR_dB=fl(6.02 * nb + 1.76))
    if Vpp is not None:
        out["step_size"] = fl(float(value(Vpp)) / 2 ** nb)
    return out


def delta_modulation(step, fs, Am=None, fm_=None):
    """Delta modulation: slope overload is avoided when Δ·f_s ≥ 2π f_m A_m."""
    d, f = value(step), value(fs)
    out = Result(max_slope=fl(d * f))
    if Am is not None:
        need = 2 * sp.pi * value(fm_) * value(Am)
        out.update(signal_slope=fl(need), slope_overload=bool(d * f < need), max_amplitude=fl(d * f / (2 * sp.pi * value(fm_))))
    return out


def ber(scheme, EbN0_dB, M=None):
    """Bit-error probability with Q(x) = ½ erfc(x/√2): BPSK/QPSK, coherent BFSK, non-coherent
    FSK, DPSK, OOK/ASK, M-PSK and square M-QAM (approximations)."""
    from scipy.special import erfc
    g = 10 ** (float(value(EbN0_dB)) / 10)

    def Q(x):
        return 0.5 * erfc(x / math.sqrt(2))

    sch = scheme.lower()
    if sch in ("bpsk", "qpsk"):
        p = Q(math.sqrt(2 * g))
        formula = "Q(√(2E_b/N₀))"
    elif sch in ("bfsk", "fsk"):
        p = Q(math.sqrt(g))
        formula = "Q(√(E_b/N₀))"
    elif sch in ("ncfsk", "noncoherent_fsk"):
        p = 0.5 * math.exp(-g / 2)
        formula = "½ e^{−E_b/2N₀}"
    elif sch == "dpsk":
        p = 0.5 * math.exp(-g)
        formula = "½ e^{−E_b/N₀}"
    elif sch in ("ask", "ook"):
        p = Q(math.sqrt(g))
        formula = "Q(√(E_b/N₀)) (average energy)"
    elif sch == "mpsk":
        k = math.log2(M)
        p = 2 * Q(math.sqrt(2 * k * g) * math.sin(math.pi / M)) / k
        formula = "(2/k) Q(√(2kE_b/N₀) sin(π/M))"
    elif sch in ("qam", "mqam"):
        k = math.log2(M)
        p = 4 / k * (1 - 1 / math.sqrt(M)) * Q(math.sqrt(3 * k * g / (M - 1)))
        formula = "(4/k)(1 − 1/√M) Q(√(3kE_b/((M−1)N₀)))"
    else:
        raise ValueError(scheme)
    return Result(scheme=scheme, EbN0=fl(g), BER=float(f"{p:.4g}"), formula=formula)


def ber_plot(schemes=("bpsk", "bfsk", "dpsk", "ncfsk"), dB=(0, 12), show=True, save=None):
    xs = np.linspace(float(dB[0]), float(dB[1]), 200)
    ys = [[ber(sc, x).BER for x in xs] for sc in schemes]
    plt = _plt()
    fig, ax = plt.subplots(figsize=(7, 4.4))
    colors = [ACCENT, "#eb6834", "#3a9e4f", "#8b5cf6", "#d63384"]
    for i, (sc, y) in enumerate(zip(schemes, ys)):
        ax.semilogy(xs, y, color=colors[i % len(colors)], lw=2, label=sc.upper())
    ax.set_xlabel("E_b/N₀ (dB)")
    ax.set_ylabel("bit-error probability")
    ax.legend(frameon=False, fontsize=9, labelcolor=INK_2)
    _style(ax)
    return _finish(fig, ax, "Bit-error rate", None, show, save)


# --------------------------------------------------------------------------- information theory

def entropy(probs, base=2):
    """H(X) = −Σ p log p (exact where possible), maximum entropy and redundancy."""
    ps = [value(p) for p in probs]
    H = sp.nsimplify(sp.simplify(-sum(p * sp.log(p, base) for p in ps if p != 0)))
    Hmax = sp.log(len(ps), base)
    return Result(H=H, H_value=fl(H), H_max=fl(Hmax), efficiency=fl(H / Hmax), redundancy=fl(1 - H / Hmax))


def huffman(probs, symbols=None):
    """Binary Huffman code: codewords, average length, efficiency."""
    ps = [float(value(p)) for p in probs]
    syms = symbols or [f"s{i + 1}" for i in range(len(ps))]
    heap = [(p, i, [k]) for i, (p, k) in enumerate(zip(ps, range(len(ps))))]
    heapq.heapify(heap)
    codes = {k: "" for k in range(len(ps))}
    cnt = len(ps)
    while len(heap) > 1:
        p1, _, a = heapq.heappop(heap)
        p2, _, b = heapq.heappop(heap)
        for k in a:
            codes[k] = "1" + codes[k]
        for k in b:
            codes[k] = "0" + codes[k]
        heapq.heappush(heap, (p1 + p2, cnt, a + b))
        cnt += 1
    L = sum(ps[k] * len(codes[k]) for k in codes)
    H = -sum(p * math.log2(p) for p in ps if p > 0)
    return Result(codes=Table(["symbol", "p", "code", "length"], [[syms[k], ps[k], codes[k], len(codes[k])] for k in codes]),
                  L_avg=fl(L), H=fl(H), efficiency_percent=fl(100 * H / L), variance=fl(sum(ps[k] * (len(codes[k]) - L) ** 2 for k in codes)))


def shannon_fano(probs, symbols=None):
    """Shannon–Fano code by recursive equal-probability splitting."""
    ps = [float(value(p)) for p in probs]
    syms = symbols or [f"s{i + 1}" for i in range(len(ps))]
    order = sorted(range(len(ps)), key=lambda k: -ps[k])
    codes = {k: "" for k in order}

    def split(items):
        if len(items) < 2:
            return
        tot = sum(ps[k] for k in items)
        best, acc, cut = None, 0, 1
        for i in range(1, len(items)):
            acc += ps[items[i - 1]]
            d = abs(tot - 2 * acc)
            if best is None or d < best:
                best, cut = d, i
        for k in items[:cut]:
            codes[k] += "0"
        for k in items[cut:]:
            codes[k] += "1"
        split(items[:cut])
        split(items[cut:])

    split(order)
    L = sum(ps[k] * len(codes[k]) for k in codes)
    H = -sum(p * math.log2(p) for p in ps if p > 0)
    return Result(codes=Table(["symbol", "p", "code"], [[syms[k], ps[k], codes[k]] for k in order]),
                  L_avg=fl(L), efficiency_percent=fl(100 * H / L))


def channel(P, px=None):
    """Discrete memoryless channel with transition matrix P(y|x): entropies, mutual information
    for an input distribution, and capacity (Blahut–Arimoto)."""
    Pm = np.array(sf.linalg.matrix(P).tolist(), dtype=float)
    nx_ = Pm.shape[0]

    def info(p):
        py = p @ Pm
        I = sum(p[i] * Pm[i, j] * math.log2(Pm[i, j] / py[j]) for i in range(nx_) for j in range(Pm.shape[1])
                if Pm[i, j] > 0 and p[i] > 0)
        return I, py

    out = Result()
    if px is not None:
        p = np.array([float(value(v)) for v in px])
        I, py = info(p)
        Hx = -sum(v * math.log2(v) for v in p if v > 0)
        Hy = -sum(v * math.log2(v) for v in py if v > 0)
        out.update(H_X=fl(Hx), H_Y=fl(Hy), I_XY=fl(I), H_X_given_Y=fl(Hx - I), H_Y_given_X=fl(Hy - I), p_y=[fl(v) for v in py])
    p = np.full(nx_, 1 / nx_)
    for _ in range(2000):
        py = p @ Pm
        D = np.array([sum(Pm[i, j] * math.log(Pm[i, j] / py[j]) for j in range(Pm.shape[1]) if Pm[i, j] > 0) for i in range(nx_)])
        newp = p * np.exp(D)
        newp /= newp.sum()
        if np.max(np.abs(newp - p)) < 1e-12:
            p = newp
            break
        p = newp
    C, _ = info(p)
    out.update(capacity=fl(C), optimal_input=[fl(v, 5) for v in p])
    return out


def bsc_capacity(p):
    """Binary symmetric channel: C = 1 − H(p)."""
    pv = value(p)
    H = -pv * sp.log(pv, 2) - (1 - pv) * sp.log(1 - pv, 2) if 0 < pv < 1 else 0
    return Result(C=fl(1 - H), H_p=fl(H))


def shannon_capacity(B, SNR=None, SNR_dB=None):
    """Shannon–Hartley C = B log₂(1 + S/N)."""
    snr = value(SNR) if SNR is not None else 10 ** (value(SNR_dB) / 10)
    C = value(B) * sp.log(1 + snr, 2)
    return Result(C=fl(C), SNR=fl(snr))


def linear_block_code(G=None, H=None, received=None):
    """Systematic (n, k) block code: all codewords, d_min, error capability, syndrome decoding."""
    Gm = sp.Matrix(sf.linalg.matrix(G)) if G is not None else None
    k, nn = Gm.shape
    P = Gm[:, k:]
    Hm = sp.Matrix.hstack(P.T, sp.eye(nn - k))
    words = []
    for msg in itertools.product([0, 1], repeat=k):
        c = (sp.Matrix([msg]) * Gm).applyfunc(lambda v: v % 2)
        words.append(["".join(map(str, msg)), "".join(map(str, c)), sum(c)])
    dmin = min(w[2] for w in words if w[2] > 0)
    out = Result(H=Hm, codewords=Table(["message", "codeword", "weight"], words), d_min=dmin,
                 detects=dmin - 1, corrects=(dmin - 1) // 2)
    if received is not None:
        r = sp.Matrix([[int(b) for b in str(received)]])
        syn = (r * Hm.T).applyfunc(lambda v: v % 2)
        pos = None
        for j in range(nn):
            if list(Hm[:, j]) == list(syn):
                pos = j
        fixed = list(r)
        if pos is not None:
            fixed[pos] ^= 1
        out.update(syndrome="".join(map(str, syn)), error_bit=None if pos is None else pos + 1,
                   corrected="".join(map(str, fixed)))
    return out


def crc(message, generator):
    """Cyclic redundancy check by modulo-2 division: remainder and transmitted frame."""
    g = str(generator)
    m = str(message) + "0" * (len(g) - 1)
    rem = list(m)
    for i in range(len(message)):
        if rem[i] == "1":
            for j, gb in enumerate(g):
                rem[i + j] = str(int(rem[i + j]) ^ int(gb))
    r = "".join(rem[-(len(g) - 1):])
    return Result(remainder=r, frame=str(message) + r)


# --------------------------------------------------------------------------- noise & links

def thermal_noise(T=290, B=1, R=None):
    """Noise power kTB (and RMS voltage √(4kTRB) across R)."""
    P = const.k_B * float(value(T)) * float(value(B))
    out = Result(P=fl(P), P_dBm=fl(10 * math.log10(P / 1e-3)))
    if R is not None:
        out["V_rms"] = fl(math.sqrt(4 * P * float(value(R))))
    return out


def friis_noise(F, G):
    """Cascade noise factor F = F₁ + (F₂ − 1)/G₁ + … (linear values; dB strings like '3dB' accepted)."""
    def lin(v):
        st = str(v)
        return 10 ** (float(st[:-2]) / 10) if st.lower().endswith("db") else float(value(v))
    Fs = [lin(f) for f in F]
    Gs = [lin(g) for g in G]
    tot, gain = Fs[0], 1
    for i in range(1, len(Fs)):
        gain *= Gs[i - 1]
        tot += (Fs[i] - 1) / gain
    return Result(F=fl(tot), NF_dB=fl(10 * math.log10(tot)), T_e=fl(290 * (tot - 1)))


def friis(Pt=None, Gt=1, Gr=1, f=None, d=None, wavelength=None, dB=False):
    """Free-space link: P_r = P_t G_t G_r (λ/4πd)², and the path loss in dB."""
    lam = value(wavelength) if wavelength is not None else const.c / value(f)
    d_ = value(d)
    L = (4 * sp.pi * d_ / lam) ** 2
    out = Result(wavelength=fl(lam), FSPL_dB=fl(10 * sp.log(L, 10)))
    if Pt is not None:
        Pr = value(Pt) * value(Gt) * value(Gr) / L
        out.update(P_r=fl(Pr), P_r_dBm=fl(10 * sp.log(Pr / sp.Rational(1, 1000), 10)))
    return out


def radar_range(Pt, G, sigma, Smin, f=None, wavelength=None):
    """Radar equation: R_max = [P_t G² λ² σ / ((4π)³ S_min)]^{1/4}."""
    lam = value(wavelength) if wavelength is not None else const.c / value(f)
    R = (value(Pt) * value(G) ** 2 * lam ** 2 * value(sigma) / ((4 * sp.pi) ** 3 * value(Smin))) ** sp.Rational(1, 4)
    return Result(R_max=fl(R))


def cellular(N=None, n=4, i0=6, SIR_dB=None):
    """Frequency reuse: Q = D/R = √(3N), S/I = Qⁿ / i₀; or the smallest valid cluster for a target S/I."""
    if N is None:
        target = 10 ** (float(value(SIR_dB)) / 10)
        valid = sorted({i * i + i * j + j * j for i in range(8) for j in range(8)} - {0})
        for Nv in valid:
            if (math.sqrt(3 * Nv)) ** n / i0 >= target:
                N = Nv
                break
    Q = math.sqrt(3 * N)
    sir = Q ** n / i0
    return Result(N=N, Q=fl(Q), SIR=fl(sir), SIR_dB=fl(10 * math.log10(sir)))


def hata(f_MHz, hb, hm, d_km, area="urban", city="small"):
    """Okumura–Hata median path loss (150–1500 MHz)."""
    f, hb_, hm_, d = (float(value(v)) for v in (f_MHz, hb, hm, d_km))
    if city == "large":
        a = 3.2 * (math.log10(11.75 * hm_)) ** 2 - 4.97 if f >= 300 else 8.29 * (math.log10(1.54 * hm_)) ** 2 - 1.1
    else:
        a = (1.1 * math.log10(f) - 0.7) * hm_ - (1.56 * math.log10(f) - 0.8)
    L = 69.55 + 26.16 * math.log10(f) - 13.82 * math.log10(hb_) - a + (44.9 - 6.55 * math.log10(hb_)) * math.log10(d)
    if area == "suburban":
        L -= 2 * (math.log10(f / 28)) ** 2 + 5.4
    elif area == "rural":
        L -= 4.78 * math.log10(f) ** 2 - 18.33 * math.log10(f) + 40.94
    return Result(L_dB=fl(L, 5))


# --------------------------------------------------------------------------- antennas

def directivity(U, plot=False, show=True, save=None):
    """D = 4π U_max / ∫∫ U sinθ dθ dφ for a radiation intensity U(θ, φ) (lovebomb integration)."""
    th, ph = sp.symbols("theta phi", real=True)
    Ue = sf.ex(U, ("theta", "phi")) if isinstance(U, str) else U
    Ue = Ue.xreplace({q: th for q in Ue.free_symbols if q.name == "theta"}).xreplace({q: ph for q in Ue.free_symbols if q.name == "phi"})
    Prad = sp.integrate(sp.integrate(Ue * sp.sin(th), (th, 0, sp.pi)), (ph, 0, 2 * sp.pi))
    Prad = sp.simplify(Prad)
    f = sp.lambdify((th, ph), Ue, "numpy")
    T, P = np.meshgrid(np.linspace(0, np.pi, 181), np.linspace(0, 2 * np.pi, 181))
    Umax = float(np.max(np.broadcast_to(f(T, P), T.shape)))
    D = 4 * sp.pi * sp.nsimplify(Umax, rational=True, tolerance=1e-9) / Prad
    out = Result(P_rad=Prad, U_max=fl(Umax), D=sp.simplify(D), D_dBi=fl(10 * sp.log(D, 10)))
    if plot:
        polar_pattern(Ue.subs(ph, 0), show=show, save=save)
    return out


def dipole(length=None, wavelength=1, current=1, kind=None):
    """Hertzian (short) dipole R_rad = 80π²(dl/λ)², D = 1.5; half-wave dipole R ≈ 73 Ω, D = 1.64."""
    if kind == "half" or (length is not None and abs(float(value(length)) / float(value(wavelength)) - 0.5) < 1e-9):
        th = sp.Symbol("theta")
        Rr = 30 * (sp.EulerGamma + sp.log(2 * sp.pi) - sp.Ci(2 * sp.pi))
        return Result(R_rad=fl(Rr), D=1.64, D_dBi=2.15, pattern="cos(π/2 cos θ)/sin θ", HPBW_deg=78)
    r = value(length) / value(wavelength)
    Rr = 80 * sp.pi ** 2 * r ** 2
    I0 = value(current)
    return Result(R_rad=fl(Rr), D=1.5, D_dBi=fl(10 * sp.log(sp.Rational(3, 2), 10)),
                  P_rad=fl(Rr * I0 ** 2 / 2), pattern="sin²θ", HPBW_deg=90)


def array_factor(N, d, beta=0, wavelength=1, plot=False, show=True, save=None):
    """Uniform linear array: AF(θ) = sin(Nψ/2)/(N sin(ψ/2)), ψ = kd cosθ + β; nulls, main beam
    and the broadside/end-fire conditions."""
    th = sp.Symbol("theta", real=True)
    N_ = int(N)
    k = 2 * sp.pi / value(wavelength)
    psi = k * value(d) * sp.cos(th) + value(beta)
    AF = sp.sin(N_ * psi / 2) / (N_ * sp.sin(psi / 2))
    main = [r for r in sp.solve(sp.Eq(psi, 0), th) if 0 <= float(r) <= float(sp.pi)]
    nulls = []
    for m in range(1, N_):
        for sgn in (1, -1):
            c = (sgn * 2 * sp.pi * m / N_ - value(beta)) / (k * value(d))
            if abs(float(c)) <= 1:
                nulls.append(fl(sp.acos(c) * 180 / sp.pi))
    out = Result(AF=AF, main_beam_deg=[fl(r * 180 / sp.pi) for r in main], nulls_deg=sorted(set(nulls)),
                 broadside_beta=0, endfire_beta=fl(-k * value(d)))
    if plot:
        polar_pattern(sp.Abs(AF), show=show, save=save, title=f"Array factor, N = {N_}")
    return out


def polar_pattern(F, show=True, save=None, title="Radiation pattern"):
    """Polar plot of a pattern F(θ) (normalised)."""
    th = next((q for q in F.free_symbols if q.name == "theta"), sp.Symbol("theta"))
    f = sp.lambdify(th, F, "numpy")
    ts = np.linspace(1e-6, 2 * np.pi - 1e-6, 1441)
    with np.errstate(all="ignore"):
        r = np.abs(np.broadcast_to(f(ts), ts.shape).astype(float))
    r = r / np.nanmax(r)
    plt = _plt()
    fig = plt.figure(figsize=(5.2, 5.2))
    ax = fig.add_subplot(111, projection="polar")
    ax.plot(ts, r, color=ACCENT, lw=2)
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.tick_params(colors=INK_2, labelsize=8)
    ax.grid(color="#e6e6e6")
    ax.set_title(title, color=INK, fontsize=11, pad=14)
    fig.tight_layout()
    if save:
        fig.savefig(save, dpi=150, bbox_inches="tight")
    if show:
        plt.show()
    return fig, ax


def aperture(G=None, Ae=None, f=None, wavelength=None, D=None, efficiency=1):
    """Effective aperture A_e = Gλ²/4π (or G from A_e); parabolic dish gain ηπ²D²/λ²."""
    lam = value(wavelength) if wavelength is not None else const.c / value(f)
    out = Result(wavelength=fl(lam))
    if G is not None:
        out["A_e"] = fl(value(G) * lam ** 2 / (4 * sp.pi))
    if Ae is not None:
        out["G"] = fl(4 * sp.pi * value(Ae) / lam ** 2)
    if D is not None:
        g = value(efficiency) * (sp.pi * value(D) / lam) ** 2
        out.update(G_dish=fl(g), G_dish_dBi=fl(10 * sp.log(g, 10)), HPBW_deg=fl(70 * lam / value(D)))
    return out

###############################################################################
# em
###############################################################################
# Electromagnetics: Coulomb fields and potentials, continuous charge distributions by
# integration, Gauss/divergence and Maxwell-equation checks (lb.vector), capacitance and
# inductance, Biot–Savart, Faraday, Poynting, plane waves in lossy media, reflection,
# transmission lines (Z_in, Γ, VSWR, stubs, Smith chart), waveguides and cavities,
# method of images, multipoles, Laplace's equation with Legendre series, magnetic circuits.

_em_x, y, zc = sp.symbols("x y z", real=True)
k_e = 1 / (4 * sp.pi * sp.Symbol("epsilon_0", positive=True))
EPS0 = const.eps0
MU0 = const.mu0


def _vec(v):
    return sp.Matrix(vector(v))


# --------------------------------------------------------------------------- electrostatics

def point_charges(charges, at, eps_r=1):
    """Superposition of point charges: E (vector), |E|, V at a point and the force on a test
    charge there. ``point_charges([("1n", (0,0,0)), ("-2n", (1,0,0))], (0,1,0))``."""
    P = _vec(at)
    E = sp.zeros(3, 1)
    V = 0
    k = 1 / (4 * sp.pi * EPS0 * value(eps_r))
    for q, pos in charges:
        r = P - _vec(pos)
        R = sp.sqrt(r.dot(r))
        E += k * value(q) * r / R ** 3
        V += k * value(q) / R
    Ef = [fl(c) for c in E]
    return Result(E=Ef, E_magnitude=fl(sp.sqrt(E.dot(E))), V=fl(V))


def force_between(charges, on, eps_r=1):
    """Net Coulomb force on charge number ``on`` (index) from the others."""
    q0, p0 = charges[on]
    others = [c for i, c in enumerate(charges) if i != on]
    E = point_charges(others, p0, eps_r).E
    F = [fl(value(q0) * e) for e in E]
    return Result(F=F, magnitude=fl(math.sqrt(sum(f * f for f in F))))


def charge_distribution(kind, **p):
    """Fields of continuous distributions derived by integrating Coulomb's law (symbolic).

    kind: 'line' (finite line of λ, length 2L, field at distance r on the bisector),
    'infinite_line', 'ring' (radius a, on the axis at z), 'disk' (radius a, axis), 'plane', 'sphere'.
    """
    eps0 = sp.Symbol("epsilon_0", positive=True)
    r, zz, a, L = sp.symbols("r z a L", positive=True)
    lam, rho_s, Q = sp.symbols("lambda rho_s Q", positive=True)
    u = sp.Symbol("u", real=True)
    if kind in ("line", "infinite_line"):
        dE = lam * r / (4 * sp.pi * eps0 * (r ** 2 + u ** 2) ** sp.Rational(3, 2))
        lim = (u, -L, L) if kind == "line" else (u, -sp.oo, sp.oo)
        E = sp.simplify(sp.integrate(dE, lim))
        return Result(E_r=E, integrand="dE_r = λ r du / (4πε₀ (r² + u²)^{3/2})")
    if kind == "ring":
        phi = sp.Symbol("phi")
        dE = lam * a * zz / (4 * sp.pi * eps0 * (a ** 2 + zz ** 2) ** sp.Rational(3, 2))
        E = sp.simplify(sp.integrate(dE, (phi, 0, 2 * sp.pi)))
        return Result(E_z=E, in_terms_of_Q=sp.simplify(E.subs(lam, Q / (2 * sp.pi * a))),
                      max_at=sp.solve(sp.diff(E, zz), zz))
    if kind == "disk":
        rp = sp.Symbol("rho", positive=True)
        dE = rho_s * zz * 2 * sp.pi * rp / (4 * sp.pi * eps0 * (rp ** 2 + zz ** 2) ** sp.Rational(3, 2))
        E = sp.simplify(sp.integrate(dE, (rp, 0, a)))
        return Result(E_z=E, a_to_infinity=sp.limit(E, a, sp.oo))
    if kind == "plane":
        return Result(E=rho_s / (2 * eps0))
    if kind == "sphere":   # uniformly charged solid sphere via Gauss's law
        Rr = sp.Symbol("R", positive=True)
        return Result(E_inside=Q * r / (4 * sp.pi * eps0 * Rr ** 3), E_outside=Q / (4 * sp.pi * eps0 * r ** 2),
                      V_inside=Q * (3 * Rr ** 2 - r ** 2) / (8 * sp.pi * eps0 * Rr ** 3), V_outside=Q / (4 * sp.pi * eps0 * r))
    raise ValueError(kind)


def gauss_law(D, shape):
    """Charge enclosed = ∯ D·dS = ∭ ∇·D dV (lb.vector.gauss); ρ_v = ∇·D."""
    out = sf.vector.gauss(D, shape)
    out["rho_v"] = sf.vector.div(D)
    return out


def potential_field(V):
    """E = −∇V and ρ_v = −ε₀∇²V (Poisson) from a potential."""
    g = sf.vector.grad(V)
    E = [sp.simplify(-c) for c in (g if isinstance(g, (list, tuple)) else g["grad"] if isinstance(g, dict) else g)]
    lap = sf.vector.laplacian(V)
    lap = lap if isinstance(lap, sp.Basic) else lap.get("laplacian", lap)
    return Result(E=E, laplacian=sp.simplify(lap), rho_over_eps0=sp.simplify(-lap),
                  satisfies_laplace=sp.simplify(lap) == 0)


def maxwell_check(E=None, H=None, eps=None, mu=None, sigma=0):
    """Check source-free Maxwell's equations for given E(x,y,z,t), H(x,y,z,t):
    ∇·E, ∇·H, ∇×E + μ ∂H/∂t, ∇×H − σE − ε ∂E/∂t (lb.vector.div/curl)."""
    eps_ = sp.Symbol("epsilon", positive=True) if eps is None else value(eps)
    mu_ = sp.Symbol("mu", positive=True) if mu is None else value(mu)
    sig = value(sigma)

    def vec(F):
        return vector(F)

    out = Result()
    Ev = vec(E) if E is not None else None
    Hv = vec(H) if H is not None else None
    if Ev:
        out["div_E"] = sp.simplify(sf.vector.div(Ev))
    if Hv:
        out["div_H"] = sp.simplify(sf.vector.div(Hv))
    if Ev and Hv:
        cE = sf.vector.curl(Ev)
        cH = sf.vector.curl(Hv)
        far = [sp.simplify(a + mu_ * sp.diff(b, t)) for a, b in zip(cE, Hv)]
        amp = [sp.simplify(a - sig * e - eps_ * sp.diff(e, t)) for a, e in zip(cH, Ev)]
        out["faraday_residual"] = far
        out["ampere_residual"] = amp
        cond = [_coefficient_part(c) for c in far + amp if c != 0]
        if cond:
            pool = set().union(*(c.free_symbols for c in cond)) - {t}
            pref = sorted(pool, key=lambda q: (0 if q.name in ("k", "beta") else 1 if q.name.startswith("H") else 2, q.name))
            sols = []
            for combo in __import__("itertools").combinations(pref, min(len(cond), len(pref))):
                sols = [d for d in sp.solve(cond, list(combo), dict=True) if all(v != 0 for v in d.values())]
                if sols:
                    break
            out["conditions"] = sols or "not satisfiable"
        out["satisfied"] = not cond and out.get("div_E", 0) == 0 and out.get("div_H", 0) == 0
    return out


def _coefficient_part(c):
    """Drop the space–time factor of a residual, keeping the constant relation that must vanish."""
    keep = []
    for f in sp.Mul.make_args(sp.factor(c)):
        if not any(q.name in ("x", "y", "z", "t") for q in f.free_symbols):
            keep.append(f)
    return sp.Mul(*keep)


def capacitance(kind, eps_r=1, **p):
    """Capacitance: parallel_plate (A, d), coaxial (a, b, L), spherical (a, b), isolated_sphere (a),
    two_wire (d, a, L), multi-dielectric plates (layers=[(eps_r, d), …], A)."""
    e = EPS0 * float(value(eps_r))
    v = {k: float(value(val)) if not isinstance(val, list) else val for k, val in p.items()}
    if kind == "parallel_plate":
        C = e * v["A"] / v["d"]
    elif kind == "coaxial":
        C = 2 * math.pi * e * v["L"] / math.log(v["b"] / v["a"])
    elif kind == "spherical":
        C = 4 * math.pi * e / (1 / v["a"] - 1 / v["b"])
    elif kind == "isolated_sphere":
        C = 4 * math.pi * e * v["a"]
    elif kind == "two_wire":
        C = math.pi * e * v["L"] / math.acosh(v["d"] / (2 * v["a"]))
    elif kind == "layers":
        C = EPS0 * v["A"] / sum(float(value(d)) / float(value(er)) for er, d in p["layers"])
    else:
        raise ValueError(kind)
    return Result(C=fl(C))


def inductance(kind, mu_r=1, **p):
    """Inductance: solenoid (N, A, l), toroid (N, h, a, b), coaxial (a, b, L, internal=True),
    two_wire (d, a, L), straight_wire_internal (L)."""
    m = MU0 * float(value(mu_r))
    v = {k: float(value(val)) for k, val in p.items() if not isinstance(val, bool)}
    if kind == "solenoid":
        Lv = m * v["N"] ** 2 * v["A"] / v["l"]
    elif kind == "toroid":
        Lv = m * v["N"] ** 2 * v["h"] / (2 * math.pi) * math.log(v["b"] / v["a"])
    elif kind == "coaxial":
        Lv = m * v["L"] / (2 * math.pi) * math.log(v["b"] / v["a"]) + (m * v["L"] / (8 * math.pi) if p.get("internal") else 0)
    elif kind == "two_wire":
        Lv = m * v["L"] / math.pi * math.acosh(v["d"] / (2 * v["a"]))
    elif kind == "straight_wire_internal":
        Lv = m * v["L"] / (8 * math.pi)
    else:
        raise ValueError(kind)
    return Result(L=fl(Lv))


def energy_density(E=None, H=None, eps_r=1, mu_r=1):
    """w_e = ½εE², w_m = ½μH²."""
    out = Result()
    if E is not None:
        out["w_e"] = fl(0.5 * EPS0 * float(value(eps_r)) * float(value(E)) ** 2)
    if H is not None:
        out["w_m"] = fl(0.5 * MU0 * float(value(mu_r)) * float(value(H)) ** 2)
    return out


# --------------------------------------------------------------------------- magnetostatics

def biot_savart(kind, I=1, **p):
    """H or B from Biot–Savart: 'finite_wire' (distance r, angles a1, a2 in degrees), 'infinite_wire' (r),
    'loop_axis' (radius a, z), 'loop_centre' (a), 'solenoid' (N, l), 'toroid' (N, r)."""
    I_ = value(I)
    v = {k: value(val) for k, val in p.items()}
    if kind == "finite_wire":
        H = I_ / (4 * sp.pi * v["r"]) * (sp.cos(v["a1"] * sp.pi / 180) - sp.cos(v["a2"] * sp.pi / 180))
    elif kind == "infinite_wire":
        H = I_ / (2 * sp.pi * v["r"])
    elif kind == "loop_axis":
        H = I_ * v["a"] ** 2 / (2 * (v["a"] ** 2 + v["z"] ** 2) ** sp.Rational(3, 2))
    elif kind == "loop_centre":
        H = I_ / (2 * v["a"])
    elif kind == "solenoid":
        H = v["N"] * I_ / v["l"]
    elif kind == "toroid":
        H = v["N"] * I_ / (2 * sp.pi * v["r"])
    else:
        raise ValueError(kind)
    return Result(H=fl(H), B=fl(MU0 * H))


def loop_axis_derivation():
    """Field on the axis of a current loop by integrating dB = μ₀I dl × R / (4πR³) (symbolic)."""
    I, a, zz, mu0 = sp.symbols("I a z mu_0", positive=True)
    ph = sp.Symbol("phi")
    dl = sp.Matrix([-a * sp.sin(ph), a * sp.cos(ph), 0])
    R = sp.Matrix([-a * sp.cos(ph), -a * sp.sin(ph), zz])
    dB = mu0 * I / (4 * sp.pi) * dl.cross(R) / (a ** 2 + zz ** 2) ** sp.Rational(3, 2)
    B = dB.applyfunc(lambda c: sp.simplify(sp.integrate(c, (ph, 0, 2 * sp.pi))))
    return Result(dB=dB, B=B)


def force_on_wire(I, L, B, angle=90):
    """F = B I L sin θ (and the force per metre between parallel wires: forces_between_wires)."""
    return Result(F=fl(value(B) * value(I) * value(L) * sp.sin(value(angle) * sp.pi / 180)))


def parallel_wires(I1, I2, d, L=1):
    """Force per length μ₀I₁I₂/(2πd): attractive for like currents."""
    F = MU0 * float(value(I1)) * float(value(I2)) / (2 * math.pi * float(value(d)))
    return Result(F_per_m=fl(F), F=fl(F * float(value(L))))


def _em_faraday(flux=None, N=1, B=None, area=None, v=None, l=None):
    """Induced EMF e = −N dΦ/dt (Φ(t) as a string), or motional EMF B l v."""
    if flux is not None:
        Phi = value(flux)
        Phi = Phi.xreplace({q: t for q in Phi.free_symbols if q.name == "t"})
        e = sp.simplify(-value(N) * sp.diff(Phi, t))
        return Result(emf=e)
    if B is not None and area is not None:
        Bt = value(B)
        Bt = Bt.xreplace({q: t for q in Bt.free_symbols if q.name == "t"})
        return Result(emf=sp.simplify(-value(N) * value(area) * sp.diff(Bt, t)))
    return Result(emf=fl(value(B) * value(l) * value(v)))


def magnetic_circuit(segments, N=None, I=None, flux=None):
    """Series magnetic circuit: reluctances ℓ/(μ₀μᵣA) of each segment [(name, ℓ, A, μᵣ)],
    then MMF = Φ ΣR (give N and I, or the required flux)."""
    rows, Rt = [], 0
    for name, l_, A, mur in segments:
        R = float(value(l_)) / (MU0 * float(value(mur)) * float(value(A)))
        Rt += R
        rows.append([name, fl(R)])
    out = Result(reluctances=Table(["segment", "R (A-t/Wb)"], rows), R_total=fl(Rt))
    if N is not None and I is not None:
        F = float(value(N)) * float(value(I))
        out.update(MMF=fl(F), flux=fl(F / Rt))
    if flux is not None:
        F = float(value(flux)) * Rt
        out["MMF_required"] = fl(F)
        if N is not None:
            out["I_required"] = fl(F / float(value(N)))
    return out


# --------------------------------------------------------------------------- waves

def plane_wave(f, sigma=0, eps_r=1, mu_r=1):
    """Uniform plane wave in a (lossy) medium: γ = α + jβ, η, phase velocity, λ, skin depth,
    loss tangent and the medium's character."""
    w = 2 * math.pi * float(value(f))
    eps = EPS0 * float(value(eps_r))
    mu = MU0 * float(value(mu_r))
    sig = float(value(sigma))
    gamma = complex(np.sqrt(1j * w * mu * (sig + 1j * w * eps)))
    eta = complex(np.sqrt(1j * w * mu / (sig + 1j * w * eps)))
    a, b = gamma.real, gamma.imag
    tan = sig / (w * eps) if eps else math.inf
    kind = "lossless" if sig == 0 else "good conductor" if tan > 100 else "good dielectric" if tan < 0.01 else "general lossy"
    out = Result(alpha=fl(a), beta=fl(b), eta=fl(eta), eta_polar=polar(eta), v_p=fl(w / b), wavelength=fl(2 * math.pi / b),
                 loss_tangent=fl(tan), medium=kind)
    if a > 0:
        out["skin_depth"] = fl(1 / a)
        out["attenuation_dB_per_m"] = fl(8.686 * a)
    return out


def wave_equation_check(E, v="c"):
    """Does E(z, t) satisfy ∂²E/∂z² = (1/v²) ∂²E/∂t²?"""
    e = value(E)
    zz = next((q for q in e.free_symbols if q.name == "z"), sp.Symbol("z"))
    tt = next((q for q in e.free_symbols if q.name == "t"), t)
    vv = value(v) if v != "c" else sp.Symbol("c", positive=True)
    res = sp.simplify(sp.diff(e, zz, 2) - sp.diff(e, tt, 2) / vv ** 2)
    return Result(residual=res, satisfied=res == 0, condition=sp.solve(res, dict=True) if res != 0 else None)


def poynting(E, H, phasor=False):
    """S = E × H (instantaneous) or ⟨S⟩ = ½ Re(E × H*) for phasors."""
    Ev, Hv = sp.Matrix(vector(E)), sp.Matrix(vector(H))
    if phasor:
        S = (Ev.cross(Hv.applyfunc(sp.conjugate)) / 2).applyfunc(lambda c: sp.simplify(sp.re(sp.expand_complex(c))))
        return Result(S_avg=list(S))
    return Result(S=[sp.simplify(c) for c in Ev.cross(Hv)])


def reflection(eta1=None, eta2=None, n1=None, n2=None, theta_i=0, polarization="TE"):
    """Normal or oblique incidence: Γ, τ, SWR, reflected/transmitted power, Brewster and
    critical angles (n or η inputs)."""
    if n1 is not None:
        n1_, n2_ = float(value(n1)), float(value(n2))
        e1, e2 = 377 / n1_, 377 / n2_
    else:
        e1, e2 = complex(sp.N(value(eta1))), complex(sp.N(value(eta2)))
        n1_ = n2_ = None
    th = math.radians(float(value(theta_i)))
    if n1_ is not None and th:
        s = n1_ * math.sin(th) / n2_
        if s > 1:
            return Result(total_internal_reflection=True, critical_deg=fl(math.degrees(math.asin(n2_ / n1_))))
        tt = math.asin(s)
        if polarization == "TE":
            G = (e2 * math.cos(th) - e1 * math.cos(tt)) / (e2 * math.cos(th) + e1 * math.cos(tt))
        else:
            G = (e2 * math.cos(tt) - e1 * math.cos(th)) / (e2 * math.cos(tt) + e1 * math.cos(th))
        out = Result(theta_t_deg=fl(math.degrees(tt)), Gamma=fl(G), R=fl(abs(G) ** 2))
    else:
        G = (e2 - e1) / (e2 + e1)
        tau = 2 * e2 / (e2 + e1)
        out = Result(Gamma=fl(G), tau=fl(tau), SWR=fl((1 + abs(G)) / (1 - abs(G))) if abs(G) < 1 else math.inf,
                     R=fl(abs(G) ** 2), T=fl(1 - abs(G) ** 2))
    if n1_ is not None:
        out["brewster_deg"] = fl(math.degrees(math.atan(n2_ / n1_)))
        if n1_ > n2_:
            out["critical_deg"] = fl(math.degrees(math.asin(n2_ / n1_)))
    return out


# --------------------------------------------------------------------------- transmission lines

def line_parameters(R=0, L=None, G=0, C=None, f=None):
    """Z₀ = √((R + jωL)/(G + jωC)), γ = α + jβ, v_p; distortionless check R/L = G/C."""
    w = 2 * sp.pi * value(f)
    Z = value(R) + sp.I * w * value(L)
    Y = value(G) + sp.I * w * value(C)
    Z0 = complex(sp.N(sp.sqrt(Z / Y)))
    g = complex(sp.N(sp.sqrt(Z * Y)))
    out = Result(Z0=fl(Z0), Z0_polar=polar(Z0), alpha=fl(g.real), beta=fl(g.imag), v_p=fl(float(sp.N(w)) / g.imag),
                 wavelength=fl(2 * math.pi / g.imag))
    if value(L) and value(C):
        out["distortionless"] = sp.simplify(value(R) / value(L) - value(G) / value(C)) == 0
    return out


def transmission_line(Z0, ZL, length=None, wavelength=None, beta=None, alpha=0, f=None, vp=None):
    """Input impedance, reflection coefficient, VSWR, return loss and V_max/V_min positions.

    ``length`` in metres (with wavelength, β, or f and v_p) or as a fraction of λ: '0.125λ'.
    """
    Z0_ = complex(sp.N(value(Z0)))
    ZL_ = complex(sp.N(phasor_or(ZL)))
    G = (ZL_ - Z0_) / (ZL_ + Z0_) if ZL_ != complex("inf") else 1
    mag = abs(G)
    out = Result(Gamma_L=fl(G), Gamma_polar=polar(G), VSWR=fl((1 + mag) / (1 - mag)) if mag < 1 else math.inf,
                 return_loss_dB=fl(-20 * math.log10(mag)) if mag > 0 else math.inf,
                 mismatch_loss_dB=fl(-10 * math.log10(1 - mag ** 2)) if mag < 1 else math.inf)
    lam = None
    if wavelength is not None:
        lam = float(value(wavelength))
    elif beta is not None:
        lam = 2 * math.pi / float(value(beta))
    elif f is not None:
        lam = float(value(vp or const.c)) / float(value(f))
    thG = math.atan2(G.imag, G.real)
    if lam:
        out["d_Vmax"] = fl((thG % (2 * math.pi)) / (4 * math.pi) * lam)
        out["d_Vmin"] = fl(((thG + math.pi) % (2 * math.pi)) / (4 * math.pi) * lam)
    if length is not None:
        sl = str(length)
        if sl.endswith("λ") or sl.endswith("lambda"):
            frac = float(value(sl.rstrip("λ").replace("lambda", "")))
            bl = 2 * math.pi * frac
        else:
            bl = 2 * math.pi * float(value(length)) / lam
        gl = complex(float(value(alpha)) * (bl * lam / (2 * math.pi) if lam else 0), bl)
        Zin = Z0_ * (ZL_ + Z0_ * np.tanh(gl)) / (Z0_ + ZL_ * np.tanh(gl))
        out["Z_in"] = fl(Zin)
        out["Z_in_polar"] = polar(Zin)
    return out


def phasor_or(v):
    pass  # (import merged)
    sv = str(v)
    if sv in ("inf", "oo", "open"):
        return sp.oo
    return phasor(v)


def quarter_wave(Z0, ZL):
    """Quarter-wave transformer impedance √(Z₀ Z_L)."""
    return Result(Z_qw=fl(sp.sqrt(value(Z0) * value(ZL))))


def single_stub(Z0, ZL, stub="short"):
    """Shunt single-stub matching: distance d from the load and stub length ℓ (in wavelengths),
    both solutions."""
    Z0_ = complex(sp.N(value(Z0)))
    zl = complex(sp.N(phasor_or(ZL))) / Z0_
    yl = 1 / zl
    G = (zl - 1) / (zl + 1)
    rows = []
    ds = np.linspace(0, 0.5, 200001)
    ys = (1 - G * np.exp(-4j * np.pi * ds)) / (1 + G * np.exp(-4j * np.pi * ds))
    idx = np.where(np.diff(np.sign(ys.real - 1)) != 0)[0]
    for i in idx[:2]:
        d = ds[i] - (ys.real[i] - 1) * (ds[i + 1] - ds[i]) / (ys.real[i + 1] - ys.real[i])
        yd = (1 - G * np.exp(-4j * np.pi * d)) / (1 + G * np.exp(-4j * np.pi * d))
        b = -yd.imag
        if stub == "short":
            l_ = (math.atan(-1 / b) / (2 * math.pi)) % 0.5 if b != 0 else 0.25
        else:
            l_ = (math.atan(b) / (2 * math.pi)) % 0.5
        rows.append([fl(d, 5), fl(yd, 5), fl(b, 5), fl(l_, 5)])
    return Result(y_L=fl(yl), solutions=Table(["d/λ", "y(d)", "stub b", "ℓ/λ"], rows), stub=f"{stub}-circuited")


def smith(ZL, Z0=50, show=True, save=None):
    """Draw a Smith chart with the normalised load and its constant-VSWR circle."""
    zl = complex(sp.N(phasor_or(ZL))) / complex(sp.N(value(Z0)))
    G = (zl - 1) / (zl + 1)
    plt = _plt()
    fig, ax = plt.subplots(figsize=(5.6, 5.6))
    th = np.linspace(0, 2 * np.pi, 400)
    ax.plot(np.cos(th), np.sin(th), color=INK_2, lw=1)
    for r in (0.2, 0.5, 1, 2, 5):
        c, rad = r / (1 + r), 1 / (1 + r)
        ax.plot(c + rad * np.cos(th), rad * np.sin(th), color="#d4d4d4", lw=0.7)
    for xv in (0.2, 0.5, 1, 2, 5):
        for sgn in (1, -1):
            zs = 1j * sgn * xv + np.linspace(0, 50, 2000)
            g = (zs - 1) / (zs + 1)
            ax.plot(g.real, g.imag, color="#d4d4d4", lw=0.7)
    ax.axhline(0, color="#d4d4d4", lw=0.7)
    ax.plot(abs(G) * np.cos(th), abs(G) * np.sin(th), color=ACCENT, lw=1.4, ls="--")
    ax.plot([G.real], [G.imag], "o", color=ACCENT, markersize=8)
    ax.annotate(f"z_L = {zl.real:.3g}{zl.imag:+.3g}j", (G.real, G.imag), textcoords="offset points", xytext=(8, 8),
                color=INK, fontsize=9)
    ax.set_aspect("equal")
    ax.set_xlim(-1.08, 1.08)
    ax.set_ylim(-1.08, 1.08)
    ax.axis("off")
    return _finish(fig, ax, "Smith chart", f"|Γ| = {abs(G):.3f}, VSWR = {(1 + abs(G)) / (1 - abs(G)):.3f}", show, save)


# --------------------------------------------------------------------------- waveguides

def waveguide(a, b, f=None, eps_r=1, mu_r=1, modes=6):
    """Rectangular waveguide: cut-off frequencies of TEₘₙ/TMₘₙ, and at f the propagating modes
    with β, λ_g, v_p, v_g and wave impedance."""
    a_, b_ = float(value(a)), float(value(b))
    v = const.c / math.sqrt(float(value(eps_r)) * float(value(mu_r)))
    eta = 376.730313 * math.sqrt(float(value(mu_r)) / float(value(eps_r)))
    rows = []
    for m in range(0, 5):
        for nn in range(0, 5):
            if m == nn == 0:
                continue
            fc = v / 2 * math.sqrt((m / a_) ** 2 + (nn / b_) ** 2)
            kinds = ["TE"] + (["TM"] if m and nn else [])
            for k in kinds:
                rows.append((fc, f"{k}{m}{nn}"))
    rows.sort()
    rows = rows[:modes]
    tab = []
    for fc, name in rows:
        line = [name, fl(fc)]
        if f is not None:
            fv = float(value(f))
            if fv > fc:
                r = math.sqrt(1 - (fc / fv) ** 2)
                beta = 2 * math.pi * fv / v * r
                Z = eta / r if name.startswith("TE") else eta * r
                line += ["yes", fl(beta), fl(2 * math.pi / beta), fl(v / r), fl(v * r), fl(Z)]
            else:
                alpha = 2 * math.pi * fc / v * math.sqrt(1 - (fv / fc) ** 2)
                line += ["no (α = %.4g Np/m)" % alpha, "", "", "", "", ""]
        tab.append(line)
    cols = ["mode", "f_c"] + (["propagates", "β", "λ_g", "v_p", "v_g", "Z_w"] if f is not None else [])
    return Result(modes=Table(cols, tab), dominant=rows[0][1], single_mode_band=(fl(rows[0][0]), fl(rows[1][0])))


def cavity(a, b, d, mode=(1, 0, 1), eps_r=1):
    """Rectangular cavity resonance f_mnp = (v/2)√((m/a)² + (n/b)² + (p/d)²)."""
    m, n_, p = mode
    v = const.c / math.sqrt(float(value(eps_r)))
    f = v / 2 * math.sqrt((m / float(value(a))) ** 2 + (n_ / float(value(b))) ** 2 + (p / float(value(d))) ** 2)
    return Result(f=fl(f))


def circular_waveguide(radius, f=None):
    """Circular waveguide dominant TE₁₁ (p′ = 1.8412) and TM₀₁ (p = 2.4049) cut-offs."""
    r = float(value(radius))
    te11 = 1.8412 * const.c / (2 * math.pi * r)
    tm01 = 2.4049 * const.c / (2 * math.pi * r)
    return Result(fc_TE11=fl(te11), fc_TM01=fl(tm01))


# --------------------------------------------------------------------------- images, multipoles, Laplace

def image_charge(q, d, kind="plane", R=None):
    """Method of images: grounded plane (image −q at −d) or grounded sphere (q′ = −qR/d at R²/d);
    induced charge and the force on q."""
    q_, d_ = value(q), value(d)
    k = 1 / (4 * sp.pi * EPS0)
    if kind == "plane":
        F = -k * q_ ** 2 / (2 * d_) ** 2
        return Result(image="−q at distance d behind the plane", force=fl(F), induced_charge=-q_)
    R_ = value(R)
    qi = -q_ * R_ / d_
    b = R_ ** 2 / d_
    F = k * q_ * qi / (d_ - b) ** 2
    return Result(image_charge=fl(qi), image_position=fl(b), force=fl(F), induced_charge=fl(qi))


def multipole(charges):
    """Monopole, dipole moment p = Σqr and traceless quadrupole Qᵢⱼ = Σq(3rᵢrⱼ − r²δᵢⱼ)."""
    Q = 0
    p = sp.zeros(3, 1)
    Qm = sp.zeros(3, 3)
    for q, pos in charges:
        qv, r = value(q), _vec(pos)
        Q += qv
        p += qv * r
        Qm += qv * (3 * r * r.T - (r.dot(r)) * sp.eye(3))
    return Result(monopole=Q, dipole=list(p), quadrupole=Qm,
                  far_potential="V ≈ kQ/r + k p·r̂/r² + (k/2) Σ Qᵢⱼ r̂ᵢ r̂ⱼ / r³")


def sphere_potential(V_surface, R="R", terms=4, inside=True):
    """Laplace's equation for a sphere with V(R, θ) given as a function of cosθ = x:
    V = Σ Aₗ rˡ Pₗ(cosθ) inside (Bₗ r^{−l−1} Pₗ outside), coefficients from the maths core's Legendre series."""
    ls = sf.advanced.legendre_series(V_surface, terms=terms)
    cs = ls["coefficients"] if "coefficients" in ls else ls.get("c", None)
    r, th = sp.symbols("r theta", positive=True)
    Rr = value(R)
    xs = sp.Symbol("x")
    series = 0
    rows = []
    coeffs = cs if cs is not None else []
    for l_, c in enumerate(coeffs):
        c = sp.nsimplify(c)
        if c == 0:
            continue
        radial = (r / Rr) ** l_ if inside else (Rr / r) ** (l_ + 1)
        series += c * radial * sp.legendre(l_, sp.cos(th))
        rows.append([l_, c])
    return Result(coefficients=Table(["l", "c_l"], rows), V=sp.simplify(series), legendre=ls)

###############################################################################
# power
###############################################################################
# Electrical machines, power electronics, power systems, drives, switchgear and measurements:
# DC machines, transformers (tests, regulation, all-day efficiency), induction motors (equivalent
# circuit, torque–slip), synchronous machines (regulation, power angle, V-curves), controlled
# rectifiers and choppers by integration, inverter harmonics by Fourier series, per-unit, line
# constants, ABCD models, sag, corona, string efficiency, Y-bus, Gauss–Seidel / Newton–Raphson
# load flow, symmetrical components and faults, swing equation and equal-area criterion,
# economic dispatch, drive dynamics, restriking voltage, travelling waves, meter extension
# and error propagation.

a_op = sp.Rational(-1, 2) + sp.sqrt(3) / 2 * sp.I     # the operator a = 1∠120°


def _power_f(v):
    return float(value(v))


def _c(v):
    return complex(sp.N(phasor(v)))


# --------------------------------------------------------------------------- DC machines

def dc_emf(P, phi, Z, N, A):
    """E = PΦZN / (60A) (A = 2 for wave, P for lap winding)."""
    return Result(E=fl(value(P) * value(phi) * value(Z) * value(N) / (60 * value(A))))


def dc_machine(V, Ra, kind="shunt_motor", IL=None, Ia=None, Rsh=None, Rse=0, N=None, Vbrush=0):
    """Shunt/series motor or generator: currents, back/generated EMF, torque and power at a load point."""
    V_, Ra_, Rse_ = _power_f(V), _power_f(Ra), _power_f(Rse)
    Ish = V_ / _power_f(Rsh) if Rsh is not None else 0.0
    motor = kind.endswith("motor")
    if Ia is None:
        IL_ = _power_f(IL)
        Ia_ = IL_ - Ish if motor else IL_ + Ish
    else:
        Ia_ = _power_f(Ia)
        IL_ = Ia_ + Ish if motor else Ia_ - Ish
    E = V_ - Ia_ * (Ra_ + Rse_) - Vbrush if motor else V_ + Ia_ * (Ra_ + Rse_) + Vbrush
    out = Result(I_a=fl(Ia_), I_sh=fl(Ish), E=fl(E), P_developed=fl(E * Ia_))
    if N is not None:
        w = 2 * math.pi * _power_f(N) / 60
        out["torque"] = fl(E * Ia_ / w)
    return out


def dc_speed(N1, E1, E2, phi1=1, phi2=1):
    """Speed equation N₂/N₁ = (E₂/E₁)(Φ₁/Φ₂)."""
    return Result(N2=fl(value(N1) * value(E2) / value(E1) * value(phi1) / value(phi2)))


def swinburne(V, I0, Ish, Ra, IL, motor=True):
    """Swinburne's no-load test: constant losses, then efficiency at a load current."""
    V_, I0_, Ish_, Ra_, IL_ = map(_power_f, (V, I0, Ish, Ra, IL))
    const_loss = V_ * I0_ - (I0_ - Ish_) ** 2 * Ra_
    Ia = IL_ - Ish_ if motor else IL_ + Ish_
    cu = Ia ** 2 * Ra_
    Pin = V_ * IL_ if motor else V_ * IL_ + const_loss + cu
    eff = (Pin - const_loss - cu) / Pin if motor else V_ * IL_ / Pin
    return Result(constant_losses=fl(const_loss), copper_loss=fl(cu), efficiency_percent=fl(100 * eff))


# --------------------------------------------------------------------------- transformers

def transformer_emf(f, N, phi_m=None, Bm=None, A=None):
    """E = 4.44 f N Φₘ."""
    ph = value(phi_m) if phi_m is not None else value(Bm) * value(A)
    return Result(E=fl(4.44 * value(f) * value(N) * ph))


def transformer_tests(oc=None, sc=None):
    """Equivalent-circuit parameters from the open-circuit (V₀, I₀, P₀) and short-circuit (V_sc, I_sc, P_sc) tests."""
    out = Result()
    if oc:
        V0, I0, P0 = map(_power_f, oc)
        cos0 = P0 / (V0 * I0)
        Iw, Im = I0 * cos0, I0 * math.sqrt(1 - cos0 ** 2)
        out.update(pf_no_load=fl(cos0), I_w=fl(Iw), I_mu=fl(Im), R0=fl(V0 / Iw), X0=fl(V0 / Im), core_loss=fl(P0))
    if sc:
        Vs, Is, Ps = map(_power_f, sc)
        Z = Vs / Is
        R = Ps / Is ** 2
        out.update(Z_eq=fl(Z), R_eq=fl(R), X_eq=fl(math.sqrt(Z * Z - R * R)), full_load_cu_loss=fl(Ps))
    return out


def transformer_performance(S, V2, R_pu=None, X_pu=None, pf=0.8, lagging=True, core_loss=None, cu_loss_fl=None,
                            load=1.0, R2=None, X2=None):
    """Regulation (approximate and exact) and efficiency at a fraction of full load; load for maximum efficiency."""
    S_, V2_ = _power_f(S), _power_f(V2)
    I2 = S_ / V2_
    if R_pu is None:
        R_pu = _power_f(R2) * I2 / V2_
        X_pu = _power_f(X2) * I2 / V2_
    r, x = _power_f(R_pu), _power_f(X_pu)
    c = _power_f(pf)
    sn = math.sqrt(1 - c * c) * (1 if lagging else -1)
    reg_approx = r * c + x * sn
    reg_exact = math.sqrt((c + r) ** 2 + (sn + x) ** 2) - 1
    out = Result(regulation_percent=fl(100 * reg_approx * load), regulation_exact_percent=fl(100 * reg_exact * load),
                 zero_regulation_pf=fl(x / math.hypot(r, x)) if True else None)
    if core_loss is not None:
        Pi, Pc = _power_f(core_loss), _power_f(cu_loss_fl) if cu_loss_fl is not None else r * S_
        k = float(load)
        Pout = k * S_ * c
        out.update(efficiency_percent=fl(100 * Pout / (Pout + Pi + k * k * Pc)),
                   max_efficiency_load_fraction=fl(math.sqrt(Pi / Pc)),
                   max_efficiency_percent=fl(100 * math.sqrt(Pi / Pc) * S_ * c / (math.sqrt(Pi / Pc) * S_ * c + 2 * Pi)))
    return out


def all_day_efficiency(S, core_loss, cu_loss_fl, schedule):
    """All-day efficiency from a schedule of (hours, load fraction, pf)."""
    Pi, Pc, S_ = _power_f(core_loss), _power_f(cu_loss_fl), _power_f(S)
    out_e = sum(h * k * S_ * pf for h, k, pf in schedule)
    cu = sum(h * k * k * Pc for h, k, pf in schedule)
    core = 24 * Pi
    return Result(output_kWh=fl(out_e / 1000), losses_kWh=fl((cu + core) / 1000),
                  all_day_efficiency_percent=fl(100 * out_e / (out_e + cu + core)))


def autotransformer(V1, V2):
    """Copper saving of an autotransformer: 1 − V₂/V₁ (step-down)."""
    k = _power_f(V2) / _power_f(V1)
    return Result(k=fl(k), copper_saving_percent=fl(100 * k), power_conducted_fraction=fl(k),
                  power_transformed_fraction=fl(1 - k))


# --------------------------------------------------------------------------- induction machines

def induction_motor(V, f, poles, R1, X1, R2, X2, Xm, slip, Rc=None, mech_loss=0, connection="star", plot=False,
                    show=True, save=None):
    """Per-phase equivalent circuit: currents, pf, air-gap power, torque, efficiency; the slip and
    value of maximum torque; starting torque — with an optional torque–slip curve."""
    Vph = _power_f(V) / (math.sqrt(3) if connection == "star" else 1)
    ns = 120 * _power_f(f) / _power_f(poles)
    ws = 2 * math.pi * ns / 60
    R1_, X1_, R2_, X2_, Xm_ = map(_power_f, (R1, X1, R2, X2, Xm))
    s_ = sp.Symbol("s", positive=True)
    Zm = 1j * Xm_ if Rc is None else (1 / (1 / _power_f(Rc) + 1 / (1j * Xm_)))
    # Thevenin of stator + magnetising branch
    Vth = Vph * Zm / (complex(R1_, X1_) + Zm)
    Zth = complex(R1_, X1_) * Zm / (complex(R1_, X1_) + Zm)
    T = 3 * abs(Vth) ** 2 * (R2_ / s_) / (ws * ((Zth.real + R2_ / s_) ** 2 + (Zth.imag + X2_) ** 2))
    smax = R2_ / math.sqrt(Zth.real ** 2 + (Zth.imag + X2_) ** 2)
    Tmax = float(T.subs(s_, smax))
    sl = _power_f(slip)
    Z2 = complex(R2_ / sl, X2_)
    Zin = complex(R1_, X1_) + Zm * Z2 / (Zm + Z2)
    I1 = Vph / Zin
    I2 = I1 * Zm / (Zm + Z2)
    Pag = 3 * abs(I2) ** 2 * R2_ / sl
    Pmech = Pag * (1 - sl)
    Pin = 3 * Vph * abs(I1) * math.cos(cmath.phase(Zin))
    Pout = Pmech - _power_f(mech_loss)
    N = ns * (1 - sl)
    out = Result(n_sync=fl(ns), speed=fl(N), I1=polar(I1), I1_mag=fl(abs(I1)), pf=fl(math.cos(cmath.phase(Zin))),
                 P_airgap=fl(Pag), rotor_cu_loss=fl(sl * Pag), P_mech=fl(Pmech), torque=fl(Pag / ws),
                 shaft_torque=fl(Pout / (2 * math.pi * N / 60)), efficiency_percent=fl(100 * Pout / Pin),
                 s_max_torque=fl(smax), T_max=fl(Tmax), T_start=fl(float(T.subs(s_, 1))))
    if plot:
        ss = np.linspace(1e-3, 1, 600)
        Tf = sp.lambdify(s_, T, "numpy")
        plot_xy(ss, [Tf(ss)], xlabel="slip s", ylabel="torque (N·m)", title="Torque–slip characteristic",
                show=show, save=save)
    return out


def slip_speed(f, poles, N=None, s=None):
    """Synchronous speed, slip ↔ speed, rotor frequency."""
    ns = 120 * _power_f(f) / _power_f(poles)
    if N is not None:
        sl = (ns - _power_f(N)) / ns
    else:
        sl = _power_f(s)
    return Result(n_sync=fl(ns), slip=fl(sl), speed=fl(ns * (1 - sl)), f_rotor=fl(sl * _power_f(f)))


def starting(method, Isc, Ifl, sfl, ratio=None):
    """Starting line current and torque as multiples of full load: DOL, star_delta, autotransformer (tap x)."""
    r = _power_f(Isc) / _power_f(Ifl)
    k = {"DOL": 1.0, "star_delta": 1 / 3}.get(method)
    if method == "autotransformer":
        k = _power_f(ratio) ** 2
    if k is None:
        raise ValueError(method)
    return Result(I_start_over_I_fl=fl(k * r), T_start_over_T_fl=fl(k * r * r * _power_f(sfl)))


# --------------------------------------------------------------------------- synchronous machines

def alternator_regulation(V, I, pf, Xs, Ra=0, lagging=True, phase_voltage=True):
    """EMF method: E = V + I(Rₐ + jXₛ); regulation (E − V)/V."""
    V_, I_ = _power_f(V), _power_f(I)
    ph = math.acos(_power_f(pf)) * (-1 if lagging else 1)
    Ic = I_ * cmath.exp(1j * ph)
    E = V_ + Ic * complex(_power_f(Ra), _power_f(Xs))
    return Result(E=polar(E), E_mag=fl(abs(E)), load_angle_deg=fl(math.degrees(cmath.phase(E))),
                  regulation_percent=fl(100 * (abs(E) - V_) / V_))


def power_angle(E, V, Xs, delta=None, P=None, plot=False, show=True, save=None):
    """P = (EV/Xₛ) sin δ (per phase), maximum power and the angle for a given P."""
    E_, V_, X_ = _power_f(E), _power_f(V), _power_f(Xs)
    Pmax = E_ * V_ / X_
    out = Result(P_max=fl(Pmax))
    if delta is not None:
        d = math.radians(_power_f(delta))
        out.update(P=fl(Pmax * math.sin(d)), Q=fl((E_ * V_ * math.cos(d) - V_ ** 2) / X_),
                   synchronising_power_per_rad=fl(Pmax * math.cos(d)))
    if P is not None:
        out["delta_deg"] = fl(math.degrees(math.asin(_power_f(P) / Pmax)))
    if plot:
        ds = np.linspace(0, math.pi, 400)
        plot_xy(np.degrees(ds), [Pmax * np.sin(ds)], xlabel="δ (degrees)", ylabel="P", title="Power–angle curve",
                show=show, save=save)
    return out


def v_curves(V, Xs, powers, E_range, show=True, save=None):
    """Armature current against excitation E for constant power (cylindrical rotor motor)."""
    V_, X_ = _power_f(V), _power_f(Xs)
    Es = np.linspace(_power_f(E_range[0]), _power_f(E_range[1]), 400)
    ys = []
    for P in powers:
        Pv = _power_f(P)
        with np.errstate(all="ignore"):
            d = np.arcsin(Pv * X_ / (Es * V_))
            Ia = np.abs((V_ - Es * np.exp(-1j * d)) / (1j * X_))
        ys.append(Ia)
    return plot_xy(Es, ys, labels=[f"P = {p}" for p in powers], xlabel="E (excitation)", ylabel="I_a",
                   title="Synchronous motor V-curves", show=show, save=save)


def salient_pole(V, I, pf, Xd, Xq, lagging=True):
    """Two-reaction theory: load angle, E₀, Id, Iq for a salient-pole generator."""
    V_, I_ = _power_f(V), _power_f(I)
    ph = math.acos(_power_f(pf)) * (1 if lagging else -1)
    psi = math.atan((V_ * math.sin(ph) + I_ * _power_f(Xq)) / (V_ * math.cos(ph)))
    d = psi - ph
    Id, Iq = I_ * math.sin(psi), I_ * math.cos(psi)
    E0 = V_ * math.cos(d) + Id * _power_f(Xd)
    return Result(delta_deg=fl(math.degrees(d)), I_d=fl(Id), I_q=fl(Iq), E0=fl(E0),
                  regulation_percent=fl(100 * (E0 - V_) / V_))


# --------------------------------------------------------------------------- power electronics

def controlled_rectifier(Vm, alpha, kind="1ph_full", load="R", R=None, E=0):
    """Phase-controlled rectifier output by integrating over a period (symbolic α in degrees).

    kind: '1ph_half', '1ph_full' (bridge or mid-point), '3ph_half', '3ph_full'; load: 'R' or 'RL' (continuous).
    """
    th = sp.Symbol("theta")
    a = value(alpha) * sp.pi / 180
    Vm_ = value(Vm)
    v = Vm_ * sp.sin(th)
    if kind == "1ph_half":
        lo, hi, T = a, sp.pi if load == "R" else sp.pi + a, 2 * sp.pi
    elif kind == "1ph_full":
        lo, hi, T = a, sp.pi if load == "R" else sp.pi + a, sp.pi
    elif kind == "3ph_half":
        lo, hi, T = sp.pi / 6 + a, (5 * sp.pi / 6 if load == "R" and value(alpha) > 30 else 5 * sp.pi / 6 + a), 2 * sp.pi / 3
        if load == "R" and value(alpha) > 30:
            hi = sp.pi
    elif kind == "3ph_full":
        v = sp.sqrt(3) * Vm_ * sp.sin(th + sp.pi / 6)   # line voltage, Vm = phase peak
        lo, hi, T = sp.pi / 3 + a - sp.pi / 6, 2 * sp.pi / 3 + a - sp.pi / 6, sp.pi / 3
        if load == "R" and value(alpha) > 60:
            hi = 5 * sp.pi / 6
    else:
        raise ValueError(kind)
    Vdc = sp.simplify(sp.integrate(v, (th, lo, hi)) / T)
    Vrms = sp.simplify(sp.sqrt(sp.integrate(v ** 2, (th, lo, hi)) / T))
    out = Result(V_dc=Vdc, V_dc_value=fl(Vdc), V_rms=fl(Vrms), form_factor=fl(Vrms / Vdc) if Vdc != 0 else sp.oo,
                 ripple_factor=fl(sp.sqrt((Vrms / Vdc) ** 2 - 1)) if Vdc != 0 else sp.oo)
    if R is not None:
        out["I_dc"] = fl((Vdc - value(E)) / value(R))
        out["P_load"] = fl(Vrms ** 2 / value(R)) if load == "R" else fl(out["I_dc"] ** 2 * value(R))
    return out


def chopper(kind, Vin, D, L=None, C=None, R=None, f=None):
    """DC–DC converters (CCM): output voltage, inductor ripple, output ripple, critical inductance."""
    Vi, d = _power_f(Vin), _power_f(D)
    if kind == "buck":
        Vo = d * Vi
    elif kind == "boost":
        Vo = Vi / (1 - d)
    elif kind in ("buckboost", "buck-boost"):
        Vo = -d * Vi / (1 - d)
    elif kind == "cuk":
        Vo = -d * Vi / (1 - d)
    else:
        raise ValueError(kind)
    out = Result(V_out=fl(Vo))
    if R is not None:
        Io = abs(Vo) / _power_f(R)
        out["I_out"] = fl(Io)
        out["I_in"] = fl(abs(Vo) * Io / Vi)
    if f is not None and L is not None:
        fs, L_ = _power_f(f), _power_f(L)
        dI = (Vi - Vo) * d / (fs * L_) if kind == "buck" else Vi * d / (fs * L_)
        out["delta_I_L"] = fl(dI)
        if R is not None:
            R_ = _power_f(R)
            Lc = (1 - d) * R_ / (2 * fs) if kind == "buck" else d * (1 - d) ** 2 * R_ / (2 * fs)
            out["L_critical"] = fl(Lc)
            out["mode"] = "CCM" if L_ > Lc else "DCM"
        if C is not None:
            Cv = _power_f(C)
            if kind == "buck":
                dV = dI / (8 * fs * Cv)
            else:
                dV = abs(Vo) * d / (_power_f(R) * fs * Cv) if R is not None else None
            out["delta_V_out"] = fl(dV)
    return out


def inverter_harmonics(kind="square", Vdc=1, n_max=15, width=None, m=None, plot=False, show=True, save=None):
    """Fourier analysis of inverter output (lb.transforms.fourier_series): harmonic amplitudes,
    fundamental, THD. kind: 'square' (half-bridge ±Vdc/2 or full-bridge ±Vdc), 'quasi' (pulse width in degrees),
    'spwm' needs m (amplitude modulation index, linear region)."""
    Vd = _power_f(Vdc)
    if kind == "spwm":
        V1 = _power_f(m) * Vd / 2
        return Result(V1_peak=fl(V1), V1_rms=fl(V1 / math.sqrt(2)), note="half-bridge; harmonics near multiples of m_f")
    nn = sp.Symbol("n", positive=True, integer=True)
    th = sp.Symbol("theta")
    Vd = value(Vdc)
    if kind == "square":
        b = sp.simplify(2 / sp.pi * sp.integrate(Vd * sp.sin(nn * th), (th, 0, sp.pi)))
    else:
        w2 = value(width) * sp.pi / 360
        b = sp.simplify(2 / sp.pi * sp.integrate(Vd * sp.sin(nn * th), (th, sp.pi / 2 - w2, sp.pi / 2 + w2)))
    rows, harm = [], []
    for k in range(1, n_max + 1):
        bk = sp.nsimplify(b.subs(nn, k))
        if bk != 0:
            rows.append([k, bk, fl(bk), fl(bk / sp.sqrt(2))])
            harm.append(float(bk))
    V1 = harm[0]
    Vrms_total = float(Vd) if kind == "square" else float(Vd) * math.sqrt(_power_f(width) / 180)
    thd = math.sqrt(max(Vrms_total ** 2 - (V1 / math.sqrt(2)) ** 2, 0)) / (V1 / math.sqrt(2))
    out = Result(b_n=b, harmonics=Table(["n", "b_n", "peak", "rms"], rows), V1_rms=fl(V1 / math.sqrt(2)),
                 THD_percent=fl(100 * thd))
    if plot:
        plt = _plt()
        fig, ax = plt.subplots(figsize=(7, 3.8))
        ax.bar([r[0] for r in rows], [abs(r[2]) for r in rows], color=ACCENT, width=0.6)
        ax.set_xlabel("harmonic n")
        ax.set_ylabel("peak amplitude")
        _style(ax)
        _finish(fig, ax, "Inverter output spectrum", None, show, save)
    return out


def ac_voltage_controller(Vs, alpha, R=None):
    """Single-phase AC voltage controller (resistive load): V_rms = V_s √((π − α + ½ sin 2α)/π)."""
    th = sp.Symbol("theta")
    a = value(alpha) * sp.pi / 180
    Vm = sp.sqrt(2) * value(Vs)
    Vrms = sp.sqrt(sp.integrate((Vm * sp.sin(th)) ** 2, (th, a, sp.pi)) / sp.pi)
    out = Result(V_rms=fl(Vrms))
    if R is not None:
        out.update(I_rms=fl(Vrms / value(R)), P=fl(Vrms ** 2 / value(R)), pf=fl(Vrms / value(Vs)))
    return out


# --------------------------------------------------------------------------- per unit & lines

def per_unit(base_MVA, base_kV, Z=None, I=None, new_MVA=None, new_kV=None, Z_pu=None):
    """Base impedance/current, ohms ↔ per unit, and change of base."""
    S, V = _power_f(base_MVA), _power_f(base_kV)
    Zb = V ** 2 / S
    Ib = S * 1e6 / (math.sqrt(3) * V * 1e3)
    out = Result(Z_base=fl(Zb), I_base=fl(Ib))
    if Z is not None:
        out["Z_pu"] = fl(_c(Z) / Zb)
    if I is not None:
        out["I_pu"] = fl(_power_f(I) / Ib)
    if Z_pu is not None and new_MVA is not None:
        nk = _power_f(new_kV) if new_kV is not None else V
        out["Z_pu_new"] = fl(_c(Z_pu) * (_power_f(new_MVA) / S) * (V / nk) ** 2)
    return out


def gmd_gmr(positions=None, radius=None, bundle=None, spacing=None, transposed=True):
    """GMR (r′ = 0.7788 r, bundles) and GMD of a 3-phase line from conductor positions."""
    r = _power_f(radius)
    gmr = 0.7788 * r
    gmr_c = r
    if bundle:
        nb, d = int(bundle), _power_f(spacing)
        if nb == 2:
            gmr, gmr_c = math.sqrt(gmr * d), math.sqrt(r * d)
        elif nb == 3:
            gmr, gmr_c = (gmr * d * d) ** (1 / 3), (r * d * d) ** (1 / 3)
        elif nb == 4:
            gmr, gmr_c = 1.09 * (gmr * d ** 3) ** 0.25, 1.09 * (r * d ** 3) ** 0.25
    out = Result(GMR_L=fl(gmr), GMR_C=fl(gmr_c))
    if positions is not None:
        p = [complex(*map(_power_f, xy)) for xy in positions]
        D = [abs(p[0] - p[1]), abs(p[1] - p[2]), abs(p[2] - p[0])]
        out["GMD"] = fl((D[0] * D[1] * D[2]) ** (1 / 3))
    return out


def line_constants(GMD, GMR_L=None, r=None, GMR_C=None, f=50, length=1):
    """Inductance 2×10⁻⁷ ln(GMD/GMR) H/m and capacitance 2πε₀/ln(GMD/r) F/m per phase."""
    D = _power_f(GMD)
    gl = _power_f(GMR_L) if GMR_L is not None else 0.7788 * _power_f(r)
    gc = _power_f(GMR_C) if GMR_C is not None else _power_f(r)
    L = 2e-7 * math.log(D / gl)
    C = 2 * math.pi * 8.854187813e-12 / math.log(D / gc)
    km = _power_f(length) * 1000
    return Result(L_per_km=fl(L * 1000), C_per_km=fl(C * 1000), X_L_per_km=fl(2 * math.pi * _power_f(f) * L * 1000),
                  L_total=fl(L * km), C_total=fl(C * km), charging_X_C=fl(1 / (2 * math.pi * _power_f(f) * C * km)))


def abcd_line(z, y=0, length=1, model="short"):
    """ABCD constants of a line from per-unit-length series z and shunt y (complex, per km).
    model: short, nominal_pi, nominal_T, long (exact, with Z_c and γ)."""
    zz, yy, L = _c(z), _c(y), _power_f(length)
    Z, Y = zz * L, yy * L
    if model == "short":
        A, B, C, D = 1, Z, 0, 1
    elif model == "nominal_pi":
        A = D = 1 + Y * Z / 2
        B, C = Z, Y * (1 + Y * Z / 4)
    elif model == "nominal_T":
        A = D = 1 + Y * Z / 2
        B, C = Z * (1 + Y * Z / 4), Y
    elif model == "long":
        Zc = cmath.sqrt(zz / yy)
        gl = cmath.sqrt(zz * yy) * L
        A = D = cmath.cosh(gl)
        B, C = Zc * cmath.sinh(gl), cmath.sinh(gl) / Zc
    else:
        raise ValueError(model)
    out = Result(A=fl(A), B=fl(B), C=fl(C), D=fl(D), check_AD_minus_BC=fl(A * D - B * C))
    if model == "long":
        out.update(Z_c=fl(Zc), gamma_l=fl(gl))
    return out


def line_performance(abcd, VR_kV, P_MW, pf=0.8, lagging=True):
    """Sending-end voltage/current, regulation and efficiency from ABCD and the receiving-end load."""
    A, B, C, D = (complex(abcd[k]) for k in ("A", "B", "C", "D"))
    VR = _power_f(VR_kV) * 1e3 / math.sqrt(3)
    IR_mag = _power_f(P_MW) * 1e6 / (math.sqrt(3) * _power_f(VR_kV) * 1e3 * _power_f(pf))
    IR = IR_mag * cmath.exp(-1j * math.acos(_power_f(pf)) * (1 if lagging else -1))
    VS = A * VR + B * IR
    IS = C * VR + D * IR
    PS = 3 * (VS * IS.conjugate()).real
    VRnl = abs(VS) / abs(A)
    return Result(V_S_line_kV=fl(abs(VS) * math.sqrt(3) / 1e3), V_S_angle_deg=fl(math.degrees(cmath.phase(VS))),
                  I_S=polar(IS), pf_S=fl(math.cos(cmath.phase(VS) - cmath.phase(IS))),
                  regulation_percent=fl(100 * (VRnl - VR) / VR), efficiency_percent=fl(100 * _power_f(P_MW) * 1e6 / PS),
                  P_S_MW=fl(PS / 1e6))


def sag(w, span, T, supports_level=True, h=None, wind=0, ice_w=0, catenary=False):
    """Conductor sag: parabolic S = wl²/(8T) (with ice/wind the resultant load), or the catenary;
    unequal supports given height difference h."""
    wv = math.hypot(_power_f(w) + _power_f(ice_w), _power_f(wind))
    L, T_ = _power_f(span), _power_f(T)
    if catenary:
        c = T_ / wv
        S = c * (math.cosh(L / (2 * c)) - 1)
        length = 2 * c * math.sinh(L / (2 * c))
        return Result(sag=fl(S), conductor_length=fl(length), parameter_c=fl(c))
    if h is None:
        S = wv * L ** 2 / (8 * T_)
        out = Result(sag=fl(S), conductor_length=fl(L + 8 * S ** 2 / (3 * L)), resultant_load=fl(wv))
        if wind:
            out["vertical_sag"] = fl(S * (_power_f(w) + _power_f(ice_w)) / wv)
            out["sag_angle_deg"] = fl(math.degrees(math.atan(_power_f(wind) / (_power_f(w) + _power_f(ice_w)))))
        return out
    hv = _power_f(h)
    x1 = L / 2 - T_ * hv / (wv * L)
    x2 = L / 2 + T_ * hv / (wv * L)
    return Result(x1=fl(x1), x2=fl(x2), sag_lower=fl(wv * x1 ** 2 / (2 * T_)), sag_upper=fl(wv * x2 ** 2 / (2 * T_)))


def corona(r_cm, D_cm, m0=1, mv=None, delta=None, p_cmHg=76, T_C=25, g0=21.1, f=50, V_kV=None):
    """Disruptive and visual critical voltages (Peek) and corona loss."""
    r, D = _power_f(r_cm), _power_f(D_cm)
    d = _power_f(delta) if delta is not None else 3.92 * _power_f(p_cmHg) / (273 + _power_f(T_C))
    Vd = _power_f(m0) * g0 * d * r * math.log(D / r)
    out = Result(delta=fl(d), V_disruptive_kV=fl(Vd))
    mv_ = _power_f(mv) if mv is not None else None
    if mv_ is not None:
        out["V_visual_kV"] = fl(mv_ * g0 * d * r * (1 + 0.3 / math.sqrt(d * r)) * math.log(D / r))
    if V_kV is not None:
        Vp = _power_f(V_kV)
        loss = 242.2 / d * (_power_f(f) + 25) * math.sqrt(r / D) * (Vp - Vd) ** 2 * 1e-5 if Vp > Vd else 0
        out["peek_loss_kW_per_km_per_phase"] = fl(loss)
    return out


def string_efficiency(n, m, V=None):
    """Voltage distribution over an n-disc suspension string with shunt/self capacitance ratio m."""
    k = _power_f(m)
    v = [sp.Integer(1)]
    for i in range(1, int(n)):
        # V_{i+1} = V_i + k Σ_{j≤i} V_j  (node equation at each link)
        v.append(v[-1] + k * sum(v))
    total = sum(v)
    fr = [fl(x / total) for x in v]
    eff = total / (int(n) * v[-1])
    out = Result(fractions_top_to_bottom=fr, string_efficiency_percent=fl(100 * eff))
    if V is not None:
        out["disc_voltages"] = [fl(_power_f(V) * x / total) for x in v]
    return out


def cable(r, R, V, eps_r=1, rho=None, length=1, f=50):
    """Single-core cable: max/min dielectric stress, most economical r = R/e, capacitance, charging
    current, insulation resistance."""
    r_, R_, V_ = _power_f(r), _power_f(R), _power_f(V)
    g_max = V_ / (r_ * math.log(R_ / r_))
    C = 2 * math.pi * 8.854187813e-12 * _power_f(eps_r) / math.log(R_ / r_) * _power_f(length)
    out = Result(g_max=fl(g_max), g_min=fl(V_ / (R_ * math.log(R_ / r_))), economical_r=fl(R_ / math.e),
                 C=fl(C), charging_current=fl(2 * math.pi * _power_f(f) * C * V_))
    if rho is not None:
        out["insulation_resistance"] = fl(_power_f(rho) / (2 * math.pi * _power_f(length)) * math.log(R_ / r_))
    return out


# --------------------------------------------------------------------------- network solution

def ybus(lines, n=None):
    """Bus admittance matrix from (from, to, z_series, y_shunt_total) line data (buses numbered from 1)."""
    nb = n or max(max(int(l[0]), int(l[1])) for l in lines)
    Y = sp.zeros(nb, nb)
    for ln in lines:
        i, k = int(ln[0]) - 1, int(ln[1]) - 1
        yv = 1 / phasor(ln[2])
        ysh = phasor(ln[3]) / 2 if len(ln) > 3 else 0
        Y[i, i] += yv + ysh
        Y[k, k] += yv + ysh
        Y[i, k] -= yv
        Y[k, i] -= yv
    Y = Y.applyfunc(lambda q: sp.nsimplify(sp.expand_complex(q)))
    return Result(Y=Y, Z=Y.inv().applyfunc(lambda q: fl(sp.expand_complex(q))) if Y.det() != 0 else None)


def load_flow(Y, buses, method="newton", tol=1e-6, max_iter=50, accel=1.0):
    """Load flow by Gauss–Seidel or Newton–Raphson (polar), with the iteration table.

    buses: list of dicts, e.g. {"type": "slack", "V": 1.05}, {"type": "PV", "P": 0.5, "V": 1.02},
    {"type": "PQ", "P": -0.6, "Q": -0.25} (injected, per unit).
    """
    Ym = np.array([[complex(sp.N(Y[i, k])) for k in range(Y.cols)] for i in range(Y.rows)])
    N = len(buses)
    V = np.array([complex(_power_f(b.get("V", 1.0))) for b in buses])
    kinds = [b["type"] for b in buses]
    P = np.array([_power_f(b.get("P", 0)) for b in buses])
    Q = np.array([_power_f(b.get("Q", 0)) for b in buses])
    rows = []
    if method.startswith("gauss"):
        for it in range(1, max_iter + 1):
            Vold = V.copy()
            for i in range(N):
                if kinds[i] == "slack":
                    continue
                if kinds[i] == "PV":
                    Q[i] = -np.imag(np.conj(V[i]) * (Ym[i] @ V))
                Vi = ((P[i] - 1j * Q[i]) / np.conj(V[i]) - (Ym[i] @ V - Ym[i, i] * V[i])) / Ym[i, i]
                if kinds[i] == "PV":
                    Vi = abs(V[i]) * Vi / abs(Vi)
                V[i] = V[i] + accel * (Vi - V[i]) if kinds[i] == "PQ" else Vi
            dv = np.max(np.abs(V - Vold))
            rows.append([it] + [f"{abs(v):.5f}∠{math.degrees(cmath.phase(v)):.4f}°" for v in V] + [f"{dv:.2e}"])
            if dv < tol:
                break
    else:
        pv = [i for i in range(N) if kinds[i] != "slack"]
        pq = [i for i in range(N) if kinds[i] == "PQ"]
        Vm, th = np.abs(V), np.angle(V)
        for it in range(1, max_iter + 1):
            Vc = Vm * np.exp(1j * th)
            S = Vc * np.conj(Ym @ Vc)
            dP = P[pv] - S.real[pv]
            dQ = Q[pq] - S.imag[pq]
            mis = np.concatenate([dP, dQ])
            rows.append([it] + [f"{m:.5f}∠{math.degrees(a):.4f}°" for m, a in zip(Vm, th)] + [f"{np.max(np.abs(mis)):.2e}"])
            if np.max(np.abs(mis)) < tol:
                break
            J = np.zeros((len(mis), len(mis)))
            G, B = Ym.real, Ym.imag
            for a, i in enumerate(pv):
                for b_, k in enumerate(pv):
                    if i == k:
                        J[a, b_] = -S.imag[i] - B[i, i] * Vm[i] ** 2
                    else:
                        J[a, b_] = Vm[i] * Vm[k] * (G[i, k] * math.sin(th[i] - th[k]) - B[i, k] * math.cos(th[i] - th[k]))
                for b_, k in enumerate(pq):
                    if i == k:
                        J[a, len(pv) + b_] = S.real[i] / Vm[i] + G[i, i] * Vm[i]
                    else:
                        J[a, len(pv) + b_] = Vm[i] * (G[i, k] * math.cos(th[i] - th[k]) + B[i, k] * math.sin(th[i] - th[k]))
            for a, i in enumerate(pq):
                for b_, k in enumerate(pv):
                    if i == k:
                        J[len(pv) + a, b_] = S.real[i] - G[i, i] * Vm[i] ** 2
                    else:
                        J[len(pv) + a, b_] = -Vm[i] * Vm[k] * (G[i, k] * math.cos(th[i] - th[k]) + B[i, k] * math.sin(th[i] - th[k]))
                for b_, k in enumerate(pq):
                    if i == k:
                        J[len(pv) + a, len(pv) + b_] = S.imag[i] / Vm[i] - B[i, i] * Vm[i]
                    else:
                        J[len(pv) + a, len(pv) + b_] = Vm[i] * (G[i, k] * math.sin(th[i] - th[k]) - B[i, k] * math.cos(th[i] - th[k]))
            dx = np.linalg.solve(J, mis)
            th[pv] += dx[: len(pv)]
            Vm[pq] += dx[len(pv):]
        V = Vm * np.exp(1j * th)
    S = V * np.conj(Ym @ V)
    cols = ["iter"] + [f"V{i + 1}" for i in range(N)] + ["max change" if method.startswith("gauss") else "max mismatch"]
    flows = Table(["bus", "|V|", "angle (°)", "P inj", "Q inj"],
                  [[i + 1, fl(abs(v), 6), fl(math.degrees(cmath.phase(v)), 6), fl(s_.real, 6), fl(s_.imag, 6)] for i, (v, s_) in enumerate(zip(V, S))])
    return Result(iterations=Table(cols, rows), buses=flows, losses=fl(S.real.sum(), 6))


# --------------------------------------------------------------------------- faults

def symmetrical_components(Va, Vb=None, Vc=None, inverse=False):
    """Fortescue: [V₀, V₁, V₂] = (1/3)[[1,1,1],[1,a,a²],[1,a²,a]] [Va, Vb, Vc] (inverse=True goes back)."""
    A = sp.Matrix([[1, 1, 1], [1, a_op ** 2, a_op], [1, a_op, a_op ** 2]])
    v = sp.Matrix([phasor(Va), phasor(Vb), phasor(Vc)])
    if inverse:
        r = (A * v).applyfunc(lambda q: sp.nsimplify(sp.expand_complex(q)))
        return Result(Va=polar(r[0]), Vb=polar(r[1]), Vc=polar(r[2]), exact=list(r))
    r = (A.inv() * v).applyfunc(lambda q: sp.simplify(sp.expand_complex(q)))
    return Result(V0=polar(r[0]) if r[0] != 0 else 0, V1=polar(r[1]) if r[1] != 0 else 0,
                  V2=polar(r[2]) if r[2] != 0 else 0, exact=list(r))


def fault(kind, Z1, Z2=None, Z0=None, Zf=0, E=1):
    """Fault currents (per unit) at a bus with Thevenin sequence impedances.

    kind: '3ph', 'LG', 'LL', 'LLG'. Returns sequence currents and phase currents.
    """
    E_ = _c(E)
    z1 = _c(Z1)
    z2 = _c(Z2) if Z2 is not None else z1
    z0 = _c(Z0) if Z0 is not None else z1
    zf = _c(Zf)
    a = complex(sp.N(a_op))
    if kind == "3ph":
        I1 = E_ / (z1 + zf)
        I0 = I2 = 0
    elif kind == "LG":
        I1 = E_ / (z1 + z2 + z0 + 3 * zf)
        I0 = I2 = I1
    elif kind == "LL":
        I1 = E_ / (z1 + z2 + zf)
        I2, I0 = -I1, 0
    elif kind == "LLG":
        I1 = E_ / (z1 + z2 * (z0 + 3 * zf) / (z2 + z0 + 3 * zf))
        I2 = -I1 * (z0 + 3 * zf) / (z2 + z0 + 3 * zf)
        I0 = -I1 * z2 / (z2 + z0 + 3 * zf)
    else:
        raise ValueError(kind)
    Ia = I0 + I1 + I2
    Ib = I0 + a * a * I1 + a * I2
    Ic = I0 + a * I1 + a * a * I2
    return Result(I0=polar(I0) if I0 else 0, I1=polar(I1), I2=polar(I2) if I2 else 0,
                  Ia=polar(Ia) if abs(Ia) > 1e-12 else 0, Ib=polar(Ib) if abs(Ib) > 1e-12 else 0,
                  Ic=polar(Ic) if abs(Ic) > 1e-12 else 0, I_fault_mag=fl(max(abs(Ia), abs(Ib), abs(Ic))),
                  ground_current=polar(3 * I0) if I0 else 0)


def short_circuit_mva(base_MVA, X_pu):
    """Fault MVA = base MVA / X_pu."""
    return Result(fault_MVA=fl(_power_f(base_MVA) / _power_f(X_pu)))


# --------------------------------------------------------------------------- stability

def swing_equation(H, f, Pm, Pmax_fault, Pmax_post=None, delta0=None, Pmax_pre=None, t_clear=None, t_end=1.0,
                   plot=False, show=True, save=None):
    """Solve M d²δ/dt² = Pm − Pmax sin δ (M = H/(π f) in pu·s²/rad) through a fault and after clearing."""
    from scipy.integrate import solve_ivp
    Hh, fv, Pm_ = _power_f(H), _power_f(f), _power_f(Pm)
    M = Hh / (math.pi * fv)
    d0 = math.radians(_power_f(delta0)) if delta0 is not None else math.asin(Pm_ / _power_f(Pmax_pre))
    Pf, Pp = _power_f(Pmax_fault), _power_f(Pmax_post if Pmax_post is not None else Pmax_pre)
    tc = _power_f(t_clear) if t_clear is not None else math.inf

    def rhs(tt, yv):
        Pmax = Pf if tt < tc else Pp
        return [yv[1], (Pm_ - Pmax * math.sin(yv[0])) / M]

    sol = solve_ivp(rhs, (0, _power_f(t_end)), [d0, 0], max_step=1e-3, rtol=1e-8)
    deg = np.degrees(sol.y[0])
    stable = bool(np.max(deg) < 180)
    out = Result(delta0_deg=fl(math.degrees(d0)), max_delta_deg=fl(float(np.max(deg))), stable=stable)
    if plot:
        plot_xy(sol.t, [deg], xlabel="t (s)", ylabel="δ (degrees)", title="Swing curve", show=show, save=save)
    return out


def equal_area(Pm, Pmax_pre, Pmax_fault=0, Pmax_post=None, H=None, f=50):
    """Equal-area criterion: critical clearing angle (and time when the fault P_max is zero)."""
    Pm_, P1 = _power_f(Pm), _power_f(Pmax_pre)
    P2 = _power_f(Pmax_fault)
    P3 = _power_f(Pmax_post) if Pmax_post is not None else P1
    d0 = math.asin(Pm_ / P1)
    dmax = math.pi - math.asin(Pm_ / P3)
    c = (Pm_ * (dmax - d0) + P3 * math.cos(dmax) - P2 * math.cos(d0)) / (P3 - P2)
    dcr = math.acos(c)
    out = Result(delta0_deg=fl(math.degrees(d0)), delta_max_deg=fl(math.degrees(dmax)), delta_cr_deg=fl(math.degrees(dcr)))
    if H is not None and P2 == 0:
        tcr = math.sqrt(2 * _power_f(H) * (dcr - d0) / (math.pi * _power_f(f) * Pm_))
        out["t_cr"] = fl(tcr)
    return out


def economic_dispatch(costs, demand, limits=None, B=None):
    """Equal incremental cost dispatch (Lagrange multipliers): Cᵢ(P) given as strings in P,
    optional (min, max) limits; transmission losses ignored unless B coefficients are given."""
    P = sp.Symbol("P", positive=True)
    lam = sp.Symbol("lambda", positive=True)
    Cs = [value(c).xreplace({q: P for q in value(c).free_symbols if q.name == "P"}) for c in costs]
    ICs = [sp.diff(c, P) for c in Cs]
    PD = _power_f(demand)
    fixed = {}
    for _ in range(len(Cs) + 1):
        free = [i for i in range(len(Cs)) if i not in fixed]
        Ps = {i: sp.solve(sp.Eq(ICs[i], lam), P)[0] for i in free}
        lv = sp.solve(sp.Eq(sum(Ps.values()) + sum(fixed.values()), PD), lam)
        lv = [x for x in lv if x.is_real][0]
        vals = {i: float(Ps[i].subs(lam, lv)) for i in free}
        changed = False
        if limits:
            for i, v in vals.items():
                lo, hi = map(_power_f, limits[i])
                if v < lo:
                    fixed[i] = lo
                    changed = True
                elif v > hi:
                    fixed[i] = hi
                    changed = True
        if not changed:
            break
    vals.update(fixed)
    cost = sum(float(Cs[i].subs(P, vals[i])) for i in range(len(Cs)))
    rows = [[i + 1, fl(vals[i]), fl(ICs[i].subs(P, vals[i])), "at limit" if i in fixed else ""] for i in range(len(Cs))]
    return Result(lambda_=fl(lv), dispatch=Table(["unit", "P", "dC/dP", ""], rows), total_cost=fl(cost))


# --------------------------------------------------------------------------- drives

def drive_dynamics(J, Tm, TL, w0=0, t_end=None, plot=False, show=True, save=None):
    """J dω/dt = T_m(ω) − T_L(ω): equilibrium speeds and their steady-state stability
    (stable if d(T_L − T_m)/dω > 0), and ω(t) solved by the maths core's ODE solver."""
    wv = sp.Symbol("omega")
    Tm_ = value(Tm).xreplace({q: wv for q in value(Tm).free_symbols if q.name in ("omega", "w")})
    TL_ = value(TL).xreplace({q: wv for q in value(TL).free_symbols if q.name in ("omega", "w")})
    eqs = [r for r in sp.solve(sp.Eq(Tm_, TL_), wv) if r.is_real]
    rows = []
    for r in eqs:
        d = sp.diff(TL_ - Tm_, wv).subs(wv, r)
        rows.append([fl(r), "stable" if d > 0 else "unstable"])
    out = Result(equilibria=Table(["ω", "steady state"], rows))
    ode = sf.parse(f"w(t): {sp.sstr(value(J))} w' = {sp.sstr(Tm_ - TL_).replace('omega', 'w')}")
    try:
        sol = ode.solution(ics={"w(0)": value(w0)})
        out["omega_t"] = sol.expr if hasattr(sol, "expr") else sol
    except Exception as exc:   # nonlinear speed–torque laws
        out["omega_t"] = f"no closed form ({type(exc).__name__}); use plot=True for the numeric curve"
    if plot:
        from scipy.integrate import solve_ivp
        f_ = sp.lambdify(wv, (Tm_ - TL_) / value(J), "numpy")
        T = _power_f(t_end) if t_end else 10.0
        sol_n = solve_ivp(lambda tt, yv: [f_(yv[0])], (0, T), [float(value(w0))], max_step=T / 500)
        plot_xy(sol_n.t, [sol_n.y[0]], xlabel="t (s)", ylabel="ω (rad/s)", title="Drive speed", show=show, save=save)
    return out


def motor_heating(theta_final, tau, t_on=None, theta0=0, cooling_tau=None):
    """θ(t) = θ_f (1 − e^{−t/τ}) + θ₀ e^{−t/τ}; short-time rating overload factor."""
    tf, ta = _power_f(theta_final), _power_f(tau)
    out = Result(theta="θ_f(1 − e^{−t/τ}) + θ₀e^{−t/τ}")
    if t_on is not None:
        to = _power_f(t_on)
        out["theta_at_t"] = fl(tf * (1 - math.exp(-to / ta)) + _power_f(theta0) * math.exp(-to / ta))
        out["short_time_overload_factor"] = fl(math.sqrt(1 / (1 - math.exp(-to / ta))))
    return out


# --------------------------------------------------------------------------- switchgear & HV

def restriking_voltage(V, L, C, R=None):
    """Restriking voltage after current zero: v = V(1 − cos ω_n t), f_n = 1/(2π√LC), peak 2V, RRRV."""
    V_, L_, C_ = _power_f(V), _power_f(L), _power_f(C)
    wn = 1 / math.sqrt(L_ * C_)
    out = Result(f_n=fl(wn / (2 * math.pi)), peak=fl(2 * V_), t_peak=fl(math.pi / wn),
                 max_RRRV=fl(V_ * wn), average_RRRV=fl(2 * V_ / (math.pi / wn)))
    if R is not None:
        out["critical_R"] = fl(0.5 * math.sqrt(L_ / C_))
    return out


def current_chopping(i, L, C):
    """Prospective overvoltage when chopping current i: v = i √(L/C)."""
    return Result(V=fl(_power_f(i) * math.sqrt(_power_f(L) / _power_f(C))))


def breaker_rating(MVA, kV):
    """Breaking current, making current (2.55 × peak factor) and short-time rating."""
    Ib = _power_f(MVA) * 1e6 / (math.sqrt(3) * _power_f(kV) * 1e3)
    return Result(breaking_current_rms=fl(Ib), making_current_peak=fl(2.55 * Ib))


def travelling_wave(V, Z1, Z2=None, Zs=None):
    """Wave at a junction Z₁ → Z₂ (or Z₂ ∥ … given as a list): reflected/transmitted voltage and current."""
    z1 = _power_f(Z1)
    if isinstance(Z2, (list, tuple)):
        z2 = 1 / sum(1 / _power_f(x) for x in Z2)
    elif Z2 in (None, "open", "inf"):
        z2 = math.inf
    else:
        z2 = _power_f(Z2)
    V_ = _power_f(V)
    if z2 == math.inf:
        tau, rho = 2.0, 1.0
    else:
        tau = 2 * z2 / (z1 + z2)
        rho = (z2 - z1) / (z1 + z2)
    return Result(transmitted_V=fl(tau * V_), reflected_V=fl(rho * V_), transmitted_I=fl(tau * V_ / z2) if z2 != math.inf else 0,
                  reflected_I=fl(-rho * V_ / z1), refraction_coeff=fl(tau), reflection_coeff=fl(rho))


def paschen(pd, A=15, B=365, gamma=0.01):
    """Paschen's law V_b = B·pd / (ln(A·pd) − ln(ln(1 + 1/γ))) (air defaults; pd in Torr·cm)."""
    x = _power_f(pd)
    Vb = B * x / (math.log(A * x) - math.log(math.log(1 + 1 / gamma)))
    pd_min = math.e * math.log(1 + 1 / gamma) / A
    Vmin = B * pd_min / (math.log(A * pd_min) - math.log(math.log(1 + 1 / gamma)))
    return Result(V_breakdown=fl(Vb), pd_min=fl(pd_min), V_min=fl(Vmin))


# --------------------------------------------------------------------------- generation & tariffs

def load_curve(loads, hours=None, capacity=None):
    """Load factor, demand/diversity figures, energy, plant capacity and use factors from a daily curve."""
    Ls = [_power_f(x) for x in loads]
    hs = [_power_f(h) for h in hours] if hours else [24 / len(Ls)] * len(Ls)
    E = sum(l * h for l, h in zip(Ls, hs))
    avg = E / sum(hs)
    out = Result(max_demand=fl(max(Ls)), energy=fl(E), average_load=fl(avg), load_factor=fl(avg / max(Ls)))
    if capacity is not None:
        out["plant_capacity_factor"] = fl(avg / _power_f(capacity))
    return out


def hydro(Q, H, efficiency=0.85, rho=1000):
    """P = η ρ g Q H."""
    return Result(P=fl(_power_f(efficiency) * _power_f(rho) * 9.80665 * _power_f(Q) * _power_f(H)))


def wind(v, A=None, D=None, Cp=0.59, rho=1.225):
    """P = ½ ρ A v³ Cp (Betz limit 16/27)."""
    Av = _power_f(A) if A is not None else math.pi * _power_f(D) ** 2 / 4
    return Result(P_available=fl(0.5 * _power_f(rho) * Av * _power_f(v) ** 3), P=fl(0.5 * _power_f(rho) * Av * _power_f(v) ** 3 * _power_f(Cp)),
                  betz_limit=fl(16 / 27))


def tariff(units, slabs=None, fixed=0, max_demand=None, demand_rate=0):
    """Energy bill: two-part (fixed + kW demand charge + energy) with slab rates [(units, rate), …]."""
    u = _power_f(units)
    cost = _power_f(fixed) + (_power_f(max_demand) * _power_f(demand_rate) if max_demand is not None else 0)
    rows, left = [], u
    for limit, rate in slabs or [(math.inf, 1)]:
        take = min(left, _power_f(limit) if limit != math.inf else left)
        rows.append([fl(take), _power_f(rate), fl(take * _power_f(rate))])
        cost += take * _power_f(rate)
        left -= take
        if left <= 0:
            break
    return Result(breakdown=Table(["units", "rate", "amount"], rows), total=fl(cost), average_rate=fl(cost / u))


# --------------------------------------------------------------------------- measurements

def meter_extension(Rm, Ifs, I=None, V=None):
    """Ammeter shunt R_sh = I_m R_m / (I − I_m) or voltmeter multiplier R_s = V/I_m − R_m."""
    Rm_, Im = _power_f(Rm), _power_f(Ifs)
    if I is not None:
        return Result(R_shunt=fl(Im * Rm_ / (_power_f(I) - Im)), multiplying_power=fl(_power_f(I) / Im))
    return Result(R_series=fl(_power_f(V) / Im - Rm_), ohms_per_volt=fl(1 / Im))


def error_propagation(expr, values, errors, relative=False):
    """Limiting error of a computed quantity: δf = Σ |∂f/∂xᵢ| δxᵢ (errors absolute, or relative fractions)."""
    e = value(expr)
    vals = {next(q for q in e.free_symbols if q.name == k): value(v) for k, v in values.items()}
    f0 = e.subs(vals)
    tot = 0
    rows = []
    for k, err in errors.items():
        sym = next(q for q in e.free_symbols if q.name == k)
        dx = value(err) * (vals[sym] if relative else 1)
        part = sp.Abs(sp.diff(e, sym).subs(vals)) * dx
        rows.append([k, sp.diff(e, sym), fl(part)])
        tot += part
    return Result(value=fl(f0), terms=Table(["variable", "∂f/∂x", "contribution"], rows), limiting_error=fl(tot),
                  relative_percent=fl(100 * tot / sp.Abs(f0)))


def wattmeter_3ph(W1, W2):
    """Alias of the two-wattmeter method."""
    pass  # (import merged)
    return two_wattmeter(W1, W2)


def energy_meter(revs, meter_constant, V, I, pf, hours):
    """Energy-meter error: registered vs true energy."""
    reg = _power_f(revs) / _power_f(meter_constant)
    true = _power_f(V) * _power_f(I) * _power_f(pf) * _power_f(hours) / 1000
    return Result(registered_kWh=fl(reg), true_kWh=fl(true), error_percent=fl(100 * (reg - true) / true))

###############################################################################
# mechanics
###############################################################################
# Engineering mechanics, strength of materials, machine dynamics and FEM: resultants and
# equilibrium, trusses (method of joints and the stiffness method), friction and belts,
# composite sections, kinematics, Mohr's circle (principal stresses as eigenvalues), beams by
# singularity functions (SFD, BMD, slope, deflection), torsion, buckling, cylinders, springs,
# vibrations (free, damped, forced, transmissibility, 2-DOF), mechanisms (four-bar,
# slider–crank, gears, cams), flywheels, governors, balancing, gyroscopes, shaft and bearing
# design, and influence lines.

_mechanics_x = sp.Symbol("x", real=True)
g0 = 9.80665


def _mechanics_f(v):
    return float(value(v))


def _mechanics_sv(v):
    return sp.nsimplify(value(v)) if not isinstance(value(v), sp.Basic) or not value(v).free_symbols else value(v)


# --------------------------------------------------------------------------- statics

def resultant(forces, about=(0, 0)):
    """Resultant of coplanar forces [(F, angle_deg, (x, y)), …]: magnitude, direction, moment about a point
    and the line of action (Varignon)."""
    Rx = Ry = M = 0
    ox, oy = (_mechanics_sv(v) for v in about)
    for F, ang, *pt in forces:
        Fv, a = _mechanics_sv(F), _mechanics_sv(ang) * sp.pi / 180
        fx, fy = Fv * sp.cos(a), Fv * sp.sin(a)
        Rx += fx
        Ry += fy
        if pt:
            px, py = (_mechanics_sv(v) for v in pt[0])
            M += (px - ox) * fy - (py - oy) * fx
    R = sp.sqrt(Rx ** 2 + Ry ** 2)
    out = Result(Rx=fl(Rx), Ry=fl(Ry), R=fl(R), angle_deg=fl(sp.atan2(Ry, Rx) * 180 / sp.pi), moment=fl(M))
    if Ry != 0:
        out["x_intercept"] = fl(M / Ry)
    return out


def _mechanics_equilibrium(forces, unknowns, moments_about=(0, 0)):
    """Solve ΣFx = ΣFy = ΣM = 0 for unknown force magnitudes. forces: [(F, angle_deg, (x, y)), …],
    F and angle may be symbols named in ``unknowns``; free couples as ('M', value)."""
    unk = [sp.Symbol(u) for u in unknowns]
    sx = sy = sm = 0
    ox, oy = (_mechanics_sv(v) for v in moments_about)
    for item in forces:
        if item[0] == "M":
            sm += value(item[1])
            continue
        F, ang, pt = item

        def val(q):
            q = value(q)
            return q.xreplace({s_: next((u for u in unk if u.name == s_.name), s_) for s_ in q.free_symbols})
        Fv, a = val(F), val(ang) * sp.pi / 180
        fx, fy = Fv * sp.cos(a), Fv * sp.sin(a)
        px, py = (val(v) for v in pt)
        sx += fx
        sy += fy
        sm += (px - ox) * fy - (py - oy) * fx
    eqs = [sp.Eq(sp.nsimplify(sx), 0), sp.Eq(sp.nsimplify(sy), 0), sp.Eq(sp.nsimplify(sm), 0)]
    sol = sp.solve(eqs, unk, dict=True)
    return Result(equations=eqs, solution={k: fl(v) for k, v in sol[0].items()} if sol else None)


def truss(nodes, members, supports, loads, plot=False, show=True, save=None):
    """Plane pin-jointed truss by the method of joints (all joints at once):
    nodes {name: (x, y)}, members [(a, b)], supports {node: 'pin'|'roller_x'|'roller_y'},
    loads {node: (Fx, Fy)}. Member forces: + tension, − compression."""
    names = list(nodes)
    pos = {n: (sp.nsimplify(value(p[0])), sp.nsimplify(value(p[1]))) for n, p in nodes.items()}
    unknowns = [sp.Symbol(f"F_{a}{b}") for a, b in members]
    reacts = []
    for n, kind in supports.items():
        if kind == "pin":
            reacts += [(n, "x"), (n, "y")]
        elif kind == "roller_y":       # vertical reaction (roller on horizontal surface)
            reacts.append((n, "y"))
        elif kind == "roller_x":
            reacts.append((n, "x"))
    rsyms = [sp.Symbol(f"R_{n}{d}") for n, d in reacts]
    m_, r_, j_ = len(members), len(reacts), len(names)
    det = "determinate" if m_ + r_ == 2 * j_ else ("indeterminate" if m_ + r_ > 2 * j_ else "mechanism (unstable)")
    eqs = []
    for n in names:
        fx = fy = 0
        for (a, b), F in zip(members, unknowns):
            if n in (a, b):
                o = b if n == a else a
                dx, dy = pos[o][0] - pos[n][0], pos[o][1] - pos[n][1]
                L = sp.sqrt(dx ** 2 + dy ** 2)
                fx += F * dx / L
                fy += F * dy / L
        for (rn, d), R in zip(reacts, rsyms):
            if rn == n:
                if d == "x":
                    fx += R
                else:
                    fy += R
        lx, ly = loads.get(n, (0, 0))
        eqs += [sp.Eq(fx + value(lx), 0), sp.Eq(fy + value(ly), 0)]
    sol = sp.solve(eqs, unknowns + rsyms, dict=True)
    if not sol:
        raise ValueError(f"no unique solution ({det})")
    s0 = sol[0]
    rows = [[f"{a}{b}", fl(s0[F]), "tension" if s0[F] > 0 else "compression" if s0[F] < 0 else "zero"] for (a, b), F in zip(members, unknowns)]
    out = Result(check=f"m + r = {m_ + r_}, 2j = {2 * j_}: {det}",
                 members=Table(["member", "force", "nature"], rows),
                 reactions={str(R): fl(s0[R]) for R in rsyms})
    if plot:
        plt = _plt()
        fig, ax = plt.subplots(figsize=(7, 4))
        for (a, b), F in zip(members, unknowns):
            v = float(s0[F])
            col = ACCENT if v > 1e-9 else "#eb6834" if v < -1e-9 else INK_2
            ax.plot([float(pos[a][0]), float(pos[b][0])], [float(pos[a][1]), float(pos[b][1])], color=col, lw=2.5)
            ax.text((float(pos[a][0]) + float(pos[b][0])) / 2, (float(pos[a][1]) + float(pos[b][1])) / 2, f"{v:.3g}",
                    fontsize=8, color=INK, ha="center", va="bottom")
        for n in names:
            ax.plot(float(pos[n][0]), float(pos[n][1]), "o", color=INK, markersize=5)
            ax.text(float(pos[n][0]), float(pos[n][1]), f" {n}", fontsize=9, color=INK_2)
        ax.set_aspect("equal")
        ax.axis("off")
        _finish(fig, ax, "Truss member forces (blue tension, orange compression)", None, show, save)
    return out


def truss_stiffness(nodes, elements, supports, loads, E=1, A=1):
    """Direct stiffness method for a plane truss: element k = (EA/L)[c², cs; …], assembly, reduced
    solution, member axial forces. supports {node: (fix_x, fix_y)}."""
    names = list(nodes)
    idx = {n: i for i, n in enumerate(names)}
    N = 2 * len(names)
    K = sp.zeros(N, N)
    info = []
    for el in elements:
        a, b = el[:2]
        Ee = value(el[2]) if len(el) > 2 else value(E)
        Ae = value(el[3]) if len(el) > 3 else value(A)
        (x1, y1), (x2, y2) = ((sp.nsimplify(value(c)) for c in nodes[n]) for n in (a, b))
        L = sp.sqrt((x2 - x1) ** 2 + (y2 - y1) ** 2)
        c, s_ = (x2 - x1) / L, (y2 - y1) / L
        k = Ee * Ae / L * sp.Matrix([[c * c, c * s_, -c * c, -c * s_], [c * s_, s_ * s_, -c * s_, -s_ * s_],
                                     [-c * c, -c * s_, c * c, c * s_], [-c * s_, -s_ * s_, c * s_, s_ * s_]])
        dofs = [2 * idx[a], 2 * idx[a] + 1, 2 * idx[b], 2 * idx[b] + 1]
        for i in range(4):
            for j in range(4):
                K[dofs[i], dofs[j]] += k[i, j]
        info.append((a, b, Ee * Ae / L, c, s_, dofs))
    F = sp.zeros(N, 1)
    for n, (fx, fy) in loads.items():
        F[2 * idx[n]] += value(fx)
        F[2 * idx[n] + 1] += value(fy)
    fixed = []
    for n, (fx, fy) in supports.items():
        if fx:
            fixed.append(2 * idx[n])
        if fy:
            fixed.append(2 * idx[n] + 1)
    free = [i for i in range(N) if i not in fixed]
    Kff = K.extract(free, free)
    uf = Kff.LUsolve(F.extract(free, [0]))
    u = sp.zeros(N, 1)
    for i, d in enumerate(free):
        u[d] = uf[i]
    R = K * u - F
    rows = []
    for a, b, kk, c, s_, dofs in info:
        axial = kk * (c * (u[dofs[2]] - u[dofs[0]]) + s_ * (u[dofs[3]] - u[dofs[1]]))
        rows.append([f"{a}{b}", fl(axial)])
    disp = Table(["node", "u", "v"], [[n, fl(u[2 * i]), fl(u[2 * i + 1])] for i, n in enumerate(names)])
    return Result(K=K, displacements=disp, member_forces=Table(["member", "axial force"], rows),
                  reactions={f"{names[d // 2]}{'xy'[d % 2]}": fl(R[d]) for d in fixed})


# --------------------------------------------------------------------------- friction & belts

def incline(W, angle, mu, P_angle=None):
    """Block on an incline: limiting friction, force parallel to the plane to start it up / prevent sliding
    down, angle of repose."""
    Wv, a, m = _mechanics_f(W), math.radians(_mechanics_f(angle)), _mechanics_f(mu)
    N = Wv * math.cos(a)
    return Result(normal=fl(N), friction_max=fl(m * N), push_up=fl(Wv * math.sin(a) + m * N),
                  hold_from_sliding=fl(max(0.0, Wv * math.sin(a) - m * N)), angle_of_repose_deg=fl(math.degrees(math.atan(m))),
                  slides_by_itself=Wv * math.sin(a) > m * N)


def belt(T_tight=None, T_slack=None, mu=0.3, wrap_deg=180, groove_deg=None, v=None, m_per_len=None, T_max=None):
    """Belt friction T₁/T₂ = e^{μθ} (V-belt: μ/sin(β/2)), power (T₁ − T₂)v, centrifugal tension mv²,
    and the speed for maximum power (T_c = T_max/3)."""
    th = math.radians(_mechanics_f(wrap_deg))
    me = _mechanics_f(mu) / math.sin(math.radians(_mechanics_f(groove_deg)) / 2) if groove_deg else _mechanics_f(mu)
    ratio = math.exp(me * th)
    out = Result(ratio=fl(ratio))
    if T_tight is not None:
        T1 = _mechanics_f(T_tight)
        T2 = T1 / ratio
        out.update(T_slack=fl(T2))
    elif T_slack is not None:
        T2 = _mechanics_f(T_slack)
        T1 = T2 * ratio
        out.update(T_tight=fl(T1))
    if T_max is not None and m_per_len is not None:
        mm = _mechanics_f(m_per_len)
        vopt = math.sqrt(_mechanics_f(T_max) / (3 * mm))
        T1 = _mechanics_f(T_max) - mm * vopt ** 2
        out.update(v_max_power=fl(vopt), P_max=fl(T1 * (1 - 1 / ratio) * vopt))
    elif v is not None and (T_tight is not None or T_slack is not None):
        out["power"] = fl((T1 - T2) * _mechanics_f(v))
        if m_per_len is not None:
            out["centrifugal_tension"] = fl(_mechanics_f(m_per_len) * _mechanics_f(v) ** 2)
    return out


def screw_jack(d_mean, pitch, mu, W, starts=1):
    """Square-thread screw: effort to raise/lower, efficiency, self-locking check."""
    lead = _mechanics_f(pitch) * starts
    al = math.atan(lead / (math.pi * _mechanics_f(d_mean)))
    ph = math.atan(_mechanics_f(mu))
    Wv = _mechanics_f(W)
    P_up, P_down = Wv * math.tan(al + ph), Wv * math.tan(ph - al)
    eff = math.tan(al) / math.tan(al + ph)
    return Result(helix_deg=fl(math.degrees(al)), effort_raise=fl(P_up), effort_lower=fl(P_down),
                  torque_raise=fl(P_up * _mechanics_f(d_mean) / 2), efficiency_percent=fl(100 * eff), self_locking=ph > al)


# --------------------------------------------------------------------------- sections

def section(parts):
    """Composite area by parts [(shape, dims, (xc, yc)), …], shape 'rect' (b, h), 'circle' (d),
    'tri' (b, h; centroid given), 'hole_rect', 'hole_circle'. Centroid and centroidal Ixx, Iyy (parallel axes)."""
    rows, A, Ax, Ay = [], 0, 0, 0
    items = []
    for shape, dims, (xc, yc) in parts:
        sgn = -1 if shape.startswith("hole") else 1
        kind = shape.replace("hole_", "")
        d = [sp.nsimplify(value(v)) for v in dims]
        if kind == "rect":
            a_, ix, iy = d[0] * d[1], d[0] * d[1] ** 3 / 12, d[1] * d[0] ** 3 / 12
        elif kind == "circle":
            a_, ix = sp.pi * d[0] ** 2 / 4, sp.pi * d[0] ** 4 / 64
            iy = ix
        elif kind == "tri":
            a_, ix, iy = d[0] * d[1] / 2, d[0] * d[1] ** 3 / 36, d[1] * d[0] ** 3 / 48
        else:
            raise ValueError(shape)
        X, Y = sp.nsimplify(value(xc)), sp.nsimplify(value(yc))
        items.append((sgn * a_, X, Y, sgn * ix, sgn * iy))
        A += sgn * a_
        Ax += sgn * a_ * X
        Ay += sgn * a_ * Y
        rows.append([shape, fl(sgn * a_), fl(X), fl(Y)])
    xb, yb = Ax / A, Ay / A
    Ixx = sum(ix + a_ * (Y - yb) ** 2 for a_, X, Y, ix, iy in items)
    Iyy = sum(iy + a_ * (X - xb) ** 2 for a_, X, Y, ix, iy in items)
    return Result(parts=Table(["part", "area", "x", "y"], rows), A=fl(A), x_bar=fl(xb), y_bar=fl(yb), Ixx=fl(Ixx),
                  Iyy=fl(Iyy), exact=dict(A=sp.simplify(A), x_bar=sp.simplify(xb), y_bar=sp.simplify(yb), Ixx=sp.simplify(Ixx)),
                  r_xx=fl(sp.sqrt(Ixx / A)))


# --------------------------------------------------------------------------- kinematics

def motion(a=None, v=None, s=None, var="t", v0=0, s0=0):
    """Rectilinear motion from a(t), v(t) or s(t): the other two by integration/differentiation."""
    tv = sp.Symbol(var, real=True)

    def bind(e):
        e = value(e, vars=(var,))
        return e.xreplace({q: tv for q in e.free_symbols if q.name == var})
    if s is not None:
        S = bind(s)
        V = sp.diff(S, tv)
        A = sp.diff(V, tv)
    elif v is not None:
        V = bind(v)
        S = value(s0) + sp.integrate(V, (tv, 0, tv))
        A = sp.diff(V, tv)
    else:
        A = bind(a)
        V = value(v0) + sp.integrate(A, (tv, 0, tv))
        S = value(s0) + sp.integrate(V, (tv, 0, tv))
    stops = [r_ for r_ in sp.solve(V, tv) if r_.is_real and r_ >= 0] if V.free_symbols else []
    return Result(s=sp.simplify(S), v=sp.simplify(V), a=sp.simplify(A), v_zero_at=stops or None)


def projectile(v0, angle, h0=0, g=g0):
    """Projectile from height h₀: time of flight, range, maximum height."""
    v, a, h, gg = _mechanics_f(v0), math.radians(_mechanics_f(angle)), _mechanics_f(h0), _mechanics_f(g)
    vx, vy = v * math.cos(a), v * math.sin(a)
    T = (vy + math.sqrt(vy * vy + 2 * gg * h)) / gg
    return Result(time_of_flight=fl(T), range=fl(vx * T), max_height=fl(h + vy * vy / (2 * gg)),
                  impact_speed=fl(math.hypot(vx, vy - gg * T)))


# --------------------------------------------------------------------------- stresses

def mohr(sx, sy, txy, sz=None, txz=0, tyz=0, plot=False, show=True, save=None):
    """Principal stresses as eigenvalues of the stress tensor (lb.linalg.eigen), max shear,
    principal-plane angle, and Mohr's circle."""
    if sz is None:
        S = sp.Matrix([[_mechanics_sv(sx), _mechanics_sv(txy)], [_mechanics_sv(txy), _mechanics_sv(sy)]])
    else:
        S = sp.Matrix([[_mechanics_sv(sx), _mechanics_sv(txy), _mechanics_sv(txz)], [_mechanics_sv(txy), _mechanics_sv(sy), _mechanics_sv(tyz)], [_mechanics_sv(txz), _mechanics_sv(tyz), _mechanics_sv(sz)]])
    ev = sf.linalg.eigen(S)
    vals = sorted([sp.nsimplify(v) for v, m_ in S.eigenvals().items() for _ in range(m_)], key=lambda q: -float(q))
    s1, s2 = vals[0], vals[-1]
    th = sp.atan2(2 * _mechanics_sv(txy), _mechanics_sv(sx) - _mechanics_sv(sy)) / 2
    out = Result(principal=vals, principal_values=[fl(v) for v in vals], tau_max=fl((s1 - s2) / 2),
                 theta_p_deg=fl(th * 180 / sp.pi), eigen=ev)
    if plot and sz is None:
        c, R = float((_mechanics_sv(sx) + _mechanics_sv(sy)) / 2), float((s1 - s2) / 2)
        ts = np.linspace(0, 2 * np.pi, 400)
        plt = _plt()
        fig, ax = plt.subplots(figsize=(5.6, 5.2))
        ax.plot(c + R * np.cos(ts), R * np.sin(ts), color=ACCENT, lw=2)
        ax.plot([_mechanics_f(sx), _mechanics_f(sy)], [_mechanics_f(txy), -_mechanics_f(txy)], "o-", color=INK, lw=1)
        for v_, lab in ((float(s1), "σ₁"), (float(s2), "σ₂")):
            ax.plot(v_, 0, "o", color=ACCENT)
            ax.annotate(f"{lab} = {v_:.4g}", (v_, 0), textcoords="offset points", xytext=(4, 6), fontsize=9, color=INK)
        ax.axhline(0, color=INK_2, lw=0.8)
        ax.set_aspect("equal")
        ax.set_xlabel("σ")
        ax.set_ylabel("τ")
        _style(ax)
        _finish(fig, ax, "Mohr's circle", None, show, save)
    return out


def strain_rosette(e_a, e_b, e_c, kind="45", E=None, nu=None):
    """Rectangular (0/45/90) or delta (0/60/120) rosette → εx, εy, γxy, principal strains (and stresses)."""
    a, b, c = (_mechanics_f(v) for v in (e_a, e_b, e_c))
    if kind == "45":
        ex, ey, gxy = a, c, 2 * b - a - c
    else:
        ex = a
        ey = (2 * (b + c) - a) / 3
        gxy = 2 * (b - c) / math.sqrt(3)
    cen, R = (ex + ey) / 2, math.hypot((ex - ey) / 2, gxy / 2)
    out = Result(ex=fl(ex), ey=fl(ey), gxy=fl(gxy), e1=fl(cen + R), e2=fl(cen - R))
    if E is not None:
        Ev, n = _mechanics_f(E), _mechanics_f(nu)
        e1, e2 = cen + R, cen - R
        out.update(s1=fl(Ev / (1 - n * n) * (e1 + n * e2)), s2=fl(Ev / (1 - n * n) * (e2 + n * e1)))
    return out


# --------------------------------------------------------------------------- beams

def _fmt_num(v):
    try:
        f = float(v)
    except (TypeError, ValueError):
        return str(v)
    return f"{f:.6g}"


class _Diagram:
    """A beam diagram (shear, moment, slope, deflection) along x: prints piece by piece, r.M(3) evaluates,
    r.M.expr is the single Macaulay/Heaviside expression."""

    def __init__(self, name, what, expr, breaks):
        self.name, self.what, self.expr, self.breaks = name, what, expr, breaks

    def __call__(self, xv):
        x0 = sp.nsimplify(value(xv))
        return self._piece_at(x0, inclusive_right=True).subs(_mechanics_x, x0)

    def _piece_at(self, xm, inclusive_right=False):
        e = self.expr.replace(sp.DiracDelta, lambda *a: 0)
        e = e.replace(sp.Heaviside, lambda arg, *h: sp.Integer(1) if (arg.subs(_mechanics_x, xm) > 0 or
                      (inclusive_right and arg.subs(_mechanics_x, xm) == 0)) else sp.Integer(0))
        return sp.expand(e)

    def pieces(self):
        """[(a, b, expression valid for a < x < b)] between load and support points."""
        out = []
        for a, b in zip(self.breaks[:-1], self.breaks[1:]):
            piece = self._piece_at((a + b) / 2)
            if out and sp.simplify(out[-1][2] - piece) == 0:
                out[-1] = (out[-1][0], b, piece)
            else:
                out.append((a, b, piece))
        return out

    def __repr__(self):
        ei = [s_ for s_ in self.expr.free_symbols if s_.name == "EI"]
        scale, label = (ei[0], f"EI·{self.name}(x)") if ei else (1, f"{self.name}(x)")

        def tidy(e):
            e = sp.N(sp.expand(e * scale), 6)
            return e.xreplace({f: sp.Integer(int(f)) for f in e.atoms(sp.Float) if float(f) == int(float(f))})
        rows = [f"{_fmt_num(a)} < x < {_fmt_num(b)}:  {sp.sstr(tidy(e), order='rev-lex').replace('**', '^').replace('*', '·')}"
                for a, b, e in self.pieces()]
        return f"{label}, {self.what}:\n    " + "\n    ".join(rows)


    def _sympy_(self):
        return self.expr

    def subs(self, *a, **k):
        return self.expr.subs(*a, **k)


class Beam:
    """Statically determinate beam by singularity (Macaulay) functions.

    >>> b = Beam(6, supports=("pin", 0, "roller", 6))
    >>> b.point(10, 2); b.udl(4, 0, 6); b.moment(5, 4)       # downward loads positive
    >>> b.solve()        # reactions, V(x), M(x), max moment, slope, deflection (EI symbolic or given)
    >>> b.plot()
    """

    def __init__(self, L, supports=("pin", 0, "roller", "L"), EI="EI"):
        self.L = sp.nsimplify(value(L, name="L"))
        if not (self.L.is_number and self.L > 0):
            raise InputError(f"span L = {L!r}: the beam needs a positive length, e.g. Beam(6) or Beam('6 m')")
        self.EI = sp.Symbol(EI, positive=True) if isinstance(EI, str) and not EI[0].isdigit() else sp.nsimplify(value(EI))
        sup = list(supports)
        sup = [self.L if (isinstance(s_, str) and s_ == "L") else s_ for s_ in sup]
        if sup[0] == "fixed":
            self.kind = "cantilever"
            self.a = sp.nsimplify(value(sup[1])) if len(sup) > 1 else 0
        else:
            self.kind = "simple"
            if len(sup) != 4 or sup[0] not in ("pin", "roller") or sup[2] not in ("pin", "roller"):
                raise InputError(f"supports={supports!r}: write ('pin', 0, 'roller', 'L') for a simply supported "
                                 f"beam or ('fixed', 0) for a cantilever")
            self.a, self.b = sp.nsimplify(value(sup[1], name="support")), sp.nsimplify(value(sup[3], name="support"))
            if self.a == self.b:
                raise InputError("both supports are at the same point; the beam would be a mechanism")
        for pos in ([self.a] if self.kind == "cantilever" else [self.a, self.b]):
            self._inside(pos, "support")
        self.loads = []    # w(x) distributed load expression pieces (downward positive) and point items

    def _inside(self, pos, what):
        pos = sp.sympify(pos)
        if pos.is_number and not (0 <= pos <= self.L):
            raise InputError(f"{what} at x = {_fmt_num(pos)} is off the beam: the span runs from x = 0 to "
                             f"x = {_fmt_num(self.L)}")
        return pos

    def _pos(self, v, what):
        return self._inside(sp.nsimplify(value(v, name=what)), what)

    def _span(self, start, end, what):
        a = self._pos(start, f"{what} start")
        b = self._pos(end if end is not None else self.L, f"{what} end")
        if a.is_number and b.is_number and b <= a:
            raise InputError(f"{what} from x = {_fmt_num(a)} to x = {_fmt_num(b)}: the end must be to the right "
                             f"of the start")
        return a, b

    def point(self, P, at):
        """Point load P (downward positive) at x = at."""
        self.loads.append(("P", sp.nsimplify(value(P, name="P")), self._pos(at, "point load")))
        return self

    def udl(self, w, start=0, end=None):
        """Uniform load w per unit length (downward positive) from start to end (default: whole span)."""
        a, b = self._span(start, end, "udl")
        self.loads.append(("w", sp.nsimplify(value(w, name="w")), a, b))
        return self

    def uvl(self, w_start, w_end, start=0, end=None):
        """Linearly varying load from w_start to w_end."""
        a, b = self._span(start, end, "uvl")
        self.loads.append(("uvl", sp.nsimplify(value(w_start, name="w_start")), sp.nsimplify(value(w_end, name="w_end")), a, b))
        return self

    def moment(self, M, at):
        """Applied couple, clockwise positive."""
        self.loads.append(("M", sp.nsimplify(value(M, name="M")), self._pos(at, "moment")))
        return self

    def _breaks(self):
        pts = {sp.Integer(0), self.L, self.a} | ({self.b} if self.kind == "simple" else set())
        for ld in self.loads:
            pts |= {v for v in ld[2:] if isinstance(v, sp.Basic) and v.is_number}
        return sorted(p_ for p_ in pts if p_.is_number)

    def _terms(self):
        """Bending moment as Macaulay terms (coef, a, n) meaning coef·⟨x − a⟩ⁿ (sagging +), plus the
        total downward load and its clockwise moment about x = 0."""
        T, totF, totM0 = [], 0, 0
        for ld in self.loads:
            if ld[0] == "P":
                _, P, a = ld
                T.append((-P, a, 1))
                totF += P
                totM0 += P * a
            elif ld[0] == "w":
                _, w, a, b = ld
                T += [(-w / 2, a, 2), (w / 2, b, 2)]
                totF += w * (b - a)
                totM0 += w * (b - a) * (a + b) / 2
            elif ld[0] == "uvl":
                _, w1, w2, a, b = ld
                k = (w2 - w1) / (b - a)
                T += [(-w1 / 2, a, 2), (-k / 6, a, 3), (w1 / 2, b, 2), (k / 6, b, 3), (k * (b - a) / 2, b, 2)]
                totF += (w1 + w2) * (b - a) / 2
                xs = sp.Symbol("s")
                totM0 += sp.integrate((w1 + k * (xs - a)) * xs, (xs, a, b))
            elif ld[0] == "M":
                _, C, a = ld
                T.append((C, a, 0))           # clockwise couple on the left part: sagging
                totM0 += C
        return T, totF, totM0

    @staticmethod
    def _expr(terms, shift=0):
        """Σ c⟨x − a⟩ⁿ integrated ``shift`` times, as a SymPy expression with Heaviside steps."""
        out = 0
        for c, a, n in terms:
            k = n + shift
            fac = sp.prod([sp.Integer(n + i) for i in range(1, shift + 1)])
            out += c / fac * sp.Heaviside(_mechanics_x - a, 1) * (_mechanics_x - a) ** k
        return out

    @staticmethod
    def _num(terms, xs, shift=0):
        out = np.zeros_like(xs, dtype=float)
        for c, a, n in terms:
            k = n + shift
            fac = float(sp.prod([sp.Integer(n + i) for i in range(1, shift + 1)]))
            af = float(a)
            out += float(c) / fac * np.where(xs >= af, (xs - af) ** k, 0.0)
        return out

    def solve(self):
        T, F, M0 = self._terms()
        out = Result()
        if self.kind == "simple":
            Rb = sp.nsimplify((M0 - F * self.a) / (self.b - self.a))
            Ra = sp.nsimplify(F - Rb)
            T = [(Ra, self.a, 1), (Rb, self.b, 1)] + T
            out.update(R_a=Ra, R_b=Rb)
        else:
            MA = M0
            T = [(F, 0, 1), (-MA, 0, 0)] + T
            out.update(R=F, M_fixed=-MA)
        C1, C2 = sp.symbols("C1 C2")
        th = self._expr(T, 1) + C1
        y = self._expr(T, 2) + C1 * _mechanics_x + C2
        if self.kind == "simple":
            bc = [y.subs(_mechanics_x, self.a), y.subs(_mechanics_x, self.b)]
        else:
            bc = [th.subs(_mechanics_x, 0), y.subs(_mechanics_x, 0)]
        cs = sp.solve(bc, [C1, C2], dict=True)[0]
        self._T, self._C = T, cs
        Mx = self._expr(T)
        brk = self._breaks()
        out.update(V=_Diagram("V", "shear force", sp.diff(Mx, _mechanics_x).subs(sp.DiracDelta(0), 0), brk),
                   M=_Diagram("M", "bending moment", Mx, brk))
        xs = np.linspace(0, float(self.L), 4001)
        Mv = self._num(T, xs)
        i = int(np.argmax(np.abs(Mv)))
        out.update(M_max=fl(Mv[i]), at=fl(xs[i]))
        out["slope"] = _Diagram("θ", "slope", th.subs(cs) / self.EI, brk)
        out["deflection"] = _Diagram("y", "deflection", y.subs(cs) / self.EI, brk)
        yv = self._num(T, xs, 2) + float(cs[C1]) * xs + float(cs[C2])
        k = int(np.argmax(np.abs(yv)))
        if isinstance(self.EI, sp.Symbol):
            out.update(EI_y_max=fl(yv[k]), y_max_at=fl(xs[k]))
        else:
            out.update(y_max=fl(yv[k] / float(self.EI)), y_max_at=fl(xs[k]))
        sgn = np.sign(np.round(Mv, 9))
        zeros = np.where(sgn[:-1] * sgn[1:] < 0)[0]
        out["contraflexure"] = [fl(xs[z], 5) for z in zeros] or None
        return out

    def at(self, xv):
        """V, M and EI·y (or y) at a section."""
        if not hasattr(self, "_T"):
            self.solve()
        xs = np.array([float(value(xv))])
        C1, C2 = sp.symbols("C1 C2")
        M = self._num(self._T, xs)[0]
        V = (self._num(self._T, xs + 1e-9)[0] - self._num(self._T, xs - 1e-9)[0]) / 2e-9
        y = self._num(self._T, xs, 2)[0] + float(self._C[C1]) * xs[0] + float(self._C[C2])
        return Result(V=fl(V), M=fl(M), **({"EI_y": fl(y)} if isinstance(self.EI, sp.Symbol) else {"y": fl(y / float(self.EI))}))

    def plot(self, show=True, save=None):
        if not hasattr(self, "_T"):
            self.solve()
        plt = _plt()
        C1, C2 = sp.symbols("C1 C2")
        xs = np.linspace(0, float(self.L), 4001)
        Mv = self._num(self._T, xs)
        Vv = np.gradient(Mv, xs)
        yv = self._num(self._T, xs, 2) + float(self._C[C1]) * xs + float(self._C[C2])
        sym = isinstance(self.EI, sp.Symbol)
        if not sym:
            yv = yv / float(self.EI)
        fig, axs = plt.subplots(3, 1, figsize=(7, 7), sharex=True)
        for ax, data, lab in zip(axs, (Vv, Mv, yv), ("V (shear)", "M (moment)", "EI·y" if sym else "y")):
            ax.fill_between(xs, data, color="#cfe2fb")
            ax.plot(xs, data, color=ACCENT, lw=2)
            ax.axhline(0, color=INK_2, lw=0.8)
            ax.set_ylabel(lab)
            _style(ax)
        axs[-1].set_xlabel("x")
        axs[0].set_title("Shear force, bending moment and deflection", color=INK, fontsize=11, pad=12)
        fig.tight_layout()
        if save:
            fig.savefig(save, dpi=150, bbox_inches="tight")
        if show:
            plt.show()
        return fig, axs


def bending_stress(M, I, y=None, Z=None):
    """σ = M y / I = M / Z."""
    if Z is not None:
        return Result(sigma=fl(value(M) / value(Z)))
    return Result(sigma=fl(value(M) * value(y) / value(I)), Z=fl(value(I) / value(y)))


def torsion(T=None, d=None, G=None, L=None, d_in=0, tau_allow=None, P=None, N=None):
    """Circular shafts: τ = T r/J, θ = TL/(GJ), power P = 2πNT/60, size for an allowable stress."""
    if P is not None and N is not None:
        T = _mechanics_f(P) * 60 / (2 * math.pi * _mechanics_f(N))
    out = Result()
    if T is not None:
        out["T"] = fl(T)
    if d is None and tau_allow is not None:
        dd = (16 * _mechanics_f(T) / (math.pi * _mechanics_f(tau_allow))) ** (1 / 3)
        out["d_required"] = fl(dd)
        return out
    D, di = _mechanics_f(d), _mechanics_f(d_in)
    J = math.pi * (D ** 4 - di ** 4) / 32
    out.update(J=fl(J), tau_max=fl(_mechanics_f(T) * D / 2 / J))
    if G is not None and L is not None:
        out["twist_rad"] = fl(_mechanics_f(T) * _mechanics_f(L) / (_mechanics_f(G) * J))
        out["twist_deg"] = fl(math.degrees(_mechanics_f(T) * _mechanics_f(L) / (_mechanics_f(G) * J)))
    return out


def euler_buckling(E, I, L, ends="pinned", A=None, sigma_c=None, a_rankine=None):
    """Euler critical load π²EI/(KL)² (K: pinned 1, fixed 0.5, fixed_pinned 0.7, cantilever 2),
    slenderness, and Rankine's load."""
    K = {"pinned": 1, "fixed": 0.5, "fixed_pinned": 1 / math.sqrt(2), "cantilever": 2}[ends]
    Le = K * _mechanics_f(L)
    P = math.pi ** 2 * _mechanics_f(E) * _mechanics_f(I) / Le ** 2
    out = Result(effective_length=fl(Le), P_cr=fl(P))
    if A is not None:
        r = math.sqrt(_mechanics_f(I) / _mechanics_f(A))
        out.update(slenderness=fl(Le / r), sigma_cr=fl(P / _mechanics_f(A)))
        if sigma_c is not None and a_rankine is not None:
            out["P_rankine"] = fl(_mechanics_f(sigma_c) * _mechanics_f(A) / (1 + _mechanics_f(a_rankine) * (Le / r) ** 2))
    return out


def cylinder(p, d, t=None, d_out=None, E=None, nu=None):
    """Thin cylinder hoop pd/2t, longitudinal pd/4t (and volumetric strain); thick cylinder by Lamé."""
    if t is not None:
        P, D, T = _mechanics_f(p), _mechanics_f(d), _mechanics_f(t)
        sh, sl = P * D / (2 * T), P * D / (4 * T)
        out = Result(hoop=fl(sh), longitudinal=fl(sl))
        if E is not None:
            Ev, n = _mechanics_f(E), _mechanics_f(nu)
            out["volumetric_strain"] = fl(P * D / (4 * T * Ev) * (5 - 4 * n))
        return out
    ri, ro, P = _mechanics_f(d) / 2, _mechanics_f(d_out) / 2, _mechanics_f(p)
    A = P * ri ** 2 / (ro ** 2 - ri ** 2)
    B = A * ro ** 2
    return Result(hoop_inner=fl(A + B / ri ** 2), hoop_outer=fl(A + B / ro ** 2), radial_inner=fl(-P),
                  lame="σ_θ = A + B/r², σ_r = A − B/r²")


def spring(d, D, n, G, F=None, wahl=True):
    """Close-coiled helical spring: stiffness Gd⁴/(8D³n), deflection, shear stress (Wahl factor)."""
    dv, Dv, nn, Gv = (_mechanics_f(v) for v in (d, D, n, G))
    k = Gv * dv ** 4 / (8 * Dv ** 3 * nn)
    C = Dv / dv
    Kw = (4 * C - 1) / (4 * C - 4) + 0.615 / C if wahl else 1
    out = Result(stiffness=fl(k), index=fl(C), wahl=fl(Kw))
    if F is not None:
        out.update(deflection=fl(_mechanics_f(F) / k), tau=fl(Kw * 8 * _mechanics_f(F) * Dv / (math.pi * dv ** 3)))
    return out


def strain_energy(load=None, kind="axial", L=None, A=None, E=None, h=None, sudden=False):
    """Axial strain energy and impact/sudden loading stresses (σ = P/A (1 + √(1 + 2AEh/(PL))))."""
    P, Lv, Av, Ev = (_mechanics_f(v) for v in (load, L, A, E))
    if h is not None:
        s = P / Av * (1 + math.sqrt(1 + 2 * Av * Ev * _mechanics_f(h) / (P * Lv)))
    elif sudden:
        s = 2 * P / Av
    else:
        s = P / Av
    return Result(sigma=fl(s), U=fl(s ** 2 * Av * Lv / (2 * Ev)), extension=fl(s * Lv / Ev))


# --------------------------------------------------------------------------- vibrations

def sdof(m, k, c=0, F0=0, w=None, x0=0, v0=0, solve=True, plot=False, t_end=None, show=True, save=None):
    """m x″ + c x′ + k x = F₀ cos ωt: ωₙ, ζ, damping class, damped frequency, and x(t) solved by lovebomb."""
    m_, k_, c_ = (_mechanics_sv(v) for v in (m, k, c))
    wn = sp.sqrt(k_ / m_)
    zeta = sp.simplify(c_ / (2 * sp.sqrt(k_ * m_)))
    kind = "undamped" if zeta == 0 else "underdamped" if zeta < 1 else "critically damped" if zeta == 1 else "overdamped"
    out = Result(omega_n=sp.simplify(wn), f_n=fl(wn / (2 * sp.pi)), zeta=zeta, damping=kind)
    if 0 < zeta < 1:
        out["omega_d"] = sp.simplify(wn * sp.sqrt(1 - zeta ** 2))
        out["log_decrement"] = fl(2 * sp.pi * zeta / sp.sqrt(1 - zeta ** 2))
    if solve:
        forcing = f" = {sp.sstr(_mechanics_sv(F0))} cos({sp.sstr(_mechanics_sv(w))} t)" if F0 and w is not None else " = 0"
        ode = sf.parse(f"x(t): {sp.sstr(m_)} x'' + {sp.sstr(c_)} x' + {sp.sstr(k_)} x{forcing}")
        sol = ode.solution(ics={"x(0)": _mechanics_sv(x0), "x'(0)": _mechanics_sv(v0)})
        out["x_t"] = sol.expr if hasattr(sol, "expr") else sol
        if plot:
            T = _mechanics_f(t_end) if t_end else float(12 * sp.pi / wn) if not F0 else float(30 / max(float(wn), 1e-9))
            sol.plot([0, T], show=show, save=save) if hasattr(sol, "plot") else None
    if F0 and w is not None:
        out.update(forced_response(m, k, c, F0, w))
    return out


def forced_response(m, k, c, F0, w):
    """Steady-state amplitude X = (F₀/k)/√((1 − r²)² + (2ζr)²), phase, magnification and transmissibility."""
    m_, k_, c_, F, wv = (_mechanics_f(v) for v in (m, k, c, F0, w))
    wn = math.sqrt(k_ / m_)
    z = c_ / (2 * math.sqrt(k_ * m_))
    r = wv / wn
    MF = 1 / math.sqrt((1 - r * r) ** 2 + (2 * z * r) ** 2)
    TR = math.sqrt(1 + (2 * z * r) ** 2) * MF
    return Result(r=fl(r), magnification=fl(MF), amplitude=fl(F / k_ * MF), phase_deg=fl(math.degrees(math.atan2(2 * z * r, 1 - r * r))),
                  transmissibility=fl(TR), force_transmitted=fl(TR * F), isolation="yes" if r > math.sqrt(2) else "no (r < √2)")


def log_decrement(x1, xn, n):
    """δ = (1/n) ln(x₁/x_{n+1}), ζ = δ/√(4π² + δ²)."""
    d = math.log(_mechanics_f(x1) / _mechanics_f(xn)) / int(n)
    return Result(delta=fl(d), zeta=fl(d / math.sqrt(4 * math.pi ** 2 + d * d)))


def two_dof(m1, m2, k1, k2, k3=0):
    """Two masses, three springs (wall–k₁–m₁–k₂–m₂–k₃–wall): natural frequencies and mode shapes."""
    pass  # (import merged)
    T = sp.diag(_mechanics_sv(m1), _mechanics_sv(m2))
    V = sp.Matrix([[_mechanics_sv(k1) + _mechanics_sv(k2), -_mechanics_sv(k2)], [-_mechanics_sv(k2), _mechanics_sv(k2) + _mechanics_sv(k3)]])
    return normal_modes(T=T, V=V)


def whirling(deflection=None, k=None, m=None):
    """Critical (whirling) speed ω = √(g/δ) or √(k/m), in rad/s and rpm."""
    w = math.sqrt(g0 / _mechanics_f(deflection)) if deflection is not None else math.sqrt(_mechanics_f(k) / _mechanics_f(m))
    return Result(omega=fl(w), rpm=fl(w * 60 / (2 * math.pi)))


# --------------------------------------------------------------------------- mechanisms

def four_bar(a, b, c, d, theta2, open_=True):
    """Four-bar linkage (crank a, coupler b, rocker c, ground d): Grashof class and the position
    (θ₃, θ₄) from Freudenstein's equation."""
    a_, b_, c_, d_ = (_mechanics_f(v) for v in (a, b, c, d))
    L = sorted([a_, b_, c_, d_])
    gras = L[0] + L[3] <= L[1] + L[2]
    kind = "Grashof" if gras else "non-Grashof (triple rocker)"
    if gras:
        if L[0] == a_:
            kind += ": crank–rocker"
        elif L[0] == d_:
            kind += ": double crank"
        elif L[0] == b_:
            kind += ": double rocker"
        else:
            kind += ": rocker–crank"
    t2 = math.radians(_mechanics_f(theta2))
    K1, K2, K3 = d_ / a_, d_ / c_, (a_ ** 2 - b_ ** 2 + c_ ** 2 + d_ ** 2) / (2 * a_ * c_)
    A = math.cos(t2) - K1 - K2 * math.cos(t2) + K3
    B = -2 * math.sin(t2)
    C = K1 - (K2 + 1) * math.cos(t2) + K3
    disc = B * B - 4 * A * C
    if disc < 0:
        return Result(type=kind, assembly="cannot be assembled at this crank angle")
    t4 = 2 * math.atan((-B - math.sqrt(disc)) / (2 * A)) if open_ else 2 * math.atan((-B + math.sqrt(disc)) / (2 * A))
    # coupler angle from the loop closure
    px = c_ * math.cos(t4) + d_ - a_ * math.cos(t2)
    py = c_ * math.sin(t4) - a_ * math.sin(t2)
    t3 = math.atan2(py, px)
    return Result(type=kind, theta3_deg=fl(math.degrees(t3) % 360), theta4_deg=fl(math.degrees(t4) % 360),
                  freudenstein="K₁cosθ₄ − K₂cosθ₂ + K₃ = cos(θ₂ − θ₄)")


def slider_crank(r, l, theta, omega=None):
    """Slider–crank: exact piston displacement, and velocity/acceleration (exact by differentiation and
    the approximate textbook forms with n = l/r)."""
    th = sp.Symbol("theta")
    r_, l_ = _mechanics_sv(r), _mechanics_sv(l)
    xp = r_ * (1 - sp.cos(th)) + l_ - sp.sqrt(l_ ** 2 - r_ ** 2 * sp.sin(th) ** 2)
    a0 = _mechanics_sv(theta) * sp.pi / 180
    out = Result(x=fl(xp.subs(th, a0)), x_expr=sp.simplify(xp))
    if omega is not None:
        w = _mechanics_sv(omega)
        v = sp.diff(xp, th) * w
        acc = sp.diff(xp, th, 2) * w ** 2
        n = l_ / r_
        out.update(v=fl(v.subs(th, a0)), a=fl(acc.subs(th, a0)),
                   v_approx=fl(w * r_ * (sp.sin(a0) + sp.sin(2 * a0) / (2 * n))),
                   a_approx=fl(w ** 2 * r_ * (sp.cos(a0) + sp.cos(2 * a0) / n)))
    return out


def gears(z1, z2, module=None, N1=None, pressure_angle=20, addendum=None):
    """Spur gear pair: velocity ratio, pitch diameters, centre distance, contact ratio."""
    Z1, Z2 = _mechanics_f(z1), _mechanics_f(z2)
    out = Result(ratio=fl(Z2 / Z1))
    if N1 is not None:
        out["N2"] = fl(_mechanics_f(N1) * Z1 / Z2)
    if module is not None:
        m_ = _mechanics_f(module)
        d1, d2 = m_ * Z1, m_ * Z2
        out.update(d1=fl(d1), d2=fl(d2), centre_distance=fl((d1 + d2) / 2))
        ad = _mechanics_f(addendum) if addendum is not None else m_
        phi = math.radians(_mechanics_f(pressure_angle))
        r1, r2 = d1 / 2, d2 / 2
        rb1, rb2 = r1 * math.cos(phi), r2 * math.cos(phi)
        Lc = math.sqrt((r1 + ad) ** 2 - rb1 ** 2) + math.sqrt((r2 + ad) ** 2 - rb2 ** 2) - (r1 + r2) * math.sin(phi)
        out.update(path_of_contact=fl(Lc), contact_ratio=fl(Lc / (math.pi * m_ * math.cos(phi))),
                   min_teeth_no_interference=fl(2 * 1 / math.sin(phi) ** 2))
    return out


def gear_train(teeth, N_in=None, epicyclic=None):
    """Simple/compound train: ratio = Π(driven)/Π(driver) for [(driver, driven), …]; epicyclic by the
    tabular method: give dict(sun=, ring=, arm_speed=, sun_speed=) for a planetary set."""
    if epicyclic:
        S, R_ = _mechanics_f(epicyclic["sun"]), _mechanics_f(epicyclic["ring"])
        Na, Ns = _mechanics_f(epicyclic.get("arm_speed", 0)), _mechanics_f(epicyclic.get("sun_speed", 0))
        # Willis: (N_ring − N_arm)/(N_sun − N_arm) = −S/R
        Nr = Na - S / R_ * (Ns - Na)
        return Result(ring_speed=fl(Nr), planet_teeth=fl((R_ - S) / 2))
    ratio = 1.0
    for drv, dvn in teeth:
        ratio *= _mechanics_f(dvn) / _mechanics_f(drv)
    out = Result(train_value=fl(1 / ratio), speed_ratio=fl(ratio))
    if N_in is not None:
        out["N_out"] = fl(_mechanics_f(N_in) / ratio)
    return out


def cam(h, beta_deg, law="shm", N=None, plot=False, show=True, save=None):
    """Follower displacement, velocity and acceleration over the rise (law: uniform, shm, uniform_acc,
    cycloidal), symbolic in θ, with peaks for a cam speed N (rpm)."""
    th = sp.Symbol("theta", nonnegative=True)
    H = _mechanics_sv(h)
    Bt = _mechanics_sv(beta_deg) * sp.pi / 180
    if law == "uniform":
        s_ = H * th / Bt
    elif law == "shm":
        s_ = H / 2 * (1 - sp.cos(sp.pi * th / Bt))
    elif law == "cycloidal":
        s_ = H * (th / Bt - sp.sin(2 * sp.pi * th / Bt) / (2 * sp.pi))
    elif law == "uniform_acc":
        s_ = sp.Piecewise((2 * H * (th / Bt) ** 2, th <= Bt / 2), (H * (1 - 2 * (1 - th / Bt) ** 2), True))
    else:
        raise ValueError(law)
    out = Result(s=s_)
    if N is not None:
        w = 2 * sp.pi * _mechanics_sv(N) / 60
        v = sp.diff(s_, th) * w
        a = sp.diff(s_, th, 2) * w ** 2
        ths = np.linspace(0, float(Bt), 721)
        vf = np.broadcast_to(sp.lambdify(th, v, "numpy")(ths), ths.shape)
        af = np.broadcast_to(sp.lambdify(th, a, "numpy")(ths), ths.shape)
        out.update(v=sp.simplify(v), a=sp.simplify(a), v_max=fl(np.max(np.abs(vf))), a_max=fl(np.max(np.abs(af))))
    if plot:
        ths = np.linspace(0, float(Bt), 400)
        sf_ = np.broadcast_to(sp.lambdify(th, s_, "numpy")(ths), ths.shape)
        plot_xy(np.degrees(ths), [sf_], xlabel="cam angle (°)", ylabel="lift", title=f"Cam displacement ({law})",
                show=show, save=save)
    return out


def flywheel(dE=None, N=None, Cs=None, I=None, torque=None, mean_torque=None):
    """Flywheel: I = ΔE/(ω²C_s); ΔE from the area of a turning-moment expression T(θ) − T_mean
    (lovebomb-style string in theta) over a cycle."""
    out = Result()
    if torque is not None:
        th = sp.Symbol("theta")
        T = value(torque, vars=("theta",))
        T = T.xreplace({q: th for q in T.free_symbols if q.name == "theta"})
        Tm = sp.integrate(T, (th, 0, 2 * sp.pi)) / (2 * sp.pi) if mean_torque is None else _mechanics_sv(mean_torque)
        fT = sp.lambdify(th, T - Tm, "numpy")
        ths = np.linspace(0, 2 * np.pi, 20001)
        E = np.concatenate([[0], np.cumsum((fT(ths[1:]) + fT(ths[:-1])) / 2 * np.diff(ths))])
        dE = float(E.max() - E.min())
        out.update(T_mean=fl(Tm), dE=fl(dE))
    w = 2 * math.pi * _mechanics_f(N) / 60
    if I is None:
        out["I"] = fl(_mechanics_f(dE) / (w * w * _mechanics_f(Cs)))
    else:
        out["Cs"] = fl(_mechanics_f(dE) / (_mechanics_f(I) * w * w))
    return out


def governor(kind, N=None, h=None, m=None, M=None, rpm=True):
    """Watt h = 895/N² (m), Porter h = (895/N²)(m + M)/m (equal arms)."""
    if kind == "watt":
        return Result(h=fl(895 / _mechanics_f(N) ** 2)) if h is None else Result(N=fl(math.sqrt(895 / _mechanics_f(h))))
    ratio = (_mechanics_f(m) + _mechanics_f(M)) / _mechanics_f(m)
    return Result(h=fl(895 / _mechanics_f(N) ** 2 * ratio)) if h is None else Result(N=fl(math.sqrt(895 * ratio / _mechanics_f(h))))


def balance(masses, radius_b=1):
    """Single-plane balancing of rotating masses [(m, r, angle_deg), …]: balancing m·r and its angle."""
    sx = sum(_mechanics_f(m) * _mechanics_f(r) * math.cos(math.radians(_mechanics_f(a))) for m, r, a in masses)
    sy = sum(_mechanics_f(m) * _mechanics_f(r) * math.sin(math.radians(_mechanics_f(a))) for m, r, a in masses)
    mr = math.hypot(sx, sy)
    return Result(unbalance_mr=fl(mr), balancing_mass=fl(mr / _mechanics_f(radius_b)),
                  balancing_angle_deg=fl((math.degrees(math.atan2(sy, sx)) + 180) % 360))


def gyroscope(I, spin_rpm, precession_rad_s):
    """Gyroscopic couple C = I ω ω_p."""
    w = 2 * math.pi * _mechanics_f(spin_rpm) / 60
    return Result(couple=fl(_mechanics_f(I) * w * _mechanics_f(precession_rad_s)))


# --------------------------------------------------------------------------- design

def shaft_design(T, M=0, tau_allow=None, sigma_allow=None, Km=1, Kt=1):
    """Shaft diameter: maximum shear stress (Guest) d³ = 16√((KmM)² + (KtT)²)/(πτ); maximum normal (Rankine)."""
    Te = math.hypot(_mechanics_f(Km) * _mechanics_f(M), _mechanics_f(Kt) * _mechanics_f(T))
    out = Result(T_equivalent=fl(Te))
    if tau_allow is not None:
        out["d_shear"] = fl((16 * Te / (math.pi * _mechanics_f(tau_allow))) ** (1 / 3))
    if sigma_allow is not None:
        Me = 0.5 * (_mechanics_f(Km) * _mechanics_f(M) + Te)
        out.update(M_equivalent=fl(Me), d_normal=fl((32 * Me / (math.pi * _mechanics_f(sigma_allow))) ** (1 / 3)))
    return out


def bearing_life(C, P, N=None, ball=True, reliability=None):
    """Rolling bearing L₁₀ = (C/P)^k million revolutions (k = 3 ball, 10/3 roller), hours at N rpm."""
    k = 3 if ball else 10 / 3
    L = (_mechanics_f(C) / _mechanics_f(P)) ** k
    out = Result(L10_million_rev=fl(L))
    if N is not None:
        out["L10_hours"] = fl(L * 1e6 / (60 * _mechanics_f(N)))
    return out


def fatigue(sigma_a, sigma_m, Se, Sut, Sy=None):
    """Fatigue factor of safety: Goodman 1/n = σa/Se + σm/Sut, Soderberg (with Sy), Gerber."""
    a, m_, se, su = (_mechanics_f(v) for v in (sigma_a, sigma_m, Se, Sut))
    out = Result(goodman_n=fl(1 / (a / se + m_ / su)))
    if Sy is not None:
        out["soderberg_n"] = fl(1 / (a / se + m_ / _mechanics_f(Sy)))
    n = sp.Symbol("n", positive=True)
    sol = [s_ for s_ in sp.solve(sp.Eq(n * a / se + (n * m_ / su) ** 2, 1), n) if s_.is_positive]
    out["gerber_n"] = fl(sol[0]) if sol else None
    return out


# --------------------------------------------------------------------------- influence lines

def influence_line(L, quantity="R_A", at=None, plot=False, show=True, save=None, loads=None):
    """Influence line ordinates for a simply supported span as a function of the unit-load position ξ:
    R_A, R_B, V_at, M_at; with ``loads=[(P, ξ), …]`` the value for a load group."""
    xi = sp.Symbol("xi", real=True)
    Lv = sp.nsimplify(value(L))
    a = sp.nsimplify(value(at)) if at is not None else None
    if quantity == "R_A":
        f = 1 - xi / Lv
    elif quantity == "R_B":
        f = xi / Lv
    elif quantity == "V_at":
        f = sp.Piecewise((-xi / Lv, xi < a), (1 - xi / Lv, True))
    elif quantity == "M_at":
        f = sp.Piecewise((xi * (Lv - a) / Lv, xi <= a), (a * (Lv - xi) / Lv, True))
    else:
        raise ValueError(quantity)
    out = Result(ordinate=f)
    if loads:
        out["value"] = fl(sum(value(P) * f.subs(xi, value(p)) for P, p in loads))
    if plot:
        xs = np.linspace(0, float(Lv), 801)
        ys = np.broadcast_to(sp.lambdify(xi, f, "numpy")(xs), xs.shape)
        plot_xy(xs, [ys], xlabel="unit-load position ξ", ylabel="ordinate", title=f"Influence line: {quantity}",
                show=show, save=save)
    return out


def fem_bar(p="1", q="0", f="1", domain=(0, 1), bc=(0, 0), elements=4):
    """1-D linear finite elements (lb.advanced.fem_1d)."""
    return sf.advanced.fem_1d(p, q, f, domain, bc, elements)

###############################################################################
# thermal
###############################################################################
# Thermodynamics, heat transfer, fluid mechanics, turbomachines and refrigeration (ideal-gas and
# property-free calculations): processes and polytropic work, entropy change, air-standard cycles
# (Carnot, Otto, Diesel, dual, Brayton, Stirling) and vapour-compression COP, conduction through
# composite walls and cylinders, critical insulation radius, fins (ODE solved by lovebomb), lumped
# capacitance, transient conduction (PDE by series), LMTD and ε-NTU exchangers, radiation;
# hydrostatics, Bernoulli, Reynolds number, Darcy/Colebrook friction, Hagen–Poiseuille,
# pipes in series/parallel, boundary layers, dimensional analysis, pumps and turbines.

R_AIR = 287.0


def _thermal_f(v):
    return float(value(v))


# --------------------------------------------------------------------------- thermodynamics

def process(kind, p1=None, V1=None, T1=None, p2=None, V2=None, T2=None, n=None, gamma=1.4, R=R_AIR, m=None):
    """Ideal-gas process: states, work, ΔU, heat and ΔS for isothermal, isobaric, isochoric, adiabatic or
    polytropic (index n) change. With p₁, V₁ and T₁ all given the mass is m = p₁V₁/(RT₁)."""
    g, Rr = _thermal_f(gamma), _thermal_f(R)
    if m is None:
        mm = _thermal_f(p1) * _thermal_f(V1) / (Rr * _thermal_f(T1)) if None not in (p1, V1, T1) else 1.0
    else:
        mm = _thermal_f(m)
    cv = Rr / (g - 1)
    s = {k: (_thermal_f(v) if v is not None else None) for k, v in dict(p1=p1, V1=V1, T1=T1, p2=p2, V2=V2, T2=T2).items()}
    for i in ("1", "2"):
        p, V, T = s["p" + i], s["V" + i], s["T" + i]
        if p is None and V is not None and T is not None:
            s["p" + i] = mm * Rr * T / V
        elif V is None and p is not None and T is not None:
            s["V" + i] = mm * Rr * T / p
        elif T is None and p is not None and V is not None:
            s["T" + i] = p * V / (mm * Rr)
    k = {"isothermal": 1, "isobaric": 0, "adiabatic": g, "isentropic": g, "polytropic": _thermal_f(n) if n else None}.get(kind)
    p1_, V1_, T1_ = s["p1"], s["V1"], s["T1"]
    if kind == "isochoric":
        s["V2"] = V1_
        if s["p2"] is not None:
            s["T2"] = T1_ * s["p2"] / p1_
        else:
            s["p2"] = p1_ * s["T2"] / T1_
    elif kind == "isobaric":
        s["p2"] = p1_
        if s["V2"] is not None:
            s["T2"] = T1_ * s["V2"] / V1_
        else:
            s["V2"] = V1_ * s["T2"] / T1_
    else:
        if s["V2"] is not None:
            s["p2"] = p1_ * (V1_ / s["V2"]) ** k
        elif s["p2"] is not None:
            s["V2"] = V1_ * (p1_ / s["p2"]) ** (1 / k)
        elif s["T2"] is not None:
            s["V2"] = V1_ * (T1_ / s["T2"]) ** (1 / (k - 1)) if k != 1 else None
            s["p2"] = p1_ * (V1_ / s["V2"]) ** k
        s["T2"] = s["p2"] * s["V2"] / (mm * Rr)
    p2_, V2_, T2_ = s["p2"], s["V2"], s["T2"]
    out_m = mm
    if kind == "isothermal":
        W = p1_ * V1_ * math.log(V2_ / V1_)
    elif kind == "isochoric":
        W = 0.0
    elif kind == "isobaric":
        W = p1_ * (V2_ - V1_)
    else:
        W = (p1_ * V1_ - p2_ * V2_) / (k - 1)
    dU = mm * cv * (T2_ - T1_)
    Q = W + dU
    dS = mm * (cv * math.log(T2_ / T1_) + Rr * math.log(V2_ / V1_))
    return Result(mass=fl(out_m), state2=dict(p=fl(p2_), V=fl(V2_), T=fl(T2_)), W=fl(W), dU=fl(dU), Q=fl(Q), dS=fl(dS))


def entropy_change(T1, T2, p1=None, p2=None, V1=None, V2=None, cp=1005, R=R_AIR, m=1, c=None):
    """Δs for an ideal gas (cp ln T₂/T₁ − R ln p₂/p₁) or a solid/liquid (c ln T₂/T₁)."""
    if c is not None:
        return Result(dS=fl(_thermal_f(m) * _thermal_f(c) * math.log(_thermal_f(T2) / _thermal_f(T1))))
    cpv, Rr = _thermal_f(cp), _thermal_f(R)
    if p1 is not None:
        ds = cpv * math.log(_thermal_f(T2) / _thermal_f(T1)) - Rr * math.log(_thermal_f(p2) / _thermal_f(p1))
    else:
        ds = (cpv - Rr) * math.log(_thermal_f(T2) / _thermal_f(T1)) + Rr * math.log(_thermal_f(V2) / _thermal_f(V1))
    return Result(dS=fl(_thermal_f(m) * ds))


def mixing_entropy(m1, T1, m2, T2, c=4186):
    """Two bodies of the same substance mixed adiabatically: final T and entropy generated."""
    a, b, ta, tb, cc = (_thermal_f(v) for v in (m1, m2, T1, T2, c))
    Tf = (a * ta + b * tb) / (a + b)
    S = a * cc * math.log(Tf / ta) + b * cc * math.log(Tf / tb)
    return Result(T_final=fl(Tf), S_gen=fl(S))


def carnot(T_hot, T_cold, Q_in=None, kind="engine"):
    """Carnot efficiency 1 − T_c/T_h, refrigerator COP T_c/(T_h − T_c), heat pump T_h/(T_h − T_c)."""
    th, tc = _thermal_f(T_hot), _thermal_f(T_cold)
    out = Result(efficiency=fl(1 - tc / th), COP_refrigerator=fl(tc / (th - tc)), COP_heat_pump=fl(th / (th - tc)))
    if Q_in is not None:
        out["W"] = fl(_thermal_f(Q_in) * (1 - tc / th))
    return out


def air_cycle(kind, r=None, gamma=1.4, rc=None, rp=None, alpha=None, T1=None, p1=None, T3=None, cv=718, cp=1005):
    """Air-standard cycles. Otto η = 1 − 1/r^{γ−1}; Diesel with cut-off rc; dual with pressure ratio α;
    Brayton η = 1 − 1/rp^{(γ−1)/γ} (and net work, optimum rp for given T1, T3)."""
    g = _thermal_f(gamma)
    out = Result()
    if kind == "otto":
        eta = 1 - 1 / _thermal_f(r) ** (g - 1)
    elif kind == "diesel":
        rr, c_ = _thermal_f(r), _thermal_f(rc)
        eta = 1 - (c_ ** g - 1) / (g * rr ** (g - 1) * (c_ - 1))
    elif kind == "dual":
        rr, c_, a = _thermal_f(r), _thermal_f(rc), _thermal_f(alpha)
        eta = 1 - (a * c_ ** g - 1) / (rr ** (g - 1) * ((a - 1) + g * a * (c_ - 1)))
    elif kind == "brayton":
        eta = 1 - 1 / _thermal_f(rp) ** ((g - 1) / g)
        if T1 is not None and T3 is not None:
            t1, t3 = _thermal_f(T1), _thermal_f(T3)
            T2, T4 = t1 * _thermal_f(rp) ** ((g - 1) / g), t3 / _thermal_f(rp) ** ((g - 1) / g)
            w = _thermal_f(cp) * ((t3 - T4) - (T2 - t1))
            out.update(T2=fl(T2), T4=fl(T4), net_work=fl(w), back_work_ratio=fl((T2 - t1) / (t3 - T4)),
                       rp_optimum=fl((t3 / t1) ** (g / (2 * (g - 1)))))
    elif kind == "stirling":
        eta = 1 - _thermal_f(T1) / _thermal_f(T3)
    else:
        raise ValueError(kind)
    out["efficiency"] = fl(eta)
    if kind in ("otto", "diesel", "dual") and T1 is not None:
        t1 = _thermal_f(T1)
        out["T2"] = fl(t1 * _thermal_f(r) ** (g - 1))
    return out


def otto_states(r, T1, p1, q_in, gamma=1.4, cv=718, plot=False, show=True, save=None):
    """Otto cycle state points, net work, MEP, and a p–V diagram (per kg of air)."""
    g, t1, P1, q, c = (_thermal_f(v) for v in (gamma, T1, p1, q_in, cv))
    rr = _thermal_f(r)
    v1 = R_AIR * t1 / P1
    v2 = v1 / rr
    T2, P2 = t1 * rr ** (g - 1), P1 * rr ** g
    T3 = T2 + q / c
    P3 = P2 * T3 / T2
    T4, P4 = T3 / rr ** (g - 1), P3 / rr ** g
    w = q - c * (T4 - t1)
    states = Table(["state", "p", "v", "T"], [[1, fl(P1), fl(v1), fl(t1)], [2, fl(P2), fl(v2), fl(T2)],
                                              [3, fl(P3), fl(v2), fl(T3)], [4, fl(P4), fl(v1), fl(T4)]])
    if plot:
        vs = np.linspace(v2, v1, 200)
        plot_xy(np.concatenate([vs[::-1], vs, [v1]]),
                [np.concatenate([P1 * (v1 / vs[::-1]) ** g, P3 * (v2 / vs) ** g, [P1]])],
                xlabel="v (m³/kg)", ylabel="p (Pa)", title="Otto cycle p–v", show=show, save=save)
    return Result(states=states, net_work=fl(w), efficiency=fl(w / q), MEP=fl(w / (v1 - v2)))


def vapour_compression(h1, h2, h3, h4=None, m=1):
    """Vapour-compression refrigeration from enthalpies (kJ/kg): RE = h₁ − h₄, W = h₂ − h₁, COP, capacity in TR."""
    a, b, c = _thermal_f(h1), _thermal_f(h2), _thermal_f(h3)
    d = _thermal_f(h4) if h4 is not None else c
    RE, W = a - d, b - a
    return Result(refrigerating_effect=fl(RE), work=fl(W), COP=fl(RE / W), heat_rejected=fl(b - c),
                  capacity_TR=fl(_thermal_f(m) * RE / 211))


def psychrometry(T_db, phi=None, p=101.325, T_wb=None):
    """Moist air from dry-bulb °C and relative humidity: saturation pressure (Magnus), humidity ratio,
    dew point, enthalpy (kJ/kg dry air), specific volume."""
    T = _thermal_f(T_db)
    ps = 0.61094 * math.exp(17.625 * T / (T + 243.04))
    pv = _thermal_f(phi) * ps
    P = _thermal_f(p)
    w = 0.622 * pv / (P - pv)
    a = math.log(pv / 0.61094)
    Td = 243.04 * a / (17.625 - a)
    h = 1.005 * T + w * (2501 + 1.88 * T)
    v = 0.287 * (T + 273.15) / (P - pv)
    return Result(p_sat_kPa=fl(ps), p_v_kPa=fl(pv), humidity_ratio=fl(w), dew_point=fl(Td), enthalpy=fl(h),
                  specific_volume=fl(v))


# --------------------------------------------------------------------------- heat transfer

def conduction(layers, T_in, T_out, A=1, h_in=None, h_out=None, kind="plane", L=1):
    """Steady conduction through a composite plane wall [(k, thickness), …] or cylinder
    [(k, r_inner, r_outer), …] with optional convection films: resistances, Q, interface temperatures."""
    Rs, names = [], []
    if h_in is not None:
        Rs.append(1 / (_thermal_f(h_in) * (_thermal_f(A) if kind == "plane" else 2 * math.pi * _thermal_f(layers[0][1]) * _thermal_f(L))))
        names.append("film in")
    for i, lay in enumerate(layers):
        if kind == "plane":
            k, t_ = _thermal_f(lay[0]), _thermal_f(lay[1])
            Rs.append(t_ / (k * _thermal_f(A)))
        else:
            k, r1, r2 = (_thermal_f(v) for v in lay)
            Rs.append(math.log(r2 / r1) / (2 * math.pi * k * _thermal_f(L)))
        names.append(f"layer {i + 1}")
    if h_out is not None:
        Rs.append(1 / (_thermal_f(h_out) * (_thermal_f(A) if kind == "plane" else 2 * math.pi * _thermal_f(layers[-1][2]) * _thermal_f(L))))
        names.append("film out")
    Rt = sum(Rs)
    Q = (_thermal_f(T_in) - _thermal_f(T_out)) / Rt
    T = _thermal_f(T_in)
    rows = []
    for nm, R in zip(names, Rs):
        T -= Q * R
        rows.append([nm, fl(R), fl(T)])
    return Result(R_total=fl(Rt), Q=fl(Q), U=fl(1 / (Rt * _thermal_f(A))) if kind == "plane" else None,
                  profile=Table(["resistance", "R (K/W)", "T after"], rows))


def critical_radius(k, h, kind="cylinder"):
    """Critical insulation radius k/h (cylinder) or 2k/h (sphere)."""
    return Result(r_critical=fl((1 if kind == "cylinder" else 2) * _thermal_f(k) / _thermal_f(h)))


def fin(h, k, P=None, A=None, L=None, T_base=None, T_inf=None, tip="insulated", d=None):
    """Straight fin of uniform section: θ″ − m²θ = 0 solved by lovebomb with the chosen tip condition;
    heat rate, efficiency and effectiveness. ``d`` gives a pin fin (P = πd, A = πd²/4)."""
    hv, kv = _thermal_f(h), _thermal_f(k)
    if d is not None:
        P, A = math.pi * _thermal_f(d), math.pi * _thermal_f(d) ** 2 / 4
    Pv, Av, Lv = _thermal_f(P), _thermal_f(A), _thermal_f(L)
    m = math.sqrt(hv * Pv / (kv * Av))
    xs = sp.Symbol("x")
    msym = sp.Symbol("m", positive=True)
    th0, Ls = sp.symbols("theta_b L", positive=True)
    ode = sf.parse("theta(x): theta'' - m^2 theta = 0")
    gen = ode.solution()
    gexpr = gen.expr if hasattr(gen, "expr") else gen
    gexpr = gexpr.xreplace({q: msym for q in gexpr.free_symbols if q.name == "m"}).xreplace(
        {q: xs for q in gexpr.free_symbols if q.name == "x"})
    C1, C2 = [q for q in sorted(gexpr.free_symbols, key=lambda q: q.name) if q.name.startswith("C")][:2]
    bcs = [sp.Eq(gexpr.subs(xs, 0), th0)]
    if tip == "insulated":
        bcs.append(sp.Eq(sp.diff(gexpr, xs).subs(xs, Ls), 0))
    elif tip == "infinite":
        gexpr = gexpr.subs({c: 0 for c in (C1, C2) if gexpr.coeff(c).has(sp.exp(msym * xs))})
        bcs = bcs[:1]
    else:   # convective tip
        hs, ks = sp.symbols("h k", positive=True)
        bcs.append(sp.Eq(-ks * sp.diff(gexpr, xs).subs(xs, Ls), hs * gexpr.subs(xs, Ls)))
    sol = sp.solve(bcs, [c for c in (C1, C2) if gexpr.has(c)], dict=True)[0]
    theta = sp.simplify(gexpr.subs(sol))
    if tip == "insulated":
        Q = math.sqrt(hv * Pv * kv * Av) * math.tanh(m * Lv)
        eff = math.tanh(m * Lv) / (m * Lv)
    elif tip == "infinite":
        Q = math.sqrt(hv * Pv * kv * Av)
        eff = 1 / (m * Lv) if Lv else None
    else:
        r = hv / (m * kv)
        Q = math.sqrt(hv * Pv * kv * Av) * (math.sinh(m * Lv) + r * math.cosh(m * Lv)) / (math.cosh(m * Lv) + r * math.sinh(m * Lv))
        eff = Q / (hv * (Pv * Lv + Av))
    dT = _thermal_f(T_base) - _thermal_f(T_inf) if T_base is not None else 1
    return Result(m=fl(m), theta_x=theta, Q=fl(Q * dT), efficiency=fl(eff) if eff else None,
                  effectiveness=fl(Q / (hv * Av)))


def lumped(h, V=None, A=None, rho=None, c=None, k=None, T0=None, T_inf=None, t=None, T=None, d=None):
    """Lumped capacitance (valid for Bi < 0.1): τ = ρcV/(hA), T(t) − T∞ = (T₀ − T∞)e^{−t/τ}; time to reach T.
    ``d`` for a sphere."""
    if d is not None:
        V, A = math.pi * _thermal_f(d) ** 3 / 6, math.pi * _thermal_f(d) ** 2
    Vv, Av = _thermal_f(V), _thermal_f(A)
    tau = _thermal_f(rho) * _thermal_f(c) * Vv / (_thermal_f(h) * Av)
    out = Result(time_constant=fl(tau))
    if k is not None:
        Bi = _thermal_f(h) * (Vv / Av) / _thermal_f(k)
        out.update(Bi=fl(Bi), lumped_valid=Bi < 0.1)
    if t is not None:
        out["T"] = fl(_thermal_f(T_inf) + (_thermal_f(T0) - _thermal_f(T_inf)) * math.exp(-_thermal_f(t) / tau))
    if T is not None:
        out["time"] = fl(-tau * math.log((_thermal_f(T) - _thermal_f(T_inf)) / (_thermal_f(T0) - _thermal_f(T_inf))))
    return out


def slab_transient(alpha, L, T0, Ts, x=None, t=None, terms=6, plot=False, show=True, save=None):
    """1-D transient conduction in a slab 0 ≤ x ≤ L, initially T₀, faces held at Tₛ: separation of
    variables series T = Tₛ + Σ (4(T₀ − Tₛ)/(nπ)) sin(nπx/L) e^{−α(nπ/L)²t} (odd n)."""
    xs, ts = sp.symbols("x t", nonnegative=True)
    a, Lv, t0, tsurf = (sp.nsimplify(value(v)) for v in (alpha, L, T0, Ts))
    nn = sp.Symbol("n", positive=True, integer=True)
    Bn = sp.simplify(2 / Lv * sp.integrate((t0 - tsurf) * sp.sin(nn * sp.pi * xs / Lv), (xs, 0, Lv)))
    series = tsurf + sum(Bn.subs(nn, k) * sp.sin(k * sp.pi * xs / Lv) * sp.exp(-a * (k * sp.pi / Lv) ** 2 * ts)
                         for k in range(1, 2 * terms, 1))
    out = Result(B_n=Bn, T_series=series)
    if x is not None and t is not None:
        out["T"] = fl(series.subs({xs: value(x), ts: value(t)}))
    if plot:
        X = np.linspace(0, float(Lv), 200)
        f = sp.lambdify((xs, ts), series, "numpy")
        tau = float(Lv ** 2 / a)
        times = [0.005 * tau, 0.02 * tau, 0.05 * tau, 0.15 * tau]
        plot_xy(X, [np.broadcast_to(f(X, tt), X.shape) for tt in times], labels=[f"t = {tt:.3g}" for tt in times],
                xlabel="x", ylabel="T", title="Transient slab temperature", show=show, save=save)
    return out


def lmtd(Th_in, Th_out, Tc_in, Tc_out, flow="counter", U=None, Q=None, F=1):
    """Log-mean temperature difference, and area A = Q/(U F LMTD)."""
    a, b, c, d = (_thermal_f(v) for v in (Th_in, Th_out, Tc_in, Tc_out))
    d1, d2 = (a - d, b - c) if flow == "counter" else (a - c, b - d)
    L = (d1 - d2) / math.log(d1 / d2) if abs(d1 - d2) > 1e-12 else d1
    out = Result(dT1=fl(d1), dT2=fl(d2), LMTD=fl(L))
    if U is not None and Q is not None:
        out["area"] = fl(_thermal_f(Q) / (_thermal_f(U) * _thermal_f(F) * L))
    return out


def effectiveness_ntu(UA, C_hot, C_cold, Th_in=None, Tc_in=None, flow="counter"):
    """ε-NTU: NTU = UA/C_min, Cr, ε (counter/parallel/one fluid mixed), heat rate and outlet temperatures."""
    Ch, Cc = _thermal_f(C_hot), _thermal_f(C_cold)
    Cmin, Cmax = min(Ch, Cc), max(Ch, Cc)
    Cr = Cmin / Cmax
    N = _thermal_f(UA) / Cmin
    if Cr == 0:
        e = 1 - math.exp(-N)
    elif flow == "counter":
        e = (1 - math.exp(-N * (1 - Cr))) / (1 - Cr * math.exp(-N * (1 - Cr))) if Cr != 1 else N / (1 + N)
    else:
        e = (1 - math.exp(-N * (1 + Cr))) / (1 + Cr)
    out = Result(NTU=fl(N), Cr=fl(Cr), effectiveness=fl(e))
    if Th_in is not None:
        Q = e * Cmin * (_thermal_f(Th_in) - _thermal_f(Tc_in))
        out.update(Q=fl(Q), Th_out=fl(_thermal_f(Th_in) - Q / Ch), Tc_out=fl(_thermal_f(Tc_in) + Q / Cc))
    return out


def radiation(T1, T2=None, eps=1, A=1, eps2=None, A2=None, F12=1, kind="grey"):
    """Radiation: emissive power εσT⁴, net exchange between surfaces (two grey surfaces / small body in
    a large enclosure / parallel plates), Wien peak."""
    s = const.sigma
    t1 = _thermal_f(T1)
    out = Result(E=fl(_thermal_f(eps) * s * t1 ** 4), lambda_max=fl(2.897771955e-3 / t1))
    if T2 is not None:
        t2 = _thermal_f(T2)
        if kind == "plates":
            q = s * (t1 ** 4 - t2 ** 4) / (1 / _thermal_f(eps) + 1 / _thermal_f(eps2) - 1)
            out["q_net_per_area"] = fl(q)
        elif kind == "enclosure":
            out["Q_net"] = fl(_thermal_f(eps) * s * _thermal_f(A) * (t1 ** 4 - t2 ** 4))
        else:
            e2 = _thermal_f(eps2) if eps2 is not None else 1
            a2 = _thermal_f(A2) if A2 is not None else _thermal_f(A)
            R = (1 - _thermal_f(eps)) / (_thermal_f(eps) * _thermal_f(A)) + 1 / (_thermal_f(A) * _thermal_f(F12)) + (1 - e2) / (e2 * a2)
            out["Q_net"] = fl(s * (t1 ** 4 - t2 ** 4) / R)
    return out


def convection(Re=None, Pr=None, kind="pipe_turbulent", k=None, L=None, heating=True):
    """Common Nusselt correlations: Dittus–Boelter 0.023Re^0.8Prⁿ, laminar pipe 3.66/4.36, flat plate
    laminar 0.664Re^½Pr^⅓, turbulent plate 0.037Re^0.8Pr^⅓; h = Nu k/L."""
    R_, P_ = (_thermal_f(Re) if Re is not None else None), (_thermal_f(Pr) if Pr is not None else None)
    if kind == "pipe_turbulent":
        Nu = 0.023 * R_ ** 0.8 * P_ ** (0.4 if heating else 0.3)
    elif kind == "pipe_laminar_T":
        Nu = 3.66
    elif kind == "pipe_laminar_q":
        Nu = 4.36
    elif kind == "plate_laminar":
        Nu = 0.664 * R_ ** 0.5 * P_ ** (1 / 3)
    elif kind == "plate_turbulent":
        Nu = 0.037 * R_ ** 0.8 * P_ ** (1 / 3)
    else:
        raise ValueError(kind)
    out = Result(Nu=fl(Nu))
    if k is not None and L is not None:
        out["h"] = fl(Nu * _thermal_f(k) / _thermal_f(L))
    return out


# --------------------------------------------------------------------------- fluids

def hydrostatics(depth=None, rho=1000, shape=None, width=None, height=None, top=0, angle=90, p_atm=0):
    """Pressure at depth, and the total force and centre of pressure on a submerged rectangle
    (top edge at depth ``top``, inclined at ``angle`` to the surface)."""
    g = const.g
    r = _thermal_f(rho)
    out = Result()
    if depth is not None:
        out["p"] = fl(_thermal_f(p_atm) + r * g * _thermal_f(depth))
    if shape == "rect":
        b, d = _thermal_f(width), _thermal_f(height)
        th = math.radians(_thermal_f(angle))
        A = b * d
        hc = _thermal_f(top) + d / 2 * math.sin(th)
        F = r * g * A * hc
        Ig = b * d ** 3 / 12
        hcp = hc + Ig * math.sin(th) ** 2 / (A * hc)
        out.update(F=fl(F), h_centroid=fl(hc), h_centre_of_pressure=fl(hcp))
    return out


def bernoulli(p1=None, v1=None, z1=0, p2=None, v2=None, z2=0, rho=1000, losses=0, pump_head=0):
    """p/ρg + v²/2g + z conserved (with head loss/pump head): solves for the one missing p or v."""
    g = const.g
    r = _thermal_f(rho)
    pp1, vv1, pp2, vv2 = (None if v is None else _thermal_f(v) for v in (p1, v1, p2, v2))
    H1 = None if None in (pp1, vv1) else pp1 / (r * g) + vv1 ** 2 / (2 * g) + _thermal_f(z1)
    if H1 is None:
        H2 = pp2 / (r * g) + vv2 ** 2 / (2 * g) + _thermal_f(z2)
        target = H2 + _thermal_f(losses) - _thermal_f(pump_head)
        if pp1 is None:
            return Result(p1=fl((target - vv1 ** 2 / (2 * g) - _thermal_f(z1)) * r * g))
        return Result(v1=fl(math.sqrt(2 * g * (target - pp1 / (r * g) - _thermal_f(z1)))))
    target = H1 - _thermal_f(losses) + _thermal_f(pump_head)
    if pp2 is None:
        return Result(p2=fl((target - vv2 ** 2 / (2 * g) - _thermal_f(z2)) * r * g), total_head=fl(H1))
    return Result(v2=fl(math.sqrt(2 * g * (target - pp2 / (r * g) - _thermal_f(z2)))), total_head=fl(H1))


def venturi(d1, d2, dh=None, dp=None, Cd=0.98, rho=1000, rho_m=None):
    """Venturi/orifice meter: Q = C_d a₁a₂√(2gH)/√(a₁² − a₂²); H from a manometer reading if ρ_m given."""
    a1, a2 = math.pi * _thermal_f(d1) ** 2 / 4, math.pi * _thermal_f(d2) ** 2 / 4
    g = const.g
    if dp is not None:
        H = _thermal_f(dp) / (_thermal_f(rho) * g)
    else:
        H = _thermal_f(dh) * (_thermal_f(rho_m) / _thermal_f(rho) - 1) if rho_m is not None else _thermal_f(dh)
    Q = _thermal_f(Cd) * a1 * a2 * math.sqrt(2 * g * H) / math.sqrt(a1 ** 2 - a2 ** 2)
    return Result(head=fl(H), Q=fl(Q))


def reynolds(V, D, nu=None, rho=None, mu=None):
    """Re = VD/ν and the flow regime."""
    Re = _thermal_f(V) * _thermal_f(D) / (_thermal_f(nu) if nu is not None else _thermal_f(mu) / _thermal_f(rho))
    return Result(Re=fl(Re), regime="laminar" if Re < 2000 else "transitional" if Re < 4000 else "turbulent")


def friction_factor(Re, rel_rough=0):
    """Darcy f: 64/Re (laminar) or Colebrook (solved with the maths core's Newton–Raphson), plus Haaland."""
    R_ = _thermal_f(Re)
    if R_ < 2000:
        return Result(f=fl(64 / R_), method="laminar 64/Re")
    e = _thermal_f(rel_rough)
    haal = (-1.8 * math.log10((e / 3.7) ** 1.11 + 6.9 / R_)) ** -2
    xx = sp.Symbol("x")     # x = 1/√f
    nr = sf.numerical.newton_raphson(xx + 2 * sp.log(e / 3.7 + 2.51 * xx / R_, 10), 1 / math.sqrt(haal))
    f = 1 / float(nr.root) ** 2
    return Result(f=fl(f), haaland=fl(haal), method="Colebrook")


def pipe_flow(Q=None, D=None, L=None, nu="1e-6", rough=0, V=None, minor_K=0):
    """Pipe head loss (Darcy–Weisbach + minor losses) and Hagen–Poiseuille when laminar."""
    Dv = _thermal_f(D)
    A = math.pi * Dv ** 2 / 4
    Vv = _thermal_f(V) if V is not None else _thermal_f(Q) / A
    Re = Vv * Dv / _thermal_f(nu)
    ff = friction_factor(Re, _thermal_f(rough) / Dv).f
    hf = ff * _thermal_f(L) / Dv * Vv ** 2 / (2 * const.g)
    out = Result(V=fl(Vv), Re=fl(Re), f=ff, h_f=fl(hf), h_minor=fl(_thermal_f(minor_K) * Vv ** 2 / (2 * const.g)),
                 h_total=fl(hf + _thermal_f(minor_K) * Vv ** 2 / (2 * const.g)))
    if Re < 2000:
        out["hagen_poiseuille_dp_per_rho_g"] = fl(32 * _thermal_f(nu) * Vv * _thermal_f(L) / (const.g * Dv ** 2))
    return out


def pipes_parallel(pipes, Q_total, nu="1e-6"):
    """Flow split between parallel pipes [(L, D, f), …] with equal head loss (constant f)."""
    ks = [_thermal_f(f) * _thermal_f(L) / _thermal_f(D) / (2 * const.g * (math.pi * _thermal_f(D) ** 2 / 4) ** 2) for L, D, f in pipes]
    w = [1 / math.sqrt(k) for k in ks]
    Qs = [_thermal_f(Q_total) * wi / sum(w) for wi in w]
    h = ks[0] * Qs[0] ** 2
    return Result(flows=[fl(q) for q in Qs], head_loss=fl(h))


def boundary_layer(x, U, nu="1.5e-5", turbulent=False):
    """Flat-plate boundary layer: δ = 5x/√Re (laminar, Blasius) or 0.37x/Re^{1/5}; skin friction."""
    Re = _thermal_f(U) * _thermal_f(x) / _thermal_f(nu)
    if turbulent:
        d, cf = 0.37 * _thermal_f(x) / Re ** 0.2, 0.074 / Re ** 0.2
    else:
        d, cf = 5 * _thermal_f(x) / math.sqrt(Re), 1.328 / math.sqrt(Re)
    return Result(Re_x=fl(Re), delta=fl(d), C_f_average=fl(cf))


def drag(Cd, rho, V, A):
    """F_D = ½ C_D ρ V² A."""
    return Result(F=fl(0.5 * _thermal_f(Cd) * _thermal_f(rho) * _thermal_f(V) ** 2 * _thermal_f(A)))


def buckingham_pi(variables, dims):
    """Dimensional analysis by the null space of the dimension matrix (lb.linalg): Π groups.
    ``variables`` names; ``dims`` rows of exponents of M, L, T for each variable."""
    D = sp.Matrix([[sp.nsimplify(e) for e in row] for row in dims]).T
    ns = D.nullspace()
    groups = []
    for v in ns:
        v = v * sp.ilcm(*[sp.fraction(c)[1] for c in v])
        groups.append(sp.Mul(*[sp.Symbol(n) ** e for n, e in zip(variables, v)]))
    return Result(rank=D.rank(), pi_groups=groups, count=len(groups))


# --------------------------------------------------------------------------- turbomachines

def pump(Q, H, rho=1000, efficiency=None, N=None, power=None):
    """Hydraulic power ρgQH, shaft power, specific speed N√Q/H^{3/4}."""
    P = _thermal_f(rho) * const.g * _thermal_f(Q) * _thermal_f(H)
    out = Result(hydraulic_power=fl(P))
    if efficiency is not None:
        out["shaft_power"] = fl(P / _thermal_f(efficiency))
    if power is not None:
        out["efficiency"] = fl(P / _thermal_f(power))
    if N is not None:
        out["specific_speed"] = fl(_thermal_f(N) * math.sqrt(_thermal_f(Q)) / _thermal_f(H) ** 0.75)
    return out


def affinity(N1, N2, Q1=None, H1=None, P1=None, D1=1, D2=1):
    """Pump affinity laws Q ∝ ND³, H ∝ N²D², P ∝ N³D⁵."""
    r, d = _thermal_f(N2) / _thermal_f(N1), _thermal_f(D2) / _thermal_f(D1)
    out = Result()
    if Q1 is not None:
        out["Q2"] = fl(_thermal_f(Q1) * r * d ** 3)
    if H1 is not None:
        out["H2"] = fl(_thermal_f(H1) * r ** 2 * d ** 2)
    if P1 is not None:
        out["P2"] = fl(_thermal_f(P1) * r ** 3 * d ** 5)
    return out


def pelton(H, Q=None, d=None, Cv=0.98, speed_ratio=0.46, D=None, deflection=165, k=1, efficiency=None):
    """Pelton wheel: jet velocity C_v√(2gH), bucket speed, hydraulic efficiency from the velocity triangles."""
    g = const.g
    V1 = _thermal_f(Cv) * math.sqrt(2 * g * _thermal_f(H))
    u = _thermal_f(speed_ratio) * V1
    phi = math.radians(180 - _thermal_f(deflection))
    eta = 2 * (V1 - u) * (1 + _thermal_f(k) * math.cos(phi)) * u / V1 ** 2
    out = Result(V_jet=fl(V1), u=fl(u), hydraulic_efficiency=fl(eta))
    if Q is not None:
        out["power"] = fl(1000 * g * _thermal_f(Q) * _thermal_f(H) * (eta if efficiency is None else _thermal_f(efficiency)))
    if D is not None:
        out["N_rpm"] = fl(60 * u / (math.pi * _thermal_f(D)))
    return out


def impulse_stage(V1, alpha1_deg, u, beta2_deg=None, k=1):
    """Simple impulse (De Laval) stage from inlet velocity, nozzle angle and blade speed: whirl
    velocities, work per kg, blade efficiency; optimum u/V₁ = cos α₁/2."""
    v1, a, U = _thermal_f(V1), math.radians(_thermal_f(alpha1_deg)), _thermal_f(u)
    Vw1, Vf1 = v1 * math.cos(a), v1 * math.sin(a)
    Vr1 = math.hypot(Vw1 - U, Vf1)
    b1 = math.atan2(Vf1, Vw1 - U)
    b2 = math.radians(_thermal_f(beta2_deg)) if beta2_deg is not None else b1
    Vr2 = _thermal_f(k) * Vr1
    Vw2 = Vr2 * math.cos(b2) - U
    W = U * (Vw1 + Vw2)
    return Result(beta1_deg=fl(math.degrees(b1)), work_per_kg=fl(W), blade_efficiency=fl(2 * W / v1 ** 2),
                  optimum_u_over_V1=fl(math.cos(a) / 2), max_efficiency=fl(math.cos(a) ** 2))


def compressor(p1, p2, T1, n=1.4, m=1, stages=1, R=R_AIR, isothermal=False):
    """Reciprocating compressor work (polytropic/isothermal), optimum intermediate pressure √(p₁p₂)."""
    P1, P2, t, nn, Rr = (_thermal_f(v) for v in (p1, p2, T1, n, R))
    k = stages
    if isothermal:
        W = _thermal_f(m) * Rr * t * math.log(P2 / P1)
    else:
        W = k * nn / (nn - 1) * _thermal_f(m) * Rr * t * ((P2 / P1) ** ((nn - 1) / (k * nn)) - 1)
    out = Result(work=fl(W), T2=fl(t * (P2 / P1) ** ((nn - 1) / (k * nn))))
    if k == 2:
        out["p_intermediate"] = fl(math.sqrt(P1 * P2))
    return out

###############################################################################
# civil
###############################################################################
# Civil engineering: soil phase relations, permeability, flow nets, Terzaghi consolidation (PDE by
# Fourier series, degree of consolidation), settlement, shear strength (Mohr–Coulomb), earth pressure
# (Rankine/Coulomb), bearing capacity, slope stability (infinite slope); open-channel flow (Manning,
# normal and critical depth, specific energy, hydraulic jump); hydrology (rational method, unit
# hydrograph convolution, Horton infiltration); traffic flow (Greenshields) and highway geometry;
# surveying (traverse closure); project scheduling (CPM/PERT with probabilities).

GW = 9.81      # unit weight of water, kN/m³


def _civil_f(v):
    return float(value(v))


# --------------------------------------------------------------------------- soils

def phase_relations(Gs=None, e=None, w=None, S=None, n=None, gamma_w=GW):
    """Soil phase relations from any consistent set (Gs, e, w, S): Se = wGs, n = e/(1+e), unit weights."""
    Gs_ = _civil_f(Gs) if Gs is not None else None
    if e is None and n is not None:
        e = _civil_f(n) / (1 - _civil_f(n))
    if S is None and w is not None and e is not None:
        S = _civil_f(w) * Gs_ / _civil_f(e)
    if e is None and w is not None and S is not None:
        e = _civil_f(w) * Gs_ / _civil_f(S)
    if w is None and S is not None and e is not None:
        w = _civil_f(S) * _civil_f(e) / Gs_
    e_, S_, w_ = _civil_f(e), _civil_f(S) if S is not None else 0.0, _civil_f(w) if w is not None else 0.0
    gw = _civil_f(gamma_w)
    return Result(e=fl(e_), n=fl(e_ / (1 + e_)), S=fl(S_), w=fl(w_), gamma_bulk=fl((Gs_ + S_ * e_) * gw / (1 + e_)),
                  gamma_dry=fl(Gs_ * gw / (1 + e_)), gamma_sat=fl((Gs_ + e_) * gw / (1 + e_)),
                  gamma_submerged=fl((Gs_ - 1) * gw / (1 + e_)), air_content=fl(e_ * (1 - S_) / (1 + e_)))


def permeability(kind, **p):
    """Constant head k = QL/(Aht), falling head k = (aL/(At)) ln(h₁/h₂), layered soils (horizontal/vertical)."""
    v = {k: _civil_f(x) for k, x in p.items() if not isinstance(x, list)}
    if kind == "constant_head":
        return Result(k=fl(v["Q"] * v["L"] / (v["A"] * v["h"] * v["t"])))
    if kind == "falling_head":
        return Result(k=fl(v["a"] * v["L"] / (v["A"] * v["t"]) * math.log(v["h1"] / v["h2"])))
    if kind == "layers":
        lay = [(float(value(k)), float(value(h))) for k, h in p["layers"]]
        H = sum(h for _, h in lay)
        return Result(k_horizontal=fl(sum(k * h for k, h in lay) / H), k_vertical=fl(H / sum(h / k for k, h in lay)))
    raise ValueError(kind)


def flow_net(k, H, Nf, Nd, L=1):
    """Seepage from a flow net: q = k H N_f/N_d per unit length."""
    return Result(q=fl(_civil_f(k) * _civil_f(H) * _civil_f(Nf) / _civil_f(Nd) * _civil_f(L)))


def effective_stress(layers, water_table=0, depth=None):
    """Total, pore and effective stress profile for layers [(thickness, γ_above_WT, γ_sat), …]."""
    rows, z, s = [], 0.0, 0.0
    wt = _civil_f(water_table)
    rows.append([0.0, 0.0, 0.0, 0.0])
    for t_, g1, g2 in layers:
        t_, g1, g2 = _civil_f(t_), _civil_f(g1), _civil_f(g2)
        # split a layer at the water table if needed
        pts = [z + t_] if not (z < wt < z + t_) else [wt, z + t_]
        for zz in pts:
            g = g1 if zz <= wt else g2
            s += g * (zz - z)
            z = zz
            u = GW * max(0.0, z - wt)
            rows.append([fl(z), fl(s), fl(u), fl(s - u)])
    return Table(["depth", "σ", "u", "σ′"], rows, title="Stress profile (kPa)")


def consolidation(cv=None, H_dr=None, t=None, U=None, terms=50, plot=False, show=True, save=None):
    """Terzaghi 1-D consolidation: u(z,t) = Σ (2u₀/M) sin(Mz/H) e^{−M²T_v}, M = π(2m+1)/2 (PDE solved by
    Fourier series), average degree U(T_v), and times for a degree of consolidation."""
    Tv = sp.Symbol("T_v", positive=True)
    Z = sp.Symbol("Z", positive=True)           # z/H_dr
    M = [sp.pi * (2 * m + 1) / 2 for m in range(terms)]
    U_series = 1 - sum(2 / Mi ** 2 * sp.exp(-Mi ** 2 * Tv) for Mi in M)
    u_series = sum(2 / Mi * sp.sin(Mi * Z) * sp.exp(-Mi ** 2 * Tv) for Mi in M[:3])
    Uf = sp.lambdify(Tv, U_series, "numpy")
    out = Result(U_of_Tv="1 − Σ 2/M² e^{−M²T_v}", u_over_u0_first_terms=u_series, approx="T_v = (π/4)U² (U < 60%), "
                 "T_v = 1.781 − 0.933 log₁₀(100 − U%) (U > 60%)")
    if cv is not None and H_dr is not None:
        c, H = _civil_f(cv), _civil_f(H_dr)
        if t is not None:
            tv = c * _civil_f(t) / H ** 2
            out.update(T_v=fl(tv), U=fl(Uf(tv)))
        if U is not None:
            from scipy.optimize import brentq
            Ut = _civil_f(U)
            tv = brentq(lambda q: Uf(q) - Ut, 1e-6, 5)
            out.update(T_v_required=fl(tv), time=fl(tv * H ** 2 / c))
    if plot:
        tvs = np.logspace(-3, 0.5, 300)
        plot_xy(tvs, [100 * Uf(tvs)], xlabel="T_v", ylabel="U (%)", title="Degree of consolidation", logx=True,
                show=show, save=save)
    return out


def settlement(H, e0, Cc=None, sigma0=None, dsigma=None, mv=None, Cs=None, sigma_p=None):
    """Primary consolidation settlement: NC clay Cc H/(1+e₀) log((σ₀+Δσ)/σ₀), OC clay with σ_p, or m_v H Δσ."""
    Hv = _civil_f(H)
    if mv is not None:
        return Result(settlement=fl(_civil_f(mv) * Hv * _civil_f(dsigma)))
    s0, ds, e = _civil_f(sigma0), _civil_f(dsigma), _civil_f(e0)
    if sigma_p is None or s0 + ds <= _civil_f(sigma0):
        S = _civil_f(Cc) * Hv / (1 + e) * math.log10((s0 + ds) / s0)
    else:
        sp_ = _civil_f(sigma_p)
        if s0 + ds <= sp_:
            S = _civil_f(Cs) * Hv / (1 + e) * math.log10((s0 + ds) / s0)
        else:
            S = Hv / (1 + e) * (_civil_f(Cs) * math.log10(sp_ / s0) + _civil_f(Cc) * math.log10((s0 + ds) / sp_))
    return Result(settlement=fl(S))


def mohr_coulomb(c=0, phi=0, sigma3=None, sigma1=None, sigma_n=None):
    """τ_f = c + σ tan φ; σ₁ at failure from σ₃: σ₁ = σ₃ tan²(45 + φ/2) + 2c tan(45 + φ/2); failure plane angle."""
    cv, ph = _civil_f(c), math.radians(_civil_f(phi))
    out = Result(failure_plane_deg=fl(45 + _civil_f(phi) / 2))
    if sigma_n is not None:
        out["tau_f"] = fl(cv + _civil_f(sigma_n) * math.tan(ph))
    if sigma3 is not None:
        Kp = math.tan(math.pi / 4 + ph / 2) ** 2
        out["sigma1_failure"] = fl(_civil_f(sigma3) * Kp + 2 * cv * math.sqrt(Kp))
    return out


def shear_tests(tests):
    """c and φ from triaxial/direct-shear results [(σ₃, σ₁), …]: σ₁ = σ₃ N_φ + 2c√N_φ by least squares."""
    s3 = np.array([_civil_f(a) for a, b in tests])
    s1 = np.array([_civil_f(b) for a, b in tests])
    slope, icpt = np.polyfit(s3, s1, 1)
    phi = math.degrees(2 * math.atan(math.sqrt(slope)) - math.pi / 2)
    c = icpt / (2 * math.sqrt(slope))
    return Result(phi_deg=fl(phi), c=fl(c), N_phi=fl(slope))


def earth_pressure(H, gamma, phi, c=0, kind="active", surcharge=0, wall_friction=None, beta=0, alpha=90):
    """Rankine (and Coulomb with wall friction δ) lateral earth pressure: K, pressure at base, thrust,
    point of action; tension-crack depth for cohesive soils."""
    Hv, g, ph, cv, q = (_civil_f(v) for v in (H, gamma, phi, c, surcharge))
    p = math.radians(ph)
    if wall_friction is None:
        K = math.tan(math.pi / 4 - p / 2) ** 2 if kind == "active" else math.tan(math.pi / 4 + p / 2) ** 2
    else:
        d, b, a = math.radians(_civil_f(wall_friction)), math.radians(_civil_f(beta)), math.radians(_civil_f(alpha))
        sgn = 1 if kind == "active" else -1
        num = math.sin(a + sgn * p) ** 2
        den = math.sin(a) ** 2 * math.sin(a - sgn * d) * (1 + math.sqrt(math.sin(p + d) * math.sin(p - sgn * b) / (math.sin(a - sgn * d) * math.sin(a + b)))) ** 2
        K = num / den
    sgn = -1 if kind == "active" else 1
    pb = K * (g * Hv + q) + sgn * 2 * cv * math.sqrt(K)
    P = 0.5 * K * g * Hv ** 2 + K * q * Hv + sgn * 2 * cv * math.sqrt(K) * Hv
    out = Result(K=fl(K), p_base=fl(pb), thrust=fl(P))
    if cv and kind == "active":
        zc = 2 * cv / (g * math.sqrt(K))
        out["tension_crack_depth"] = fl(zc)
    if not cv and not q:
        out["acts_above_base"] = fl(Hv / 3)
    return out


def bearing_capacity(c, gamma, phi, B, Df, shape="strip", FS=3):
    """Terzaghi ultimate bearing capacity: strip cN_c + qN_q + ½γBN_γ, square 1.3cN_c + qN_q + 0.4γBN_γ,
    circular 1.3cN_c + qN_q + 0.3γBN_γ, with N_q = a²/(2cos²(45° + φ/2)), N_c = (N_q − 1)cot φ and
    N_γ ≈ 2(N_q + 1)tan φ; net safe capacity with a factor of safety."""
    ph = math.radians(_civil_f(phi))
    a = math.exp((0.75 * math.pi - ph / 2) * math.tan(ph))
    Nq = a * a / (2 * math.cos(math.pi / 4 + ph / 2) ** 2)
    Nc = (Nq - 1) / math.tan(ph) if ph > 0 else 5.7
    Ng = 2 * (Nq + 1) * math.tan(ph)
    sc, sg = {"strip": (1.0, 0.5), "square": (1.3, 0.4), "circular": (1.3, 0.3)}[shape]
    cv, g, Bv, D = (_civil_f(v) for v in (c, gamma, B, Df))
    q = g * D
    qu = sc * cv * Nc + q * Nq + sg * g * Bv * Ng
    qnet = qu - q
    return Result(Nc=fl(Nc), Nq=fl(Nq), Ngamma=fl(Ng), q_ultimate=fl(qu), q_net_safe=fl(qnet / _civil_f(FS)),
                  q_safe=fl(qnet / _civil_f(FS) + q))


def infinite_slope(beta, phi, c=0, gamma=None, z=None, seepage=False, gamma_sat=None):
    """Factor of safety of an infinite slope: dry/cohesionless tanφ/tanβ, with cohesion and seepage."""
    b, p = math.radians(_civil_f(beta)), math.radians(_civil_f(phi))
    if not c and not seepage:
        return Result(FS=fl(math.tan(p) / math.tan(b)))
    g = _civil_f(gamma_sat if seepage else gamma)
    gp = g - GW if seepage else g
    zz = _civil_f(z)
    FS = (_civil_f(c) + gp * zz * math.cos(b) ** 2 * math.tan(p)) / (g * zz * math.sin(b) * math.cos(b))
    return Result(FS=fl(FS))


# --------------------------------------------------------------------------- open channels

def manning(n, S, A=None, P=None, R=None, b=None, y=None, z=0, D=None, Q=None):
    """Manning Q = (1/n) A R^{2/3} S^{1/2} for a trapezoid (b, side slope z, depth y), circle (D, full), or
    given A and P; or the normal depth for a discharge Q."""
    nv, Sv = _civil_f(n), _civil_f(S)
    if Q is not None and y is None:
        yy = sp.Symbol("y", positive=True)
        bb, zz = _civil_f(b), _civil_f(z)
        A_ = (bb + zz * yy) * yy
        P_ = bb + 2 * yy * math.sqrt(1 + zz * zz)
        f = A_ * (A_ / P_) ** sp.Rational(2, 3) * math.sqrt(Sv) / nv - _civil_f(Q)
        yn = float(sp.nsolve(f, yy, 1.0))
        return Result(normal_depth=fl(yn), V=fl(_civil_f(Q) / float(A_.subs(yy, yn))))
    if b is not None:
        bb, yy, zz = _civil_f(b), _civil_f(y), _civil_f(z)
        A_ = (bb + zz * yy) * yy
        P_ = bb + 2 * yy * math.sqrt(1 + zz * zz)
    elif D is not None:
        A_, P_ = math.pi * _civil_f(D) ** 2 / 4, math.pi * _civil_f(D)
    else:
        A_, P_ = _civil_f(A), _civil_f(P)
    Rh = A_ / P_
    V = Rh ** (2 / 3) * math.sqrt(Sv) / nv
    return Result(A=fl(A_), P=fl(P_), R=fl(Rh), V=fl(V), Q=fl(V * A_))


def specific_energy(q=None, y=None, Q=None, b=None, plot=False, show=True, save=None):
    """Rectangular channel: E = y + q²/(2gy²), critical depth (q²/g)^{1/3}, E_min = 1.5y_c, Froude number,
    alternate depth."""
    g = 9.81
    qv = _civil_f(q) if q is not None else _civil_f(Q) / _civil_f(b)
    yc = (qv ** 2 / g) ** (1 / 3)
    out = Result(q=fl(qv), y_critical=fl(yc), E_min=fl(1.5 * yc))
    if y is not None:
        yv = _civil_f(y)
        E = yv + qv ** 2 / (2 * g * yv ** 2)
        Fr = qv / (yv * math.sqrt(g * yv))
        roots = np.roots([1, -E, 0, qv ** 2 / (2 * g)])        # y³ − E y² + q²/2g = 0
        alt = [r.real for r in roots if abs(r.imag) < 1e-9 and r.real > 0 and abs(r.real - yv) > 1e-6]
        out.update(E=fl(E), Froude=fl(Fr), flow="subcritical" if Fr < 1 else "supercritical",
                   alternate_depth=fl(alt[0]) if alt else None)
    if plot:
        ys = np.linspace(0.4 * yc, 5 * yc, 400)
        plot_xy(qv ** 2 / (2 * g * ys ** 2) + ys, [ys], xlabel="E (m)", ylabel="y (m)", title="Specific energy curve",
                show=show, save=save)
    return out


def hydraulic_jump(y1, V1=None, q=None):
    """Sequent depth y₂ = (y₁/2)(√(1 + 8Fr₁²) − 1), energy loss (y₂ − y₁)³/(4y₁y₂)."""
    g = 9.81
    yv = _civil_f(y1)
    Vv = _civil_f(V1) if V1 is not None else _civil_f(q) / yv
    Fr = Vv / math.sqrt(g * yv)
    y2 = yv / 2 * (math.sqrt(1 + 8 * Fr * Fr) - 1)
    return Result(Fr1=fl(Fr), y2=fl(y2), energy_loss=fl((y2 - yv) ** 3 / (4 * yv * y2)), length_approx=fl(6 * (y2 - yv)))


def best_section(Q, n, S, z=0):
    """Most economical trapezoidal/rectangular section (R = y/2)."""
    nv, Sv, zz = _civil_f(n), _civil_f(S), _civil_f(z)
    yy = sp.Symbol("y", positive=True)
    if zz == 0:
        bb = 2 * yy
    else:
        bb = 2 * yy * (math.sqrt(1 + zz * zz) - zz)
    A_ = (bb + zz * yy) * yy
    yv = float(sp.nsolve(A_ * (yy / 2) ** sp.Rational(2, 3) * math.sqrt(Sv) / nv - _civil_f(Q), yy, 1.0))
    return Result(y=fl(yv), b=fl(float(bb.subs(yy, yv))))


# --------------------------------------------------------------------------- hydrology

def rational_method(C, i_mm_hr, A_km2):
    """Peak runoff Q = CiA/3.6 (m³/s)."""
    return Result(Q_peak=fl(_civil_f(C) * _civil_f(i_mm_hr) * _civil_f(A_km2) / 3.6))


def unit_hydrograph(uh, excess, dt=1):
    """Direct-runoff hydrograph by discrete convolution of a unit hydrograph with rainfall excess (cm)."""
    u = [_civil_f(v) for v in uh]
    p = [_civil_f(v) for v in excess]
    Q = np.convolve(p, u)
    return Result(runoff=Table(["t", "Q"], [[fl(i * _civil_f(dt)), fl(q)] for i, q in enumerate(Q)]), peak=fl(Q.max()))


def horton(f0, fc, k, t=None, T=None):
    """Horton infiltration f = f_c + (f₀ − f_c)e^{−kt}, cumulative F over [0, T]."""
    tt = sp.Symbol("t", nonnegative=True)
    f = value(fc) + (value(f0) - value(fc)) * sp.exp(-value(k) * tt)
    out = Result(f=f)
    if t is not None:
        out["f_t"] = fl(f.subs(tt, value(t)))
    if T is not None:
        out["F"] = fl(sp.integrate(f, (tt, 0, value(T))))
    return out


def phi_index(rain, runoff_depth, dt=1):
    """φ-index: constant loss rate giving the observed runoff depth (rain intensities per interval)."""
    r = sorted([_civil_f(v) for v in rain], reverse=True)
    R = _civil_f(runoff_depth)
    for k in range(1, len(r) + 1):
        phi = (sum(r[:k]) - R / _civil_f(dt)) / k
        if k == len(r) or r[k] <= phi:
            return Result(phi=fl(phi), intervals_contributing=k)


# --------------------------------------------------------------------------- transportation & surveying

def traffic(vf, kj, k=None, q=None):
    """Greenshields: v = v_f(1 − k/k_j), q = vk; capacity v_f k_j/4 at k_j/2."""
    v_f, k_j = _civil_f(vf), _civil_f(kj)
    out = Result(capacity=fl(v_f * k_j / 4), k_at_capacity=fl(k_j / 2), v_at_capacity=fl(v_f / 2))
    if k is not None:
        kv = _civil_f(k)
        out.update(v=fl(v_f * (1 - kv / k_j)), q=fl(v_f * kv * (1 - kv / k_j)))
    if q is not None:
        kk = sp.Symbol("k", positive=True)
        out["k_for_q"] = [fl(r) for r in sp.solve(v_f * kk * (1 - kk / k_j) - _civil_f(q), kk)]
    return out


def sight_distance(V_kmh, t_r=2.5, f=0.35, grade=0):
    """Stopping sight distance 0.278Vt + V²/(254(f ± G))."""
    V = _civil_f(V_kmh)
    return Result(SSD=fl(0.278 * V * _civil_f(t_r) + V ** 2 / (254 * (_civil_f(f) + _civil_f(grade)))))


def superelevation(V_kmh, R, f=0.15):
    """e + f = V²/(127R): required superelevation (and the design limit check)."""
    e = _civil_f(V_kmh) ** 2 / (127 * _civil_f(R)) - _civil_f(f)
    return Result(e=fl(e), e_mixed_traffic=fl((0.75 * _civil_f(V_kmh)) ** 2 / (127 * _civil_f(R))))


def traverse(legs):
    """Closed traverse [(length, bearing_deg), …]: latitudes/departures, closing error, Bowditch correction."""
    L = [_civil_f(l) for l, b in legs]
    B = [math.radians(_civil_f(b)) for l, b in legs]
    lat = [round(l * math.cos(b), 9) for l, b in zip(L, B)]
    dep = [round(l * math.sin(b), 9) for l, b in zip(L, B)]
    el, ed = sum(lat), sum(dep)
    P = sum(L)
    rows = [[i + 1, fl(la), fl(de), fl(la - el * l / P), fl(de - ed * l / P)] for i, (la, de, l) in enumerate(zip(lat, dep, L))]
    return Result(closing_error=fl(math.hypot(el, ed)), precision=f"1 in {P / math.hypot(el, ed):.0f}" if el or ed else "perfect",
                  legs=Table(["leg", "latitude", "departure", "corr. lat", "corr. dep"], rows))


# --------------------------------------------------------------------------- scheduling

def cpm(activities, pert=False, target=None, plot=False, show=True, save=None):
    """CPM/PERT on activity-on-node data {name: (duration, [predecessors])} or with PERT
    (a, m, b) durations: earliest/latest times, floats, critical path; for PERT the expected
    duration, variance and P(T ≤ target) from the normal distribution (lb.probability)."""
    import networkx as nx
    G = nx.DiGraph()
    dur, var = {}, {}
    for n, (d, preds) in activities.items():
        if isinstance(d, (list, tuple)):
            a, m, b = (_civil_f(x) for x in d)
            dur[n] = (a + 4 * m + b) / 6
            var[n] = ((b - a) / 6) ** 2
        else:
            dur[n] = _civil_f(d)
            var[n] = 0.0
        G.add_node(n)
        for p in preds:
            G.add_edge(p, n)
    order = list(nx.topological_sort(G))
    ES, EF = {}, {}
    for n in order:
        ES[n] = max((EF[p] for p in G.predecessors(n)), default=0.0)
        EF[n] = ES[n] + dur[n]
    T = max(EF.values())
    LF, LS = {}, {}
    for n in reversed(order):
        LF[n] = min((LS[s_] for s_ in G.successors(n)), default=T)
        LS[n] = LF[n] - dur[n]
    rows = []
    crit = []
    for n in order:
        tf = LS[n] - ES[n]
        ff = min((ES[s_] for s_ in G.successors(n)), default=T) - EF[n]
        tf, ff = round(tf, 9) + 0.0, round(ff, 9) + 0.0
        rows.append([n, fl(dur[n]), fl(ES[n]), fl(EF[n]), fl(round(LS[n], 9) + 0.0), fl(LF[n]), fl(tf), fl(ff), "★" if abs(tf) < 1e-9 else ""])
        if abs(tf) < 1e-9:
            crit.append(n)
    out = Result(project_duration=fl(T), critical_path=" → ".join(crit),
                 table=Table(["act", "t", "ES", "EF", "LS", "LF", "total float", "free float", "critical"], rows))
    if any(var.values()):
        sv = sum(var[n] for n in crit)
        out["variance"] = fl(sv)
        out["std_dev"] = fl(math.sqrt(sv))
        if target is not None:
            z = (_civil_f(target) - T) / math.sqrt(sv)
            out["z"] = fl(z)
            out["P_complete_by_target"] = fl(0.5 * (1 + math.erf(z / math.sqrt(2))))
    if plot:
        plt = _plt()
        fig, ax = plt.subplots(figsize=(7.5, 0.45 * len(order) + 1.2))
        for i, n in enumerate(order):
            ax.barh(i, dur[n], left=ES[n], color=ACCENT if n in crit else "#a9c9f2", height=0.6)
            if LS[n] > ES[n]:
                ax.barh(i, LS[n] - ES[n], left=EF[n], color="none", edgecolor=INK_2, height=0.6, hatch="//", lw=0.6)
        ax.set_yticks(range(len(order)))
        ax.set_yticklabels(order)
        ax.invert_yaxis()
        ax.set_xlabel("time")
        _style(ax)
        _finish(fig, ax, "Schedule (critical activities dark, float hatched)", None, show, save)
    return out


def crashing(activities, crash, indirect_per_day, target):
    """Time–cost trade-off: repeatedly crash the cheapest critical activity (cost slope) until the
    project reaches the target duration. crash {name: (crash_duration, cost_slope)}."""
    acts = {k: [v[0], v[1]] for k, v in activities.items()}
    steps = []
    T = cpm({k: (v[0], v[1]) for k, v in acts.items()}).project_duration
    total_extra = 0.0
    while T > _civil_f(target):
        res = cpm({k: (v[0], v[1]) for k, v in acts.items()})
        crit = res.critical_path.split(" → ")
        cand = [(crash[c][1], c) for c in crit if c in crash and acts[c][0] > _civil_f(crash[c][0])]
        if not cand:
            break
        cost, c = min(cand)
        acts[c][0] -= 1
        total_extra += cost
        T = cpm({k: (v[0], v[1]) for k, v in acts.items()}).project_duration
        steps.append([c, fl(T), fl(cost), fl(total_extra - indirect_per_day * len(steps))])
    return Result(steps=Table(["crashed", "new duration", "direct cost added", "net change"], steps), final_duration=fl(T))

###############################################################################
# chemical
###############################################################################
# Chemical engineering: material balances (linear systems), stoichiometry and conversion, vapour
# pressure (Antoine, Clausius–Clapeyron), Raoult's-law VLE (bubble/dew points, flash, x–y diagram,
# relative volatility), McCabe–Thiele distillation, reactor design (batch, CSTR, PFR, series/
# parallel, Levenspiel plots, multiple reactions A → B → C by lovebomb ODE systems), residence-time
# distributions, diffusion and mass-transfer coefficients, and process-control models.

_chemical_R = 8.314462618


def _chemical_f(v):
    return float(value(v))


# --------------------------------------------------------------------------- balances

def material_balance(equations, unknowns=None):
    """Solve linear balance equations given as strings, e.g. ["F = D + W", "0.4 F = 0.95 D + 0.05 W",
    "F = 100"], by Gaussian elimination with steps (lb.linalg.solve_system)."""
    import re
    exact = [re.sub(r"(?<![\w.])(\d+\.\d+)", lambda m_: f"({sp.Rational(m_.group(1))})", e) for e in equations]
    return sf.linalg.solve_system(exact, unknowns=unknowns.split() if isinstance(unknowns, str) else unknowns)


def mixer(streams, components):
    """Mix streams [(flow, {comp: fraction}), …]: total flow and outlet composition."""
    F = sum(_chemical_f(s_[0]) for s_ in streams)
    comp = {c: sum(_chemical_f(s_[0]) * _chemical_f(s_[1].get(c, 0)) for s_ in streams) / F for c in components}
    return Result(F=fl(F), composition={c: fl(v) for c, v in comp.items()})


def reaction_extent(feed, stoich, conversion=None, key=None, extent=None):
    """Outlet moles from feed {species: mol}, stoichiometry {species: ν} and a conversion of the key
    reactant (or an extent ξ); limiting reactant and excess percentages."""
    lim = min((s_ for s_ in stoich if stoich[s_] < 0), key=lambda s_: _chemical_f(feed.get(s_, 0)) / -_chemical_f(stoich[s_]))
    k = key or lim
    if extent is None:
        extent = _chemical_f(conversion) * _chemical_f(feed[k]) / -_chemical_f(stoich[k])
    xi = _chemical_f(extent)
    species = list(dict.fromkeys(list(stoich) + list(feed)))
    out = {s_: fl(_chemical_f(feed.get(s_, 0)) + _chemical_f(stoich.get(s_, 0)) * xi) for s_ in species}
    excess = {s_: fl(100 * (_chemical_f(feed[s_]) / -_chemical_f(stoich[s_]) - _chemical_f(feed[lim]) / -_chemical_f(stoich[lim])) / (_chemical_f(feed[lim]) / -_chemical_f(stoich[lim])))
              for s_ in stoich if stoich[s_] < 0 and s_ != lim and s_ in feed}
    return Result(limiting=lim, extent=fl(xi), outlet=out, excess_percent=excess or None)


def combustion(C=0, H=0, O=0, S=0, N=0, excess_percent=0, basis="mol"):
    """Theoretical and actual air for a fuel CₓHᵧOᵤSₛ (moles per mole fuel), flue-gas composition (dry & wet)."""
    c, h, o, s_ = (_chemical_f(v) for v in (C, H, O, S))
    O2 = c + h / 4 + s_ - o / 2
    ex = 1 + _chemical_f(excess_percent) / 100
    air = O2 * ex / 0.21
    N2 = 0.79 * air + _chemical_f(N) / 2
    flue = {"CO2": c, "H2O": h / 2, "SO2": s_, "O2": O2 * (ex - 1), "N2": N2}
    wet = sum(flue.values())
    dry = wet - flue["H2O"]
    return Result(O2_theoretical=fl(O2), air_actual=fl(air), flue_wet={k: fl(v / wet) for k, v in flue.items()},
                  flue_dry={k: fl(v / dry) for k, v in flue.items() if k != "H2O"})


# --------------------------------------------------------------------------- vapour pressure & VLE

def antoine(A, B, C, T=None, P=None, log10=True):
    """Antoine equation log P = A − B/(C + T): P at T or T at P (units of the constants)."""
    a, b, c = (_chemical_f(v) for v in (A, B, C))
    base = 10 if log10 else math.e
    if T is not None:
        return Result(P=fl(base ** (a - b / (c + _chemical_f(T)))))
    return Result(T=fl(b / (a - math.log(_chemical_f(P), base)) - c))


def clausius_clapeyron(P1=None, T1=None, T2=None, P2=None, dH=None):
    """ln(P₂/P₁) = −(ΔH/R)(1/T₂ − 1/T₁): solve for the missing quantity."""
    if dH is None:
        return Result(dH_vap=fl(-_chemical_R * math.log(_chemical_f(P2) / _chemical_f(P1)) / (1 / _chemical_f(T2) - 1 / _chemical_f(T1))))
    if P2 is None:
        return Result(P2=fl(_chemical_f(P1) * math.exp(-_chemical_f(dH) / _chemical_R * (1 / _chemical_f(T2) - 1 / _chemical_f(T1)))))
    return Result(T2=fl(1 / (1 / _chemical_f(T1) - _chemical_R * math.log(_chemical_f(P2) / _chemical_f(P1)) / _chemical_f(dH))))


def raoult(components, P=None, T=None, x=None, y=None, kind="bubble_T"):
    """Ideal VLE with Antoine constants {name: (A, B, C)} (log₁₀, consistent units):
    bubble_P / dew_P at T, bubble_T / dew_T at P, solved with the maths core's Newton–Raphson."""
    names = list(components)
    TT = sp.Symbol("x")

    def psat(n, Tv):
        A, B, C = (_chemical_f(v) for v in components[n])
        return 10 ** (A - B / (C + Tv))

    def psat_s(n):
        A, B, C = (_chemical_f(v) for v in components[n])
        return 10 ** (A - B / (C + TT))

    comp = x if kind.startswith("bubble") else y
    z = {n: _chemical_f(comp[n]) for n in names}
    if kind == "bubble_P":
        Tv = _chemical_f(T)
        Pb = sum(z[n] * psat(n, Tv) for n in names)
        return Result(P=fl(Pb), y={n: fl(z[n] * psat(n, Tv) / Pb) for n in names})
    if kind == "dew_P":
        Tv = _chemical_f(T)
        Pd = 1 / sum(z[n] / psat(n, Tv) for n in names)
        return Result(P=fl(Pd), x={n: fl(z[n] * Pd / psat(n, Tv)) for n in names})
    Pv = _chemical_f(P)
    if kind == "bubble_T":
        f = sum(z[n] * psat_s(n) for n in names) - Pv
    else:
        f = sum(z[n] / psat_s(n) for n in names) - 1 / Pv
    guess = sum(z[n] * (_chemical_f(components[n][1]) / (_chemical_f(components[n][0]) - math.log10(Pv)) - _chemical_f(components[n][2])) for n in names)
    Tv = float(sf.numerical.newton_raphson(f, guess).root)
    if kind == "bubble_T":
        return Result(T=fl(Tv), y={n: fl(z[n] * psat(n, Tv) / Pv) for n in names})
    return Result(T=fl(Tv), x={n: fl(z[n] * Pv / psat(n, Tv)) for n in names})


def flash(z, K, F=1):
    """Isothermal flash by Rachford–Rice Σ zᵢ(Kᵢ − 1)/(1 + V/F(Kᵢ − 1)) = 0."""
    names = list(z)
    zz = {n: _chemical_f(z[n]) for n in names}
    KK = {n: _chemical_f(K[n]) for n in names}
    v = sp.Symbol("x")
    f = sum(zz[n] * (KK[n] - 1) / (1 + v * (KK[n] - 1)) for n in names)
    from scipy.optimize import brentq
    g = sp.lambdify(v, f)
    lo = max([1 / (1 - KK[n]) for n in names if KK[n] > 1] + [0.0]) + 1e-9
    hi = min([1 / (1 - KK[n]) for n in names if KK[n] < 1] + [1.0]) - 1e-9
    psi = brentq(g, max(lo, 0.0), min(hi, 1.0)) if g(0.0) * g(1.0) < 0 else (0.0 if g(0.0) < 0 else 1.0)
    xs = {n: zz[n] / (1 + psi * (KK[n] - 1)) for n in names}
    return Result(V_over_F=fl(psi), V=fl(psi * _chemical_f(F)), L=fl((1 - psi) * _chemical_f(F)), x={n: fl(xs[n]) for n in names},
                  y={n: fl(KK[n] * xs[n]) for n in names})


def xy_diagram(alpha, show=True, save=None, q=None, xF=None):
    """Equilibrium curve y = αx/(1 + (α − 1)x) with the 45° line."""
    a = _chemical_f(alpha)
    xs = np.linspace(0, 1, 300)
    return plot_xy(xs, [a * xs / (1 + (a - 1) * xs), xs], labels=["equilibrium", "y = x"], xlabel="x (liquid)",
                   ylabel="y (vapour)", title=f"x–y diagram, α = {a:g}", show=show, save=save,
                   styles=[{}, {"color": INK_2, "linewidth": 1, "linestyle": "--"}])


def mccabe_thiele(alpha, xF, xD, xW, R_ratio=None, q=1, plot=False, show=True, save=None):
    """McCabe–Thiele for a binary with constant α: minimum reflux, Fenske minimum stages, operating lines,
    the stage-by-stage construction, number of theoretical stages and the feed stage."""
    a, F_, D_, W_, qv = (_chemical_f(v) for v in (alpha, xF, xD, xW, q))

    def yeq(x_):
        return a * x_ / (1 + (a - 1) * x_)

    def xeq(y_):
        return y_ / (a - (a - 1) * y_)

    # pinch of the q-line with equilibrium → R_min
    if abs(qv - 1) < 1e-12:
        xp = F_
    else:
        xs_ = sp.Symbol("x")
        qline = qv / (qv - 1) * xs_ - F_ / (qv - 1)
        sols = [float(s_) for s_ in sp.solve(sp.Eq(a * xs_ / (1 + (a - 1) * xs_), qline), xs_) if s_.is_real and 0 <= s_ <= 1]
        xp = sols[0]
    yp = yeq(xp)
    Rmin = (D_ - yp) / (yp - xp)
    Nmin = math.log((D_ / (1 - D_)) * ((1 - W_) / W_)) / math.log(a)
    Rv = _chemical_f(R_ratio) if R_ratio is not None else 1.5 * Rmin
    # intersection of the rectifying line with the q-line
    if abs(qv - 1) < 1e-12:
        xi = F_
    else:
        xi = (D_ / (Rv + 1) + F_ / (qv - 1)) / (qv / (qv - 1) - Rv / (Rv + 1))
    yi = Rv / (Rv + 1) * xi + D_ / (Rv + 1)

    def op(x_):
        if x_ >= xi:
            return Rv / (Rv + 1) * x_ + D_ / (Rv + 1)
        return W_ + (yi - W_) / (xi - W_) * (x_ - W_)

    steps, x_, y_ = [], D_, D_
    feed_stage = None
    pts = [(D_, D_)]
    for n in range(1, 200):
        xn = xeq(y_)
        steps.append([n, fl(y_, 5), fl(xn, 5)])
        pts += [(xn, y_)]
        if feed_stage is None and xn < xi:
            feed_stage = n
        if xn <= W_:
            break
        y_ = op(xn)
        pts += [(xn, y_)]
    out = Result(R_min=fl(Rmin), R=fl(Rv), N_min_fenske=fl(Nmin), stages=len(steps), feed_stage=feed_stage,
                 construction=Table(["stage", "y", "x"], steps))
    if plot:
        plt = _plt()
        fig, ax = plt.subplots(figsize=(5.8, 5.6))
        xs = np.linspace(0, 1, 300)
        ax.plot(xs, yeq(xs), color=ACCENT, lw=2, label="equilibrium")
        ax.plot(xs, xs, color=INK_2, lw=0.8, ls="--")
        ax.plot([W_, xi, D_], [W_, yi, D_], color="#eb6834", lw=1.5, label="operating lines")
        px, py = zip(*pts)
        ax.plot(px, py, color=INK, lw=1)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.legend(frameon=False, fontsize=9, labelcolor=INK_2)
        _style(ax)
        _finish(fig, ax, f"McCabe–Thiele: {len(steps)} theoretical stages", None, show, save)
    return out


def relative_volatility(PA, PB):
    """α = P_A^sat / P_B^sat."""
    return Result(alpha=fl(_chemical_f(PA) / _chemical_f(PB)))


# --------------------------------------------------------------------------- reactors

def rate_law_integrated(order, k="k", CA0="C_A0"):
    """Integrated rate laws for −r_A = kC_Aⁿ in a constant-volume batch reactor (symbolic), half-life."""
    kk, C0 = sp.Symbol(k, positive=True), sp.Symbol(CA0, positive=True)
    ts, CA = sp.Symbol("t", positive=True), sp.Function("C_A")
    ode = sp.Eq(CA(ts).diff(ts), -kk * CA(ts) ** order)
    sol = sp.dsolve(ode, CA(ts), ics={CA(0): C0})
    sol = sol[0] if isinstance(sol, list) else sol
    half = sp.solve(sp.Eq(sol.rhs, C0 / 2), ts)
    return Result(C_A=sp.simplify(sol.rhs), half_life=sp.simplify(half[0]) if half else None)


def reactor(kind, k=None, order=1, X=None, tau=None, CA0=1, FA0=None, v0=None, eps=0, rate=None):
    """Ideal reactors for −r_A = kC_Aⁿ (liquid, or gas with expansion ε): space time for a conversion, or
    conversion for a space time. kind: 'batch', 'cstr', 'pfr'. A general rate expression in X can be
    given as ``rate``."""
    Xs = sp.Symbol("X", nonnegative=True)
    C0 = sp.nsimplify(value(CA0))
    e = sp.nsimplify(value(eps))
    CA = C0 * (1 - Xs) / (1 + e * Xs)
    r = value(rate).xreplace({q: Xs for q in value(rate).free_symbols if q.name == "X"}) if rate is not None else sp.nsimplify(value(k)) * CA ** order
    if X is not None:
        Xv = sp.nsimplify(value(X))
        if kind == "cstr":
            T = C0 * Xv / r.subs(Xs, Xv)
        elif kind in ("pfr", "batch"):
            T = C0 * sp.integrate(1 / r, (Xs, 0, Xv))
        out = Result(tau=sp.simplify(T), tau_value=fl(T))
        if FA0 is not None:
            out["volume"] = fl(T * value(FA0) / C0)
        elif v0 is not None:
            out["volume"] = fl(T * value(v0))
        return out
    tv = sp.nsimplify(value(tau))
    if kind == "cstr":
        sols = [s_ for s_ in sp.solve(sp.Eq(C0 * Xs, tv * r), Xs) if s_.is_real and 0 <= s_ <= 1]
    else:
        sols = [s_ for s_ in sp.solve(sp.Eq(C0 * sp.integrate(1 / r, (Xs, 0, Xs)), tv), Xs) if s_.is_real and 0 <= s_ <= 1]
    return Result(X=sp.simplify(sols[0]) if sols else None, X_value=fl(sols[0]) if sols else None)


def reactors_in_series(N, k, tau_total, kind="cstr"):
    """N equal CSTRs in series (first order): X = 1 − 1/(1 + kτ/N)ᴺ, versus a PFR 1 − e^{−kτ}."""
    kk, T = _chemical_f(k), _chemical_f(tau_total)
    Xc = 1 - 1 / (1 + kk * T / int(N)) ** int(N)
    return Result(X_series=fl(Xc), X_single_cstr=fl(kk * T / (1 + kk * T)), X_pfr=fl(1 - math.exp(-kk * T)))


def levenspiel(rate_points, X_target=None, CA0=1, FA0=1, show=True, save=None, plot=True):
    """Levenspiel plot FA0/(−r_A) vs X from data [(X, −r_A), …]: PFR volume by the trapezoidal/Simpson
    area and CSTR volume as the rectangle."""
    pts = sorted((_chemical_f(a), _chemical_f(b)) for a, b in rate_points)
    X = np.array([p[0] for p in pts])
    inv = np.array([_chemical_f(FA0) / p[1] for p in pts])
    Xt = _chemical_f(X_target) if X_target is not None else X[-1]
    mask = X <= Xt + 1e-12
    Vp = float(np.trapezoid(inv[mask], X[mask]))
    Vc = float(Xt * np.interp(Xt, X, inv))
    if plot:
        plot_xy(X, [inv], xlabel="X", ylabel="F_A0/(−r_A)", title="Levenspiel plot", show=show, save=save)
    return Result(V_pfr=fl(Vp), V_cstr=fl(Vc))


def series_reactions(k1, k2, CA0=1, plot=False, t_end=None, show=True, save=None):
    """A → B → C (first order) solved as an ODE system by lovebomb: C_A, C_B, C_C, t at maximum B and C_B,max."""
    a, b = sp.nsimplify(value(k1)), sp.nsimplify(value(k2))
    sysm = sf.system(f"A' = -{sp.sstr(a)} A", f"B' = {sp.sstr(a)} A - {sp.sstr(b)} B", f"C' = {sp.sstr(b)} B")
    sol = sysm.solution(ics={"A(0)": value(CA0), "B(0)": 0, "C(0)": 0})
    ex_ = {f.name: f.expr for f in sol}
    out = Result(C_A=ex_["A"], C_B=ex_["B"], C_C=ex_["C"])
    if a != b:
        tm = sp.log(b / a) / (b - a)
        out.update(t_max=sp.simplify(tm), t_max_value=fl(tm), C_B_max=fl(ex_["B"].subs(next(iter(ex_["B"].free_symbols)), tm)))
    if plot:
        tv = next(iter(ex_["A"].free_symbols))
        T = _chemical_f(t_end) if t_end else float(6 / min(a, b))
        xs = np.linspace(0, T, 400)
        plot_xy(xs, [np.broadcast_to(sp.lambdify(tv, ex_[n], "numpy")(xs), xs.shape) for n in "ABC"], labels=["A", "B", "C"],
                xlabel="t", ylabel="concentration", title="A → B → C", show=show, save=save)
    return out


def parallel_reactions(k1, k2, n1=1, n2=1, CA0=1, X=None):
    """A → R (k₁, order n₁), A → S (k₂, order n₂): instantaneous selectivity and fractional yield."""
    CA = sp.Symbol("C_A", positive=True)
    a, b = value(k1), value(k2)
    phi = a * CA ** n1 / (a * CA ** n1 + b * CA ** n2)
    out = Result(selectivity=sp.simplify(a * CA ** n1 / (b * CA ** n2)), fractional_yield=sp.simplify(phi))
    if X is not None:
        C0 = value(CA0)
        Cf = C0 * (1 - value(X))
        out.update(yield_cstr=fl(phi.subs(CA, Cf)), yield_pfr=fl(sp.integrate(phi, (CA, Cf, C0)) / (C0 - Cf)))
    return out


def arrhenius(k1=None, T1=None, k2=None, T2=None, Ea=None, A=None, T=None, data=None):
    """k = A e^{−Ea/RT}: Ea from two points, k at a new T, or a least-squares fit of ln k vs 1/T."""
    if data is not None:
        Ts = np.array([_chemical_f(a) for a, b in data])
        ks = np.array([_chemical_f(b) for a, b in data])
        slope, icpt = np.polyfit(1 / Ts, np.log(ks), 1)
        return Result(Ea=fl(-slope * _chemical_R), A=fl(math.exp(icpt)), r2=fl(np.corrcoef(1 / Ts, np.log(ks))[0, 1] ** 2))
    if Ea is None:
        Eav = _chemical_R * math.log(_chemical_f(k2) / _chemical_f(k1)) / (1 / _chemical_f(T1) - 1 / _chemical_f(T2))
        return Result(Ea=fl(Eav), A=fl(_chemical_f(k1) * math.exp(Eav / (_chemical_R * _chemical_f(T1)))))
    if A is not None:
        return Result(k=fl(_chemical_f(A) * math.exp(-_chemical_f(Ea) / (_chemical_R * _chemical_f(T)))))
    return Result(k2=fl(_chemical_f(k1) * math.exp(-_chemical_f(Ea) / _chemical_R * (1 / _chemical_f(T2) - 1 / _chemical_f(T1)))))


def rtd(data=None, E=None, tau=None, N=None, k=None, plot=False, show=True, save=None):
    """Residence-time distribution from tracer data [(t, C), …] (E(t), mean, variance, tanks-in-series N),
    or the ideal models (CSTR, N tanks) with segregated first-order conversion."""
    if data is not None:
        ts = np.array([_chemical_f(a) for a, b in data])
        Cs = np.array([_chemical_f(b) for a, b in data])
        area = np.trapezoid(Cs, ts)
        Ev = Cs / area
        tm = np.trapezoid(ts * Ev, ts)
        var = np.trapezoid((ts - tm) ** 2 * Ev, ts)
        out = Result(area=fl(area), mean=fl(tm), variance=fl(var), N_tanks=fl(tm ** 2 / var))
        if k is not None:
            out["X_segregation"] = fl(1 - np.trapezoid(np.exp(-_chemical_f(k) * ts) * Ev, ts))
        if plot:
            plot_xy(ts, [Ev], xlabel="t", ylabel="E(t)", title="Residence-time distribution", show=show, save=save)
        return out
    tt = sp.Symbol("t", positive=True)
    T = sp.nsimplify(value(tau))
    n = int(N) if N else 1
    Et = tt ** (n - 1) / (sp.factorial(n - 1) * (T / n) ** n) * sp.exp(-n * tt / T)
    out = Result(E=sp.simplify(Et), mean=sp.simplify(sp.integrate(tt * Et, (tt, 0, sp.oo))),
                 variance=sp.simplify(sp.integrate((tt - T) ** 2 * Et, (tt, 0, sp.oo))))
    if k is not None:
        out["X_first_order"] = fl(1 - sp.integrate(sp.exp(-value(k) * tt) * Et, (tt, 0, sp.oo)))
    return out


# --------------------------------------------------------------------------- mass transfer

def diffusion(D, kind="equimolar", L=None, pA1=None, pA2=None, P=None, T=None, CA1=None, CA2=None):
    """Steady molecular diffusion flux: equimolar counter-diffusion and diffusion of A through stagnant B
    (gas, partial pressures with P, T), or Fick in a liquid with concentrations."""
    Dv, Lv = _chemical_f(D), _chemical_f(L)
    if CA1 is not None:
        return Result(N_A=fl(Dv * (_chemical_f(CA1) - _chemical_f(CA2)) / Lv))
    Pt, Tv = _chemical_f(P), _chemical_f(T)
    p1, p2 = _chemical_f(pA1), _chemical_f(pA2)
    if kind == "equimolar":
        N = Dv * (p1 - p2) / (_chemical_R * Tv * Lv)
    else:
        pB1, pB2 = Pt - p1, Pt - p2
        pBM = (pB2 - pB1) / math.log(pB2 / pB1)
        N = Dv * Pt * (p1 - p2) / (_chemical_R * Tv * Lv * pBM)
    return Result(N_A=fl(N))


def mass_transfer_coefficient(Re, Sc, D, L, kind="pipe"):
    """Sherwood correlations (Gilliland/Linton–Sherwood 0.023Re^0.83Sc^0.33 pipe; 0.664Re^½Sc^⅓ plate) → k_c."""
    r_, s_ = _chemical_f(Re), _chemical_f(Sc)
    Sh = 0.023 * r_ ** 0.83 * s_ ** 0.33 if kind == "pipe" else 0.664 * r_ ** 0.5 * s_ ** (1 / 3)
    return Result(Sh=fl(Sh), k_c=fl(Sh * _chemical_f(D) / _chemical_f(L)))


def absorption_ntu(y_in, y_out, m, L_over_G):
    """Dilute absorption (Colburn): N_OG with absorption factor A = L/(mG)."""
    A = _chemical_f(L_over_G) / _chemical_f(m)
    r = _chemical_f(y_in) / _chemical_f(y_out)
    Nog = math.log(r * (1 - 1 / A) + 1 / A) / (1 - 1 / A) if abs(A - 1) > 1e-9 else r - 1
    return Result(A=fl(A), N_OG=fl(Nog), min_L_over_G=fl(_chemical_f(m) * (1 - 1 / r)))


def drying(X1, X2, Xc, Rc, Ls_over_A, Xstar=0):
    """Drying time: constant-rate period (X₁ → X_c) plus falling-rate period (linear, to X₂)."""
    a, b, c, rc, k, xs = (_chemical_f(v) for v in (X1, X2, Xc, Rc, Ls_over_A, Xstar))
    t1 = k * (a - c) / rc
    t2 = k * (c - xs) / rc * math.log((c - xs) / (b - xs))
    return Result(t_constant=fl(t1), t_falling=fl(t2), t_total=fl(t1 + t2))


# --------------------------------------------------------------------------- process control

def first_order_process(K, tau, theta=0, input_="step", M=1):
    """G(s) = K e^{−θs}/(τs + 1): response y(t) to a step/impulse/ramp (control.TF), time constants."""
    pass  # (import merged)
    Kv, T = value(K), value(tau)
    G = TF(Kv / (T * sp.Symbol("s") + 1))
    u = {"step": f"{sp.sstr(value(M))}", "ramp": f"{sp.sstr(value(M))} t", "impulse": None}[input_]
    y = G.impulse() * value(M) if u is None else G.response(u)
    out = Result(G=G, y=y, t_63=T, t_95=3 * T)
    if value(theta):
        out["with_dead_time"] = f"y(t − {theta}) for t ≥ {theta}"
    return out


def second_order_process(K, tau, zeta):
    """G(s) = K/(τ²s² + 2ζτs + 1): step response, overshoot, decay ratio, period."""
    pass  # (import merged)
    s_ = sp.Symbol("s")
    Kv, T, z = (sp.nsimplify(value(v)) for v in (K, tau, zeta))
    G = TF(Kv / (T ** 2 * s_ ** 2 + 2 * z * T * s_ + 1))
    out = Result(G=G, y_step=G.step())
    if z < 1:
        OS = sp.exp(-sp.pi * z / sp.sqrt(1 - z ** 2))
        out.update(overshoot=fl(OS), decay_ratio=fl(OS ** 2), period=fl(2 * sp.pi * T / sp.sqrt(1 - z ** 2)))
    return out


def cohen_coon(K, tau, theta):
    """Cohen–Coon PID settings from a first-order-plus-dead-time model."""
    Kv, T, th = _chemical_f(K), _chemical_f(tau), _chemical_f(theta)
    r = th / T
    return Table(["controller", "K_c", "τ_I", "τ_D"], [
        ["P", fl(1 / Kv / r * (1 + r / 3)), None, None],
        ["PI", fl(1 / Kv / r * (0.9 + r / 12)), fl(th * (30 + 3 * r) / (9 + 20 * r)), None],
        ["PID", fl(1 / Kv / r * (4 / 3 + r / 4)), fl(th * (32 + 6 * r) / (13 + 8 * r)), fl(th * 4 / (11 + 2 * r))]],
        title="Cohen–Coon settings")

###############################################################################
# chemistry
###############################################################################
# Chemistry: electrochemistry (Nernst, cell EMF and ΔG/K, concentration cells, Kohlrausch, Debye–Hückel,
# Butler–Volmer/Tafel, Faraday's laws, batteries and fuel cells, corrosion rates), solar-cell I–V and
# maximum power, kinetics (integrated laws, half-lives, fits, Arrhenius/Eyring, steady-state and
# Michaelis–Menten-type mechanisms), equilibrium and thermochemistry, adsorption isotherms, Hückel
# molecular orbitals, crystal-field splitting and magnetic moments, point-group character tables
# with reduction of representations and IR/Raman activity, spectroscopy (Beer–Lambert), water
# hardness and polymer molecular weights.

_chemistry_R = 8.314462618
F = 96485.33212


def _chemistry_f(v):
    return float(value(v))


# --------------------------------------------------------------------------- electrochemistry

def nernst(E0, n, Q=None, T=298.15, ox=None, red=None):
    """E = E° − (RT/nF) ln Q (or with [ox]/[red] for a half-cell)."""
    if Q is None:
        Q = _chemistry_f(red) / _chemistry_f(ox)
    E = _chemistry_f(E0) - _chemistry_R * _chemistry_f(T) / (_chemistry_f(n) * F) * math.log(_chemistry_f(Q))
    return Result(E=fl(E), slope_V_per_decade=fl(2.302585 * _chemistry_R * _chemistry_f(T) / (_chemistry_f(n) * F)))


def cell(E_cathode, E_anode, n, Q=1, T=298.15):
    """Cell EMF E° = E°cathode − E°anode, E (Nernst), ΔG° = −nFE°, K = e^{nFE°/RT}, spontaneity."""
    E0 = _chemistry_f(E_cathode) - _chemistry_f(E_anode)
    E = E0 - _chemistry_R * _chemistry_f(T) / (_chemistry_f(n) * F) * math.log(_chemistry_f(Q))
    dG = -_chemistry_f(n) * F * E0
    return Result(E0=fl(E0), E=fl(E), dG0=fl(dG), K=fl(math.exp(-dG / (_chemistry_R * _chemistry_f(T)))), spontaneous=E > 0)


def concentration_cell(c1, c2, n=1, T=298.15):
    """Concentration cell E = (RT/nF) ln(c₂/c₁) (c₂ at the cathode)."""
    return Result(E=fl(_chemistry_R * _chemistry_f(T) / (_chemistry_f(n) * F) * math.log(_chemistry_f(c2) / _chemistry_f(c1))))


def temperature_coefficient(E, dEdT, n, T=298.15):
    """ΔG = −nFE, ΔS = nF(∂E/∂T), ΔH = ΔG + TΔS."""
    dG = -_chemistry_f(n) * F * _chemistry_f(E)
    dS = _chemistry_f(n) * F * _chemistry_f(dEdT)
    return Result(dG=fl(dG), dS=fl(dS), dH=fl(dG + _chemistry_f(T) * dS))


def kohlrausch(data=None, lambdas=None, combine=None):
    """Kohlrausch: Λ_m = Λ°_m − A√c by least squares from [(c, Λ), …]; or Λ° of a weak electrolyte from
    strong ones, e.g. combine={"+": ["HCl", "CH3COONa"], "-": ["NaCl"]} with lambdas {name: Λ°}."""
    if data is not None:
        c = np.array([_chemistry_f(a) for a, b in data])
        L = np.array([_chemistry_f(b) for a, b in data])
        slope, icpt = np.polyfit(np.sqrt(c), L, 1)
        return Result(Lambda0=fl(icpt), A=fl(-slope))
    tot = sum(_chemistry_f(lambdas[n]) for n in combine["+"]) - sum(_chemistry_f(lambdas[n]) for n in combine["-"])
    return Result(Lambda0=fl(tot))


def degree_of_dissociation(Lambda, Lambda0, c=None):
    """Ostwald: α = Λ/Λ°, K_a = cα²/(1 − α)."""
    a = _chemistry_f(Lambda) / _chemistry_f(Lambda0)
    out = Result(alpha=fl(a))
    if c is not None:
        out["Ka"] = fl(_chemistry_f(c) * a * a / (1 - a))
    return out


def ionic_strength(ions):
    """I = ½ Σ cᵢzᵢ² for [(c, z), …]; Debye–Hückel log γ± = −0.509|z₊z₋|√I (and the extended form)."""
    I = 0.5 * sum(_chemistry_f(c) * _chemistry_f(z) ** 2 for c, z in ions)
    zs = [abs(_chemistry_f(z)) for c, z in ions]
    zz = zs[0] * zs[1] if len(zs) >= 2 else zs[0] ** 2
    lg = -0.509 * zz * math.sqrt(I)
    return Result(I=fl(I), log_gamma_limiting=fl(lg), gamma_limiting=fl(10 ** lg),
                  gamma_extended=fl(10 ** (-0.509 * zz * math.sqrt(I) / (1 + math.sqrt(I)))))


def butler_volmer(i0, eta, alpha=0.5, n=1, T=298.15, plot=False, show=True, save=None):
    """i = i₀[e^{αnFη/RT} − e^{−(1−α)nFη/RT}]; Tafel slope 2.303RT/(αnF) and low-field resistance."""
    f = _chemistry_f(n) * F / (_chemistry_R * _chemistry_f(T))
    a = _chemistry_f(alpha)
    i = _chemistry_f(i0) * (math.exp(a * f * _chemistry_f(eta)) - math.exp(-(1 - a) * f * _chemistry_f(eta)))
    out = Result(i=fl(i), tafel_slope_V_per_decade=fl(2.302585 / (a * f)), charge_transfer_R=fl(1 / (_chemistry_f(i0) * f)))
    if plot:
        es = np.linspace(-0.3, 0.3, 400)
        ii = _chemistry_f(i0) * (np.exp(a * f * es) - np.exp(-(1 - a) * f * es))
        plot_xy(es, [ii], xlabel="η (V)", ylabel="i", title="Butler–Volmer", show=show, save=save)
    return out


def tafel_fit(data, n=1, T=298.15):
    """Fit η = a + b log|i| from [(i, η), …] in the Tafel region: exchange current, α."""
    i = np.array([_chemistry_f(a) for a, b in data])
    e = np.array([_chemistry_f(b) for a, b in data])
    b, a = np.polyfit(np.log10(np.abs(i)), e, 1)
    alpha = 2.302585 * _chemistry_R * _chemistry_f(T) / (_chemistry_f(n) * F * abs(b))
    return Result(slope=fl(b), intercept=fl(a), i0=fl(10 ** (-a / b)), alpha=fl(alpha))


def _chemistry_faraday(I=None, t=None, M=None, n=None, mass=None, efficiency=1):
    """Electrolysis: m = (Q M)/(nF) with current efficiency; or the time/charge needed for a mass."""
    if mass is None:
        Q = _chemistry_f(I) * _chemistry_f(t) * _chemistry_f(efficiency)
        return Result(Q=fl(Q), mass=fl(Q * _chemistry_f(M) / (_chemistry_f(n) * F)), moles_e=fl(Q / F))
    Q = _chemistry_f(mass) * _chemistry_f(n) * F / (_chemistry_f(M) * _chemistry_f(efficiency))
    out = Result(Q=fl(Q))
    if I is not None:
        out["time"] = fl(Q / _chemistry_f(I))
    return out


def battery(capacity_Ah=None, V=None, mass_kg=None, n=None, M_total=None, E0=None):
    """Energy, specific energy (Wh/kg) and theoretical capacity nF/(3.6 M) mAh/g."""
    out = Result()
    if capacity_Ah is not None:
        E = _chemistry_f(capacity_Ah) * _chemistry_f(V)
        out["energy_Wh"] = fl(E)
        if mass_kg is not None:
            out["specific_energy_Wh_per_kg"] = fl(E / _chemistry_f(mass_kg))
    if n is not None and M_total is not None:
        cap = _chemistry_f(n) * F / (3.6 * _chemistry_f(M_total))
        out["theoretical_mAh_per_g"] = fl(cap)
        if E0 is not None:
            out["theoretical_Wh_per_kg"] = fl(cap * _chemistry_f(E0))
    return out


def fuel_cell(dH, dG, n=2, actual_V=None):
    """Thermodynamic efficiency ΔG/ΔH, reversible voltage −ΔG/(nF), voltage efficiency."""
    E = -_chemistry_f(dG) / (_chemistry_f(n) * F)
    out = Result(E_rev=fl(E), max_efficiency=fl(_chemistry_f(dG) / _chemistry_f(dH)))
    if actual_V is not None:
        out.update(voltage_efficiency=fl(_chemistry_f(actual_V) / E), overall_efficiency=fl(_chemistry_f(actual_V) / E * _chemistry_f(dG) / _chemistry_f(dH)))
    return out


def corrosion_rate(weight_loss=None, area=None, time_h=None, density=None, icorr=None, M=None, n=None):
    """Corrosion penetration rate: mpy = 534W/(DAT) (W mg, A in², T h, D g/cm³) or from i_corr (A/cm²)
    via Faraday's law (mm/year)."""
    if weight_loss is not None:
        return Result(mpy=fl(534 * _chemistry_f(weight_loss) / (_chemistry_f(density) * _chemistry_f(area) * _chemistry_f(time_h))))
    mmy = _chemistry_f(icorr) * _chemistry_f(M) / (_chemistry_f(n) * F * _chemistry_f(density)) * 10 * 3.156e7
    return Result(mm_per_year=fl(mmy))


def pourbaix_line(E0, n, m_H, T=298.15):
    """Line E = E° − (2.303RT·m/nF) pH for a couple consuming m H⁺ per n e⁻ (slope in V/pH)."""
    s_ = 2.302585 * _chemistry_R * _chemistry_f(T) / F * _chemistry_f(m_H) / _chemistry_f(n)
    return Result(E_at_pH0=fl(_chemistry_f(E0)), slope_V_per_pH=fl(-s_), E_of_pH=f"{_chemistry_f(E0):.4g} − {s_:.4g}·pH")


# --------------------------------------------------------------------------- photovoltaics

def solar_cell(Isc, I0, n=1, T=300, Rs=0, Rsh=None, area=None, irradiance=1000, plot=False, show=True, save=None):
    """Single-diode model I = I_sc − I₀(e^{V/(nV_T)} − 1): V_oc, maximum power point (dP/dV = 0 solved
    numerically), fill factor and efficiency."""
    VT = const.k_B * _chemistry_f(T) / const.q
    isc, i0, nn = _chemistry_f(Isc), _chemistry_f(I0), _chemistry_f(n)
    Voc = nn * VT * math.log(isc / i0 + 1)
    V = sp.Symbol("x")
    Pexpr = V * (isc - i0 * (sp.exp(V / (nn * VT)) - 1))
    vmp = float(sf.numerical.newton_raphson(sp.diff(Pexpr, V), 0.8 * Voc).root)
    imp = isc - i0 * (math.exp(vmp / (nn * VT)) - 1)
    Pm = vmp * imp
    out = Result(V_oc=fl(Voc), V_mp=fl(vmp), I_mp=fl(imp), P_max=fl(Pm), fill_factor=fl(Pm / (Voc * isc)))
    if area is not None:
        out["efficiency"] = fl(Pm / (_chemistry_f(irradiance) * _chemistry_f(area)))
    if plot:
        vs = np.linspace(0, Voc, 400)
        ii = isc - i0 * (np.exp(vs / (nn * VT)) - 1)
        plot_xy(vs, [ii, vs * ii], labels=["I", "P"], xlabel="V", ylabel="I, P", title="Solar cell I–V", show=show, save=save)
    return out


# --------------------------------------------------------------------------- kinetics & equilibrium

def kinetics_fit(data, orders=(0, 1, 2)):
    """Order of reaction from concentration–time data [(t, C), …] by the integral method: linear fits of
    C, ln C, 1/C against t (best R²), rate constant and half-life."""
    ts = np.array([_chemistry_f(a) for a, b in data])
    Cs = np.array([_chemistry_f(b) for a, b in data])
    rows = []
    best = None
    for n in orders:
        y = {0: Cs, 1: np.log(Cs), 2: 1 / Cs, 3: 1 / Cs ** 2}[n]
        slope, icpt = np.polyfit(ts, y, 1)
        r2 = np.corrcoef(ts, y)[0, 1] ** 2
        k = {0: -slope, 1: -slope, 2: slope, 3: slope / 2}[n]
        rows.append([n, fl(r2, 6), fl(k)])
        if best is None or r2 > best[1]:
            best = (n, r2, k)
    n, r2, k = best
    C0 = Cs[0]
    hl = {0: C0 / (2 * k), 1: math.log(2) / k, 2: 1 / (k * C0), 3: 3 / (2 * k * C0 ** 2)}[n]
    return Result(fits=Table(["order", "R²", "k"], rows), order=n, k=fl(k), half_life=fl(hl))


def half_life(order, k, C0=1):
    """t½ for nth order: n = 1 ln2/k, otherwise (2^{n−1} − 1)/((n − 1)kC₀^{n−1})."""
    n, kk, c = _chemistry_f(order), _chemistry_f(k), _chemistry_f(C0)
    if n == 1:
        return Result(t_half=fl(math.log(2) / kk))
    if n == 0:
        return Result(t_half=fl(c / (2 * kk)))
    return Result(t_half=fl((2 ** (n - 1) - 1) / ((n - 1) * kk * c ** (n - 1))))


def eyring(k=None, T=None, data=None):
    """Eyring: k = (k_B T/h) e^{ΔS‡/R} e^{−ΔH‡/RT}; ΔH‡ and ΔS‡ from ln(k/T) vs 1/T, or ΔG‡ from one k."""
    if data is not None:
        Ts = np.array([_chemistry_f(a) for a, b in data])
        ks = np.array([_chemistry_f(b) for a, b in data])
        slope, icpt = np.polyfit(1 / Ts, np.log(ks / Ts), 1)
        dH = -slope * _chemistry_R
        dS = (icpt - math.log(const.k_B / const.h)) * _chemistry_R
        return Result(dH=fl(dH), dS=fl(dS))
    dG = -_chemistry_R * _chemistry_f(T) * math.log(_chemistry_f(k) * const.h / (const.k_B * _chemistry_f(T)))
    return Result(dG=fl(dG))


def steady_state(mechanism="lindemann"):
    """Classic steady-state derivations: Lindemann (unimolecular), Michaelis–Menten, chain H₂ + Br₂ (rate form)."""
    if mechanism == "lindemann":
        k1, km1, k2, A, M = sp.symbols("k1 k_-1 k2 A M", positive=True)
        As = sp.Symbol("A*")
        ss = sp.solve(sp.Eq(k1 * A * M - km1 * As * M - k2 * As, 0), As)[0]
        rate = sp.simplify(k2 * ss)
        return Result(A_star=ss, rate=rate, high_pressure=sp.limit(rate, M, sp.oo), low_pressure=sp.limit(rate / M, M, 0) * M)
    if mechanism == "michaelis":
        k1, km1, k2, E0, S = sp.symbols("k1 k_-1 k2 E_0 S", positive=True)
        ES = sp.Symbol("ES")
        ss = sp.solve(sp.Eq(k1 * (E0 - ES) * S - (km1 + k2) * ES, 0), ES)[0]
        v = sp.simplify(k2 * ss)
        return Result(ES=ss, v=v, K_M=(km1 + k2) / k1, V_max=k2 * E0)
    raise ValueError(mechanism)


def _chemistry_equilibrium(dG0=None, K=None, T=298.15, dH=None, T2=None):
    """ΔG° = −RT ln K; van 't Hoff K₂ at T₂ from ΔH°."""
    out = Result()
    if dG0 is not None:
        K = math.exp(-_chemistry_f(dG0) / (_chemistry_R * _chemistry_f(T)))
        out["K"] = fl(K)
    else:
        out["dG0"] = fl(-_chemistry_R * _chemistry_f(T) * math.log(_chemistry_f(K)))
    if dH is not None and T2 is not None:
        out["K2"] = fl(_chemistry_f(K) * math.exp(-_chemistry_f(dH) / _chemistry_R * (1 / _chemistry_f(T2) - 1 / _chemistry_f(T))))
    return out


def ice_table(K, initial, stoich):
    """Equilibrium composition from K (concentration units), initial amounts and stoichiometry, by solving for
    the extent x (physically valid root)."""
    x = sp.Symbol("x", real=True)
    conc = {s_: sp.nsimplify(value(initial.get(s_, 0))) + sp.nsimplify(value(nu)) * x for s_, nu in stoich.items()}
    expr = sp.prod([conc[s_] ** sp.nsimplify(value(nu)) for s_, nu in stoich.items()])
    sols = [r for r in sp.solve(sp.Eq(expr, sp.nsimplify(value(K))), x) if r.is_real and all(c.subs(x, r) >= 0 for c in conc.values())]
    xv = sols[0]
    return Result(x=fl(xv), equilibrium={s_: fl(c.subs(x, xv)) for s_, c in conc.items()})


def hess(reactions):
    """ΔH of a target from [(coefficient, ΔH), …] combinations (Hess's law)."""
    return Result(dH=fl(sum(_chemistry_f(c) * _chemistry_f(h) for c, h in reactions)))


def adsorption(kind, P=None, data=None, K=None, n=None, qm=None):
    """Isotherms: Langmuir θ = KP/(1 + KP) (or a linear fit P/q = 1/(Kqₘ) + P/qₘ), Freundlich q = K P^{1/n}
    (log fit), BET (fit of P/(V(P₀ − P)))."""
    if data is not None:
        Ps = np.array([_chemistry_f(a) for a, b in data])
        qs = np.array([_chemistry_f(b) for a, b in data])
        if kind == "langmuir":
            slope, icpt = np.polyfit(Ps, Ps / qs, 1)
            return Result(q_max=fl(1 / slope), K=fl(slope / icpt), r2=fl(np.corrcoef(Ps, Ps / qs)[0, 1] ** 2))
        if kind == "freundlich":
            slope, icpt = np.polyfit(np.log10(Ps), np.log10(qs), 1)
            return Result(K=fl(10 ** icpt), n=fl(1 / slope))
        if kind == "bet":   # data as (P/P0, V)
            x_ = Ps
            y_ = x_ / (qs * (1 - x_))
            slope, icpt = np.polyfit(x_, y_, 1)
            Vm = 1 / (slope + icpt)
            return Result(V_m=fl(Vm), C=fl(slope / icpt + 1))
    Pv = _chemistry_f(P)
    if kind == "langmuir":
        th = _chemistry_f(K) * Pv / (1 + _chemistry_f(K) * Pv)
        return Result(theta=fl(th), q=fl(th * _chemistry_f(qm)) if qm is not None else None)
    return Result(q=fl(_chemistry_f(K) * Pv ** (1 / _chemistry_f(n))))


# --------------------------------------------------------------------------- quantum chemistry

def huckel(system="butadiene", n=None, cyclic=None, electrons=None, adjacency=None):
    """Hückel MO theory: secular determinant (x = (α − E)/β), energies α + kβ, coefficients, total π energy,
    delocalisation energy, HOMO–LUMO gap, bond orders and charges."""
    presets = {"ethylene": (2, False), "allyl": (3, False), "butadiene": (4, False), "hexatriene": (6, False),
               "cyclopropenyl": (3, True), "cyclobutadiene": (4, True), "cyclopentadienyl": (5, True), "benzene": (6, True)}
    if adjacency is not None:
        A = sf.linalg.matrix(adjacency)
        N = A.rows
    else:
        if n is not None:
            N, cyc = int(n), bool(cyclic)
        else:
            N, cyc = presets[system]
        A = sp.zeros(N, N)
        for i in range(N - 1):
            A[i, i + 1] = A[i + 1, i] = 1
        if cyc:
            A[0, N - 1] = A[N - 1, 0] = 1
    xs = sp.Symbol("x")
    det = sp.factor((xs * sp.eye(N) + A).det())
    vecs = A.eigenvects()
    levels = []
    for k, mult, vs in sorted(vecs, key=lambda q: -float(q[0])):
        on = sp.Matrix.hstack(*vs)
        q, _ = on.QRdecomposition() if len(vs) > 1 else (on / sp.sqrt((on.T * on)[0]), None)
        for j in range(q.cols):
            levels.append((sp.nsimplify(k), [sp.nsimplify(sp.simplify(c)) for c in q[:, j]]))
    ne = int(electrons) if electrons is not None else N
    occ = []
    left = ne
    for k, c in levels:
        o = min(2, left)
        occ.append(o)
        left -= o
    Epi = sum(o * k for o, (k, c) in zip(occ, levels))
    E_local = ne * 1   # isolated ethylene bonds: 2β per bond pair → β per electron
    rows = [[f"α + ({sp.sstr(k)})β", fl(k), o, [fl(cc, 4) for cc in c]] for (k, c), o in zip(levels, occ)]
    P = sp.zeros(N, N)
    for o, (k, c) in zip(occ, levels):
        for i in range(N):
            for j in range(N):
                P[i, j] += o * c[i] * c[j]
    bonds = {f"{i + 1}-{j + 1}": fl(sp.simplify(P[i, j]), 4) for i in range(N) for j in range(i + 1, N) if A[i, j] != 0}
    homo = max(i for i, o in enumerate(occ) if o > 0)
    gap = levels[homo][0] - levels[homo + 1][0] if homo + 1 < len(levels) else None
    return Result(secular_determinant=sp.Eq(det, 0), levels=Table(["E", "k", "occupancy", "coefficients"], rows),
                  E_pi=f"{ne}α + ({sp.sstr(sp.simplify(Epi))})β", E_pi_beta=fl(Epi),
                  delocalisation_beta=fl(Epi - (ne if ne % 2 == 0 else ne - 1)),
                  HOMO_LUMO_gap_beta=fl(gap) if gap is not None else None, bond_orders=bonds,
                  charges={i + 1: fl(1 - P[i, i], 4) for i in range(N)})


def particle_in_box_dye(N_carbons, bond_length=1.39e-10, extra=1):
    """Free-electron model of a conjugated polyene: L ≈ (N + extra)·d, HOMO→LUMO λ = 8mL²c/(h(n+1))."""
    N = int(N_carbons)
    L = (N - 1 + 2 * extra) * _chemistry_f(bond_length) / 1 if extra else (N - 1) * _chemistry_f(bond_length)
    n_homo = N // 2
    dE = const.h ** 2 * (2 * n_homo + 1) / (8 * const.m_e * L ** 2)
    return Result(box_length=fl(L), HOMO=n_homo, wavelength=fl(const.h * const.c / dE))


# --------------------------------------------------------------------------- inorganic

_DCOUNT = {"Ti": 4, "V": 5, "Cr": 6, "Mn": 7, "Fe": 8, "Co": 9, "Ni": 10, "Cu": 11, "Zn": 12}


def cfse(d_electrons=None, metal=None, oxidation=None, geometry="octahedral", spin="high", Dq=None, P=None):
    """Crystal-field stabilisation energy and unpaired electrons for dⁿ in octahedral/tetrahedral fields
    (high/low spin), spin-only magnetic moment √(n(n+2)) BM."""
    if d_electrons is None:
        d_electrons = _DCOUNT[metal] - int(oxidation)
    n = int(d_electrons)
    if geometry == "octahedral":
        lower, upper, El, Eu = 3, 2, -0.4, 0.6
    else:
        lower, upper, El, Eu = 2, 3, -0.6, 0.4
    orbitals = [El] * lower + [Eu] * upper
    fill = [0] * 5
    order = list(range(5))
    if spin == "low" and geometry == "octahedral":
        for k in range(n):
            # fill t2g first (two each) then eg
            idx = (k % 3) if k < 6 else 3 + ((k - 6) % 2)
            fill[idx] += 1
    else:
        for k in range(n):
            fill[k % 5] += 1
    unpaired = sum(1 for f in fill if f == 1)
    pairs = sum(1 for f in fill if f == 2)
    E = sum(f * e for f, e in zip(fill, orbitals))
    out = Result(d_electrons=n, configuration=_config(fill, geometry), unpaired=unpaired, CFSE_Delta=fl(E),
                 mu_spin_only=fl(math.sqrt(unpaired * (unpaired + 2))))
    if Dq is not None:
        out["CFSE"] = fl(E * 10 * _chemistry_f(Dq) + (pairs * _chemistry_f(P) if P is not None else 0))
    return out


def _config(fill, geometry):
    if geometry == "octahedral":
        return f"t2g^{sum(fill[:3])} eg^{sum(fill[3:])}"
    return f"e^{sum(fill[:2])} t2^{sum(fill[2:])}"


_CHAR = {
    "C2v": (["E", "C2", "σv(xz)", "σv'(yz)"], [1, 1, 1, 1],
            {"A1": [1, 1, 1, 1], "A2": [1, 1, -1, -1], "B1": [1, -1, 1, -1], "B2": [1, -1, -1, 1]},
            {"A1": "z; x², y², z²", "A2": "Rz; xy", "B1": "x, Ry; xz", "B2": "y, Rx; yz"}),
    "C3v": (["E", "2C3", "3σv"], [1, 2, 3],
            {"A1": [1, 1, 1], "A2": [1, 1, -1], "E": [2, -1, 0]},
            {"A1": "z; x²+y², z²", "A2": "Rz", "E": "(x, y), (Rx, Ry); (x²−y², xy), (xz, yz)"}),
    "C4v": (["E", "2C4", "C2", "2σv", "2σd"], [1, 2, 1, 2, 2],
            {"A1": [1, 1, 1, 1, 1], "A2": [1, 1, 1, -1, -1], "B1": [1, -1, 1, 1, -1], "B2": [1, -1, 1, -1, 1], "E": [2, 0, -2, 0, 0]},
            {"A1": "z; x²+y², z²", "A2": "Rz", "B1": "x²−y²", "B2": "xy", "E": "(x, y), (Rx, Ry); (xz, yz)"}),
    "D3h": (["E", "2C3", "3C2", "σh", "2S3", "3σv"], [1, 2, 3, 1, 2, 3],
            {"A1'": [1, 1, 1, 1, 1, 1], "A2'": [1, 1, -1, 1, 1, -1], "E'": [2, -1, 0, 2, -1, 0],
             "A1''": [1, 1, 1, -1, -1, -1], "A2''": [1, 1, -1, -1, -1, 1], "E''": [2, -1, 0, -2, 1, 0]},
            {"A1'": "x²+y², z²", "A2'": "Rz", "E'": "(x, y); (x²−y², xy)", "A1''": "", "A2''": "z", "E''": "(Rx, Ry); (xz, yz)"}),
    "Td": (["E", "8C3", "3C2", "6S4", "6σd"], [1, 8, 3, 6, 6],
           {"A1": [1, 1, 1, 1, 1], "A2": [1, 1, 1, -1, -1], "E": [2, -1, 2, 0, 0], "T1": [3, 0, -1, 1, -1], "T2": [3, 0, -1, -1, 1]},
           {"A1": "x²+y²+z²", "A2": "", "E": "(2z²−x²−y², x²−y²)", "T1": "(Rx, Ry, Rz)", "T2": "(x, y, z); (xy, xz, yz)"}),
    "D4h": (["E", "2C4", "C2", "2C2'", "2C2''", "i", "2S4", "σh", "2σv", "2σd"], [1, 2, 1, 2, 2, 1, 2, 1, 2, 2],
            {"A1g": [1, 1, 1, 1, 1, 1, 1, 1, 1, 1], "A2g": [1, 1, 1, -1, -1, 1, 1, 1, -1, -1],
             "B1g": [1, -1, 1, 1, -1, 1, -1, 1, 1, -1], "B2g": [1, -1, 1, -1, 1, 1, -1, 1, -1, 1],
             "Eg": [2, 0, -2, 0, 0, 2, 0, -2, 0, 0], "A1u": [1, 1, 1, 1, 1, -1, -1, -1, -1, -1],
             "A2u": [1, 1, 1, -1, -1, -1, -1, -1, 1, 1], "B1u": [1, -1, 1, 1, -1, -1, 1, -1, -1, 1],
             "B2u": [1, -1, 1, -1, 1, -1, 1, -1, 1, -1], "Eu": [2, 0, -2, 0, 0, -2, 0, 2, 0, 0]},
            {"A1g": "x²+y², z²", "A2g": "Rz", "B1g": "x²−y²", "B2g": "xy", "Eg": "(Rx, Ry); (xz, yz)", "A1u": "",
             "A2u": "z", "B1u": "", "B2u": "", "Eu": "(x, y)"}),
}


def character_table(group):
    """Character table of a point group (C2v, C3v, C4v, D3h, Td, D4h)."""
    classes, sizes, irreps, basis = _CHAR[group]
    rows = [[ir] + chars + [basis[ir]] for ir, chars in irreps.items()]
    return Table(["Γ"] + [f"{s_}" for s_ in classes] + ["basis"], rows, title=f"{group} (order {sum(sizes)})")


def reduce_representation(group, characters, vibrations=False, atoms_unmoved=None):
    """Reduction formula nᵢ = (1/h) Σ g χ(R) χᵢ(R). With ``atoms_unmoved`` (per class) the 3N Cartesian
    representation is built, translations and rotations removed, and the vibrations classified as IR /
    Raman active."""
    classes, sizes, irreps, basis = _CHAR[group]
    h = sum(sizes)
    if atoms_unmoved is not None:
        contrib = _CART[group]
        characters = [u * c for u, c in zip(atoms_unmoved, contrib)]
    chi = [sp.nsimplify(value(c)) for c in characters]
    counts = {ir: sp.nsimplify(sum(g * a * b for g, a, b in zip(sizes, chi, ch)) / h) for ir, ch in irreps.items()}
    out = Result(Gamma=chi, decomposition=" + ".join(f"{c}{ir}" if c != 1 else ir for ir, c in counts.items() if c))
    if atoms_unmoved is not None or vibrations:
        tr = _translations_rotations(group)
        vib = {ir: counts[ir] - tr.get(ir, 0) for ir in irreps}
        rows = []
        for ir, c in vib.items():
            if c:
                b = basis[ir]
                lin = b.split(";")[0]
                ir_active = any(tok.strip("() ,") in ("x", "y", "z") for tok in lin.replace("(", " ").replace(")", " ").replace(",", " ").split())
                raman_active = ("²" in b) or ("xy" in b) or ("xz" in b) or ("yz" in b)
                rows.append([ir, c, "IR" if ir_active else "", "Raman" if raman_active else ""])
        out["vibrations"] = Table(["Γ", "count", "IR", "Raman"], rows)
        out["total_vibrational_modes"] = sum(c * irreps[ir][0] for ir, c in vib.items()) if all(v >= 0 for v in vib.values()) else None
    return out


# χ per unmoved atom for each class (3 for E, 1 + 2cosθ for Cₙ, 1 for σ, −1 + 2cosθ for Sₙ, −3 for i)
_CART = {"C2v": [3, -1, 1, 1], "C3v": [3, 0, 1], "C4v": [3, 1, -1, 1, 1], "D3h": [3, 0, -1, 1, -2, 1],
         "Td": [3, 0, -1, -1, 1], "D4h": [3, 1, -1, -1, -1, -3, -1, 1, 1, 1]}


def _translations_rotations(group):
    classes, sizes, irreps, basis = _CHAR[group]
    out = {}
    for ir, b in basis.items():
        lin = b.split(";")[0]
        toks = lin.replace("(", " ").replace(")", " ").replace(",", " ").split()
        n = sum(1 for tk in toks if tk in ("x", "y", "z", "Rx", "Ry", "Rz"))
        if n:
            out[ir] = n // (irreps[ir][0]) if irreps[ir][0] > 1 else n
    return out


# --------------------------------------------------------------------------- spectroscopy & analysis

def beer_lambert(A=None, epsilon=None, c=None, l=1, T=None):
    """A = εcl = −log T: solve for the missing quantity."""
    if T is not None:
        A = -math.log10(_chemistry_f(T))
    if A is None:
        A = _chemistry_f(epsilon) * _chemistry_f(c) * _chemistry_f(l)
        return Result(A=fl(A), T=fl(10 ** -A))
    if c is None:
        return Result(A=fl(A), c=fl(_chemistry_f(A) / (_chemistry_f(epsilon) * _chemistry_f(l))))
    return Result(A=fl(A), epsilon=fl(_chemistry_f(A) / (_chemistry_f(c) * _chemistry_f(l))))


def calibration(data, A_unknown=None):
    """Least-squares calibration line A = mc + b and the unknown concentration."""
    c = np.array([_chemistry_f(a) for a, b in data])
    A = np.array([_chemistry_f(b) for a, b in data])
    m, b = np.polyfit(c, A, 1)
    out = Result(slope=fl(m), intercept=fl(b), r2=fl(np.corrcoef(c, A)[0, 1] ** 2))
    if A_unknown is not None:
        out["c_unknown"] = fl((_chemistry_f(A_unknown) - b) / m)
    return out


def ir_frequency(k, m1, m2):
    """ν̃ = (1/2πc)√(k/μ) (cm⁻¹), masses in u, k in N/m; isotope shift ratio."""
    mu = _chemistry_f(m1) * _chemistry_f(m2) / (_chemistry_f(m1) + _chemistry_f(m2)) * 1.66053906660e-27
    nu = math.sqrt(_chemistry_f(k) / mu) / (2 * math.pi * const.c) / 100
    return Result(wavenumber_cm=fl(nu), mu_u=fl(mu / 1.66053906660e-27))


def nmr_shift(nu_sample, nu_ref, spectrometer_MHz):
    """Chemical shift δ = (ν − ν_ref)/ν₀ × 10⁶ ppm."""
    return Result(delta_ppm=fl((_chemistry_f(nu_sample) - _chemistry_f(nu_ref)) / _chemistry_f(spectrometer_MHz)))


def mass_spec_isotopes(n_Cl=0, n_Br=0):
    """M, M+2, … isotope pattern for Cl/Br atoms (binomial)."""
    pc = [0.7577, 0.2423]
    pb = [0.5069, 0.4931]
    pat = np.array([1.0])
    for _ in range(int(n_Cl)):
        pat = np.convolve(pat, pc)
    for _ in range(int(n_Br)):
        pat = np.convolve(pat, pb)
    pat = pat / pat.max()
    return Table(["peak", "relative"], [[f"M+{2 * i}" if i else "M", fl(v, 4)] for i, v in enumerate(pat)])


# --------------------------------------------------------------------------- water & polymers

def hardness(ions_mg_L):
    """Hardness as CaCO₃ equivalents (mg/L = ppm) from salt/ion concentrations {formula: mg/L}."""
    eq = {"Ca2+": 100 / 40.08, "Mg2+": 100 / 24.305, "CaCl2": 100 / 111, "MgCl2": 100 / 95.2, "CaSO4": 100 / 136,
          "MgSO4": 100 / 120.4, "Ca(HCO3)2": 100 / 162, "Mg(HCO3)2": 100 / 146, "CaCO3": 1, "MgCO3": 100 / 84,
          "Mg(NO3)2": 100 / 148}
    temp = {"Ca(HCO3)2", "Mg(HCO3)2", "CaCO3", "MgCO3"}
    rows, t_, p_ = [], 0.0, 0.0
    for k, v in ions_mg_L.items():
        e = _chemistry_f(v) * eq[k]
        rows.append([k, fl(v), fl(e), "temporary" if k in temp else "permanent"])
        if k in temp:
            t_ += e
        else:
            p_ += e
    return Result(table=Table(["salt", "mg/L", "as CaCO₃", "type"], rows), temporary=fl(t_), permanent=fl(p_), total=fl(t_ + p_))


def edta_hardness(V_sample, V_edta, M_edta=0.01):
    """Hardness (ppm CaCO₃) from an EDTA titration."""
    return Result(ppm=fl(_chemistry_f(V_edta) * _chemistry_f(M_edta) * 100.09 * 1000 / _chemistry_f(V_sample)))


def lime_soda(temporary_Ca=0, temporary_Mg=0, permanent_Ca=0, permanent_Mg=0, CO2=0, HCO3=0, volume_L=1, purity=1):
    """Lime and soda requirements (kg) for softening: lime = 74/100[tCa + 2tMg + pMg + CO₂(as CaCO₃) + …],
    soda = 106/100[pCa + pMg] (all in mg/L as CaCO₃)."""
    lime = 0.74 * (_chemistry_f(temporary_Ca) + 2 * _chemistry_f(temporary_Mg) + _chemistry_f(permanent_Mg) + _chemistry_f(CO2) + _chemistry_f(HCO3)) * _chemistry_f(volume_L) / 1e6 / _chemistry_f(purity)
    soda = 1.06 * (_chemistry_f(permanent_Ca) + _chemistry_f(permanent_Mg)) * _chemistry_f(volume_L) / 1e6 / _chemistry_f(purity)
    return Result(lime_kg=fl(lime), soda_kg=fl(soda))


def polymer_mw(fractions, kind="number"):
    """Number- and weight-average molecular weights and PDI from [(nᵢ, Mᵢ), …] (counts or mole fractions)."""
    n = np.array([_chemistry_f(a) for a, b in fractions])
    M = np.array([_chemistry_f(b) for a, b in fractions])
    Mn = (n * M).sum() / n.sum()
    Mw = (n * M ** 2).sum() / (n * M).sum()
    return Result(Mn=fl(Mn), Mw=fl(Mw), PDI=fl(Mw / Mn))


def degree_of_polymerisation(M_polymer, M_repeat):
    """DP = M_polymer / M_repeat."""
    return Result(DP=fl(_chemistry_f(M_polymer) / _chemistry_f(M_repeat)))


def carothers(p=None, Xn=None, f_avg=None):
    """Carothers: Xₙ = 1/(1 − p) (linear step growth); gel point p_c = 2/f_avg."""
    out = Result()
    if p is not None:
        out["Xn"] = fl(1 / (1 - _chemistry_f(p)))
    if Xn is not None:
        out["p"] = fl(1 - 1 / _chemistry_f(Xn))
    if f_avg is not None:
        out["p_gel"] = fl(2 / _chemistry_f(f_avg))
    return out

###############################################################################
# biology
###############################################################################
# Quantitative biology: enzyme kinetics (Michaelis–Menten, Lineweaver–Burk/Eadie–Hofstee fits,
# inhibition, Hill), microbial growth (exponential, logistic, Monod, chemostat), population dynamics
# (Lotka–Volterra, competition, Leslie matrices) with equilibria and Jacobian stability (phase
# plane), epidemics (SIR/SEIR), Mendelian genetics with chi-square tests (lb.stats), Hardy–Weinberg,
# linkage mapping, selection and genetic drift, membrane potentials (Nernst/GHK), FitzHugh–Nagumo,
# pharmacokinetics, sequence statistics and biostatistics helpers.

def _biology_f(v):
    return float(value(v))


# --------------------------------------------------------------------------- enzymes

def michaelis_menten(Vmax="V_max", Km="K_m", S=None, inhibitor=None, I=0, Ki=None, Ki2=None):
    """v = V_max[S]/(K_m + [S]) with competitive / uncompetitive / non-competitive / mixed inhibition
    (apparent V_max and K_m)."""
    Ss = sp.Symbol("S", positive=True)
    V, K = value(Vmax), value(Km)
    a = 1 + value(I) / value(Ki) if Ki is not None else 1
    a2 = 1 + value(I) / value(Ki2) if Ki2 is not None else (a if inhibitor in ("noncompetitive", "non-competitive") else 1)
    if inhibitor == "competitive":
        Vapp, Kapp = V, a * K
    elif inhibitor == "uncompetitive":
        Vapp, Kapp = V / a, K / a
    elif inhibitor in ("noncompetitive", "non-competitive"):
        Vapp, Kapp = V / a, K
    elif inhibitor == "mixed":
        Vapp, Kapp = V / a2, a * K / a2
    else:
        Vapp, Kapp = V, K
    v = Vapp * Ss / (Kapp + Ss)
    out = Result(v=sp.simplify(v), V_app=sp.simplify(Vapp), K_app=sp.simplify(Kapp))
    if S is not None:
        out["v_at_S"] = fl(v.subs(Ss, value(S)))
    return out


def enzyme_fit(data, method="lineweaver"):
    """V_max and K_m from [(S, v), …] by Lineweaver–Burk, Eadie–Hofstee, Hanes–Woolf or nonlinear
    least squares ('nonlinear', scipy)."""
    S = np.array([_biology_f(a) for a, b in data])
    v = np.array([_biology_f(b) for a, b in data])
    if method == "lineweaver":
        m, c = np.polyfit(1 / S, 1 / v, 1)
        Vm, Km = 1 / c, m / c
    elif method == "eadie":
        m, c = np.polyfit(v / S, v, 1)
        Vm, Km = c, -m
    elif method == "hanes":
        m, c = np.polyfit(S, S / v, 1)
        Vm, Km = 1 / m, c / m
    else:
        from scipy.optimize import curve_fit
        (Vm, Km), _ = curve_fit(lambda s_, a, b: a * s_ / (b + s_), S, v, p0=[v.max(), np.median(S)])
    return Result(V_max=fl(Vm), K_m=fl(Km), method=method)


def hill(n="n", K="K", S=None, data=None):
    """Hill equation θ = Sⁿ/(Kⁿ + Sⁿ); fit n from log(θ/(1 − θ)) vs log S."""
    if data is not None:
        S_ = np.array([_biology_f(a) for a, b in data])
        th = np.array([_biology_f(b) for a, b in data])
        m, c = np.polyfit(np.log10(S_), np.log10(th / (1 - th)), 1)
        return Result(n=fl(m), K=fl(10 ** (-c / m)))
    Ss = sp.Symbol("S", positive=True)
    nn, KK = value(n), value(K)
    th = Ss ** nn / (KK ** nn + Ss ** nn)
    out = Result(theta=th)
    if S is not None:
        out["theta_at_S"] = fl(th.subs(Ss, value(S)))
    return out


# --------------------------------------------------------------------------- growth

def growth(kind="exponential", r="r", K="K", N0="N_0", mu_max=None, Ks=None, S=None, t_val=None, doubling=None):
    """Exponential N₀e^{rt} (doubling time ln2/r), logistic (solved by lovebomb: N = K/(1 + (K/N₀ − 1)e^{−rt})),
    Monod μ = μ_max S/(K_s + S)."""
    if kind == "monod":
        mu = _biology_f(mu_max) * _biology_f(S) / (_biology_f(Ks) + _biology_f(S))
        return Result(mu=fl(mu), doubling_time=fl(math.log(2) / mu))
    if doubling is not None:
        r = math.log(2) / _biology_f(doubling)
    if kind == "exponential":
        ode = sf.parse(f"N(t): N' = {sp.sstr(value(r))} N")
        sol = ode.solution(ics={"N(0)": value(N0)})
        out = Result(N=sol.expr, doubling_time=sp.simplify(sp.log(2) / value(r)))
    else:
        rr, KK, N0v = value(r), value(K), value(N0)
        ode = sf.parse(f"N(t): N' = {sp.sstr(rr)} N (1 - N/{sp.sstr(KK)})")
        sol = ode.solution(ics={"N(0)": N0v})            # the maths core's solution, checked against the closed form
        tv = next(q for q in sol.expr.free_symbols if q.name == "t")
        closed = KK / (1 + (KK / N0v - 1) * sp.exp(-rr * tv))
        same = sp.simplify(sp.expand(sol.expr - closed).rewrite(sp.exp)) == 0 or \
            abs(float((sol.expr - closed).subs(tv, 1.3))) < 1e-9
        out = Result(N=closed, matches_ode_solution=same, inflection="N = K/2, maximum growth rate rK/4")
    if t_val is not None:
        tv = next(iter(q for q in out.N.free_symbols if q.name == "t"))
        out["N_at_t"] = fl(out.N.subs(tv, value(t_val)))
    return out


def chemostat(D, mu_max, Ks, S0, Y):
    """Chemostat steady state: S* = K_s D/(μ_max − D), X* = Y(S₀ − S*), washout D_c, productivity DX*."""
    Dv, mu, K, s0, y = (_biology_f(v) for v in (D, mu_max, Ks, S0, Y))
    Dc = mu * s0 / (K + s0)
    if Dv >= Dc:
        return Result(washout=True, D_critical=fl(Dc))
    Ss = K * Dv / (mu - Dv)
    X = y * (s0 - Ss)
    Dopt = mu * (1 - math.sqrt(K / (K + s0)))
    return Result(S=fl(Ss), X=fl(X), productivity=fl(Dv * X), D_critical=fl(Dc), D_optimal=fl(Dopt), washout=False)


# --------------------------------------------------------------------------- populations

def lotka_volterra(alpha="alpha", beta="beta", delta="delta", gamma="gamma", plot=False, x0=None, t_end=50,
                   show=True, save=None):
    """Predator–prey x′ = αx − βxy, y′ = δxy − γy: equilibria and their Jacobian classification
    (phase plane), the conserved quantity, and a numeric trajectory plot."""
    a, b, d, g = (value(v) for v in (alpha, beta, delta, gamma))
    X, Y = sp.symbols("x y", real=True)
    f1, f2 = a * X - b * X * Y, d * X * Y - g * Y
    pass  # (import merged)
    pp = phase_plane(sp.sstr(f1), sp.sstr(f2))
    Vc = d * X - g * sp.log(X) + b * Y - a * sp.log(Y)
    out = Result(equations=[sp.Eq(sp.Symbol("x'"), f1), sp.Eq(sp.Symbol("y'"), f2)], equilibria=pp.equilibria,
                 conserved=Vc, period_small_oscillation=sp.simplify(2 * sp.pi / sp.sqrt(a * g)))
    if plot:
        from scipy.integrate import solve_ivp
        fn = sp.lambdify((X, Y), [f1, f2], "numpy")
        sol = solve_ivp(lambda tt, z: fn(*z), (0, float(t_end)), [float(c) for c in (x0 or (10, 5))], max_step=0.05)
        plot_xy(sol.t, [sol.y[0], sol.y[1]], labels=["prey", "predator"], xlabel="t", ylabel="population",
                title="Lotka–Volterra", show=show, save=save)
    return out


def competition(r1, r2, K1, K2, a12, a21):
    """Lotka–Volterra competition: equilibria, stability and the outcome (coexistence / exclusion)."""
    N1, N2 = sp.symbols("N1 N2", nonnegative=True)
    R1, R2, k1, k2, A, B = (sp.nsimplify(value(v)) for v in (r1, r2, K1, K2, a12, a21))
    f1 = R1 * N1 * (1 - (N1 + A * N2) / k1)
    f2 = R2 * N2 * (1 - (N2 + B * N1) / k2)
    pass  # (import merged)
    pp = phase_plane(sp.sstr(f1).replace("N1", "x").replace("N2", "y"), sp.sstr(f2).replace("N1", "x").replace("N2", "y"))
    if k1 > A * k2 and k2 > B * k1:
        outcome = "stable coexistence"
    elif k1 > A * k2 and not k2 > B * k1:
        outcome = "species 1 excludes species 2"
    elif not k1 > A * k2 and k2 > B * k1:
        outcome = "species 2 excludes species 1"
    else:
        outcome = "bistable: winner depends on initial numbers"
    return Result(equilibria=pp.equilibria, outcome=outcome)


def leslie(fecundity, survival, n0=None, steps=5):
    """Leslie matrix: dominant eigenvalue λ (growth rate), stable age distribution and projections."""
    F = [sp.nsimplify(value(v)) for v in fecundity]
    S = [sp.nsimplify(value(v)) for v in survival]
    n = len(F)
    L = sp.zeros(n, n)
    for j in range(n):
        L[0, j] = F[j]
    for i in range(1, n):
        L[i, i - 1] = S[i - 1]
    Ln = np.array(L.tolist(), dtype=float)
    w, V = np.linalg.eig(Ln)
    k = int(np.argmax(np.abs(w)))
    lam = float(np.real(w[k]))
    vec = np.real(V[:, k])
    vec = vec / vec.sum()
    out = Result(L=L, lambda_=fl(lam), r=fl(math.log(lam)), stable_age_distribution=[fl(v, 5) for v in vec],
                 characteristic=sp.factor(L.charpoly(sp.Symbol("lambda")).as_expr()))
    if n0 is not None:
        x = np.array([_biology_f(v) for v in n0])
        rows = [[0] + [fl(v) for v in x]]
        for s_ in range(1, steps + 1):
            x = Ln @ x
            rows.append([s_] + [fl(v) for v in x])
        out["projection"] = Table(["t"] + [f"age {i}" for i in range(n)], rows)
    return out


def sir(beta, gamma, N=1, I0=0.001, R0_=0, t_end=160, plot=False, seir_sigma=None, show=True, save=None):
    """SIR (or SEIR with incubation rate σ): basic reproduction number R₀ = β/γ, herd-immunity threshold,
    final size from S∞ = S₀e^{−R₀(1 − S∞)}, peak infection, numeric epidemic curve."""
    from scipy.integrate import solve_ivp
    from scipy.optimize import brentq
    b, g, Nn = _biology_f(beta), _biology_f(gamma), _biology_f(N)
    R0 = b / g
    s0 = 1 - _biology_f(I0) / Nn - _biology_f(R0_) / Nn
    final = brentq(lambda s_: s_ - s0 * math.exp(-R0 * (1 - s_)), 1e-12, s0 - 1e-12) if R0 > 1 else s0
    if seir_sigma is None:
        rhs = lambda tt, y: [-b * y[0] * y[1], b * y[0] * y[1] - g * y[1], g * y[1]]
        y0 = [s0, _biology_f(I0) / Nn, _biology_f(R0_) / Nn]
        labels = ["S", "I", "R"]
    else:
        sg = _biology_f(seir_sigma)
        rhs = lambda tt, y: [-b * y[0] * y[2], b * y[0] * y[2] - sg * y[1], sg * y[1] - g * y[2], g * y[2]]
        y0 = [s0, 0.0, _biology_f(I0) / Nn, _biology_f(R0_) / Nn]
        labels = ["S", "E", "I", "R"]
    sol = solve_ivp(rhs, (0, _biology_f(t_end)), y0, max_step=0.25)
    Iidx = labels.index("I")
    k = int(np.argmax(sol.y[Iidx]))
    out = Result(R0=fl(R0), herd_immunity=fl(max(0.0, 1 - 1 / R0)), final_size=fl(1 - final),
                 peak_infected=fl(sol.y[Iidx][k] * Nn), peak_time=fl(sol.t[k]))
    if plot:
        plot_xy(sol.t, [sol.y[i] * Nn for i in range(len(labels))], labels=labels, xlabel="t", ylabel="people",
                title="SEIR epidemic" if seir_sigma else "SIR epidemic", show=show, save=save)
    return out


# --------------------------------------------------------------------------- genetics

def punnett(parent1, parent2):
    """Punnett square for genotypes like 'AaBb' × 'AaBb' (independent assortment): genotype and
    phenotype ratios (uppercase dominant)."""
    def gametes(g):
        pairs = [g[i:i + 2] for i in range(0, len(g), 2)]
        return ["".join(c) for c in itertools.product(*pairs)]
    g1, g2 = gametes(parent1), gametes(parent2)
    geno, pheno = {}, {}
    for a in g1:
        for b in g2:
            gt = "".join("".join(sorted(x + y, key=lambda ch: (ch.lower(), ch.islower()))) for x, y in zip(a, b))
            geno[gt] = geno.get(gt, 0) + 1
            ph = "".join(x.upper() if (x.isupper() or y.isupper()) else x.lower() for x, y in zip(a, b))
            pheno[ph] = pheno.get(ph, 0) + 1
    tot = len(g1) * len(g2)
    g_ = math.gcd(*pheno.values())
    return Result(gametes=(g1, g2), genotypes=Table(["genotype", "count", "fraction"], [[k, v, sp.Rational(v, tot)] for k, v in sorted(geno.items())]),
                  phenotypes=Table(["phenotype", "count", "fraction"], [[k, v, sp.Rational(v, tot)] for k, v in sorted(pheno.items(), key=lambda q: -q[1])]),
                  phenotype_ratio=":".join(str(v // g_) for k, v in sorted(pheno.items(), key=lambda q: -q[1])))


def chi_square(observed, expected_ratio=None, expected=None, alpha=0.05):
    """χ² goodness of fit of observed counts to a ratio (e.g. 9:3:3:1), via lb.stats.chi2_goodness."""
    obs = [_biology_f(v) for v in observed]
    if expected is None:
        ratio = [_biology_f(v) for v in (expected_ratio.split(":") if isinstance(expected_ratio, str) else expected_ratio)]
        tot = sum(obs)
        expected = [tot * r_ / sum(ratio) for r_ in ratio]
    return sf.stats.chi2_goodness(obs, [float(e) for e in expected], alpha=alpha)


def hardy_weinberg(AA=None, Aa=None, aa=None, q2=None, p=None):
    """Allele frequencies from genotype counts (with a χ² test against p², 2pq, q²), or genotype
    frequencies from q² (recessive phenotype frequency) or p."""
    if AA is not None:
        n = _biology_f(AA) + _biology_f(Aa) + _biology_f(aa)
        pv = (2 * _biology_f(AA) + _biology_f(Aa)) / (2 * n)
        qv = 1 - pv
        exp_ = [pv * pv * n, 2 * pv * qv * n, qv * qv * n]
        chi = sum((o - e) ** 2 / e for o, e in zip([_biology_f(AA), _biology_f(Aa), _biology_f(aa)], exp_))
        from scipy.stats import chi2
        return Result(p=fl(pv), q=fl(qv), expected=[fl(e) for e in exp_], chi2=fl(chi), df=1,
                      p_value=fl(1 - chi2.cdf(chi, 1)), in_equilibrium=bool(chi < chi2.ppf(0.95, 1)))
    qv = math.sqrt(_biology_f(q2)) if q2 is not None else 1 - _biology_f(p)
    pv = 1 - qv
    return Result(p=fl(pv), q=fl(qv), AA=fl(pv * pv), Aa=fl(2 * pv * qv), aa=fl(qv * qv), carriers=fl(2 * pv * qv))


def linkage(recombinant, total=None, parental=None, three_point=None):
    """Recombination frequency → map distance (cM, Haldane correction); three-point cross gene order and
    interference from class counts {'ABC': n, …}."""
    if three_point is None:
        tot = _biology_f(total) if total is not None else _biology_f(recombinant) + _biology_f(parental)
        rf = _biology_f(recombinant) / tot
        return Result(RF=fl(rf), map_distance_cM=fl(100 * rf),
                      haldane_cM=fl(-50 * math.log(1 - 2 * rf)) if rf < 0.5 else math.inf)
    classes = {k: _biology_f(v) for k, v in three_point.items()}
    tot = sum(classes.values())
    by = sorted(classes.items(), key=lambda kv: -kv[1])
    parentals = [by[0][0], by[1][0]]
    doubles = [by[-1][0], by[-2][0]]
    genes = list(range(len(parentals[0])))
    # middle gene: the one whose state differs between a parental and the double-crossover
    middle = 1
    for d in doubles:
        for pa in parentals:
            diff = [j for j in genes if pa[j] != d[j]]
            if len(diff) == 1:
                middle = diff[0]
    others = [i for i in genes if i != middle]

    def rf_between(i, j):
        rec = sum(v for k, v in classes.items() if (k[i] == parentals[0][i]) != (k[j] == parentals[0][j]))
        return rec / tot
    d1, d2 = rf_between(others[0], middle), rf_between(middle, others[1])
    dco_obs = sum(classes[d] for d in doubles) / tot
    coc = dco_obs / (d1 * d2) if d1 * d2 else 0
    return Result(middle_gene_index=middle, distance_1=fl(100 * d1), distance_2=fl(100 * d2),
                  coefficient_of_coincidence=fl(coc), interference=fl(1 - coc))


def selection(p0, w_AA, w_Aa, w_aa, generations=1, plot=False, show=True, save=None):
    """One-locus selection: p′ = (p²w_AA + pq w_Aa)/w̄ iterated; equilibrium for heterozygote advantage."""
    p = _biology_f(p0)
    traj = [p]
    for _ in range(int(generations)):
        q = 1 - p
        wbar = p * p * _biology_f(w_AA) + 2 * p * q * _biology_f(w_Aa) + q * q * _biology_f(w_aa)
        p = (p * p * _biology_f(w_AA) + p * q * _biology_f(w_Aa)) / wbar
        traj.append(p)
    out = Result(p_final=fl(p), trajectory=[fl(v, 5) for v in traj[: 12]])
    s_ = _biology_f(w_Aa) - _biology_f(w_AA)
    t_ = _biology_f(w_Aa) - _biology_f(w_aa)
    if s_ > 0 and t_ > 0:
        out["p_equilibrium_overdominance"] = fl(t_ / (s_ + t_))
    if plot:
        plot_xy(np.arange(len(traj)), [np.array(traj)], xlabel="generation", ylabel="p", title="Allele frequency under selection",
                show=show, save=save)
    return out


def genetic_drift(Ne, generations=None, H0=None, N_sim=None, p0=0.5, runs=8, seed=1, plot=False, show=True, save=None):
    """Heterozygosity decay H_t = H₀(1 − 1/(2Nₑ))ᵗ, fixation probability p₀, and Wright–Fisher simulations."""
    N = _biology_f(Ne)
    out = Result(fixation_probability=fl(_biology_f(p0)), mean_time_to_fixation_approx=fl(-4 * N * (_biology_f(p0) * math.log(_biology_f(p0)) + (1 - _biology_f(p0)) * math.log(1 - _biology_f(p0)))) if 0 < _biology_f(p0) < 1 else 0)
    if generations is not None and H0 is not None:
        out["H_t"] = fl(_biology_f(H0) * (1 - 1 / (2 * N)) ** int(generations))
    if plot:
        rng = np.random.default_rng(int(seed))
        T = int(generations or 4 * N)
        ys = []
        for _ in range(runs):
            p, path = _biology_f(p0), [_biology_f(p0)]
            for _ in range(T):
                p = rng.binomial(int(2 * N), p) / (2 * N)
                path.append(p)
            ys.append(np.array(path))
        plot_xy(np.arange(T + 1), ys, xlabel="generation", ylabel="p", title=f"Wright–Fisher drift, Nₑ = {N:g} (simulated)",
                show=show, save=save)
    return out


def ne_effective(N_males, N_females):
    """Effective population size with unequal sex ratio: 4NₘN_f/(Nₘ + N_f)."""
    m, f = _biology_f(N_males), _biology_f(N_females)
    return Result(Ne=fl(4 * m * f / (m + f)))


# --------------------------------------------------------------------------- physiology

def nernst_potential(c_out, c_in, z=1, T=310):
    """E = (RT/zF) ln(c_out/c_in) (volts)."""
    return Result(E_mV=fl(1000 * const.R * _biology_f(T) / (_biology_f(z) * const.F) * math.log(_biology_f(c_out) / _biology_f(c_in))))


def ghk(P, c_out, c_in, T=310):
    """Goldman–Hodgkin–Katz voltage for K⁺, Na⁺, Cl⁻ with permeabilities {ion: P}."""
    num = _biology_f(P["K"]) * _biology_f(c_out["K"]) + _biology_f(P["Na"]) * _biology_f(c_out["Na"]) + _biology_f(P.get("Cl", 0)) * _biology_f(c_in.get("Cl", 1))
    den = _biology_f(P["K"]) * _biology_f(c_in["K"]) + _biology_f(P["Na"]) * _biology_f(c_in["Na"]) + _biology_f(P.get("Cl", 0)) * _biology_f(c_out.get("Cl", 1))
    return Result(V_m_mV=fl(1000 * const.R * _biology_f(T) / const.F * math.log(num / den)))


def fitzhugh_nagumo(I=0.5, a=0.7, b=0.8, eps=0.08, plot=False, t_end=200, show=True, save=None):
    """FitzHugh–Nagumo v′ = v − v³/3 − w + I, w′ = ε(v + a − bw): fixed point, its stability (Jacobian), and
    a simulated spike train."""
    v, w = sp.symbols("v w", real=True)
    Iv, av, bv, ev = (sp.nsimplify(value(q)) for q in (I, a, b, eps))
    f1 = v - v ** 3 / 3 - w + Iv
    f2 = ev * (v + av - bv * w)
    sols = [s_ for s_ in sp.solve([f1, f2], [v, w], dict=True) if s_[v].is_real]
    J = sp.Matrix([[sp.diff(f1, v), sp.diff(f1, w)], [sp.diff(f2, v), sp.diff(f2, w)]])
    rows = []
    for s_ in sols:
        Je = J.subs(s_).evalf()
        ev_ = [complex(e) for e in Je.eigenvals()]
        rows.append([fl(s_[v]), fl(s_[w]), [fl(e, 4) for e in ev_], "stable" if all(e.real < 0 for e in ev_) else "unstable → oscillation"])
    out = Result(fixed_points=Table(["v*", "w*", "eigenvalues", "behaviour"], rows))
    if plot:
        from scipy.integrate import solve_ivp
        fn = sp.lambdify((v, w), [f1, f2], "numpy")
        sol = solve_ivp(lambda tt, z: fn(*z), (0, _biology_f(t_end)), [-1.0, 1.0], max_step=0.1)
        plot_xy(sol.t, [sol.y[0], sol.y[1]], labels=["v", "w"], xlabel="t", ylabel="", title="FitzHugh–Nagumo",
                show=show, save=save)
    return out


def pharmacokinetics(dose, V, k=None, half_life=None, tau=None, ka=None, F=1, t_val=None):
    """One-compartment PK: IV bolus C = (D/V)e^{−kt}, oral (Bateman) C = FDk_a/(V(k_a − k))(e^{−kt} − e^{−k_at}),
    AUC, clearance, steady-state accumulation for repeated doses every τ."""
    kk = _biology_f(k) if k is not None else math.log(2) / _biology_f(half_life)
    D, Vv = _biology_f(dose), _biology_f(V)
    tt = sp.Symbol("t", nonnegative=True)
    if ka is None:
        C = D / Vv * sp.exp(-kk * tt)
    else:
        kav = _biology_f(ka)
        C = _biology_f(F) * D * kav / (Vv * (kav - kk)) * (sp.exp(-kk * tt) - sp.exp(-kav * tt))
    out = Result(C=C, AUC=fl(sp.integrate(C, (tt, 0, sp.oo))), clearance=fl(kk * Vv), half_life=fl(math.log(2) / kk))
    if ka is not None:
        tmax = math.log(_biology_f(ka) / kk) / (_biology_f(ka) - kk)
        out.update(t_max=fl(tmax), C_max=fl(C.subs(tt, tmax)))
    if tau is not None:
        R_ = 1 / (1 - math.exp(-kk * _biology_f(tau)))
        out.update(accumulation_ratio=fl(R_), C_ss_max_iv=fl(D / Vv * R_), C_ss_avg=fl(_biology_f(F) * D / (kk * Vv * _biology_f(tau))))
    if t_val is not None:
        out["C_at_t"] = fl(C.subs(tt, value(t_val)))
    return out


# --------------------------------------------------------------------------- sequences & statistics

def sequence_stats(seq):
    """DNA composition: GC content, Wallace Tm (short oligos), molecular weight, reverse complement, ORFs."""
    s_ = seq.upper().replace(" ", "")
    counts = {b: s_.count(b) for b in "ACGT"}
    gc = (counts["G"] + counts["C"]) / len(s_)
    tm = 2 * (counts["A"] + counts["T"]) + 4 * (counts["G"] + counts["C"])
    comp = {"A": "T", "T": "A", "G": "C", "C": "G"}
    rc = "".join(comp.get(b, "N") for b in reversed(s_))
    orfs = []
    for frame in range(3):
        i = frame
        while i < len(s_) - 2:
            if s_[i:i + 3] == "ATG":
                for j in range(i, len(s_) - 2, 3):
                    if s_[j:j + 3] in ("TAA", "TAG", "TGA"):
                        orfs.append((frame, i, j + 3))
                        i = j
                        break
            i += 3
    return Result(length=len(s_), counts=counts, GC=fl(gc), Tm_wallace=tm, reverse_complement=rc,
                  MW_dsDNA=fl(len(s_) * 617.96 + 36.04), ORFs=orfs or None)


def translate(seq):
    """Translate a DNA coding sequence with the standard genetic code."""
    bases = "TCAG"
    aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
    table = {a + b + c: aa[16 * i + 4 * j + k] for i, a in enumerate(bases) for j, b in enumerate(bases) for k, c in enumerate(bases)}
    s_ = seq.upper().replace(" ", "")
    return "".join(table.get(s_[i:i + 3], "X") for i in range(0, len(s_) - 2, 3))


def jukes_cantor(p_distance):
    """Evolutionary distance d = −(3/4) ln(1 − 4p/3) from the proportion of differing sites."""
    p = _biology_f(p_distance)
    return Result(d=fl(-0.75 * math.log(1 - 4 * p / 3)))


def describe(data):
    """Descriptive statistics (lb.stats.describe)."""
    return sf.stats.describe([_biology_f(v) for v in data])


def t_test(a, b=None, mu=0, paired=False):
    """One/two-sample or paired t-test (lb.stats)."""
    if b is None:
        return sf.stats.t_test([_biology_f(v) for v in a], mu)
    if paired:
        return sf.stats.t_test_paired([_biology_f(v) for v in a], [_biology_f(v) for v in b])
    return sf.stats.t_test_two([_biology_f(v) for v in a], [_biology_f(v) for v in b])


def anova(*groups):
    """One-way ANOVA: between/within sums of squares, F and p."""
    from scipy.stats import f as fdist
    gs = [np.array([_biology_f(v) for v in g]) for g in groups]
    allv = np.concatenate(gs)
    grand = allv.mean()
    ssb = sum(len(g) * (g.mean() - grand) ** 2 for g in gs)
    ssw = sum(((g - g.mean()) ** 2).sum() for g in gs)
    dfb, dfw = len(gs) - 1, len(allv) - len(gs)
    Fv = (ssb / dfb) / (ssw / dfw)
    return Result(table=Table(["source", "SS", "df", "MS", "F"], [["between", fl(ssb), dfb, fl(ssb / dfb), fl(Fv)],
                                                                   ["within", fl(ssw), dfw, fl(ssw / dfw), None],
                                                                   ["total", fl(ssb + ssw), dfb + dfw, None, None]]),
                  F=fl(Fv), p_value=fl(1 - fdist.cdf(Fv, dfb, dfw)))

###############################################################################
# earth
###############################################################################
# Earth and climate science: seismic wave speeds from elastic moduli, S–P epicentral distance and
# triangulation, Snell's law through layers and refraction-survey depths, magnitudes and energy,
# radiometric dating and isochron regression, gravity anomalies (buried sphere/cylinder, Bouguer),
# isostasy, the barometric formula and scale height, lapse rates and potential temperature,
# Clausius–Clapeyron saturation vapour pressure, Coriolis/geostrophic/thermal wind, radiative
# balance and a layered greenhouse model, climate sensitivity, heat flow, and ocean waves.

OMEGA = 7.2921159e-5
G = 6.67430e-11


def _earth_f(v):
    return float(value(v))


# --------------------------------------------------------------------------- seismology

def seismic_velocities(K=None, mu=None, rho=None, E=None, nu=None):
    """V_P = √((K + 4μ/3)/ρ), V_S = √(μ/ρ), V_P/V_S, Poisson's ratio (from K, μ or E, ν)."""
    if E is not None:
        Ev, n = _earth_f(E), _earth_f(nu)
        K = Ev / (3 * (1 - 2 * n))
        mu = Ev / (2 * (1 + n))
    Kv, m, r = _earth_f(K), _earth_f(mu), _earth_f(rho)
    vp, vs = math.sqrt((Kv + 4 * m / 3) / r), math.sqrt(m / r)
    ratio = vp / vs
    return Result(V_P=fl(vp), V_S=fl(vs), Vp_over_Vs=fl(ratio), poisson=fl((ratio ** 2 - 2) / (2 * (ratio ** 2 - 1))))


def sp_distance(dt, Vp=6.0, Vs=3.5):
    """Epicentral distance from the S–P time: d = Δt VₚVₛ/(Vₚ − Vₛ)."""
    a, b = _earth_f(Vp), _earth_f(Vs)
    return Result(distance=fl(_earth_f(dt) * a * b / (a - b)), origin_time_before_P=fl(_earth_f(dt) * a * b / (a - b) / a))


def locate_epicentre(stations, distances):
    """Epicentre by least-squares circle intersection from station coordinates [(x, y), …] and distances."""
    from scipy.optimize import least_squares
    xs = np.array([[_earth_f(a), _earth_f(b)] for a, b in stations])
    d = np.array([_earth_f(v) for v in distances])
    res = least_squares(lambda p: np.hypot(xs[:, 0] - p[0], xs[:, 1] - p[1]) - d, xs.mean(axis=0))
    return Result(x=fl(res.x[0]), y=fl(res.x[1]), rms_misfit=fl(math.sqrt(np.mean(res.fun ** 2))))


def snell_layers(velocities, thicknesses, p=None, angle0=None):
    """Ray through flat layers: constant ray parameter p = sin i/v, angles, offsets and travel time;
    critical angle at each interface."""
    vs = [_earth_f(v) for v in velocities]
    hs = [_earth_f(h) for h in thicknesses]
    pv = _earth_f(p) if p is not None else math.sin(math.radians(_earth_f(angle0))) / vs[0]
    rows, X, T = [], 0.0, 0.0
    for i, (v, h) in enumerate(zip(vs, hs)):
        s_ = pv * v
        if s_ >= 1:
            rows.append([i + 1, "turned / critically refracted", "", ""])
            break
        a = math.asin(s_)
        dx, dt = h * math.tan(a), h / (v * math.cos(a))
        X += dx
        T += dt
        rows.append([i + 1, fl(math.degrees(a)), fl(dx), fl(dt)])
    crit = [fl(math.degrees(math.asin(vs[i] / vs[i + 1]))) for i in range(len(vs) - 1) if vs[i + 1] > vs[i]]
    return Result(p=fl(pv), layers=Table(["layer", "angle (°)", "Δx", "Δt"], rows), offset_one_way=fl(X), time_one_way=fl(T),
                  critical_angles_deg=crit)


def refraction_survey(v1, v2, t_intercept=None, x_crossover=None):
    """Two-layer refraction: depth to the interface from the intercept time or the crossover distance."""
    a, b = _earth_f(v1), _earth_f(v2)
    if t_intercept is not None:
        h = _earth_f(t_intercept) * a * b / (2 * math.sqrt(b * b - a * a))
    else:
        h = _earth_f(x_crossover) / 2 * math.sqrt((b - a) / (b + a))
    return Result(depth=fl(h), critical_angle_deg=fl(math.degrees(math.asin(a / b))))


def magnitude(amplitude_um=None, distance_km=None, Ms=None, M0=None, Mw=None):
    """Richter local magnitude (log A + 3 log(8Δt) − 2.92 style simplified: log A + 2.76 log Δ − 2.48),
    moment magnitude Mw = (2/3)log₁₀M₀ − 6.07, energy log E = 1.5M + 4.8 (J)."""
    out = Result()
    if amplitude_um is not None:
        out["M_L"] = fl(math.log10(_earth_f(amplitude_um)) + 2.76 * math.log10(_earth_f(distance_km)) - 2.48)
    if M0 is not None:
        out["Mw"] = fl(2 / 3 * math.log10(_earth_f(M0)) - 6.07)
    M = out.get("Mw", out.get("M_L", _earth_f(Mw) if Mw is not None else _earth_f(Ms) if Ms is not None else None))
    if M is not None:
        out["energy_J"] = fl(10 ** (1.5 * M + 4.8))
        out["energy_ratio_per_unit"] = fl(10 ** 1.5)
    return out


def gutenberg_richter(data=None, a=None, b=None, M=None):
    """log₁₀N = a − bM: fit from (M, N≥M) data or the expected number above M."""
    if data is not None:
        Ms = np.array([_earth_f(x) for x, y in data])
        Ns = np.array([_earth_f(y) for x, y in data])
        slope, icpt = np.polyfit(Ms, np.log10(Ns), 1)
        return Result(a=fl(icpt), b=fl(-slope))
    return Result(N=fl(10 ** (_earth_f(a) - _earth_f(b) * _earth_f(M))))


# --------------------------------------------------------------------------- geochronology

def radiometric_age(D=None, P=None, half_life=None, lam=None, D0=0, ratio=None):
    """t = (1/λ) ln(1 + D*/P) (daughter produced per parent)."""
    l_ = _earth_f(lam) if lam is not None else math.log(2) / _earth_f(half_life)
    r = _earth_f(ratio) if ratio is not None else (_earth_f(D) - _earth_f(D0)) / _earth_f(P)
    return Result(age=fl(math.log(1 + r) / l_), lambda_=fl(l_))


def isochron(data, half_life=None, lam=None):
    """Isochron regression (e.g. ⁸⁷Sr/⁸⁶Sr vs ⁸⁷Rb/⁸⁶Sr): slope = e^{λt} − 1 → age; intercept = initial ratio."""
    x = np.array([_earth_f(a) for a, b in data])
    y = np.array([_earth_f(b) for a, b in data])
    m, c = np.polyfit(x, y, 1)
    l_ = _earth_f(lam) if lam is not None else math.log(2) / _earth_f(half_life)
    return Result(slope=fl(m), initial_ratio=fl(c), age=fl(math.log(1 + m) / l_), r2=fl(np.corrcoef(x, y)[0, 1] ** 2))


def decay_series_equilibrium(lam_parent, lam_daughter, N_parent):
    """Secular equilibrium λ₁N₁ = λ₂N₂ (daughter amount) and transient-equilibrium ratio."""
    a, b, N = _earth_f(lam_parent), _earth_f(lam_daughter), _earth_f(N_parent)
    return Result(N_daughter_secular=fl(a * N / b), transient_ratio=fl(a / (b - a)) if b > a else None)


# --------------------------------------------------------------------------- gravity & isostasy

def gravity_anomaly(kind="sphere", drho=None, R=None, z=None, x=None, plot=False, show=True, save=None):
    """Buried sphere Δg = (4/3)πGΔρR³ z/(x² + z²)^{3/2} or horizontal cylinder 2πGΔρR² z/(x² + z²);
    peak, half-width and the depth rule z ≈ 0.652·x½ (sphere)."""
    xs_ = sp.Symbol("x", real=True)
    d, Rv, zv = (sp.nsimplify(value(v)) for v in (drho, R, z))
    if kind == "sphere":
        g = sp.Rational(4, 3) * sp.pi * G * d * Rv ** 3 * zv / (xs_ ** 2 + zv ** 2) ** sp.Rational(3, 2)
        half = float(zv) / 1.305
    else:
        g = 2 * sp.pi * G * d * Rv ** 2 * zv / (xs_ ** 2 + zv ** 2)
        half = float(zv)
    out = Result(delta_g=g, peak_mGal=fl(g.subs(xs_, 0) * 1e5), half_width=fl(half))
    if x is not None:
        out["at_x_mGal"] = fl(g.subs(xs_, value(x)) * 1e5)
    if plot:
        X = np.linspace(-5 * float(zv), 5 * float(zv), 400)
        plot_xy(X, [np.array([float(g.subs(xs_, xv)) * 1e5 for xv in X])], xlabel="x (m)", ylabel="Δg (mGal)",
                title=f"Gravity anomaly of a buried {kind}", show=show, save=save)
    return out


def bouguer(g_obs, g_ref, h, rho=2670, latitude=None):
    """Free-air correction 0.3086 mGal/m and Bouguer slab 2πGρh: free-air and Bouguer anomalies (mGal)."""
    fa = 0.3086 * _earth_f(h)
    bc = 2 * math.pi * G * _earth_f(rho) * _earth_f(h) * 1e5
    fa_anom = _earth_f(g_obs) - _earth_f(g_ref) + fa
    return Result(free_air_correction=fl(fa), bouguer_correction=fl(bc), free_air_anomaly=fl(fa_anom),
                  bouguer_anomaly=fl(fa_anom - bc))


def isostasy(h, rho_crust=2800, rho_mantle=3300, model="airy", rho_water=None, depth_water=None):
    """Airy root r = h ρ_c/(ρ_m − ρ_c); Pratt density ρ = ρ₀D/(D + h) (give D as depth_water hack-free param)."""
    hv, rc, rm = _earth_f(h), _earth_f(rho_crust), _earth_f(rho_mantle)
    if model == "airy":
        return Result(root=fl(hv * rc / (rm - rc)), total_thickness_extra=fl(hv * rm / (rm - rc)))
    return Result(note="Pratt: ρ(h) = ρ₀ D/(D + h)")


# --------------------------------------------------------------------------- atmosphere

def barometric(z, T=288.15, p0=101325, M=0.0289644, g=9.80665):
    """Isothermal atmosphere p = p₀e^{−z/H}, scale height H = RT/(Mg)."""
    H = 8.314462618 * _earth_f(T) / (_earth_f(M) * _earth_f(g))
    return Result(scale_height=fl(H), p=fl(_earth_f(p0) * math.exp(-_earth_f(z) / H)))


def lapse_rate(kind="dry", T=None, p=101325, cp=1004.7, g=9.80665):
    """Dry adiabatic lapse rate g/c_p; moist (saturated) adiabatic rate at T, p."""
    gd = _earth_f(g) / _earth_f(cp) * 1000
    if kind == "dry":
        return Result(gamma_K_per_km=fl(gd))
    Tv = _earth_f(T)
    L, Rd, eps = 2.501e6, 287.04, 0.622
    es = saturation_vapour_pressure(Tv - 273.15).e_s_Pa
    rs = eps * es / (_earth_f(p) - es)
    gm = _earth_f(g) * (1 + L * rs / (Rd * Tv)) / (_earth_f(cp) + L ** 2 * rs * eps / (Rd * Tv ** 2))
    return Result(gamma_K_per_km=fl(gm * 1000), dry_K_per_km=fl(gd))


def potential_temperature(T, p, p0=100000, kappa=0.2857):
    """θ = T (p₀/p)^{R/c_p}."""
    return Result(theta=fl(_earth_f(T) * (_earth_f(p0) / _earth_f(p)) ** _earth_f(kappa)))


def saturation_vapour_pressure(T_C=None, L=2.501e6, Rv=461.5, T_K=None):
    """Clausius–Clapeyron d ln eₛ/dT = L/(R_vT²) integrated from 6.11 hPa at 0 °C (and the Magnus fit)."""
    T = _earth_f(T_K) if T_K is not None else _earth_f(T_C) + 273.15
    es = 611.2 * math.exp(L / Rv * (1 / 273.15 - 1 / T))
    magnus = 611.2 * math.exp(17.67 * (T - 273.15) / (T - 29.65))
    return Result(e_s_Pa=fl(es), magnus_Pa=fl(magnus), per_kelvin_increase=fl(L / (Rv * T * T)))


def coriolis(latitude, v=None):
    """f = 2Ω sin φ, β = 2Ω cos φ/a, Coriolis acceleration f v, inertial period."""
    ph = math.radians(_earth_f(latitude))
    f = 2 * OMEGA * math.sin(ph)
    out = Result(f=fl(f), beta=fl(2 * OMEGA * math.cos(ph) / 6.371e6), inertial_period_h=fl(2 * math.pi / abs(f) / 3600) if f else math.inf)
    if v is not None:
        out["acceleration"] = fl(f * _earth_f(v))
    return out


def geostrophic_wind(dp, dx, latitude, rho=1.225, dz=None, dZ=None, g=9.80665):
    """Geostrophic speed V = (1/ρf) ∂p/∂n (or g/f ∂Z/∂n on pressure surfaces)."""
    f = 2 * OMEGA * math.sin(math.radians(_earth_f(latitude)))
    if dZ is not None:
        return Result(V=fl(_earth_f(g) / f * _earth_f(dZ) / _earth_f(dx)))
    return Result(V=fl(_earth_f(dp) / (_earth_f(rho) * f * _earth_f(dx))))


def thermal_wind(dT, dx, latitude, p_top, p_bottom, Rd=287.04):
    """Thermal wind shear ΔV = (R/f) ln(p_b/p_t) ∂T/∂n."""
    f = 2 * OMEGA * math.sin(math.radians(_earth_f(latitude)))
    return Result(dV=fl(Rd / f * math.log(_earth_f(p_bottom) / _earth_f(p_top)) * _earth_f(dT) / _earth_f(dx)))


def rossby_number(U, L, latitude):
    """Ro = U/(fL): small → rotation-dominated (geostrophic)."""
    f = 2 * OMEGA * math.sin(math.radians(_earth_f(latitude)))
    return Result(Ro=fl(_earth_f(U) / (f * _earth_f(L))))


# --------------------------------------------------------------------------- climate

def radiative_balance(S0=1361, albedo=0.3, emissivity=1, layers=0):
    """Effective temperature T_e = [S₀(1 − α)/(4εσ)]^{1/4}; n-layer grey greenhouse surface T = T_e (n + 1)^{1/4}."""
    Te = (_earth_f(S0) * (1 - _earth_f(albedo)) / (4 * _earth_f(emissivity) * const.sigma)) ** 0.25
    return Result(T_effective=fl(Te), T_surface=fl(Te * (int(layers) + 1) ** 0.25),
                  single_leaky_layer="T_s = T_e (2/(2 − ε))^{1/4}")


def leaky_greenhouse(eps, S0=1361, albedo=0.3):
    """One partially absorbing atmospheric layer (emissivity ε): T_s, T_atm."""
    Te = (_earth_f(S0) * (1 - _earth_f(albedo)) / (4 * const.sigma)) ** 0.25
    e = _earth_f(eps)
    Ts = Te * (2 / (2 - e)) ** 0.25
    return Result(T_surface=fl(Ts), T_atmosphere=fl(Ts / 2 ** 0.25), T_effective=fl(Te))


def co2_forcing(C, C0=280, sensitivity=0.8):
    """ΔF = 5.35 ln(C/C₀) W/m² and equilibrium warming λΔF (λ in K per W/m²); ECS for doubling."""
    dF = 5.35 * math.log(_earth_f(C) / _earth_f(C0))
    return Result(forcing=fl(dF), warming=fl(_earth_f(sensitivity) * dF), ECS_2xCO2=fl(_earth_f(sensitivity) * 5.35 * math.log(2)))


def energy_balance_model(C=8e8, lam=1.3, forcing=3.7, t_end_years=200, plot=False, show=True, save=None):
    """Zero-dimensional EBM C dT/dt = F − λT solved symbolically by lovebomb: e-folding time C/λ."""
    yr = 3.15576e7
    def q(v):
        return sp.sstr(sp.Rational(str(round(v, 6))))
    ode = sf.parse(f"T(t): {q(_earth_f(C) / yr)} T' = {q(_earth_f(forcing))} - {q(_earth_f(lam))} T")
    sol = ode.solution(ics={"T(0)": 0})
    out = Result(T_t_years=sol.expr, equilibrium=fl(_earth_f(forcing) / _earth_f(lam)), e_folding_years=fl(_earth_f(C) / _earth_f(lam) / yr))
    if plot:
        sol.plot([0, _earth_f(t_end_years)], show=show, save=save)
    return out


def heat_flow(k, dT, dz, A=None):
    """Conductive heat flow q = k dT/dz (W/m²)."""
    q = _earth_f(k) * _earth_f(dT) / _earth_f(dz)
    out = Result(q=fl(q))
    if A is not None:
        out["Q"] = fl(q * _earth_f(A))
    return out


def ocean_wave(T=None, wavelength=None, depth=None):
    """Linear water waves: dispersion ω² = gk tanh(kh) solved for k (Newton–Raphson); phase and group
    speeds; deep/shallow limits."""
    g = 9.80665
    h = _earth_f(depth) if depth is not None else math.inf
    if wavelength is not None:
        k = 2 * math.pi / _earth_f(wavelength)
        w = math.sqrt(g * k * (math.tanh(k * h) if h != math.inf else 1))
    else:
        w = 2 * math.pi / _earth_f(T)
        if h == math.inf:
            k = w * w / g
        else:
            xx = sp.Symbol("x")
            k = float(sf.numerical.newton_raphson(g * xx * sp.tanh(xx * h) - w * w, w * w / g).root)
    c = w / k
    n = 0.5 * (1 + (2 * k * h / math.sinh(2 * k * h) if h != math.inf and k * h < 300 else 0))
    return Result(k=fl(k), wavelength=fl(2 * math.pi / k), period=fl(2 * math.pi / w), c_phase=fl(c), c_group=fl(n * c),
                  regime="deep" if k * h > math.pi else "shallow" if k * h < math.pi / 10 else "intermediate")

###############################################################################
# computing
###############################################################################
# Computing and data science: algorithm analysis (master theorem, recurrences solved by lovebomb,
# growth-rate comparison by limits, loop operation counts by summation), number representation
# (IEEE-754 decoding, machine epsilon, floating-point error), regression (least squares with normal
# equations, polynomial fits, R², logistic regression with symbolic gradients and Newton's method),
# PCA by eigen-decomposition, gradient descent on symbolic functions, Markov chains / PageRank,
# queueing (lb.markov), information measures, confusion-matrix metrics and k-means.

_computing_n = sp.Symbol("n", positive=True, integer=True)


def _computing_f(v):
    return float(value(v))


# --------------------------------------------------------------------------- algorithms

def master_theorem(a, b, f="n"):
    """T(n) = aT(n/b) + f(n): compares f with n^{log_b a} (with the regularity check in case 3)."""
    av, bv = sp.nsimplify(value(a)), sp.nsimplify(value(b))
    fx = sf.ex(f, ("n",))
    fx = fx.xreplace({q: _computing_n for q in fx.free_symbols if q.name == "n"})
    crit = sp.log(av, bv)
    ncrit = _computing_n ** crit
    r = sp.limit(fx / ncrit, _computing_n, sp.oo)
    if r == 0:
        # f polynomially smaller? check f/n^(c−ε)
        res, case = ncrit, 1
    elif r.is_finite and r != 0:
        res, case = ncrit * sp.log(_computing_n), 2
    else:
        res, case = fx, 3
    # refine: f = Θ(n^c log^k n)
    k_ = sp.Symbol("k")
    lg = sp.limit(fx / (ncrit * sp.log(_computing_n)), _computing_n, sp.oo)
    if case == 3 and lg.is_finite and lg != 0:
        res, case = ncrit * sp.log(_computing_n) ** 2, "2 (with log factor)"
    out = Result(critical_exponent=sp.nsimplify(crit), case=case, T=f"Θ({sp.sstr(sp.simplify(res))})")
    if case == 3:
        reg = sp.limit(av * fx.subs(_computing_n, _computing_n / bv) / fx, _computing_n, sp.oo)
        out["regularity_a_f(n/b)/f(n)"] = reg
    return out


def recurrence(rec, initial=None):
    """Solve a recurrence with lovebomb.discrete.solve_recurrence (characteristic roots / generating functions)."""
    return sf.discrete.solve_recurrence(rec, initial)


def compare_growth(*funcs):
    """Order functions of n by growth using limits of ratios (e.g. 'n log n', 'n^1.5', '2^n', 'n!')."""
    ex_ = []
    for f in funcs:
        e = sf.ex(f, ("n",), extra={"factorial": sp.factorial})
        ex_.append((f, e.xreplace({q: _computing_n for q in e.free_symbols if q.name == "n"})))
    import functools

    def cmp(a, b):
        r = sp.limit(a[1] / b[1], _computing_n, sp.oo)
        return -1 if r == 0 else 1 if r == sp.oo else 0
    order = sorted(ex_, key=functools.cmp_to_key(cmp))
    rows = []
    for i in range(len(order) - 1):
        r = sp.limit(order[i][1] / order[i + 1][1], _computing_n, sp.oo)
        rows.append([order[i][0], order[i + 1][0], "o (strictly slower)" if r == 0 else f"Θ (ratio → {r})"])
    return Result(slowest_to_fastest=[o[0] for o in order], comparisons=Table(["f", "g", "f vs g"], rows))


def loop_count(expr_text, limits):
    """Operation count of nested loops as a closed-form sum: ``loop_count("1", [("i", 1, "n"), ("j", 1, "i")])``."""
    names = tuple(v for v, *_ in limits) + ("n",)
    table = {nm: (_computing_n if nm == "n" else sp.Symbol(nm, integer=True)) for nm in names}

    def bind(text):
        e_ = sf.ex(str(text), names)
        return e_.xreplace({q: table[q.name] for q in e_.free_symbols if q.name in table})
    e = bind(expr_text)
    lims = [(table[v], bind(a), bind(b)) for v, a, b in reversed(limits)]
    S = sp.Sum(e, *lims).doit()
    S = S.xreplace({q: _computing_n for q in S.free_symbols if q.name == "n"})
    return Result(count=sp.factor(sp.simplify(S)), expanded=sp.expand(S), big_theta=f"Θ({sp.sstr(sp.LT(sp.Poly(sp.expand(S), _computing_n)) / sp.LC(sp.Poly(sp.expand(S), _computing_n)))})" if sp.expand(S).is_polynomial(_computing_n) else None)


# --------------------------------------------------------------------------- numbers

def ieee754(x=None, bits=None, precision="single"):
    """Encode a float as IEEE-754 (sign, exponent, mantissa) or decode a bit string; machine epsilon."""
    fmt, nb, ne = ("!f", 32, 8) if precision == "single" else ("!d", 64, 11)
    if bits is None:
        b = "".join(f"{c:08b}" for c in struct.pack(fmt, float(value(x))))
    else:
        b = str(bits).replace(" ", "")
    s_, e, m = b[0], b[1:1 + ne], b[1 + ne:]
    bias = 2 ** (ne - 1) - 1
    E = int(e, 2)
    frac = sum(int(c) * 2.0 ** -(i + 1) for i, c in enumerate(m))
    if E == 0:
        val = (-1) ** int(s_) * frac * 2.0 ** (1 - bias)
        kind = "subnormal" if frac else "zero"
    elif E == 2 ** ne - 1:
        val, kind = (math.nan if frac else (-1) ** int(s_) * math.inf), "nan/inf"
    else:
        val, kind = (-1) ** int(s_) * (1 + frac) * 2.0 ** (E - bias), "normal"
    return Result(bits=b, sign=s_, exponent=e, exponent_unbiased=E - bias, mantissa=m, value=val, kind=kind,
                  epsilon=2.0 ** -(nb - 1 - ne))


def float_error(expr, values, precision="single"):
    """Absolute and relative error of evaluating an expression in float32/float64 vs exact arithmetic."""
    e = value(expr)
    subs = {next(q for q in e.free_symbols if q.name == k): sp.nsimplify(value(v)) for k, v in values.items()}
    exact = sp.N(e.subs(subs), 50)
    dt = np.float32 if precision == "single" else np.float64
    f = sp.lambdify(list(subs), e, "numpy")
    approx = f(*[dt(float(v)) for v in subs.values()])
    err = abs(float(exact) - float(approx))
    return Result(exact=sp.N(exact, 20), computed=float(approx), abs_error=err, rel_error=err / abs(float(exact)) if exact else None)


# --------------------------------------------------------------------------- regression

def least_squares(x, y, degree=1, plot=False, show=True, save=None):
    """Polynomial least squares through the normal equations (XᵀX)β = Xᵀy (exact with lb.linalg),
    coefficients, R², residuals."""
    xs = [sp.nsimplify(value(v)) for v in x]
    ys = [sp.nsimplify(value(v)) for v in y]
    X = sp.Matrix([[xi ** k for k in range(degree + 1)] for xi in xs])
    Y = sp.Matrix(ys)
    beta = (X.T * X).LUsolve(X.T * Y)
    xx = sp.Symbol("x")
    model = sum(beta[k] * xx ** k for k in range(degree + 1))
    pred = [model.subs(xx, xi) for xi in xs]
    ybar = sum(ys) / len(ys)
    ssr = sum((yi - pi) ** 2 for yi, pi in zip(ys, pred))
    sst = sum((yi - ybar) ** 2 for yi in ys)
    out = Result(normal_equations=sp.Eq(X.T * X * sp.Matrix(sp.symbols(f"b0:{degree + 1}")), X.T * Y),
                 coefficients=[fl(b) for b in beta], model=sp.expand(model), R2=fl(1 - ssr / sst),
                 residuals=[fl(yi - pi) for yi, pi in zip(ys, pred)])
    if plot:
        xf = np.linspace(float(min(xs)), float(max(xs)), 200)
        fm = sp.lambdify(xx, model, "numpy")
        plt = _plt()
        fig, ax = plt.subplots(figsize=(6.5, 4))
        ax.plot([float(v) for v in xs], [float(v) for v in ys], "o", color=INK, markersize=5, label="data")
        ax.plot(xf, np.broadcast_to(fm(xf), xf.shape), color=ACCENT, lw=2, label=f"degree {degree} fit")
        ax.legend(frameon=False, fontsize=9, labelcolor=INK_2)
        _style(ax)
        _finish(fig, ax, f"Least squares, R² = {float(out.R2):.4f}", None, show, save)
    return out


def multiple_regression(X, y):
    """Multiple linear regression β = (XᵀX)⁻¹Xᵀy with an intercept; R² and adjusted R²."""
    Xm = np.column_stack([np.ones(len(y)), np.array([[_computing_f(v) for v in row] for row in X])])
    yv = np.array([_computing_f(v) for v in y])
    beta, *_ = np.linalg.lstsq(Xm, yv, rcond=None)
    pred = Xm @ beta
    ss_res = ((yv - pred) ** 2).sum()
    ss_tot = ((yv - yv.mean()) ** 2).sum()
    r2 = 1 - ss_res / ss_tot
    k = Xm.shape[1] - 1
    return Result(coefficients=[fl(b) for b in beta], R2=fl(r2), adj_R2=fl(1 - (1 - r2) * (len(yv) - 1) / (len(yv) - k - 1)))


def logistic_regression(X, y, iterations=25):
    """Binary logistic regression: symbolic log-likelihood, gradient and Hessian (SymPy), fitted by
    Newton–Raphson (IRLS); coefficients, accuracy, iteration table."""
    Xm = np.column_stack([np.ones(len(y)), np.array([[_computing_f(v) for v in (row if isinstance(row, (list, tuple)) else [row])] for row in X])])
    yv = np.array([_computing_f(v) for v in y])
    k = Xm.shape[1]
    bs = sp.symbols(f"b0:{k}")
    xsym = sp.symbols(f"x0:{k}")
    ysym = sp.Symbol("y")
    z = sum(b * xv for b, xv in zip(bs, xsym))
    ll = ysym * z - sp.log(1 + sp.exp(z))
    grad_sym = [sp.simplify(sp.diff(ll, b)) for b in bs]
    beta = np.zeros(k)
    rows = []
    for it in range(iterations):
        p = 1 / (1 + np.exp(-Xm @ beta))
        g = Xm.T @ (yv - p)
        H = -(Xm.T * (p * (1 - p))) @ Xm
        step = np.linalg.solve(H, g)
        beta = beta - step
        L = float(np.sum(yv * (Xm @ beta) - np.log1p(np.exp(Xm @ beta))))
        rows.append([it + 1, [fl(b, 5) for b in beta], fl(L, 7)])
        if np.max(np.abs(step)) < 1e-10:
            break
    p = 1 / (1 + np.exp(-Xm @ beta))
    acc = float(np.mean((p > 0.5) == (yv > 0.5)))
    return Result(log_likelihood_term=ll, gradient_term=grad_sym, coefficients=[fl(b) for b in beta],
                  iterations=Table(["iter", "β", "log L"], rows), accuracy=fl(acc))


def gradient_descent(f, start, lr=0.1, steps=50, vars=("x", "y"), momentum=0.0):
    """Gradient descent on a symbolic function (gradient by differentiation), with the trajectory table."""
    e = sf.ex(f, vars)
    syms_ = [next((q for q in e.free_symbols if q.name == v), sp.Symbol(v)) for v in vars]
    grad = [sp.diff(e, s_) for s_ in syms_]
    gf = sp.lambdify(syms_, grad, "numpy")
    ff = sp.lambdify(syms_, e, "numpy")
    x = np.array([_computing_f(v) for v in start], dtype=float)
    vel = np.zeros_like(x)
    rows = []
    for k in range(int(steps) + 1):
        if k % max(1, int(steps) // 10) == 0 or k == int(steps):
            rows.append([k, [fl(v, 6) for v in x], fl(ff(*x), 7)])
        g = np.array(gf(*x), dtype=float)
        vel = _computing_f(momentum) * vel - _computing_f(lr) * g
        x = x + vel
    return Result(gradient=grad, minimum=[fl(v, 6) for v in x], f_min=fl(ff(*x)), trace=Table(["step", "x", "f"], rows))


# --------------------------------------------------------------------------- PCA & clustering

def pca(data, components=None, standardize=False):
    """Principal components from the covariance matrix eigen-decomposition (lb.linalg.eigen for small
    exact data): explained variance, loadings, scores."""
    A = np.array([[_computing_f(v) for v in row] for row in data])
    Ac = A - A.mean(axis=0)
    if standardize:
        Ac = Ac / A.std(axis=0, ddof=1)
    C = np.cov(Ac, rowvar=False)
    w, V = np.linalg.eigh(C)
    idx = np.argsort(w)[::-1]
    w, V = w[idx], V[:, idx]
    k = components or len(w)
    out = Result(covariance=sp.Matrix(np.round(C, 10)).applyfunc(sp.nsimplify),
                 eigenvalues=[fl(v) for v in w], explained_ratio=[fl(v / w.sum()) for v in w],
                 loadings=sp.Matrix(np.round(V[:, :k], 6)), scores=sp.Matrix(np.round(Ac @ V[:, :k], 6)))
    if A.shape[1] <= 3 and A.shape[0] <= 12:
        out["exact"] = sf.linalg.eigen(out.covariance)
    return out


def kmeans(points, k, iterations=20, seed=0):
    """Lloyd's k-means with the per-iteration assignment table (deterministic seed)."""
    P = np.array([[_computing_f(v) for v in p] for p in points])
    rng = np.random.default_rng(seed)
    C = P[rng.choice(len(P), int(k), replace=False)]
    for it in range(int(iterations)):
        lab = np.argmin(((P[:, None, :] - C[None, :, :]) ** 2).sum(-1), axis=1)
        newC = np.array([P[lab == j].mean(axis=0) if np.any(lab == j) else C[j] for j in range(int(k))])
        if np.allclose(newC, C):
            break
        C = newC
    inertia = float(((P - C[lab]) ** 2).sum())
    return Result(centroids=[[fl(v) for v in c] for c in C], labels=lab.tolist(), inertia=fl(inertia), iterations=it + 1)


def confusion_metrics(tp, fp, fn, tn):
    """Accuracy, precision, recall, specificity, F1, MCC."""
    TP, FP, FN, TN = (_computing_f(v) for v in (tp, fp, fn, tn))
    prec, rec = TP / (TP + FP), TP / (TP + FN)
    mcc = (TP * TN - FP * FN) / math.sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
    return Result(accuracy=fl((TP + TN) / (TP + FP + FN + TN)), precision=fl(prec), recall=fl(rec),
                  specificity=fl(TN / (TN + FP)), F1=fl(2 * prec * rec / (prec + rec)), MCC=fl(mcc))


def cross_entropy(p, q):
    """H(p, q) and KL divergence D(p‖q) in bits."""
    P = [_computing_f(v) for v in p]
    Q = [_computing_f(v) for v in q]
    H = -sum(a * math.log2(b) for a, b in zip(P, Q) if a > 0)
    KL = sum(a * math.log2(a / b) for a, b in zip(P, Q) if a > 0)
    return Result(cross_entropy=fl(H), KL=fl(KL))


def pagerank(adjacency, d=0.85, iterations=100):
    """PageRank by power iteration on the column-stochastic link matrix (dangling nodes spread uniformly);
    also the exact solution of (I − dM)r = (1 − d)/N."""
    A = np.array([[_computing_f(v) for v in row] for row in (sf.linalg.matrix(adjacency).tolist() if isinstance(adjacency, str) else adjacency)])
    N = A.shape[0]
    out_deg = A.sum(axis=1)
    M = np.zeros((N, N))
    for i in range(N):
        M[:, i] = A[i] / out_deg[i] if out_deg[i] else 1 / N
    r = np.full(N, 1 / N)
    for _ in range(iterations):
        r = (1 - d) / N + d * M @ r
    Ms = sp.Matrix(M.tolist()).applyfunc(sp.nsimplify)
    exact = (sp.eye(N) - sp.nsimplify(d) * Ms).LUsolve(sp.Matrix([sp.Rational(1, N) * (1 - sp.nsimplify(d))] * N))
    return Result(rank=[fl(v) for v in r], exact=[sp.nsimplify(v) for v in exact], order=[int(i) + 1 for i in np.argsort(-r)])


def markov_chain(P, initial=None, steps=None):
    """Discrete Markov chain via lb.markov.MarkovChain: stationary distribution, n-step probabilities."""
    mc = sf.markov.MarkovChain(P)
    out = Result(chain=mc)
    if hasattr(mc, "stationary"):
        out["stationary"] = mc.stationary()
    return out


def queue(lam, mu, c=1, K=None):
    """M/M/1 metrics from lb.markov.mm1; M/M/c by Erlang-C (L_q, W_q, P(wait))."""
    if c == 1 and K is None:
        return sf.markov.mm1(lam, mu)
    l_, m_ = _computing_f(lam), _computing_f(mu)
    a = l_ / m_
    rho = a / c
    s_ = sum(a ** k / math.factorial(k) for k in range(c))
    last = a ** c / (math.factorial(c) * (1 - rho))
    P0 = 1 / (s_ + last)
    Pw = last * P0
    Lq = Pw * rho / (1 - rho)
    return Result(rho=fl(rho), P0=fl(P0), P_wait=fl(Pw), L_q=fl(Lq), W_q=fl(Lq / l_), W=fl(Lq / l_ + 1 / m_), L=fl(Lq + a))


def amdahl(parallel_fraction, processors):
    """Amdahl speed-up 1/((1 − p) + p/N) and Gustafson's scaled speed-up."""
    p, N = _computing_f(parallel_fraction), _computing_f(processors)
    return Result(amdahl=fl(1 / ((1 - p) + p / N)), limit=fl(1 / (1 - p)) if p < 1 else math.inf,
                  gustafson=fl(N - (1 - p) * (N - 1)))


def cache_performance(hit_rate, hit_time, miss_penalty, levels=None):
    """Average memory access time AMAT = t_hit + miss rate × penalty (multi-level as nested tuples)."""
    if levels:
        amat = 0.0
        for hr, ht, *_ in reversed(levels):
            amat = _computing_f(ht) + (1 - _computing_f(hr)) * (amat if amat else _computing_f(miss_penalty))
        return Result(AMAT=fl(amat))
    return Result(AMAT=fl(_computing_f(hit_time) + (1 - _computing_f(hit_rate)) * _computing_f(miss_penalty)))

###############################################################################
# quantum
###############################################################################
# Quantum mechanics: wave packets and operators, particle in a box, harmonic oscillator,
# hydrogen atom, angular momentum and spin (matrices, Clebsch–Gordan), commutators,
# time-independent perturbation theory, the variational method, WKB, barriers and wells,
# the Born approximation, time evolution and two-level systems, and quantum information
# (states, gates, circuits, Bell states, density matrices, entanglement).

_quantum_x = sp.Symbol("x", real=True)
r = sp.Symbol("r", positive=True)
hbar, m = sp.symbols("hbar m", positive=True)
I = sp.I


def _expr(e, var=_quantum_x):
    v = value(e, vars=("x", "r", "t", "theta", "phi")) if isinstance(e, str) else sp.sympify(e)
    return v.xreplace({q: var for q in v.free_symbols if q.name == var.name}).xreplace(
        {q: hbar for q in v.free_symbols if q.name == "hbar"}).xreplace({q: m for q in v.free_symbols if q.name == "m"})


# --------------------------------------------------------------------------- basics

def de_broglie(p=None, m_=None, v=None, E_kin=None, V=None, particle="electron"):
    """λ = h/p from momentum, (m, v), kinetic energy (J), or accelerating voltage (V)."""
    mass = value(m_) if m_ is not None else {"electron": const.m_e, "proton": const.m_p, "neutron": const.m_n}[particle]
    if p is None:
        if v is not None:
            p = mass * value(v)
        elif E_kin is not None:
            p = sp.sqrt(2 * mass * value(E_kin))
        else:
            p = sp.sqrt(2 * mass * const.e * value(V))
    lam = const.h / value(p)
    return Result(p=fl(p), wavelength=fl(lam))


def compton(theta, wavelength=None):
    """Δλ = (h/m_e c)(1 − cos θ)."""
    d = const.h / (const.m_e * const.c) * (1 - math.cos(math.radians(float(value(theta)))))
    out = Result(delta_lambda=fl(d))
    if wavelength is not None:
        lam = float(value(wavelength))
        out["scattered_wavelength"] = fl(lam + d)
        out["electron_KE_eV"] = fl(const.h * const.c * (1 / lam - 1 / (lam + d)) / const.eV)
    return out


def photoelectric(wavelength=None, f=None, work_function_eV=None, stopping_V=None):
    """Einstein: KE_max = hf − φ, stopping potential, threshold frequency."""
    fr = float(value(f)) if f is not None else const.c / float(value(wavelength))
    E = const.h * fr / const.eV
    out = Result(photon_eV=fl(E))
    if work_function_eV is not None:
        phi = float(value(work_function_eV))
        out.update(KE_max_eV=fl(E - phi), stopping_V=fl(E - phi), threshold_f=fl(phi * const.eV / const.h),
                   threshold_wavelength=fl(const.h * const.c / (phi * const.eV)))
    if stopping_V is not None:
        out["work_function_eV"] = fl(E - float(value(stopping_V)))
    return out


def uncertainty(dx=None, dp=None, dE=None, dt=None, mass=None):
    """Δx Δp ≥ ħ/2 and ΔE Δt ≥ ħ/2: minimum partner uncertainty (and Δv with a mass)."""
    out = Result()
    if dx is not None:
        p = const.hbar / (2 * float(value(dx)))
        out["dp_min"] = fl(p)
        if mass is not None:
            out["dv_min"] = fl(p / float(value(mass)))
    if dp is not None:
        out["dx_min"] = fl(const.hbar / (2 * float(value(dp))))
    if dt is not None:
        out["dE_min_eV"] = fl(const.hbar / (2 * float(value(dt))) / const.eV)
    if dE is not None:
        out["dt_min"] = fl(const.hbar / (2 * float(value(dE))))
    return out


# --------------------------------------------------------------------------- wavefunctions

def normalize(psi, limits=(-sp.oo, sp.oo), var=None):
    """Normalisation constant A for A·ψ."""
    v = var or (r if "r" in str(psi) and "x" not in str(psi) else _quantum_x)
    p = _expr(psi, v)
    N = sp.integrate(sp.simplify(p * sp.conjugate(p)), (v, value(limits[0]), value(limits[1])))
    return Result(norm=sp.simplify(N), A=sp.simplify(1 / sp.sqrt(N)), normalized=sp.simplify(p / sp.sqrt(N)))


def expectation(psi, limits=(-sp.oo, sp.oo), V=None, normalize_first=True):
    """⟨x⟩, ⟨x²⟩, ⟨p⟩, ⟨p²⟩, Δx, Δp and Δx·Δp (and ⟨H⟩ if V(x) is given) for a 1-D state."""
    p = _expr(psi)
    a, b = value(limits[0]), value(limits[1])
    if normalize_first:
        p = normalize(p, (a, b), _quantum_x).normalized
    pc = sp.conjugate(p)

    def avg(op):
        return sp.simplify(sp.integrate(sp.simplify(pc * op), (_quantum_x, a, b)))

    ex_ = avg(_quantum_x * p)
    ex2 = avg(_quantum_x ** 2 * p)
    ep = avg(-I * hbar * sp.diff(p, _quantum_x))
    ep2 = avg(-hbar ** 2 * sp.diff(p, _quantum_x, 2))
    dx_ = sp.sqrt(sp.simplify(ex2 - ex_ ** 2))
    dp_ = sp.sqrt(sp.simplify(ep2 - ep ** 2))
    out = Result(x=ex_, x2=ex2, p=ep, p2=ep2, dx=sp.simplify(dx_), dp=sp.simplify(dp_), dxdp=sp.simplify(dx_ * dp_))
    if V is not None:
        Vx = _expr(V)
        out["H"] = sp.simplify(ep2 / (2 * m) + avg(Vx * p))
    return out


def check_schrodinger(psi, V, E=None, var=None):
    """Residual of −(ħ²/2m)ψ″ + Vψ − Eψ; with E=None the energy is read off as Hψ/ψ."""
    v = var or _quantum_x
    p, Vx = _expr(psi, v), _expr(V, v)
    Hpsi = -hbar ** 2 / (2 * m) * sp.diff(p, v, 2) + Vx * p
    if E is None:
        Ev = sp.simplify(Hpsi / p)
        return Result(E=Ev, eigenstate=not Ev.has(v))
    return Result(residual=sp.simplify(Hpsi - value(E) * p))


# --------------------------------------------------------------------------- standard systems

def particle_in_box(n=1, L=None, mass=None, dims=1, levels=None):
    """Infinite well [0, L]: Eₙ = n²π²ħ²/(2mL²), ψₙ, ⟨x⟩, Δx·Δp. dims=3: cubic-box levels and degeneracies."""
    Ls = sp.Symbol("L", positive=True)
    if dims == 3:
        E0 = sp.pi ** 2 * hbar ** 2 / (2 * m * Ls ** 2)
        states = {}
        for a in range(1, 6):
            for b in range(1, 6):
                for c in range(1, 6):
                    states.setdefault(a * a + b * b + c * c, []).append((a, b, c))
        keys = sorted(states)[: (levels or 6)]
        rows = [[k, f"{k}·E₀", len(states[k]), ", ".join(str(s) for s in states[k][:6])] for k in keys]
        return Result(E0=E0, levels=Table(["n²", "E", "degeneracy", "(nx, ny, nz)"], rows))
    nn = int(n)
    psi = sp.sqrt(2 / Ls) * sp.sin(nn * sp.pi * _quantum_x / Ls)
    E = nn ** 2 * sp.pi ** 2 * hbar ** 2 / (2 * m * Ls ** 2)
    ex_ = expectation(psi, (0, Ls), normalize_first=False)
    out = Result(psi=psi, E=E, x=ex_.x, dx=ex_.dx, dp=ex_.dp, dxdp=ex_.dxdp,
                 check=check_schrodinger(psi, 0).E == E)
    if L is not None:
        mass_ = float(value(mass)) if mass is not None else const.m_e
        En = float(E.subs({hbar: const.hbar, m: mass_, Ls: value(L)}))
        out["E_J"] = fl(En)
        out["E_eV"] = fl(En / const.eV)
    return out


def harmonic_oscillator(n=0, plot=False, show=True, save=None):
    """ψₙ = (mω/πħ)^{1/4} (2ⁿn!)^{−1/2} Hₙ(ξ) e^{−ξ²/2}, Eₙ = (n + ½)ħω; checks and ⟨x²⟩."""
    w = sp.Symbol("omega", positive=True)
    nn = int(n)
    xi = sp.sqrt(m * w / hbar) * _quantum_x
    psi = (m * w / (sp.pi * hbar)) ** sp.Rational(1, 4) / sp.sqrt(2 ** nn * sp.factorial(nn)) * sp.hermite(nn, xi) * sp.exp(-xi ** 2 / 2)
    V = m * w ** 2 * _quantum_x ** 2 / 2
    E = check_schrodinger(psi, V).E
    ex_ = expectation(psi, normalize_first=False)
    out = Result(psi=sp.simplify(psi), hermite=sp.hermite(nn, sp.Symbol("xi")), E=sp.simplify(E), x2=ex_.x2, p2=ex_.p2,
                 dxdp=ex_.dxdp, classical_turning_point=sp.sqrt((2 * nn + 1) * hbar / (m * w)))
    if plot:
        xs = np.linspace(-5, 5, 600)
        f = sp.lambdify(_quantum_x, psi.subs({m: 1, w: 1, hbar: 1}), "numpy")
        plot_xy(xs, [f(xs), f(xs) ** 2], labels=["ψ", "|ψ|²"], xlabel="x (units √(ħ/mω))", ylabel="",
                title=f"Harmonic oscillator, n = {nn}", show=show, save=save)
    return out


def hydrogen(n=1, l=0, mlev=0, Z=1, plot=False, show=True, save=None):
    """Hydrogen-like atom: Eₙ, radial function R_nl (Bohr radius a), ⟨r⟩, most probable r,
    and the full ψ with Yₗᵐ."""
    from sympy.physics.hydrogen import R_nl
    a = sp.Symbol("a_0", positive=True)
    th, ph = sp.symbols("theta phi", real=True)
    Rn = sp.simplify(R_nl(int(n), int(l), r, Z).subs(r, r / a) / a ** sp.Rational(3, 2))
    P = sp.simplify(r ** 2 * Rn ** 2)
    rexp = sp.simplify(sp.integrate(r * P, (r, 0, sp.oo)))
    crit = [c for c in sp.solve(sp.diff(P, r), r) if c.is_positive]
    Pvals = [(c, P.subs(r, c)) for c in crit]
    rmp = max(Pvals, key=lambda q: float(q[1].subs(a, 1)))[0] if Pvals else None
    Y = sp.Ynm(int(l), int(mlev), th, ph).expand(func=True)
    E = -13.605693 * Z ** 2 / int(n) ** 2
    out = Result(E_eV=fl(E), R_nl=Rn, r_mean=rexp, r_most_probable=rmp, Y_lm=sp.simplify(Y),
                 degeneracy=int(n) ** 2, nodes_radial=int(n) - int(l) - 1, nodes_angular=int(l))
    if plot:
        rs = np.linspace(0, 4 * int(n) ** 2 + 4, 600)
        f = sp.lambdify(r, P.subs(a, 1), "numpy")
        plot_xy(rs, [f(rs)], xlabel="r / a₀", ylabel="r²|R|²", title=f"Radial probability, n={n}, l={l}", show=show, save=save)
    return out


def finite_well(V0, a, mass=None, units="natural"):
    """Bound states of a finite square well of depth V₀ and half-width a, from the even/odd
    conditions tan z = √(z₀²/z² − 1) and −cot z = √(z₀²/z² − 1), z₀ = a√(2mV₀)/ħ."""
    if units == "natural":
        z0 = float(value(a)) * math.sqrt(2 * float(value(V0)))
        scale = 1.0
    else:
        mass_ = float(value(mass)) if mass is not None else const.m_e
        z0 = float(value(a)) * math.sqrt(2 * mass_ * float(value(V0))) / const.hbar
        scale = 1.0
    rows = []
    k = 0
    while k * math.pi / 2 < z0:
        lo, hi = k * math.pi / 2 + 1e-9, min((k + 1) * math.pi / 2 - 1e-9, z0 - 1e-12)
        if hi <= lo:
            break
        if k % 2 == 0:
            g = lambda zz: math.tan(zz) - math.sqrt(z0 ** 2 / zz ** 2 - 1)
        else:
            g = lambda zz: -1 / math.tan(zz) - math.sqrt(z0 ** 2 / zz ** 2 - 1)
        try:
            from scipy.optimize import brentq
            zr = brentq(g, lo, hi)
            E = (zr / z0) ** 2 * float(value(V0)) - float(value(V0))
            rows.append([k + 1, "even" if k % 2 == 0 else "odd", fl(zr), fl(E * scale)])
        except ValueError:
            pass
        k += 1
    return Result(z0=fl(z0), bound_states=len(rows), states=Table(["n", "parity", "z", "E (from −V₀ top = 0)"], rows))


def step_potential(E, V0):
    """Reflection and transmission at a potential step (E > V₀ or E < V₀)."""
    E_, V_ = sp.nsimplify(value(E)), sp.nsimplify(value(V0))
    if E_ > V_:
        k1, k2 = sp.sqrt(E_), sp.sqrt(E_ - V_)
        R = ((k1 - k2) / (k1 + k2)) ** 2
        return Result(R=sp.simplify(R), T=sp.simplify(1 - R), R_value=fl(R))
    return Result(R=1, T=0, note="total reflection; evanescent penetration depth ħ/√(2m(V₀ − E))")


def tunneling(E, V0, a, mass=None, units="SI"):
    """Rectangular barrier: exact T = [1 + V₀² sinh²(κa)/(4E(V₀ − E))]⁻¹ and the WKB estimate e^{−2κa}."""
    E_, V_, a_ = (float(value(v)) for v in (E, V0, a))
    if units == "eV":
        E_, V_ = E_ * const.eV, V_ * const.eV
    mass_ = float(value(mass)) if mass is not None else const.m_e
    if E_ < V_:
        kap = math.sqrt(2 * mass_ * (V_ - E_)) / const.hbar
        T = 1 / (1 + V_ ** 2 * math.sinh(kap * a_) ** 2 / (4 * E_ * (V_ - E_)))
        return Result(kappa=fl(kap), T=fl(T), T_wkb=fl(math.exp(-2 * kap * a_)), R=fl(1 - T))
    k = math.sqrt(2 * mass_ * (E_ - V_)) / const.hbar
    T = 1 / (1 + V_ ** 2 * math.sin(k * a_) ** 2 / (4 * E_ * (E_ - V_)))
    return Result(k=fl(k), T=fl(T), R=fl(1 - T))


def wkb(V, n=None, E=None, mass="m"):
    """Bohr–Sommerfeld quantisation ∮p dx = (n + ½)h: Eₙ for a confining V(x) (symbolic when possible)."""
    Vx = _expr(V)
    En = sp.Symbol("E", positive=True)
    nn = sp.Symbol("n", nonnegative=True, integer=True)
    pts = sp.solve(sp.Eq(Vx, En), _quantum_x)
    pts = sorted(pts, key=lambda q: sp.N(q.subs(En, 1).subs({qq: 1 for qq in q.free_symbols})))
    a, b = pts[0], pts[-1]
    J = sp.integrate(sp.sqrt(2 * m * (En - Vx)), (_quantum_x, a, b), conds="none")
    J = sp.simplify(J)
    sol = sp.solve(sp.Eq(2 * J, (nn + sp.Rational(1, 2)) * 2 * sp.pi * hbar), En)
    return Result(turning_points=(a, b), action=J, E_n=sol[0] if sol else None)


# --------------------------------------------------------------------------- operators

def commutator(A, B, f=None):
    """[A, B] acting on a test function, for operators written with x, p (= −iħ d/dx), numbers and
    products/powers: ``commutator("x", "p")`` → iħ, ``commutator("x^2", "p^2")``."""
    fx = sp.Function("f")(_quantum_x) if f is None else _expr(f)

    def op(text):
        terms = _op_terms(text)

        def apply(g):
            out = 0
            for coef, factors in terms:
                h = g
                for fac in reversed(factors):
                    if fac == "p":
                        h = -I * hbar * sp.diff(h, _quantum_x)
                    else:
                        h = fac * h
                out += coef * h
            return out
        return apply

    res = sp.simplify(sp.expand(op(A)(op(B)(fx)) - op(B)(op(A)(fx))))
    return Result(on_f=res, operator=sp.simplify(res / fx) if not res.has(sp.Derivative) else res)


def _op_terms(text):
    """'2 x p + p^2' → [(2, [x, 'p']), (1, ['p', 'p'])]. Factors are separated by spaces or '*'."""
    import re
    terms = re.split(r"\s*(?=[+-])(?<![(^*/])", " " + text.strip())
    out = []
    for term in terms:
        term = term.strip()
        if not term:
            continue
        sign = -1 if term.startswith("-") else 1
        term = term.lstrip("+-").strip()
        factors, coef = [], sp.Integer(sign)
        for tok in [q for q in re.split(r"[\s*]+", term) if q]:
            mp = re.fullmatch(r"p(?:\^(\d+))?", tok)
            if mp:
                factors += ["p"] * int(mp.group(1) or 1)
                continue
            v = _expr(tok)
            if v.has(_quantum_x):
                factors.append(v)
            else:
                coef *= v
        out.append((coef, factors))
    return out


# --------------------------------------------------------------------------- angular momentum

def angular_momentum(j, hbar_units=True):
    """Matrices of J_x, J_y, J_z, J² in the |j, m⟩ basis (m = j … −j) and the algebra check."""
    J = sp.nsimplify(value(j))
    ms = [J - k for k in range(int(2 * J + 1))]
    dim = len(ms)
    Jp = sp.zeros(dim, dim)
    for a, ma in enumerate(ms):
        for b, mb in enumerate(ms):
            if ma == mb + 1:
                Jp[a, b] = sp.sqrt(J * (J + 1) - mb * (mb + 1))
    Jm = Jp.T
    h = 1 if hbar_units else hbar
    Jx = (Jp + Jm) / 2 * h
    Jy = (Jp - Jm) / (2 * I) * h
    Jz = sp.diag(*ms) * h
    J2 = (Jx * Jx + Jy * Jy + Jz * Jz).applyfunc(sp.simplify)
    comm = (Jx * Jy - Jy * Jx - I * h * Jz).applyfunc(sp.simplify)
    return Result(m_values=ms, Jx=Jx, Jy=Jy, Jz=Jz, J2=J2, J2_eigenvalue=J * (J + 1),
                  commutator_check=comm.is_zero_matrix)


def pauli():
    """Pauli matrices and their algebra σᵢσⱼ = δᵢⱼ + iεᵢⱼₖσₖ."""
    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -I], [I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])
    return Result(sx=sx, sy=sy, sz=sz, sx_sy=sx * sy, anticommutator_check=(sx * sy + sy * sx).is_zero_matrix)


def spin_measurement(state, axis="z"):
    """Probabilities of ±ħ/2 along an axis ('x', 'y', 'z' or a unit vector) for a spin-½ state [a, b]."""
    psi = sp.Matrix([value(c) for c in state])
    psi = psi / sp.sqrt(sum(sp.Abs(c) ** 2 for c in psi))
    P = pauli()
    if isinstance(axis, str):
        S = {"x": P.sx, "y": P.sy, "z": P.sz}[axis]
    else:
        nx, ny, nz = (value(c) for c in axis)
        S = nx * P.sx + ny * P.sy + nz * P.sz
    vals = S.eigenvects()
    rows = []
    for ev, mult, vecs in vals:
        v = vecs[0] / sp.sqrt(sum(sp.Abs(c) ** 2 for c in vecs[0]))
        prob = sp.simplify(sp.Abs((v.H * psi)[0]) ** 2)
        rows.append([f"{sp.sstr(ev)}·ħ/2", prob, fl(prob)])
    exp_ = sp.simplify((psi.H * S * psi)[0])
    return Result(outcomes=Table(["outcome", "P", "≈"], rows), expectation=sp.simplify(exp_ / 2) * hbar)


def clebsch_gordan(j1, j2, J=None, M=None):
    """Clebsch–Gordan coefficients ⟨j₁m₁ j₂m₂|JM⟩ (SymPy), as a table for every allowed J (or one J, M)."""
    from sympy.physics.quantum.cg import CG
    j1_, j2_ = sp.nsimplify(value(j1)), sp.nsimplify(value(j2))
    Js = [J] if J is not None else [abs(j1_ - j2_) + k for k in range(int(j1_ + j2_ - abs(j1_ - j2_)) + 1)]
    rows = []
    for Jv in Js:
        Jv = sp.nsimplify(value(Jv))
        Ms = [M] if M is not None else [Jv - k for k in range(int(2 * Jv + 1))]
        for Mv in Ms:
            Mv = sp.nsimplify(value(Mv))
            for k1 in range(int(2 * j1_ + 1)):
                m1 = j1_ - k1
                m2 = Mv - m1
                if abs(m2) <= j2_:
                    c = CG(j1_, m1, j2_, m2, Jv, Mv).doit()
                    if c != 0:
                        rows.append([Jv, Mv, m1, m2, c])
    return Result(allowed_J=Js, coefficients=Table(["J", "M", "m₁", "m₂", "⟨j₁m₁j₂m₂|JM⟩"], rows))


def add_angular_momenta(j1, j2):
    """Allowed total J = |j₁ − j₂| … j₁ + j₂ with multiplicities; dimension check."""
    a, b = sp.nsimplify(value(j1)), sp.nsimplify(value(j2))
    Js = [abs(a - b) + k for k in range(int(a + b - abs(a - b)) + 1)]
    return Result(J=Js, dimension=(2 * a + 1) * (2 * b + 1), sum_check=sum(2 * Jv + 1 for Jv in Js))


# --------------------------------------------------------------------------- approximation methods

def perturbation(H0, V, order=2):
    """Time-independent perturbation theory on matrices (H = H₀ + V, H₀ diagonal): non-degenerate
    corrections to second order; degenerate levels handled by diagonalising V in the subspace."""
    H0m = sf.linalg.matrix(H0) if not isinstance(H0, sp.MatrixBase) else H0
    Vm = sf.linalg.matrix(V) if not isinstance(V, sp.MatrixBase) else V
    E = [H0m[i, i] for i in range(H0m.rows)]
    rows = []
    seen = set()
    for i, Ei in enumerate(E):
        deg = [k for k in range(len(E)) if sp.simplify(E[k] - Ei) == 0]
        if len(deg) > 1:
            if tuple(deg) in seen:
                continue
            seen.add(tuple(deg))
            sub = Vm.extract(deg, deg)
            for ev, mult in sub.eigenvals().items():
                for _ in range(mult):
                    rows.append([f"{deg} (degenerate)", Ei, sp.simplify(ev), "—", sp.simplify(Ei + ev)])
            continue
        E1 = Vm[i, i]
        E2 = sum(sp.Abs(Vm[k, i]) ** 2 / (Ei - E[k]) for k in range(len(E)) if k not in deg) if order >= 2 else 0
        rows.append([i, Ei, sp.simplify(E1), sp.simplify(E2), sp.simplify(Ei + E1 + E2)])
    Hf = H0m + Vm
    if Hf.free_symbols:
        exact = list(Hf.eigenvals())
    else:
        exact = [fl(e) for e in sorted(np.linalg.eigvalsh(np.array(Hf.tolist(), dtype=complex)))]
    return Result(levels=Table(["state", "E⁽⁰⁾", "E⁽¹⁾", "E⁽²⁾", "E ≈"], rows), exact=exact)


def first_order(psi, V, limits=(-sp.oo, sp.oo)):
    """E⁽¹⁾ = ⟨ψ|V|ψ⟩ for a perturbing potential V(x)."""
    p = _expr(psi)
    E1 = sp.integrate(sp.simplify(sp.conjugate(p) * _expr(V) * p), (_quantum_x, value(limits[0]), value(limits[1])))
    return Result(E1=sp.simplify(E1))


def _quantum_variational(trial, V, param="a", limits=(-sp.oo, sp.oo), var="x"):
    """Minimise ⟨H⟩ = ⟨ψ|−(ħ²/2m)∇² + V|ψ⟩/⟨ψ|ψ⟩ over one trial parameter (1-D, or radial with var='r')."""
    v = r if var == "r" else _quantum_x
    a = sp.Symbol(param, positive=True)
    p = _expr(trial, v).xreplace({q: a for q in _expr(trial, v).free_symbols if q.name == param})
    Vx = _expr(V, v)
    a0, b0 = value(limits[0]), value(limits[1])
    if var == "r":    # 3-D s-state: ∫ 4π r² …, ∇² = (1/r²) d/dr r² d/dr
        lap = sp.diff(r ** 2 * sp.diff(p, r), r) / r ** 2
        w8 = 4 * sp.pi * r ** 2
        a0, b0 = 0, sp.oo
    else:
        lap = sp.diff(p, _quantum_x, 2)
        w8 = 1
    N = sp.integrate(w8 * p * sp.conjugate(p), (v, a0, b0), conds="none")
    Hexp = sp.integrate(w8 * sp.conjugate(p) * (-hbar ** 2 / (2 * m) * lap + Vx * p), (v, a0, b0), conds="none")
    Ea = sp.simplify(Hexp / N)
    crit = [c for c in sp.solve(sp.diff(Ea, a), a) if c.is_positive]
    best = crit[0] if crit else None
    return Result(E_of_param=Ea, best_param=best, E_min=sp.simplify(Ea.subs(a, best)) if best is not None else None)


def born(V, q="q"):
    """First Born approximation for a central potential: f(θ) = −(2m/ħ²q) ∫₀^∞ r V(r) sin(qr) dr,
    dσ/dΩ = |f|². (q = 2k sin(θ/2).)"""
    qq = sp.Symbol(q, positive=True)
    Vr = _expr(V, r)
    f = sp.simplify(-2 * m / (hbar ** 2 * qq) * sp.integrate(r * Vr * sp.sin(qq * r), (r, 0, sp.oo), conds="none"))
    return Result(f=f, dsigma_dOmega=sp.simplify(f ** 2))


def _quantum_two_level(Delta=0, Omega=1, t_end=None):
    """Rabi oscillation: P(t) = (Ω²/Ω_R²) sin²(Ω_R t/2), Ω_R = √(Ω² + Δ²)."""
    D, O = value(Delta), value(Omega)
    OR = sp.sqrt(O ** 2 + D ** 2)
    P = O ** 2 / OR ** 2 * sp.sin(OR * t / 2) ** 2
    return Result(Omega_R=OR, P_excited=P, max_probability=sp.simplify(O ** 2 / OR ** 2))


def time_evolution(coeffs, energies, psis=None, limits=None):
    """Ψ(x,t) = Σ cₙ ψₙ e^{−iEₙt/ħ} and the probability density (shows the beats)."""
    cs = [value(c) for c in coeffs]
    Es = [value(e) for e in energies]
    norm = sp.sqrt(sum(sp.Abs(c) ** 2 for c in cs))
    out = Result(norm=norm, periods=[sp.simplify(2 * sp.pi * hbar / sp.Abs(Es[i] - Es[k]))
                                     for i in range(len(Es)) for k in range(i + 1, len(Es)) if Es[i] != Es[k]])
    if psis is not None:
        Psi = sum(c / norm * _expr(p) * sp.exp(-I * E * t / hbar) for c, p, E in zip(cs, psis, Es))
        out["Psi"] = Psi
        out["density"] = sp.simplify(sp.expand_complex(Psi * sp.conjugate(Psi)).rewrite(sp.cos))
    return out


# --------------------------------------------------------------------------- quantum information

_GATES = {
    "I": sp.eye(2), "X": sp.Matrix([[0, 1], [1, 0]]), "Y": sp.Matrix([[0, -I], [I, 0]]),
    "Z": sp.Matrix([[1, 0], [0, -1]]), "H": sp.Matrix([[1, 1], [1, -1]]) / sp.sqrt(2),
    "S": sp.Matrix([[1, 0], [0, I]]), "T": sp.Matrix([[1, 0], [0, sp.exp(I * sp.pi / 4)]]),
}


def ket(label):
    """'|01>' or '01' → column vector in the computational basis; '+', '-' allowed for single qubits."""
    s_ = label.strip("|> ")
    vecs = {"0": sp.Matrix([1, 0]), "1": sp.Matrix([0, 1]), "+": sp.Matrix([1, 1]) / sp.sqrt(2),
            "-": sp.Matrix([1, -1]) / sp.sqrt(2)}
    v = vecs[s_[0]]
    for ch in s_[1:]:
        v = sp.kronecker_product(v, vecs[ch])
    return v


def gate(name, n=1, target=0, control=None, theta=None):
    """Gate on an n-qubit register (qubit 0 is the leftmost): I X Y Z H S T, Rx/Ry/Rz(θ), CNOT, CZ, SWAP."""
    if name in ("Rx", "Ry", "Rz"):
        th = value(theta)
        U = {"Rx": sp.Matrix([[sp.cos(th / 2), -I * sp.sin(th / 2)], [-I * sp.sin(th / 2), sp.cos(th / 2)]]),
             "Ry": sp.Matrix([[sp.cos(th / 2), -sp.sin(th / 2)], [sp.sin(th / 2), sp.cos(th / 2)]]),
             "Rz": sp.Matrix([[sp.exp(-I * th / 2), 0], [0, sp.exp(I * th / 2)]])}[name]
    elif name in ("CNOT", "CX", "CZ"):
        P0, P1 = sp.Matrix([[1, 0], [0, 0]]), sp.Matrix([[0, 0], [0, 1]])
        X_ = _GATES["X"] if name != "CZ" else _GATES["Z"]
        a = [sp.eye(2)] * n
        b = [sp.eye(2)] * n
        a[control], b[control], b[target] = P0, P1, X_
        return _kron_list(a) + _kron_list(b)
    elif name == "SWAP":
        return gate("CNOT", n, target, control) * gate("CNOT", n, control, target) * gate("CNOT", n, target, control)
    else:
        U = _GATES[name]
    ops = [sp.eye(2)] * n
    ops[target] = U
    return _kron_list(ops)


def _kron_list(ms):
    out = ms[0]
    for M in ms[1:]:
        out = sp.kronecker_product(out, M)
    return out


def circuit(initial, steps):
    """Run a circuit: ``circuit("|00>", [("H", 0), ("CNOT", 0, 1)])`` → final state and outcome probabilities."""
    psi = ket(initial) if isinstance(initial, str) else sp.Matrix(initial)
    n = int(math.log2(psi.rows))
    trace = []
    for st in steps:
        name = st[0]
        if name in ("CNOT", "CX", "CZ", "SWAP"):
            U = gate(name, n, target=st[2], control=st[1])
        elif name in ("Rx", "Ry", "Rz"):
            U = gate(name, n, target=st[1], theta=st[2])
        else:
            U = gate(name, n, target=st[1])
        psi = (U * psi).applyfunc(sp.simplify)
        trace.append([" ".join(map(str, st)), _ket_str(psi)])
    probs = Table(["outcome", "P"], [[format(i, f"0{n}b"), sp.simplify(sp.Abs(c) ** 2)] for i, c in enumerate(psi) if c != 0])
    return Result(state=psi, steps=Table(["gate", "state"], trace), probabilities=probs)


def _ket_str(psi):
    n = int(math.log2(psi.rows))
    terms = [f"({sp.sstr(c)})|{format(i, f'0{n}b')}>" for i, c in enumerate(psi) if c != 0]
    return " + ".join(terms)


def bell_states():
    """The four Bell states built by H then CNOT from |00>, |01>, |10>, |11>."""
    rows = []
    for lab in ("00", "01", "10", "11"):
        out = circuit(lab, [("H", 0), ("CNOT", 0, 1)])
        rows.append([f"|{lab}>", _ket_str(out.state)])
    return Table(["input", "Bell state"], rows)


def density_matrix(psi=None, mixture=None):
    """ρ = |ψ⟩⟨ψ| or Σ pᵢ|ψᵢ⟩⟨ψᵢ|: purity Tr ρ², von Neumann entropy, reduced states and entanglement
    entropy for two qubits."""
    if mixture is not None:
        rho = sum((value(p) * (ket(s_) if isinstance(s_, str) else sp.Matrix(s_)) * (ket(s_) if isinstance(s_, str) else sp.Matrix(s_)).H
                   for p, s_ in mixture), sp.zeros(2 ** len(str(mixture[0][1]).strip("|>")) if isinstance(mixture[0][1], str) else sp.Matrix(mixture[0][1]).rows))
    else:
        v = ket(psi) if isinstance(psi, str) else sp.Matrix([sp.nsimplify(c) for c in psi])
        rho = v * v.H
    rho = rho.applyfunc(sp.simplify)
    purity = sp.simplify((rho * rho).trace())
    evs = [e for e, mlt in rho.eigenvals().items() for _ in range(mlt)]
    S = sp.simplify(-sum(e * sp.log(e, 2) for e in evs if e != 0))
    out = Result(rho=rho, purity=purity, pure=purity == 1, entropy=S)
    if rho.rows == 4:
        rA = sp.Matrix([[rho[0, 0] + rho[1, 1], rho[0, 2] + rho[1, 3]], [rho[2, 0] + rho[3, 1], rho[2, 2] + rho[3, 3]]])
        evA = [e for e, mlt in rA.eigenvals().items() for _ in range(mlt)]
        SA = sp.simplify(-sum(e * sp.log(e, 2) for e in evA if e != 0))
        out.update(rho_A=rA, entanglement_entropy=SA, entangled=bool(SA != 0) if purity == 1 else "mixed state: use concurrence")
    return out

###############################################################################
# classical
###############################################################################
# Classical mechanics: Lagrangian and Hamiltonian mechanics (equations of motion, momenta,
# cyclic coordinates, energy), Poisson brackets, central forces and Kepler orbits, small
# oscillations and normal modes, inertia tensors, rotating frames, Rutherford scattering,
# rockets, and the calculus of variations through lb.advanced.euler_lagrange.

def _coords(coords):
    return coords.replace(",", " ").split() if isinstance(coords, str) else list(coords)


def _lagr_expr(L, names):
    """Parse a Lagrangian written with primes (r', theta') → expression in q(t), q'(t)."""
    txt = L
    for c in sorted(names, key=len, reverse=True):
        txt = re.sub(rf"(?<![A-Za-z_]){re.escape(c)}'", f"{c}_dot", txt)
    vars_ = tuple(names) + tuple(f"{c}_dot" for c in names) + ("t",)
    e = sf.ex(txt, vars_)
    qs = {c: sp.Function(c)(t) for c in names}
    rep = {}
    for sym in e.free_symbols:
        if sym.name in qs:
            rep[sym] = qs[sym.name]
        elif sym.name.endswith("_dot") and sym.name[:-4] in qs:
            rep[sym] = sp.diff(qs[sym.name[:-4]], t)
        elif sym.name == "t":
            rep[sym] = t
    return e.xreplace(rep), qs


def lagrangian(L, coords):
    """Euler–Lagrange equations, generalised momenta, cyclic coordinates and the energy function
    for L(q, q′, t) written with primes: ``lagrangian("m/2 (r'^2 + r^2 theta'^2) + k/r", "r theta")``."""
    names = _coords(coords)
    Lx, qs = _lagr_expr(L, names)
    eqs, mom, cyclic = [], Result(), []
    for c, q in qs.items():
        qd = sp.diff(q, t)
        p = sp.simplify(sp.diff(Lx, qd))
        mom[f"p_{c}"] = p
        eq = sp.simplify(sp.diff(p, t) - sp.diff(Lx, q))
        eqs.append(sp.Eq(eq, 0))
        if sp.diff(Lx, q) == 0:
            cyclic.append(c)
    E = sp.simplify(sum(sp.diff(q, t) * sp.diff(Lx, sp.diff(q, t)) for q in qs.values()) - Lx)
    frozen = Lx.subs({sp.diff(q, t): sp.Dummy() for q in qs.values()}).subs({q: sp.Dummy() for q in qs.values()})
    conserved = [f"p_{c}" for c in cyclic] + ([] if frozen.has(t) else ["energy function h = Σ q′ ∂L/∂q′ − L"])
    return Result(L=Lx, equations=eqs, momenta=mom, cyclic=cyclic or None, conserved=conserved, energy_function=E)


def hamiltonian(L=None, coords=None, H=None, momenta=None):
    """Hamiltonian by Legendre transform of L (or given H(q, p)) and Hamilton's equations."""
    names = _coords(coords)
    ps = [sp.Symbol(f"p_{c}") for c in names]
    if H is None:
        Lx, qs = _lagr_expr(L, names)
        vs = [sp.Symbol(f"v_{c}") for c in names]
        Lv = Lx.subs({sp.diff(q, t): v for q, v in zip(qs.values(), vs)})
        sol = sp.solve([sp.Eq(p, sp.diff(Lv, v)) for p, v in zip(ps, vs)], vs, dict=True)[0]
        Hx = sp.simplify((sum(p * v for p, v in zip(ps, vs)) - Lv).subs(sol))
        qsym = {q: sp.Symbol(c) for c, q in qs.items()}
        Hx = Hx.subs(qsym)
    else:
        Hx = sf.ex(H, tuple(names) + tuple(f"p_{c}" for c in names))
        Hx = Hx.xreplace({q: next(p for p in ps if p.name == q.name) for q in Hx.free_symbols if q.name.startswith("p_")})
    qsyms = [next((s for s in Hx.free_symbols if s.name == c), sp.Symbol(c)) for c in names]
    eqs = []
    for q, p in zip(qsyms, ps):
        eqs.append(sp.Eq(sp.Symbol(f"{q.name}'"), sp.diff(Hx, p)))
        eqs.append(sp.Eq(sp.Symbol(f"{p.name}'"), -sp.diff(Hx, q)))
    return Result(H=Hx, equations=eqs)


def poisson_bracket(f, g, coords, momenta=None):
    """{f, g} = Σ (∂f/∂q ∂g/∂p − ∂f/∂p ∂g/∂q)."""
    names = _coords(coords)
    pn = _coords(momenta) if momenta else [f"p_{c}" for c in names]
    allv = tuple(names) + tuple(pn)
    F, G = sf.ex(f, allv), sf.ex(g, allv)

    def s_(n):
        return next((q for q in (F.free_symbols | G.free_symbols) if q.name == n), sp.Symbol(n))

    pb = sum(sp.diff(F, s_(q)) * sp.diff(G, s_(p)) - sp.diff(F, s_(p)) * sp.diff(G, s_(q)) for q, p in zip(names, pn))
    return sp.simplify(pb)


def _classical_variational(F, func="y", var="x", bcs=None, constraint=None):
    """Calculus of variations (lb.advanced.euler_lagrange): brachistochrone, geodesics, catenary…"""
    return sf.advanced.euler_lagrange(F, func=func, var=var, bcs=bcs, constraint=constraint)


# --------------------------------------------------------------------------- central forces

def central_force(V, l="l", mass="m", n_power=None):
    """Effective potential V_eff = V + l²/(2mr²), circular orbit radius and its stability,
    the Binet orbit equation u″ + u = −(m/l²) dV/du /… (for V = −k/r: conic r = p/(1 + e cos θ))."""
    r = sp.Symbol("r", positive=True)
    Vr = sf.ex(V, ("r",))
    Vr = Vr.xreplace({q: r for q in Vr.free_symbols if q.name == "r"})
    L_, M_ = sp.Symbol(l, positive=True), sp.Symbol(mass, positive=True)
    Veff = Vr + L_ ** 2 / (2 * M_ * r ** 2)
    rc = [c for c in sp.solve(sp.diff(Veff, r), r) if c.is_positive is not False]
    out = Result(V_eff=Veff, circular_radius=rc)
    if rc:
        k2 = sp.simplify(sp.diff(Veff, r, 2).subs(r, rc[0]))
        out["stable"] = bool(k2.is_positive) if k2.is_positive is not None else k2
        out["radial_frequency"] = sp.simplify(sp.sqrt(k2 / M_))
    u = sp.Symbol("u", positive=True)
    th = sp.Symbol("theta")
    F = -sp.diff(Vr, r)
    binet = sp.simplify(-M_ / (L_ ** 2 * u ** 2) * F.subs(r, 1 / u))
    out["binet"] = f"u'' + u = {sp.sstr(binet)}"
    return out


def kepler(a=None, T=None, M=None, m=0, e=None):
    """Kepler's third law T² = 4π²a³/(G(M + m)); perihelion/aphelion and speeds from a and e."""
    G = 6.67430e-11
    Mt = float(value(M)) + float(value(m))
    out = Result()
    if a is not None:
        a_ = float(value(a))
        out["T"] = fl(2 * math.pi * math.sqrt(a_ ** 3 / (G * Mt)))
        if e is not None:
            e_ = float(value(e))
            rp, ra = a_ * (1 - e_), a_ * (1 + e_)
            out.update(r_peri=fl(rp), r_apo=fl(ra), v_peri=fl(math.sqrt(G * Mt * (2 / rp - 1 / a_))),
                       v_apo=fl(math.sqrt(G * Mt * (2 / ra - 1 / a_))))
    if T is not None:
        out["a"] = fl((G * Mt * float(value(T)) ** 2 / (4 * math.pi ** 2)) ** (1 / 3))
    return out


def orbit_from_energy(E, l, k, mass):
    """For V = −k/r: eccentricity e = √(1 + 2El²/(mk²)), semi-latus rectum p = l²/(mk), orbit type."""
    E_, l_, k_, m_ = (sp.nsimplify(value(v)) for v in (E, l, k, mass))
    e2 = 1 + 2 * E_ * l_ ** 2 / (m_ * k_ ** 2)
    if e2 < 0:
        return Result(orbit="none: E is below the minimum of the effective potential", E_min=sp.simplify(-m_ * k_ ** 2 / (2 * l_ ** 2)))
    e = sp.sqrt(e2)
    kind = "circle" if e == 0 else "ellipse" if e < 1 else "parabola" if e == 1 else "hyperbola"
    return Result(e=sp.simplify(e), p=sp.simplify(l_ ** 2 / (m_ * k_)), orbit=kind)


# --------------------------------------------------------------------------- small oscillations

def normal_modes(T=None, V=None, L=None, coords=None, equilibrium=None):
    """Small oscillations: det(V − ω²T) = 0, frequencies and mode shapes (from matrices or from L)."""
    if L is not None:
        names = _coords(coords)
        Lx, qs = _lagr_expr(L, names)
        vs = [sp.diff(q, t) for q in qs.values()]
        qq = list(qs.values())
        eq = {q: value(equilibrium[i]) if equilibrium else 0 for i, q in enumerate(qq)}
        Tm = sp.Matrix(len(qq), len(qq), lambda i, j: sp.diff(Lx, vs[i], vs[j]).subs({v: 0 for v in vs}).subs(eq))
        Vpot = -(Lx.subs({v: 0 for v in vs}))
        Vm = sp.Matrix(len(qq), len(qq), lambda i, j: sp.diff(Vpot, qq[i], qq[j]).subs(eq))
        Tm, Vm = Tm.applyfunc(sp.simplify), Vm.applyfunc(sp.simplify)
    else:
        Tm, Vm = sf.linalg.matrix(T), sf.linalg.matrix(V)
    w2 = sp.Symbol("ω²")
    char = sp.factor((Vm - w2 * Tm).det())
    roots = sp.solve(char, w2)
    rows = []
    for r_ in roots:
        ns = (Vm - r_ * Tm).nullspace()
        vec = ns[0] if ns else None
        if vec is not None:
            vec = sp.simplify(vec / vec[0]) if vec[0] != 0 else vec
        rows.append([sp.simplify(sp.sqrt(r_)), list(vec) if vec is not None else None])
    return Result(T=Tm, V=Vm, characteristic=sp.Eq(char, 0), modes=Table(["ω", "shape"], rows))


def coupled_pendulums(m="m", g="g", l="l", k="k"):
    """Two pendulums joined by a spring: ω₁ = √(g/l), ω₂ = √(g/l + 2k/m)."""
    return normal_modes(T=f"{m} {l}^2, 0; 0, {m} {l}^2",
                        V=f"{m} {g} {l} + {k} {l}^2, -{k} {l}^2; -{k} {l}^2, {m} {g} {l} + {k} {l}^2")


def inertia_tensor(points=None, density=None, region=None):
    """Inertia tensor Iᵢⱼ = Σ m(r²δᵢⱼ − rᵢrⱼ) of point masses [(m, (x, y, z)), …], principal moments
    and axes (eigen-decomposition)."""
    I = sp.zeros(3)
    for mval, pos in points:
        mm = value(mval)
        rv = sp.Matrix([value(c) for c in pos])
        I += mm * (rv.dot(rv) * sp.eye(3) - rv * rv.T)
    ev = I.eigenvects()
    rows = []
    for val, mult, vecs in ev:
        for v in vecs:
            rows.append([sp.simplify(val), list(v)])
    return Result(I=I, principal=Table(["moment", "axis"], rows))


def rotating_frame(omega, r, v=None, mass=1):
    """Fictitious forces: Coriolis −2m ω×v and centrifugal −m ω×(ω×r)."""
    w_ = sp.Matrix([value(c) for c in omega])
    r_ = sp.Matrix([value(c) for c in r])
    v_ = sp.Matrix([value(c) for c in v]) if v is not None else sp.zeros(3, 1)
    m_ = value(mass)
    cor = -2 * m_ * w_.cross(v_)
    cen = -m_ * w_.cross(w_.cross(r_))
    return Result(coriolis=list(cor), centrifugal=list(cen))


def foucault(latitude_deg):
    """Foucault pendulum precession rate Ω sin λ and period."""
    lam = math.radians(float(value(latitude_deg)))
    Om = 7.2921159e-5
    rate = Om * math.sin(lam)
    return Result(rate_rad_s=fl(rate), period_hours=fl(2 * math.pi / rate / 3600) if rate else math.inf)


def rutherford(Z1, Z2, E_MeV, theta=None, b=None):
    """Rutherford scattering: b = (k Z₁Z₂e²/2E) cot(θ/2), dσ/dΩ = (k Z₁Z₂e²/4E)² / sin⁴(θ/2),
    distance of closest approach."""
    kq = 8.9875517923e9 * float(value(Z1)) * float(value(Z2)) * const.e ** 2
    E = float(value(E_MeV)) * 1e6 * const.eV
    d0 = kq / E
    out = Result(closest_approach_headon=fl(d0))
    if theta is not None:
        th = math.radians(float(value(theta)))
        out.update(b=fl(d0 / 2 / math.tan(th / 2)), dsigma_dOmega=fl((d0 / 4) ** 2 / math.sin(th / 2) ** 4))
    if b is not None:
        out["theta_deg"] = fl(math.degrees(2 * math.atan(d0 / (2 * float(value(b))))))
    return out


def rocket(ve, m0, mf, g=0, burn_time=None):
    """Tsiolkovsky Δv = vₑ ln(m₀/m_f) (minus g·t_burn for vertical flight)."""
    dv = float(value(ve)) * math.log(float(value(m0)) / float(value(mf)))
    if burn_time is not None:
        dv -= float(value(g)) * float(value(burn_time))
    return Result(delta_v=fl(dv))


def reduced_mass(m1, m2):
    return Result(mu=sp.simplify(value(m1) * value(m2) / (value(m1) + value(m2))))

###############################################################################
# statmech
###############################################################################
# Thermal and statistical physics: partition functions → U, F, S, C_v; ideal and real gases
# (Sackur–Tetrode, van der Waals critical constants, Maxwell relations), Maxwell–Boltzmann speeds,
# Bose–Einstein and Fermi–Dirac statistics, blackbody radiation, Einstein and Debye solids,
# the 1-D Ising model by transfer matrix and mean-field theory, random walks.

T = sp.Symbol("T", positive=True)
k = sp.Symbol("k_B", positive=True)
beta = sp.Symbol("beta", positive=True)


def partition_function(levels=None, degeneracies=None, Z=None, N=1, distinguishable=True):
    """Z from energy levels (with degeneracies) or a closed form in β; then
    U = −∂lnZ/∂β, F = −kT ln Z, S = (U − F)/T, C_v = ∂U/∂T (per particle × N)."""
    if Z is None:
        Es = [value(e) for e in levels]
        gs = [value(g) for g in degeneracies] if degeneracies else [1] * len(Es)
        Zx = sum(g * sp.exp(-beta * E) for g, E in zip(gs, Es))
    else:
        Zx = value(Z, vars=("beta", "T"))
        Zx = Zx.xreplace({q: beta for q in Zx.free_symbols if q.name == "beta"})
    lnZ = N * sp.log(Zx) - (0 if distinguishable else sp.log(sp.factorial(N)))
    U = sp.simplify(-sp.diff(lnZ, beta))
    sub = {beta: 1 / (k * T)}
    F = sp.simplify(-k * T * lnZ.subs(sub))
    Ut = sp.simplify(U.subs(sub))
    S = sp.simplify((Ut - F) / T)
    Cv = sp.simplify(sp.diff(Ut, T))
    return Result(Z=Zx, U=Ut, F=F, S=S, C_v=Cv, high_T_C_v=sp.limit(Cv, T, sp.oo), low_T_C_v=sp.limit(Cv, T, 0))


def _statmech_two_level(epsilon="epsilon"):
    """Two-level system (Schottky anomaly): Z = 1 + e^{−βε}."""
    e = value(epsilon)
    r = partition_function([0, e])
    x = sp.Symbol("x", positive=True)   # x = kT/ε
    cv = sp.simplify(r.C_v.subs(T, x * e / k) / k)
    peak = sp.nsolve(sp.diff(cv, x), x, 0.4)
    return Result(**r, C_v_over_k=cv, schottky_peak_kT_over_eps=fl(peak))


def quantum_oscillator():
    """Quantum harmonic oscillator: Z = e^{−βħω/2}/(1 − e^{−βħω})."""
    hw = sp.Symbol("hbar_omega", positive=True)
    return partition_function(Z=sp.exp(-beta * hw / 2) / (1 - sp.exp(-beta * hw)))


def sackur_tetrode(N=None, V=None, Tv=None, mass=None):
    """Monatomic ideal gas entropy S = Nk[ln(V/(Nλ³)) + 5/2], λ = h/√(2πmkT)."""
    if N is None:
        Nn, Vv, m = sp.symbols("N V m", positive=True)
        h = sp.Symbol("h", positive=True)
        lam = h / sp.sqrt(2 * sp.pi * m * k * T)
        return Result(S=Nn * k * (sp.log(Vv / (Nn * lam ** 3)) + sp.Rational(5, 2)), thermal_wavelength=lam)
    Nv, Vv, Tt, mv = (float(value(q)) for q in (N, V, Tv, mass))
    lam = const.h / math.sqrt(2 * math.pi * mv * const.k_B * Tt)
    S = Nv * const.k_B * (math.log(Vv / (Nv * lam ** 3)) + 2.5)
    return Result(S=fl(S), S_per_mol_R=fl(S / (Nv * const.k_B)), thermal_wavelength=fl(lam))


def van_der_waals(a="a", b="b", R="R"):
    """Critical constants from ∂P/∂V = ∂²P/∂V² = 0, reduced equation, Boyle temperature."""
    V = sp.Symbol("V", positive=True)
    a_, b_, R_ = value(a), value(b), value(R)
    P = R_ * T / (V - b_) - a_ / V ** 2
    sol = sp.solve([sp.diff(P, V), sp.diff(P, V, 2)], [T, V], dict=True)[0]
    Tc, Vc = sol[T], sol[V]
    Pc = sp.simplify(P.subs(sol))
    Pr, Vr, Tr = sp.symbols("P_r V_r T_r", positive=True)
    red = sp.simplify((P.subs({T: Tr * Tc, V: Vr * Vc}) / Pc))
    B2 = sp.simplify(sp.limit((P * V / (R_ * T) - 1) * V, V, sp.oo))
    return Result(P=P, T_c=Tc, V_c=Vc, P_c=Pc, Z_c=sp.simplify(Pc * Vc / (R_ * Tc)), reduced=sp.Eq(Pr, red),
                  second_virial=B2, T_Boyle=sp.solve(B2, T)[0], T_inversion=sp.simplify(2 * a_ / (R_ * b_)))


def maxwell_relations(F=None, vars=("T", "V")):
    """Verify a Maxwell relation from a Helmholtz free energy F(T, V): (∂S/∂V)_T = (∂P/∂T)_V,
    plus S, P, U, C_v, C_p − C_v."""
    Tt = sp.Symbol(vars[0], positive=True)
    Vv = sp.Symbol(vars[1], positive=True)
    Fx = value(F, vars=vars)
    Fx = Fx.xreplace({q: Tt for q in Fx.free_symbols if q.name == vars[0]}).xreplace({q: Vv for q in Fx.free_symbols if q.name == vars[1]})
    S = sp.simplify(-sp.diff(Fx, Tt))
    P = sp.simplify(-sp.diff(Fx, Vv))
    U = sp.simplify(Fx + Tt * S)
    lhs, rhs = sp.simplify(sp.diff(S, Vv)), sp.simplify(sp.diff(P, Tt))
    Cv = sp.simplify(sp.diff(U, Tt))
    cp_cv = sp.simplify(-Tt * sp.diff(P, Tt) ** 2 / sp.diff(P, Vv))
    return Result(S=S, P=P, U=U, dS_dV=lhs, dP_dT=rhs, relation_holds=sp.simplify(lhs - rhs) == 0, C_v=Cv, C_p_minus_C_v=cp_cv)


def maxwell_boltzmann(mass=None, Tv=None, plot=False, show=True, save=None):
    """Speed distribution f(v) = 4π(m/2πkT)^{3/2} v² e^{−mv²/2kT}: normalisation, v_p, ⟨v⟩, v_rms
    (symbolic), and numbers for a mass (kg) and temperature."""
    v = sp.Symbol("v", positive=True)
    m = sp.Symbol("m", positive=True)
    f = 4 * sp.pi * (m / (2 * sp.pi * k * T)) ** sp.Rational(3, 2) * v ** 2 * sp.exp(-m * v ** 2 / (2 * k * T))
    norm = sp.simplify(sp.integrate(f, (v, 0, sp.oo)))
    vmean = sp.simplify(sp.integrate(v * f, (v, 0, sp.oo)))
    vrms = sp.simplify(sp.sqrt(sp.integrate(v ** 2 * f, (v, 0, sp.oo))))
    vp = [c for c in sp.solve(sp.diff(f, v), v) if c.is_positive][0]
    out = Result(f=f, normalisation=norm, v_p=vp, v_mean=vmean, v_rms=vrms)
    if mass is not None:
        sub = {m: float(value(mass)), k: const.k_B, T: float(value(Tv))}
        out.update(v_p_value=fl(vp.subs(sub)), v_mean_value=fl(vmean.subs(sub)), v_rms_value=fl(vrms.subs(sub)))
        if plot:
            fv = sp.lambdify(v, f.subs(sub), "numpy")
            vs = np.linspace(0, 4 * float(vp.subs(sub)), 500)
            plot_xy(vs, [fv(vs)], xlabel="v (m/s)", ylabel="f(v)", title="Maxwell–Boltzmann speeds", show=show, save=save)
    return out


def occupancy(E, mu, Tv, kind="FD"):
    """Mean occupation: FD 1/(e^{(E−μ)/kT} + 1), BE 1/(e^{(E−μ)/kT} − 1), MB e^{−(E−μ)/kT} (energies in eV)."""
    x = (float(value(E)) - float(value(mu))) * const.eV / (const.k_B * float(value(Tv)))
    n = {"FD": 1 / (math.exp(x) + 1), "BE": 1 / (math.exp(x) - 1), "MB": math.exp(-x)}[kind]
    return Result(n=fl(n), x=fl(x))


def fermi_gas(n=None, mass=None, Tv=None):
    """Free-electron gas: E_F = ħ²(3π²n)^{2/3}/2m, T_F, v_F, mean energy 3E_F/5, C_v ≈ (π²/2)Nk T/T_F."""
    m_ = float(value(mass)) if mass is not None else const.m_e
    nv = float(value(n))
    kF = (3 * math.pi ** 2 * nv) ** (1 / 3)
    EF = const.hbar ** 2 * kF ** 2 / (2 * m_)
    out = Result(k_F=fl(kF), E_F_eV=fl(EF / const.eV), T_F=fl(EF / const.k_B), v_F=fl(const.hbar * kF / m_),
                 mean_energy_eV=fl(0.6 * EF / const.eV), pressure=fl(0.4 * nv * EF))
    if Tv is not None:
        out["C_v_per_electron_over_k"] = fl(math.pi ** 2 / 2 * float(value(Tv)) / (EF / const.k_B))
    return out


def bose_condensation(n, mass):
    """BEC critical temperature T_c = (2πħ²/mk)(n/ζ(3/2))^{2/3}."""
    nv, m_ = float(value(n)), float(value(mass))
    Tc = 2 * math.pi * const.hbar ** 2 / (m_ * const.k_B) * (nv / 2.612375) ** (2 / 3)
    return Result(T_c=fl(Tc), condensate_fraction="1 − (T/T_c)^{3/2}")


def blackbody(Tv=None, wavelength=None, plot=False, show=True, save=None):
    """Planck's law, Wien's displacement (from x = 5(1 − e^{−x})), Stefan–Boltzmann σ from
    ∫x³/(eˣ − 1)dx = π⁴/15 (symbolic)."""
    x = sp.Symbol("x", positive=True)
    I4 = sp.gamma(4) * sp.zeta(4)       # ∫₀^∞ xˢ⁻¹/(eˣ − 1) dx = Γ(s)ζ(s)
    xw = float(sp.nsolve(x - 5 * (1 - sp.exp(-x)), x, 5))
    b = const.h * const.c / (xw * const.k_B)
    sigma = 2 * math.pi ** 5 * const.k_B ** 4 / (15 * const.h ** 3 * const.c ** 2)
    out = Result(integral=I4, wien_x=fl(xw), wien_b=fl(b), sigma=fl(sigma))
    if Tv is not None:
        Tt = float(value(Tv))
        out.update(lambda_max=fl(b / Tt), exitance=fl(sigma * Tt ** 4))
        if wavelength is not None:
            lam = float(value(wavelength))
            B = 2 * const.h * const.c ** 2 / lam ** 5 / (math.exp(const.h * const.c / (lam * const.k_B * Tt)) - 1)
            out["spectral_radiance"] = fl(B)
        if plot:
            ls = np.linspace(b / Tt / 8, b / Tt * 6, 600)
            B = 2 * const.h * const.c ** 2 / ls ** 5 / (np.exp(const.h * const.c / (ls * const.k_B * Tt)) - 1)
            plot_xy(ls * 1e9, [B], xlabel="λ (nm)", ylabel="B_λ (W sr⁻¹ m⁻³)", title=f"Planck spectrum, T = {Tt:g} K",
                    show=show, save=save)
    return out


def einstein_solid(theta_E=None, Tv=None):
    """Einstein C_v = 3Nk (θ/T)² e^{θ/T}/(e^{θ/T} − 1)² (symbolic, with limits)."""
    th = sp.Symbol("theta_E", positive=True)
    u = th / T
    Cv = 3 * u ** 2 * sp.exp(u) / (sp.exp(u) - 1) ** 2
    out = Result(C_v_over_Nk=Cv, high_T=sp.limit(Cv, T, sp.oo), low_T_form="3(θ/T)² e^{−θ/T}")
    if theta_E is not None and Tv is not None:
        out["value"] = fl(Cv.subs({th: value(theta_E), T: value(Tv)}))
    return out


def debye(theta_D, Tv, N=1):
    """Debye C_v = 9Nk (T/θ)³ ∫₀^{θ/T} x⁴eˣ/(eˣ − 1)² dx (numeric) and the T³ law (12π⁴/5)Nk(T/θ)³."""
    from scipy.integrate import quad
    th, Tt = float(value(theta_D)), float(value(Tv))
    xd = th / Tt
    I, _ = quad(lambda x: x ** 4 * math.exp(x) / (math.exp(x) - 1) ** 2 if x > 0 else 0.0, 0, xd)
    Cv = 9 * (Tt / th) ** 3 * I
    return Result(C_v_over_Nk=fl(Cv), C_v_molar=fl(Cv * 8.314462618), T3_law=fl(12 * math.pi ** 4 / 5 * (Tt / th) ** 3),
                  dulong_petit=3.0)


def ising_1d(J="J", h="h", N=None):
    """1-D Ising chain by transfer matrix: eigenvalues λ±, free energy per spin −kT ln λ₊,
    magnetisation per spin, and Z_N = λ₊ᴺ + λ₋ᴺ (periodic)."""
    Jv, hv = value(J), value(h)
    Tm = sp.Matrix([[sp.exp(beta * (Jv + hv)), sp.exp(-beta * Jv)], [sp.exp(-beta * Jv), sp.exp(beta * (Jv - hv))]])
    lp = sp.exp(beta * Jv) * sp.cosh(beta * hv) + sp.sqrt(sp.exp(2 * beta * Jv) * sp.sinh(beta * hv) ** 2 + sp.exp(-2 * beta * Jv))
    lm = sp.exp(beta * Jv) * sp.cosh(beta * hv) - sp.sqrt(sp.exp(2 * beta * Jv) * sp.sinh(beta * hv) ** 2 + sp.exp(-2 * beta * Jv))
    f = -sp.log(lp) / beta
    M = sp.simplify(-sp.diff(f, hv)) if not isinstance(hv, (int, sp.Integer)) or hv != 0 else 0
    out = Result(transfer_matrix=Tm, lambda_plus=lp, free_energy_per_spin=f, magnetisation=M,
                 zero_field_correlation_length=sp.simplify(-1 / sp.log(sp.tanh(beta * Jv))))
    if N is not None:
        out["Z_N"] = sp.simplify(lp ** value(N) + lm ** value(N))
    return out


def mean_field_ising(z, J=1, h=0, Tv=None):
    """Mean field: m = tanh(β(zJm + h)), T_c = zJ/k; solves m at a temperature (units k = 1)."""
    zz, Jv = float(value(z)), float(value(J))
    Tc = zz * Jv
    out = Result(T_c=fl(Tc), equation="m = tanh((zJm + h)/kT)")
    if Tv is not None:
        from scipy.optimize import brentq
        Tt, hv = float(value(Tv)), float(value(h))
        g = lambda m: m - math.tanh((zz * Jv * m + hv) / Tt)
        m0 = brentq(g, 1e-9, 1) if (Tt < Tc or hv > 0) else 0.0
        out["m"] = fl(m0)
    return out


def random_walk(N, p=0.5, step=1):
    """1-D random walk: mean displacement N(2p − 1)ℓ, variance 4Np(1 − p)ℓ², P(m) binomial."""
    Nn, pp, l = value(N), value(p), value(step)
    return Result(mean=sp.simplify(Nn * (2 * pp - 1) * l), variance=sp.simplify(4 * Nn * pp * (1 - pp) * l ** 2),
                  rms=sp.simplify(sp.sqrt(4 * Nn * pp * (1 - pp)) * l), diffusion="⟨x²⟩ = 2Dt")


def boltzmann_ratio(dE_eV, Tv, g1=1, g2=1):
    """Population ratio N₂/N₁ = (g₂/g₁) e^{−ΔE/kT}."""
    x = float(value(dE_eV)) * const.eV / (const.k_B * float(value(Tv)))
    return Result(ratio=fl(float(value(g2)) / float(value(g1)) * math.exp(-x)))

###############################################################################
# solidstate
###############################################################################
# Solid-state physics and devices: crystal structures (APF, density), Miller planes and
# d-spacings, Bragg diffraction with structure-factor selection rules, reciprocal lattices,
# phonon dispersion, free electrons, the Kronig–Penney model, semiconductors (nᵢ, Fermi
# level, conductivity, Hall effect, p–n junctions), magnetism (Curie, Langevin, Brillouin),
# superconductivity and dielectrics.

_STRUCT = {
    "sc": dict(n=1, cn=6, r=lambda a: a / 2, basis=[(0, 0, 0)]),
    "bcc": dict(n=2, cn=8, r=lambda a: sp.sqrt(3) * a / 4, basis=[(0, 0, 0), (sp.S.Half,) * 3]),
    "fcc": dict(n=4, cn=12, r=lambda a: sp.sqrt(2) * a / 4,
                basis=[(0, 0, 0), (0, sp.S.Half, sp.S.Half), (sp.S.Half, 0, sp.S.Half), (sp.S.Half, sp.S.Half, 0)]),
    "diamond": dict(n=8, cn=4, r=lambda a: sp.sqrt(3) * a / 8,
                    basis=[(0, 0, 0), (0, sp.S.Half, sp.S.Half), (sp.S.Half, 0, sp.S.Half), (sp.S.Half, sp.S.Half, 0)]
                    + [(sp.Rational(1, 4) + p, sp.Rational(1, 4) + q, sp.Rational(1, 4) + r_) for p, q, r_ in
                       [(0, 0, 0), (0, sp.S.Half, sp.S.Half), (sp.S.Half, 0, sp.S.Half), (sp.S.Half, sp.S.Half, 0)]]),
}


def _solidstate_crystal(structure="fcc", a=None, M=None, r=None):
    """Atoms per cell, coordination number, atomic radius ↔ a, packing fraction, density nM/(N_A a³)."""
    if structure == "hcp":
        return Result(atoms_per_cell=6, coordination=12, APF=sp.pi / (3 * sp.sqrt(2)), APF_value=fl(sp.pi / (3 * sp.sqrt(2))),
                      c_over_a=sp.sqrt(sp.Rational(8, 3)))
    st = _STRUCT[structure]
    asym = sp.Symbol("a", positive=True)
    R = st["r"](asym)
    apf = sp.simplify(st["n"] * sp.Rational(4, 3) * sp.pi * R ** 3 / asym ** 3)
    out = Result(atoms_per_cell=st["n"], coordination=st["cn"], radius=R, nearest_neighbour=2 * R, APF=apf, APF_value=fl(apf))
    if r is not None:
        out["a"] = fl(sp.solve(sp.Eq(R, value(r)), asym)[0])
    if a is not None:
        av = value(a)
        out["radius_value"] = fl(R.subs(asym, av))
        if M is not None:
            out["density"] = fl(st["n"] * value(M) / (const.N_A * av ** 3))
    return out


def lattice_constant(structure, density, M):
    """a from the density: a³ = nM/(ρN_A)."""
    n = _STRUCT[structure]["n"]
    return Result(a=fl((n * float(value(M)) / (float(value(density)) * const.N_A)) ** (1 / 3)))


def _solidstate_miller(h, k, l, a=1, b=None, c=None, alpha=90, beta=90, gamma=90, wavelength=None, order=1):
    """Interplanar spacing for any lattice (via the metric tensor), and the Bragg angle."""
    av, bv, cv = value(a), value(b if b is not None else a), value(c if c is not None else a)
    al, be, ga = (value(x) * sp.pi / 180 for x in (alpha, beta, gamma))
    G = sp.Matrix([[av ** 2, av * bv * sp.cos(ga), av * cv * sp.cos(be)],
                   [av * bv * sp.cos(ga), bv ** 2, bv * cv * sp.cos(al)],
                   [av * cv * sp.cos(be), bv * cv * sp.cos(al), cv ** 2]])
    hv = sp.Matrix([h, k, l])
    inv_d2 = sp.simplify((hv.T * G.inv() * hv)[0])
    d = sp.simplify(1 / sp.sqrt(inv_d2))
    out = Result(d=d, d_value=fl(d) if not d.free_symbols else None)
    if wavelength is not None:
        sv = value(order) * value(wavelength) / (2 * d)
        out["theta_deg"] = fl(sp.asin(sv) * 180 / sp.pi) if sv <= 1 else "no reflection (nλ > 2d)"
    return out


def plane_angle(h1, h2):
    """Angle between cubic planes (h₁k₁l₁) and (h₂k₂l₂)."""
    a, b = sp.Matrix(h1), sp.Matrix(h2)
    c = a.dot(b) / sp.sqrt(a.dot(a) * b.dot(b))
    return Result(cos=sp.simplify(c), angle_deg=fl(sp.acos(c) * 180 / sp.pi))


def structure_factor(structure="fcc", hkl=None, f="f", basis=None, max_index=3, wavelength=None, a=None):
    """F_hkl = Σ fⱼ e^{2πi(hxⱼ + kyⱼ + lzⱼ)}: the general expression, and the allowed reflections in
    order of d (with 2θ if λ and a are given)."""
    h, k, l = sp.symbols("h k l", integer=True)
    bas = basis or _STRUCT[structure]["basis"]
    fs = sp.Symbol(f, positive=True) if isinstance(f, str) else f
    F = sum(fs * sp.exp(2 * sp.pi * sp.I * (h * x + k * y + l * z)) for x, y, z in bas)
    if hkl is not None:
        val = sp.simplify(F.subs({h: hkl[0], k: hkl[1], l: hkl[2]}))
        return Result(F=val, allowed=val != 0)
    rows = []
    seen = set()
    for H in range(0, max_index + 1):
        for K in range(0, H + 1):
            for L in range(0, K + 1):
                if H == K == L == 0:
                    continue
                s2 = H * H + K * K + L * L
                val = sp.nsimplify(sp.expand_complex(F.subs({h: H, k: K, l: L})))
                if val != 0 and s2 not in seen:
                    seen.add(s2)
                    row = [f"({H}{K}{L})", s2, val]
                    if wavelength is not None and a is not None:
                        sn = float(value(wavelength)) * math.sqrt(s2) / (2 * float(value(a)))
                        row.append(fl(2 * math.degrees(math.asin(sn))) if sn <= 1 else "—")
                    rows.append(row)
    rows.sort(key=lambda r_: r_[1])
    cols = ["plane", "h²+k²+l²", "F"] + (["2θ (°)"] if wavelength is not None else [])
    return Result(F=sp.simplify(F), reflections=Table(cols, rows))


def bragg(d=None, wavelength=None, theta=None, order=1):
    """nλ = 2d sin θ — solve for whichever is missing."""
    n = value(order)
    if theta is None:
        return Result(theta_deg=fl(sp.asin(n * value(wavelength) / (2 * value(d))) * 180 / sp.pi))
    th = value(theta) * sp.pi / 180
    if d is None:
        return Result(d=fl(n * value(wavelength) / (2 * sp.sin(th))))
    return Result(wavelength=fl(2 * value(d) * sp.sin(th) / n))


def reciprocal_lattice(a1, a2, a3):
    """bᵢ = 2π (aⱼ × aₖ)/(a₁·(a₂ × a₃)), cell volumes."""
    A = [sp.Matrix([value(c) for c in v]) for v in (a1, a2, a3)]
    V = sp.simplify(A[0].dot(A[1].cross(A[2])))
    B = [sp.simplify(2 * sp.pi * A[(i + 1) % 3].cross(A[(i + 2) % 3]) / V) for i in range(3)]
    return Result(b1=list(B[0]), b2=list(B[1]), b3=list(B[2]), V_cell=V,
                  V_BZ=sp.simplify(B[0].dot(B[1].cross(B[2]))))


def phonons(kind="monatomic", C="C", m="m", M=None, a="a", plot=False, show=True, save=None):
    """Lattice dispersion: monatomic ω = 2√(C/m)|sin(ka/2)|; diatomic optical/acoustic branches,
    zone-boundary gap and sound velocity."""
    kk = sp.Symbol("k", real=True)
    Cv, mv, av = value(C), value(m), value(a)
    if kind == "monatomic":
        w = 2 * sp.sqrt(Cv / mv) * sp.Abs(sp.sin(kk * av / 2))
        out = Result(omega=w, omega_max=2 * sp.sqrt(Cv / mv), v_sound=sp.simplify(sp.sqrt(Cv / mv) * av))
        branches = [w]
    else:
        Mv = value(M)
        root = sp.sqrt((1 / mv + 1 / Mv) ** 2 - 4 * sp.sin(kk * av / 2) ** 2 / (mv * Mv))
        wo = sp.sqrt(Cv * ((1 / mv + 1 / Mv) + root))
        wa = sp.sqrt(Cv * ((1 / mv + 1 / Mv) - root))
        out = Result(optical=wo, acoustic=wa, at_boundary=(sp.sqrt(2 * Cv / Mv), sp.sqrt(2 * Cv / mv)),
                     optical_k0=sp.sqrt(2 * Cv * (1 / mv + 1 / Mv)))
        branches = [wa, wo]
    if plot:
        fr = {q: 1 for q in set().union(*(b.free_symbols for b in branches)) - {kk}}
        if kind != "monatomic":
            fr.update({q: 2 for q in Mv.free_symbols} if isinstance(Mv, sp.Basic) and Mv.free_symbols else {})
        ks = np.linspace(-math.pi, math.pi, 400)
        ys = [sp.lambdify(kk, b.subs(fr), "numpy")(ks) * np.ones_like(ks) for b in branches]
        plot_xy(ks, ys, labels=["acoustic", "optical"][: len(ys)] if len(ys) > 1 else None, xlabel="ka",
                ylabel="ω", title=f"{kind.capitalize()} chain dispersion", show=show, save=save)
    return out


def kronig_penney(P, plot=False, show=True, save=None, alpha_max=4 * math.pi):
    """Kronig–Penney (δ-function limit): cos ka = P sin(αa)/(αa) + cos αa. Allowed bands where
    |RHS| ≤ 1; band edges in αa and energies in units of ħ²/(2ma²)."""
    Pv = float(value(P))
    xs = np.linspace(1e-6, alpha_max, 200000)
    f = Pv * np.sin(xs) / xs + np.cos(xs)
    ok = np.abs(f) <= 1
    edges = np.where(np.diff(ok.astype(int)) != 0)[0]
    bounds = list(xs[edges])
    if ok[0]:
        bounds = [0.0] + bounds
    rows = []
    for i in range(0, len(bounds) - 1, 2):
        lo, hi = bounds[i], bounds[i + 1]
        rows.append([i // 2 + 1, fl(lo, 5), fl(hi, 5), fl(lo ** 2, 5), fl(hi ** 2, 5)])
    if plot:
        plt = _plt()
        fig, ax = plt.subplots(figsize=(7, 4))
        ax.plot(xs, f, color=ACCENT, lw=2)
        ax.axhspan(-1, 1, color="#cfe2fb", alpha=0.5)
        ax.set_xlabel("αa")
        ax.set_ylabel("P sin(αa)/(αa) + cos(αa)")
        ax.set_ylim(-2, max(3, Pv + 1.5))
        _style(ax)
        _finish(fig, ax, f"Kronig–Penney, P = {Pv:g}", "shaded band: |cos ka| ≤ 1 (allowed)", show, save)
    return Result(bands=Table(["band", "αa from", "αa to", "E from", "E to"], rows),
                  note="E in units of ħ²/(2ma²); gaps between successive bands")


def semiconductor(Eg=1.12, Tv=300, me=1.08, mh=0.56, Nd=0, Na=0, mu_n=None, mu_p=None):
    """Effective densities of states N_c, N_v, intrinsic nᵢ, Fermi level, carrier densities
    (complete ionisation), conductivity (effective masses in units of mₑ, densities in m⁻³)."""
    Tt, eg = float(value(Tv)), float(value(Eg))
    kT = const.k_B * Tt
    Nc = 2 * (2 * math.pi * float(value(me)) * const.m_e * kT / const.h ** 2) ** 1.5
    Nv = 2 * (2 * math.pi * float(value(mh)) * const.m_e * kT / const.h ** 2) ** 1.5
    ni = math.sqrt(Nc * Nv) * math.exp(-eg * const.eV / (2 * kT))
    Ei_mid = 0.75 * kT * math.log(float(value(mh)) / float(value(me))) / const.eV
    nd, na = float(value(Nd)), float(value(Na))
    net = nd - na
    n = net / 2 + math.sqrt((net / 2) ** 2 + ni ** 2)
    p = ni ** 2 / n
    EF_minus_Ei = kT * math.log(n / ni) / const.eV
    out = Result(N_c=fl(Nc), N_v=fl(Nv), n_i=fl(ni), Ei_above_midgap_eV=fl(Ei_mid), n=fl(n), p=fl(p),
                 EF_minus_Ei_eV=fl(EF_minus_Ei), type="n" if n > p * 1.0001 else "p" if p > n * 1.0001 else "intrinsic")
    if mu_n is not None:
        sig = const.e * (n * float(value(mu_n)) + p * float(value(mu_p)))
        out.update(conductivity=fl(sig), resistivity=fl(1 / sig))
    return out


def hall(I, B, V_H, thickness, width=None, sigma=None, V=None, length=None):
    """Hall coefficient R_H = V_H t/(IB), carrier density 1/(|R_H| e), sign → carrier type, mobility."""
    RH = float(value(V_H)) * float(value(thickness)) / (float(value(I)) * float(value(B)))
    out = Result(R_H=fl(RH), carrier_density=fl(1 / (abs(RH) * const.e)), carriers="holes" if RH > 0 else "electrons")
    if sigma is not None:
        out["mobility"] = fl(abs(RH) * float(value(sigma)))
    return out


def pn_junction(Na, Nd, Tv=300, ni="1.5e16", eps_r=11.7, V=0, Is=None, A=None):
    """Abrupt p–n junction: built-in potential, depletion widths, peak field, junction capacitance
    (densities in m⁻³, V reverse-negative/forward-positive)."""
    na, nd, nn = (float(value(q)) for q in (Na, Nd, ni))
    kT_q = const.k_B * float(value(Tv)) / const.e
    Vbi = kT_q * math.log(na * nd / nn ** 2)
    eps = float(value(eps_r)) * const.eps0
    Vt = Vbi - float(value(V))
    W = math.sqrt(2 * eps * Vt / const.e * (1 / na + 1 / nd))
    xn, xp = W * na / (na + nd), W * nd / (na + nd)
    out = Result(V_bi=fl(Vbi), W=fl(W), x_n=fl(xn), x_p=fl(xp), E_max=fl(const.e * nd * xn / eps), C_per_area=fl(eps / W))
    if A is not None:
        out["C_j"] = fl(eps * float(value(A)) / W)
    if Is is not None:
        out["I"] = fl(float(value(Is)) * (math.exp(float(value(V)) / kT_q) - 1))
    return out


def langevin(mu, B, Tv, N=None, J=None, g=2):
    """Paramagnetism: Langevin L(x) = coth x − 1/x (classical) or Brillouin B_J (quantum),
    x = μB/kT; low-field Curie constant."""
    x = float(value(mu)) * float(value(B)) / (const.k_B * float(value(Tv)))
    out = Result(x=fl(x), langevin=fl(1 / math.tanh(x) - 1 / x) if x else 0.0)
    if J is not None:
        Jv = float(value(J))
        y = float(value(g)) * Jv * x / 1   # x here with μ = μ_B
        BJ = (2 * Jv + 1) / (2 * Jv) / math.tanh((2 * Jv + 1) * y / (2 * Jv)) - 1 / (2 * Jv) / math.tanh(y / (2 * Jv))
        out["brillouin"] = fl(BJ)
    if N is not None:
        Nn = float(value(N))
        out["M"] = fl(Nn * float(value(mu)) * out["langevin"])
        out["curie_constant"] = fl(const.mu0 * Nn * float(value(mu)) ** 2 / (3 * const.k_B))
    return out


def curie_weiss(C, theta, Tv):
    """χ = C/(T − θ) (ferromagnet above T_c; θ < 0 for antiferromagnets)."""
    return Result(chi=fl(value(C) / (value(Tv) - value(theta))))


def superconductor(Tc, Hc0=None, Tv=None, lambda0=None, V=None, M1=None, M2=None, alpha=0.5):
    """Critical field H_c(T) = H_c0(1 − (T/T_c)²), BCS gap 2Δ = 3.52 kT_c, penetration depth
    λ(T) = λ₀/√(1 − (T/T_c)⁴), Josephson f = 2eV/h, isotope effect T_c ∝ M^{−α}."""
    Tc_ = float(value(Tc))
    out = Result(gap_2Delta_eV=fl(3.52 * const.k_B * Tc_ / const.eV))
    if Hc0 is not None and Tv is not None:
        out["H_c"] = fl(float(value(Hc0)) * (1 - (float(value(Tv)) / Tc_) ** 2))
    if lambda0 is not None and Tv is not None:
        out["lambda"] = fl(float(value(lambda0)) / math.sqrt(1 - (float(value(Tv)) / Tc_) ** 4))
    if V is not None:
        out["josephson_f"] = fl(2 * const.e * float(value(V)) / const.h)
    if M1 is not None:
        out["Tc_new"] = fl(Tc_ * (float(value(M1)) / float(value(M2))) ** float(value(alpha)))
    return out


def clausius_mossotti(eps_r=None, N=None, alpha=None):
    """(ε_r − 1)/(ε_r + 2) = Nα/(3ε₀): polarisability from ε_r or ε_r from Nα."""
    Nn = float(value(N))
    if alpha is None:
        e = float(value(eps_r))
        return Result(alpha=fl(3 * const.eps0 / Nn * (e - 1) / (e + 2)))
    x = Nn * float(value(alpha)) / (3 * const.eps0)
    return Result(eps_r=fl((1 + 2 * x) / (1 - x)))


def moseley(Z, line="K_alpha"):
    """Moseley's law: Kα frequency f = (3/4) R c (Z − 1)²."""
    Zv = float(value(Z))
    f = 0.75 * 1.0973731568e7 * const.c * (Zv - 1) ** 2
    return Result(f=fl(f), wavelength=fl(const.c / f), energy_keV=fl(const.h * f / const.eV / 1000))

###############################################################################
# optics
###############################################################################
# Optics, lasers and fibres: interference (Young, thin films, Newton's rings, Michelson),
# diffraction (single slit, double slit, grating, resolving power), polarisation (Malus,
# Brewster, wave plates), geometrical optics (thin lenses, lensmaker, mirrors, ray-transfer
# matrices), lasers (Einstein coefficients, Boltzmann populations, threshold gain, cavity
# modes, coherence) and optical fibres (NA, V-number, modes, attenuation, dispersion).

def _optics_f(v):
    return float(value(v))


# --------------------------------------------------------------------------- interference

def young(d, D, wavelength, n=None, plot=False, show=True, save=None):
    """Double slit: fringe width β = λD/d, position of the nth bright/dark fringe, I ∝ cos²(πdy/λD)."""
    d_, D_, lam = _optics_f(d), _optics_f(D), _optics_f(wavelength)
    beta = lam * D_ / d_
    out = Result(fringe_width=fl(beta), angular_width=fl(lam / d_))
    if n is not None:
        out.update(bright_y=fl(int(n) * beta), dark_y=fl((int(n) - 0.5) * beta))
    if plot:
        ys = np.linspace(-4 * beta, 4 * beta, 800)
        plot_xy(ys * 1e3, [np.cos(np.pi * d_ * ys / (lam * D_)) ** 2], xlabel="y (mm)", ylabel="I / I₀",
                title="Young's double slit", show=show, save=save)
    return out


def thin_film(n_film, wavelength=None, t=None, theta_r=0, n_above=1, n_below=None, reflected=True, order=1):
    """Thin-film interference: path difference 2nt cos r (+λ/2 per hard reflection). Gives the condition,
    the minimum thickness for constructive/destructive reflection, or the reinforced wavelengths for t."""
    nf = _optics_f(n_film)
    nb = _optics_f(n_below) if n_below is not None else 1.0
    na = _optics_f(n_above)
    flips = (nf > na) + (nb > nf)
    shift = (flips % 2) * 0.5      # extra half wave between the two reflected beams
    cr = math.cos(math.radians(_optics_f(theta_r)))
    out = Result(phase_flips=int(flips), relative_half_wave=bool(shift))
    if wavelength is not None and t is None:
        lam = _optics_f(wavelength)
        bright = [(m + shift) * lam / (2 * nf * cr) for m in range(0, 3)]
        dark = [(m + 0.5 - shift) * lam / (2 * nf * cr) for m in range(0, 3)]
        bright = [b for b in bright if b > 0][:2]
        dark = [d for d in dark if d > 0][:2]
        if not reflected:
            bright, dark = dark, bright
        out.update(t_constructive=[fl(b) for b in bright], t_destructive=[fl(d) for d in dark])
    if t is not None:
        tt = _optics_f(t)
        opd = 2 * nf * tt * cr
        lams = [opd / (m + shift) for m in range(1 if shift == 0 else 0, 8) if (m + shift) > 0]
        out["reinforced_wavelengths"] = [fl(lv) for lv in lams if 380e-9 <= lv <= 750e-9] or [fl(lv) for lv in lams[:3]]
    return out


def antireflection(n_substrate, wavelength, n_outside=1):
    """Quarter-wave AR coating: n = √(n₀ n_s), t = λ/(4n)."""
    n = math.sqrt(_optics_f(n_outside) * _optics_f(n_substrate))
    return Result(n_coating=fl(n), thickness=fl(_optics_f(wavelength) / (4 * n)))


def newton_rings(R=None, wavelength=None, n=None, mu=1, D_n=None, D_np=None, p=None, dark=True):
    """Newton's rings: r_n² = nλR/μ (dark) or (n − ½)λR/μ (bright); λ = (D²_{n+p} − D²_n)/(4pR)."""
    out = Result()
    if D_n is not None:
        lam = (_optics_f(D_np) ** 2 - _optics_f(D_n) ** 2) / (4 * int(p) * _optics_f(R))
        out["wavelength"] = fl(lam * _optics_f(mu))
        return out
    r2 = (int(n) if dark else int(n) - 0.5) * _optics_f(wavelength) * _optics_f(R) / _optics_f(mu)
    out.update(radius=fl(math.sqrt(r2)), diameter=fl(2 * math.sqrt(r2)))
    return out


def michelson(N=None, d=None, wavelength=None, n=None, t=None):
    """Michelson: 2d = Nλ; inserting a plate of index n, thickness t shifts 2(n − 1)t/λ fringes."""
    out = Result()
    if N is not None and d is not None:
        out["wavelength"] = fl(2 * _optics_f(d) / _optics_f(N))
    if N is not None and wavelength is not None and n is None:
        out["mirror_shift"] = fl(_optics_f(N) * _optics_f(wavelength) / 2)
    if n is not None:
        if t is not None:
            out["fringes"] = fl(2 * (_optics_f(n) - 1) * _optics_f(t) / _optics_f(wavelength))
        else:
            out["thickness"] = fl(_optics_f(N) * _optics_f(wavelength) / (2 * (_optics_f(n) - 1)))
    return out


# --------------------------------------------------------------------------- diffraction

def single_slit(a, wavelength, D=None, plot=False, show=True, save=None):
    """Fraunhofer single slit: minima a sin θ = mλ, I = I₀(sin β/β)², secondary maxima from tan β = β."""
    a_, lam = _optics_f(a), _optics_f(wavelength)
    xx = sp.Symbol("x")
    # tan β = β  ⇔  sin β − β cos β = 0 (no poles), solved with the maths core's Newton–Raphson
    maxima = [float(sf.numerical.newton_raphson(sp.sin(xx) - xx * sp.cos(xx), (k + 0.5) * math.pi - 0.1).root)
              for k in range(1, 4)]
    rel = [(math.sin(x) / x) ** 2 for x in maxima]
    out = Result(first_min_deg=fl(math.degrees(math.asin(lam / a_))) if lam < a_ else None,
                 secondary_maxima_beta=[fl(x, 5) for x in maxima], relative_intensities=[fl(r_, 4) for r_ in rel])
    if D is not None:
        out["central_width"] = fl(2 * lam * _optics_f(D) / a_)
    if plot:
        th = np.linspace(-3 * lam / a_, 3 * lam / a_, 2000)
        be = np.pi * a_ * np.sin(th) / lam
        plot_xy(np.degrees(th), [np.sinc(be / np.pi) ** 2], xlabel="θ (degrees)", ylabel="I / I₀",
                title="Single-slit diffraction", show=show, save=save)
    return out


def double_slit(a, d, wavelength, plot=False, show=True, save=None):
    """Double slit with finite width: I = I₀ cos²(πd sinθ/λ)(sin β/β)², missing orders where d/a is an integer."""
    a_, d_, lam = _optics_f(a), _optics_f(d), _optics_f(wavelength)
    ratio = d_ / a_
    missing = [int(round(ratio * k)) for k in range(1, 4)] if abs(ratio - round(ratio)) < 1e-9 else []
    out = Result(d_over_a=fl(ratio), missing_orders=missing, fringes_in_central_max=int(2 * ratio - 1) if missing else None)
    if plot:
        th = np.linspace(-2.2 * lam / a_, 2.2 * lam / a_, 4000)
        be = np.pi * a_ * np.sin(th) / lam
        al = np.pi * d_ * np.sin(th) / lam
        plot_xy(np.degrees(th), [np.cos(al) ** 2 * np.sinc(be / np.pi) ** 2, np.sinc(be / np.pi) ** 2],
                labels=["double slit", "envelope"], xlabel="θ (degrees)", ylabel="I / I₀",
                title="Double slit with diffraction", show=show, save=save, styles=[{}, {"linestyle": "--", "linewidth": 1.2}])
    return out


def grating(lines_per_m=None, d=None, wavelength=None, order=1, N=None, theta=None):
    """Diffraction grating d sin θ = nλ: angle, maximum order, resolving power nN, dispersion."""
    dd = _optics_f(d) if d is not None else 1 / _optics_f(lines_per_m)
    out = Result(d=fl(dd))
    if wavelength is not None:
        lam = _optics_f(wavelength)
        s = int(order) * lam / dd
        out.update(theta_deg=fl(math.degrees(math.asin(s))) if s <= 1 else "order not visible",
                   max_order=int(dd / lam), dispersion_rad_per_m=fl(int(order) / (dd * math.sqrt(max(1e-12, 1 - min(s, 1) ** 2)))))
        if N is not None:
            out.update(resolving_power=int(order) * int(_optics_f(N)), min_dlambda=fl(lam / (int(order) * _optics_f(N))))
    if theta is not None:
        out["wavelength"] = fl(dd * math.sin(math.radians(_optics_f(theta))) / int(order))
    return out


def resolving_power(D=None, wavelength=None, kind="telescope", NA=None):
    """Rayleigh criterion: telescope θ = 1.22λ/D; microscope d = 0.61λ/NA."""
    lam = _optics_f(wavelength)
    if kind == "telescope":
        return Result(theta_min_rad=fl(1.22 * lam / _optics_f(D)))
    return Result(d_min=fl(0.61 * lam / _optics_f(NA)))


# --------------------------------------------------------------------------- polarisation

def malus(I0, theta, polarizers=None):
    """I = I₀ cos²θ (or through a sequence of polariser angles, unpolarised light halved first)."""
    if polarizers:
        I = _optics_f(I0) / 2
        prev = _optics_f(polarizers[0])
        for a in polarizers[1:]:
            I *= math.cos(math.radians(_optics_f(a) - prev)) ** 2
            prev = _optics_f(a)
        return Result(I=fl(I))
    return Result(I=fl(_optics_f(I0) * math.cos(math.radians(_optics_f(theta))) ** 2))


def brewster(n1, n2):
    """tan θ_B = n₂/n₁; reflected and refracted rays perpendicular."""
    th = math.degrees(math.atan(_optics_f(n2) / _optics_f(n1)))
    return Result(theta_B_deg=fl(th), refraction_deg=fl(90 - th))


def wave_plate(wavelength, n_o, n_e, kind="quarter"):
    """Minimum thickness of a quarter/half wave plate: t = λ/(4|n_o − n_e|) or λ/(2|…|)."""
    dn = abs(_optics_f(n_o) - _optics_f(n_e))
    k = 4 if kind == "quarter" else 2
    return Result(thickness=fl(_optics_f(wavelength) / (k * dn)))


def specific_rotation(theta_deg, l_dm, c_g_per_cc):
    """[α] = θ/(l c) (l in decimetres, c in g/cm³)."""
    return Result(specific_rotation=fl(_optics_f(theta_deg) / (_optics_f(l_dm) * _optics_f(c_g_per_cc))))


# --------------------------------------------------------------------------- geometrical optics

def thin_lens(f=None, u=None, v=None, h=None):
    """1/v − 1/u = 1/f (Cartesian sign convention); magnification v/u."""
    fs, us, vs = sp.symbols("f u v")
    eq = sp.Eq(1 / vs - 1 / us, 1 / fs)
    known = {s_: value(x_) for s_, x_ in ((fs, f), (us, u), (vs, v)) if x_ is not None}
    unknown = [s_ for s_ in (fs, us, vs) if s_ not in known][0]
    sol = sp.solve(eq.subs(known), unknown)[0]
    vals = {**known, unknown: sol}
    mag = vals[vs] / vals[us]
    out = Result(**{unknown.name: fl(sol)}, magnification=fl(mag),
                 image="real" if vals[vs] > 0 else "virtual", orientation="inverted" if mag < 0 else "erect")
    if h is not None:
        out["image_height"] = fl(mag * value(h))
    return out


def mirror(f=None, u=None, v=None):
    """1/v + 1/u = 1/f (Cartesian), magnification −v/u."""
    fs, us, vs = sp.symbols("f u v")
    eq = sp.Eq(1 / vs + 1 / us, 1 / fs)
    known = {s_: value(x_) for s_, x_ in ((fs, f), (us, u), (vs, v)) if x_ is not None}
    unknown = [s_ for s_ in (fs, us, vs) if s_ not in known][0]
    sol = sp.solve(eq.subs(known), unknown)[0]
    vals = {**known, unknown: sol}
    return Result(**{unknown.name: fl(sol)}, magnification=fl(-vals[vs] / vals[us]))


def lensmaker(n, R1, R2, n_medium=1):
    """1/f = (n/n_m − 1)(1/R₁ − 1/R₂)."""
    P = (_optics_f(n) / _optics_f(n_medium) - 1) * (1 / _optics_f(R1) - 1 / _optics_f(R2))
    return Result(f=fl(1 / P), power_dioptre=fl(P))


def lens_combination(f1, f2, d=0):
    """Two thin lenses: 1/F = 1/f₁ + 1/f₂ − d/(f₁f₂)."""
    a, b, dd = _optics_f(f1), _optics_f(f2), _optics_f(d)
    P = 1 / a + 1 / b - dd / (a * b)
    return Result(F=fl(1 / P), power=fl(P))


def ray_matrix(elements, ray=None):
    """Ray-transfer (ABCD) matrices multiplied right-to-left: ('T', d) translation, ('L', f) thin lens,
    ('R', R, n1, n2) refraction at a sphere, ('M', R) mirror."""
    M = sp.eye(2)
    for el in elements:
        kind = el[0]
        if kind == "T":
            E = sp.Matrix([[1, value(el[1])], [0, 1]])
        elif kind == "L":
            E = sp.Matrix([[1, 0], [-1 / value(el[1]), 1]])
        elif kind == "R":
            R_, n1, n2 = (value(q) for q in el[1:])
            E = sp.Matrix([[1, 0], [(n1 - n2) / (n2 * R_), n1 / n2]])
        elif kind == "M":
            E = sp.Matrix([[1, 0], [-2 / value(el[1]), 1]])
        else:
            raise ValueError(kind)
        M = E * M
    out = Result(M=M.applyfunc(sp.nsimplify), det=sp.nsimplify(M.det()))
    if M[1, 0] != 0:
        out["effective_focal_length"] = fl(-1 / M[1, 0])
    if ray is not None:
        out["ray_out"] = list(M * sp.Matrix([value(c) for c in ray]))
    return out


# --------------------------------------------------------------------------- lasers

def einstein_coefficients(wavelength=None, f=None, A21=None, n=1):
    """A₂₁/B₂₁ = 8πhν³n³/c³; B₁₂ = B₂₁ for equal degeneracies; ratio of spontaneous to stimulated
    emission at a temperature via kT."""
    nu = _optics_f(f) if f is not None else const.c / _optics_f(wavelength)
    ratio = 8 * math.pi * const.h * nu ** 3 * _optics_f(n) ** 3 / const.c ** 3
    out = Result(A_over_B=fl(ratio))
    if A21 is not None:
        out["B21"] = fl(_optics_f(A21) / ratio)
        out["lifetime"] = fl(1 / _optics_f(A21))
    return out


def spontaneous_vs_stimulated(wavelength, T):
    """R = A/(Bρ) = e^{hν/kT} − 1."""
    x = const.h * const.c / (_optics_f(wavelength) * const.k_B * _optics_f(T))
    return Result(ratio=fl(math.exp(x) - 1))


def population(dE_eV=None, wavelength=None, T=300, g1=1, g2=1):
    """Boltzmann population ratio N₂/N₁ = (g₂/g₁) e^{−ΔE/kT} (thermal equilibrium: no inversion)."""
    dE = _optics_f(dE_eV) * const.eV if dE_eV is not None else const.h * const.c / _optics_f(wavelength)
    return Result(ratio=fl(_optics_f(g2) / _optics_f(g1) * math.exp(-dE / (const.k_B * _optics_f(T)))))


def laser_threshold(L, R1, R2, alpha=0):
    """Threshold gain γ_th = α + (1/2L) ln(1/(R₁R₂))."""
    g = _optics_f(alpha) + math.log(1 / (_optics_f(R1) * _optics_f(R2))) / (2 * _optics_f(L))
    return Result(gain_threshold=fl(g))


def cavity_modes(L, wavelength=None, n=1, linewidth=None):
    """Longitudinal mode spacing Δν = c/(2nL), mode number, modes inside a gain linewidth."""
    dnu = const.c / (2 * _optics_f(n) * _optics_f(L))
    out = Result(mode_spacing=fl(dnu))
    if wavelength is not None:
        out["mode_number"] = int(round(2 * _optics_f(n) * _optics_f(L) / _optics_f(wavelength)))
    if linewidth is not None:
        out["modes_in_linewidth"] = int(_optics_f(linewidth) // dnu) + 1
    return out


def coherence(wavelength, dlambda=None, dnu=None):
    """Coherence length λ²/Δλ (= c/Δν) and time."""
    lam = _optics_f(wavelength)
    Lc = lam ** 2 / _optics_f(dlambda) if dlambda is not None else const.c / _optics_f(dnu)
    return Result(coherence_length=fl(Lc), coherence_time=fl(Lc / const.c))


def gaussian_beam(w0, wavelength, z=None):
    """Rayleigh range z_R = πw₀²/λ, divergence λ/(πw₀), w(z), R(z)."""
    w, lam = _optics_f(w0), _optics_f(wavelength)
    zR = math.pi * w * w / lam
    out = Result(z_R=fl(zR), divergence_rad=fl(lam / (math.pi * w)))
    if z is not None:
        zz = _optics_f(z)
        out.update(w_z=fl(w * math.sqrt(1 + (zz / zR) ** 2)), R_z=fl(zz * (1 + (zR / zz) ** 2)) if zz else math.inf)
    return out


# --------------------------------------------------------------------------- fibres

def fiber(n1, n2, a=None, wavelength=None, n0=1, L=None):
    """Step-index fibre: NA, acceptance angle, Δ, V-number, number of modes ≈ V²/2, single-mode cut-off
    wavelength, intermodal dispersion over a length L."""
    n1_, n2_ = _optics_f(n1), _optics_f(n2)
    NA = math.sqrt(n1_ ** 2 - n2_ ** 2)
    D = (n1_ ** 2 - n2_ ** 2) / (2 * n1_ ** 2)
    out = Result(NA=fl(NA), acceptance_deg=fl(math.degrees(math.asin(NA / _optics_f(n0)))), Delta=fl(D),
                 critical_deg=fl(math.degrees(math.asin(n2_ / n1_))))
    if a is not None and wavelength is not None:
        V = 2 * math.pi * _optics_f(a) / _optics_f(wavelength) * NA
        out.update(V=fl(V), modes=max(1, int(V * V / 2)), single_mode=V < 2.405,
                   cutoff_wavelength=fl(2 * math.pi * _optics_f(a) * NA / 2.405))
    if L is not None:
        out["intermodal_delay"] = fl(_optics_f(L) * n1_ * D / const.c)
    return out


def attenuation(P_in=None, P_out=None, L_km=None, alpha_dB_km=None):
    """Loss in dB: 10 log(P_in/P_out); α = loss/L; or P_out from α and L."""
    if alpha_dB_km is not None:
        Pout = _optics_f(P_in) * 10 ** (-_optics_f(alpha_dB_km) * _optics_f(L_km) / 10)
        return Result(P_out=fl(Pout), loss_dB=fl(_optics_f(alpha_dB_km) * _optics_f(L_km)))
    loss = 10 * math.log10(_optics_f(P_in) / _optics_f(P_out))
    out = Result(loss_dB=fl(loss))
    if L_km is not None:
        out["alpha_dB_per_km"] = fl(loss / _optics_f(L_km))
    return out


def link_budget(P_tx_dBm, sensitivity_dBm, L_km, alpha_dB_km, connectors=0, splices=0, conn_loss=0.5,
                splice_loss=0.1, margin=3):
    """Optical power budget: total loss vs available margin."""
    loss = _optics_f(L_km) * _optics_f(alpha_dB_km) + connectors * _optics_f(conn_loss) + splices * _optics_f(splice_loss)
    avail = _optics_f(P_tx_dBm) - _optics_f(sensitivity_dBm)
    return Result(total_loss_dB=fl(loss), available_dB=fl(avail), spare_dB=fl(avail - loss - _optics_f(margin)),
                  ok=avail - loss >= _optics_f(margin))

###############################################################################
# atomic
###############################################################################
# Atomic, molecular and nuclear physics: Bohr model and spectral series, quantum defects,
# Landé g and Zeeman patterns, LS term symbols with Hund's rules, fine structure, molecular
# rotation–vibration spectra, radioactive decay and Bateman chains (lovebomb ODE systems),
# the semi-empirical mass formula, Q-values and thresholds, nuclear radii.

RYD = 1.0973731568160e7
U_MEV = 931.49410242
_MASS_U = {  # atomic masses (u)
    "n": 1.00866491595, "H1": 1.00782503223, "p": 1.007276466621, "H2": 2.01410177812, "H3": 3.0160492779,
    "He3": 3.0160293201, "He4": 4.00260325413, "Li6": 6.0151228874, "Li7": 7.0160034366, "Be7": 7.016928717,
    "Be8": 8.005305102, "Be9": 9.012183065, "B10": 10.01293695, "B11": 11.00930536, "C12": 12.0, "C13": 13.00335483507,
    "C14": 14.0032419884, "N14": 14.00307400443, "N15": 15.00010889888, "O16": 15.99491461957, "O17": 16.99913175650,
    "O18": 17.99915961286, "F19": 18.99840316273, "Na23": 22.9897692820, "Al27": 26.98153853, "P30": 29.97831375,
    "Si30": 29.97377014, "Fe56": 55.93493633, "Co60": 59.93381554, "Ni60": 59.93078588, "Kr92": 91.926173094,
    "Sr90": 89.90772787, "Ba141": 140.914403, "U235": 235.0439301, "U238": 238.0507884, "Th234": 234.0436014,
    "Ra226": 226.0254103, "Rn222": 222.0175782, "Pb206": 205.9744657, "Po210": 209.9828736, "Xe140": 139.9216458,
}
_ME_U = 0.000548579909065


def bohr(n=1, Z=1, reduced=False, M=None):
    """Bohr model: rₙ = a₀n²/Z, Eₙ = −13.6 Z²/n² eV, vₙ, orbital period (reduced-mass correction optional)."""
    nn, Zv = int(n), float(value(Z))
    mu = 1.0
    if reduced and M is not None:
        Mm = float(value(M))
        mu = Mm / (Mm + const.m_e)
    a0 = 5.29177210903e-11 / mu
    E = -13.605693122994 * mu * Zv ** 2 / nn ** 2
    v = 2.18769126364e6 * Zv / nn
    r = a0 * nn ** 2 / Zv
    return Result(r=fl(r), E_eV=fl(E), v=fl(v), period=fl(2 * math.pi * r / v), ionisation_eV=fl(-E))


def spectral_line(n1, n2, Z=1, R=RYD):
    """1/λ = RZ²(1/n₁² − 1/n₂²) with the series name."""
    a, b = int(n1), int(n2)
    inv = float(value(R)) * float(value(Z)) ** 2 * (1 / a ** 2 - 1 / b ** 2)
    names = {1: "Lyman", 2: "Balmer", 3: "Paschen", 4: "Brackett", 5: "Pfund"}
    return Result(series=names.get(a, f"n₁={a}"), wavenumber=fl(inv), wavelength=fl(1 / inv),
                  energy_eV=fl(const.h * const.c * inv / const.eV), series_limit=fl(a ** 2 / (float(value(R)) * float(value(Z)) ** 2)))


def series_table(n1=2, count=5, Z=1):
    """First lines of a spectral series."""
    rows = [[f"{n2}→{n1}", fl(spectral_line(n1, n2, Z).wavelength * 1e9, 6)] for n2 in range(n1 + 1, n1 + 1 + count)]
    return Table(["transition", "λ (nm)"], rows, title=spectral_line(n1, n1 + 1, Z).series + " series")


def quantum_defect(n, delta, Z_core=1):
    """Alkali levels Eₙₗ = −13.6 Z²/(n − δₗ)² eV."""
    return Result(E_eV=fl(-13.605693 * float(value(Z_core)) ** 2 / (int(n) - float(value(delta))) ** 2),
                  n_star=fl(int(n) - float(value(delta))))


def lande_g(L, S, J):
    """g_J = 1 + [J(J+1) + S(S+1) − L(L+1)] / [2J(J+1)]."""
    L_, S_, J_ = (sp.nsimplify(value(v)) for v in (L, S, J))
    return sp.simplify(1 + (J_ * (J_ + 1) + S_ * (S_ + 1) - L_ * (L_ + 1)) / (2 * J_ * (J_ + 1)))


def zeeman(upper, lower, B=None):
    """Anomalous Zeeman pattern for a transition between (L, S, J) levels: sublevel shifts g m_J μ_B B,
    allowed Δm_J = 0, ±1 components in units of μ_B B."""
    gu, gl = lande_g(*upper), lande_g(*lower)
    Ju, Jl = sp.nsimplify(value(upper[2])), sp.nsimplify(value(lower[2]))
    mus = [Ju - k for k in range(int(2 * Ju + 1))]
    mls = [Jl - k for k in range(int(2 * Jl + 1))]
    comps = sorted({sp.nsimplify(gu * mu - gl * ml) for mu in mus for ml in mls if abs(mu - ml) <= 1})
    out = Result(g_upper=gu, g_lower=gl, components_muB=comps, count=len(comps),
                 normal=gu == gl)
    if B is not None:
        muB = 9.2740100783e-24
        out["unit_shift_eV"] = fl(muB * float(value(B)) / const.eV)
    return out


_L_LETTER = "SPDFGHIK"


def term_symbols(config):
    """LS terms of an open subshell like 'p2', 'd3' (Pauli-allowed microstates), with the ground term
    from Hund's rules."""
    lchar, ne = config[0], int(config[1:])
    l = "spdfg".index(lchar)
    orbitals = [(ml, ms) for ml in range(l, -l - 1, -1) for ms in (sp.S.Half, -sp.S.Half)]
    micro = {}
    for combo in itertools.combinations(orbitals, ne):
        ML = sum(o[0] for o in combo)
        MS = sum(o[1] for o in combo)
        micro[(ML, MS)] = micro.get((ML, MS), 0) + 1
    terms = []
    while any(v > 0 for v in micro.values()):
        ML = max(k[0] for k, v in micro.items() if v > 0)
        MS = max(k[1] for k, v in micro.items() if v > 0 and k[0] == ML)
        terms.append((ML, MS))
        for a in range(-ML, ML + 1):
            s_ = -MS
            while s_ <= MS:
                micro[(a, s_)] -= 1
                s_ += 1
    names = []
    for L, S in terms:
        Js = [abs(L - S) + k for k in range(int(L + S - abs(L - S)) + 1)]
        names.append([f"{int(2 * S + 1)}{_L_LETTER[L]}", ", ".join(str(j) for j in Js)])
    # Hund: max S, then max L, then J = |L−S| (less than half filled) or L+S
    Lg, Sg = max(terms, key=lambda q: (q[1], q[0]))
    half = 2 * l + 1
    Jg = abs(Lg - Sg) if ne < half else Lg + Sg
    ground = f"{int(2 * Sg + 1)}{_L_LETTER[Lg]}{sp.nsimplify(Jg)}"
    return Result(terms=Table(["term", "J values"], names), ground=ground, microstates=math.comb(len(orbitals), ne))


def fine_structure(n, l, Z=1):
    """Hydrogen fine structure ΔE between j = l ± ½: α²Z⁴ 13.6 eV / (n³ l(l+1))."""
    nn, ll = int(n), int(l)
    if ll == 0:
        return Result(splitting_eV=0.0)
    alpha = 7.2973525693e-3
    dE = alpha ** 2 * float(value(Z)) ** 4 * 13.605693 / (nn ** 3 * ll * (ll + 1))
    return Result(splitting_eV=fl(dE))


# --------------------------------------------------------------------------- molecules

def rotational(B=None, m1=None, m2=None, r=None, J_max=5, wavenumber_lines=None):
    """Rigid rotor: B = h/(8π²cI) (cm⁻¹), F(J) = BJ(J+1), lines 2B(J+1), bond length from B."""
    out = Result()
    if B is None:
        mu = float(value(m1)) * float(value(m2)) / (float(value(m1)) + float(value(m2))) * 1.66053906660e-27
        I = mu * float(value(r)) ** 2
        Bv = const.h / (8 * math.pi ** 2 * const.c * I) / 100
        out.update(I=fl(I), mu=fl(mu))
    else:
        Bv = float(value(B))
        if m1 is not None:
            mu = float(value(m1)) * float(value(m2)) / (float(value(m1)) + float(value(m2))) * 1.66053906660e-27
            I = const.h / (8 * math.pi ** 2 * const.c * Bv * 100)
            out.update(I=fl(I), bond_length=fl(math.sqrt(I / mu)))
    out["B_cm"] = fl(Bv)
    out["levels"] = Table(["J", "F(J) cm⁻¹", "line J→J+1 cm⁻¹"], [[J, fl(Bv * J * (J + 1)), fl(2 * Bv * (J + 1))] for J in range(J_max + 1)])
    return out


def vibrational(wavenumber=None, k=None, m1=None, m2=None, xe=0, v_max=4):
    """Harmonic/anharmonic oscillator: ν̃ = (1/2πc)√(k/μ), G(v) = ν̃(v+½) − ν̃xₑ(v+½)², D₀ ≈ ν̃/(4xₑ)."""
    mu = float(value(m1)) * float(value(m2)) / (float(value(m1)) + float(value(m2))) * 1.66053906660e-27 if m1 is not None else None
    if wavenumber is None:
        nu = math.sqrt(float(value(k)) / mu) / (2 * math.pi * const.c) / 100
    else:
        nu = float(value(wavenumber))
    x = float(value(xe))
    out = Result(wavenumber_cm=fl(nu))
    if k is None and mu is not None:
        out["force_constant"] = fl(mu * (2 * math.pi * const.c * nu * 100) ** 2)
    out["levels"] = Table(["v", "G(v) cm⁻¹"], [[v, fl(nu * (v + 0.5) - nu * x * (v + 0.5) ** 2)] for v in range(v_max + 1)])
    if x:
        out["fundamental"] = fl(nu * (1 - 2 * x))
        out["first_overtone"] = fl(2 * nu * (1 - 3 * x))
        out["D0_cm"] = fl(nu / (4 * x) - nu / 2)
    return out


# --------------------------------------------------------------------------- nuclear

def decay(N0=None, half_life=None, lam=None, t_=None, activity=None, mass=None, M=None):
    """N = N₀e^{−λt}, λ = ln2/T½, mean life, activity λN (from mass and molar mass if given)."""
    l_ = float(value(lam)) if lam is not None else math.log(2) / float(value(half_life))
    out = Result(lambda_=fl(l_), half_life=fl(math.log(2) / l_), mean_life=fl(1 / l_))
    if mass is not None:
        N0 = float(value(mass)) / float(value(M)) * const.N_A
    if N0 is not None:
        Nv = float(value(N0))
        out["A0"] = fl(l_ * Nv)
        if t_ is not None:
            Nt = Nv * math.exp(-l_ * float(value(t_)))
            out.update(N=fl(Nt), A=fl(l_ * Nt), fraction_left=fl(Nt / Nv))
    if activity is not None and N0 is None:
        out["N"] = fl(float(value(activity)) / l_)
    return out


def bateman(lams, N0=None, plot=False, t_end=None, show=True, save=None):
    """Decay chain A → B → C → … solved as a linear ODE system by lovebomb (exact Bateman solution),
    with the time of maximum daughter activity."""
    ls = [sp.nsimplify(value(l)) for l in lams]
    names = [chr(65 + i) for i in range(len(ls) + 1)]
    eqs = []
    for i, nm in enumerate(names):
        rhs = (f"- {sp.sstr(ls[i])} {nm}" if i < len(ls) else "") + (f" + {sp.sstr(ls[i - 1])} {names[i - 1]}" if i > 0 else "")
        eqs.append(f"{nm}' = {rhs.strip() or '0'}")
    sysm = sf.system(*eqs)
    N0s = [sp.nsimplify(value(v)) for v in (N0 or [1] + [0] * len(ls))]
    sol = sysm.solution(ics={f"{nm}(0)": v for nm, v in zip(names, N0s)})
    exprs = {fobj.name: fobj.expr for fobj in sol}
    out = Result(equations=eqs, solution=exprs)
    if len(ls) >= 2 or (len(ls) == 1):
        tt = next(iter(next(iter(exprs.values())).free_symbols), sp.Symbol("t"))
        B = exprs.get("B")
        if B is not None and len(ls) >= 2 and ls[0] != ls[1]:
            tm = sp.log(ls[1] / ls[0]) / (ls[1] - ls[0])
            out["t_max_daughter"] = sp.simplify(tm)
            out["t_max_value"] = fl(tm)
    if plot:
        tt = next(iter(next(iter(exprs.values())).free_symbols))
        T = float(value(t_end)) if t_end else 6 / float(min(ls))
        xs = np.linspace(0, T, 500)
        ys = [np.broadcast_to(sp.lambdify(tt, e, "numpy")(xs), xs.shape) for e in exprs.values()]
        plot_xy(xs, ys, labels=list(exprs), xlabel="t", ylabel="N", title="Decay chain", show=show, save=save)
    return out


def semf(A, Z, coeffs=None):
    """Semi-empirical (Weizsäcker) binding energy B(A, Z), B/A, the most stable Z for A, and the mass."""
    a = coeffs or dict(av=15.75, as_=17.8, ac=0.711, aa=23.7, ap=11.18)
    Av, Zv = int(A), int(Z)
    N = Av - Zv
    pair = a["ap"] / math.sqrt(Av) * (1 if Zv % 2 == 0 and N % 2 == 0 else -1 if Zv % 2 and N % 2 else 0)
    terms = Result(volume=a["av"] * Av, surface=-a["as_"] * Av ** (2 / 3), coulomb=-a["ac"] * Zv * (Zv - 1) / Av ** (1 / 3),
                   asymmetry=-a["aa"] * (Av - 2 * Zv) ** 2 / Av, pairing=pair)
    B = sum(terms.values())
    Zs = Av / (2 + a["ac"] * Av ** (2 / 3) / (2 * a["aa"]))
    mass_u = Zv * _MASS_U["H1"] + N * _MASS_U["n"] - B / U_MEV
    return Result(terms={k: fl(v) for k, v in terms.items()}, B_MeV=fl(B), B_per_A=fl(B / Av), Z_stable=fl(Zs),
                  atomic_mass_u=fl(mass_u))


def binding_energy(Z, A, mass_u):
    """Mass defect and binding energy from the atomic mass."""
    Zv, Av, M = int(Z), int(A), float(value(mass_u))
    dm = Zv * _MASS_U["H1"] + (Av - Zv) * _MASS_U["n"] - M
    return Result(mass_defect_u=fl(dm), B_MeV=fl(dm * U_MEV), B_per_A=fl(dm * U_MEV / Av))


def q_value(reactants, products, masses=None):
    """Q = (Σm_reactants − Σm_products)c² with atomic masses (built-in table or given); threshold
    energy for endothermic reactions (projectile = first reactant, target at rest)."""
    tab = dict(_MASS_U)
    tab.update(masses or {})
    mr = [tab[x] for x in reactants]
    mp = [tab[x] for x in products]
    Q = (sum(mr) - sum(mp)) * U_MEV
    out = Result(Q_MeV=fl(Q), kind="exothermic" if Q > 0 else "endothermic")
    if Q < 0 and len(mr) == 2:
        out["threshold_MeV"] = fl(-Q * (1 + mr[0] / mr[1]))
    if len(reactants) == 1 and len(products) == 2:   # two-body decay at rest: KE shared inversely to mass
        light, heavy = sorted(mp)
        out.update(KE_light=fl(Q * heavy / (light + heavy)), KE_heavy=fl(Q * light / (light + heavy)))
    return out


def nuclear_radius(A, r0=1.2e-15):
    """R = r₀A^{1/3}; nuclear density (independent of A)."""
    Av = float(value(A))
    R = float(value(r0)) * Av ** (1 / 3)
    rho = Av * 1.66053906660e-27 / (4 / 3 * math.pi * R ** 3)
    return Result(R=fl(R), density=fl(rho))


def carbon_dating(ratio=None, activity=None, A0=None, half_life=5730):
    """Age t = (T½/ln2) ln(N₀/N) from a ¹⁴C fraction or activities."""
    frac = float(value(ratio)) if ratio is not None else float(value(activity)) / float(value(A0))
    return Result(age=fl(float(value(half_life)) / math.log(2) * math.log(1 / frac)))

###############################################################################
# relativity
###############################################################################
# Special and general relativity: Lorentz factors and transformations, velocity addition,
# time dilation, length contraction, four-momentum and invariant mass, relativistic Doppler;
# metrics through lb.advanced.Metric with the Einstein tensor, Schwarzschild geometry
# (vacuum check, horizon, time dilation, orbits, precession, light bending), and Friedmann
# cosmology.

c = const.c


def gamma(v=None, beta=None):
    """γ = 1/√(1 − β²)."""
    b = float(value(beta)) if beta is not None else float(value(v)) / c
    g = 1 / math.sqrt(1 - b * b)
    return Result(beta=fl(b), gamma=fl(g), rapidity=fl(math.atanh(b)))


def lorentz(t_, x_, v, units="SI"):
    """Lorentz transformation of an event (t, x) into a frame moving at v along x (units='natural' sets c = 1)."""
    cc = 1 if units == "natural" else sp.Symbol("c", positive=True) if units == "symbolic" else c
    vv, tt, xx = value(v), value(t_), value(x_)
    g = 1 / sp.sqrt(1 - vv ** 2 / cc ** 2)
    tp = g * (tt - vv * xx / cc ** 2)
    xp = g * (xx - vv * tt)
    return Result(t_prime=sp.simplify(tp) if units == "symbolic" else fl(tp), x_prime=sp.simplify(xp) if units == "symbolic" else fl(xp),
                  interval=sp.simplify((cc * tt) ** 2 - xx ** 2) if units == "symbolic" else fl((cc * tt) ** 2 - xx ** 2))


def boost_matrix(beta="beta"):
    """4×4 boost Λ along x and the check Λᵀ η Λ = η."""
    b = value(beta)
    g = 1 / sp.sqrt(1 - b ** 2)
    L = sp.Matrix([[g, -g * b, 0, 0], [-g * b, g, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
    eta = sp.diag(1, -1, -1, -1)
    return Result(Lambda=L, preserves_metric=(L.T * eta * L - eta).applyfunc(sp.simplify).is_zero_matrix)


def velocity_addition(u, v, units="c"):
    """w = (u + v)/(1 + uv/c²) (speeds as fractions of c by default)."""
    uu, vv = value(u), value(v)
    cc = 1 if units == "c" else c
    w = (uu + vv) / (1 + uu * vv / cc ** 2)
    return Result(w=sp.nsimplify(w) if units == "c" else fl(w))


def time_dilation(proper_time=None, v=None, beta=None, dilated=None):
    """Δt = γΔτ (or solve for v given both times)."""
    if dilated is not None:
        g = float(value(dilated)) / float(value(proper_time))
        return Result(gamma=fl(g), beta=fl(math.sqrt(1 - 1 / g ** 2)))
    g = gamma(v, beta).gamma
    return Result(gamma=g, dilated=fl(g * float(value(proper_time))))


def length_contraction(L0, v=None, beta=None):
    """L = L₀/γ."""
    g = gamma(v, beta).gamma
    return Result(L=fl(float(value(L0)) / g))


def energy_momentum(m=None, v=None, beta=None, p=None, KE=None, units="MeV", rest_MeV=None):
    """E = γmc², p = γmv, KE = (γ − 1)mc², E² = (pc)² + (mc²)²; in MeV with rest energy given, or SI."""
    if rest_MeV is not None:
        m0 = float(value(rest_MeV))
        if KE is not None:
            E = m0 + float(value(KE))
        elif p is not None:
            E = math.sqrt(float(value(p)) ** 2 + m0 ** 2)
        else:
            E = gamma(v, beta).gamma * m0
        pc = math.sqrt(E * E - m0 * m0)
        return Result(E_MeV=fl(E), pc_MeV=fl(pc), KE_MeV=fl(E - m0), gamma=fl(E / m0), beta=fl(pc / E))
    mm = float(value(m))
    g = gamma(v, beta)
    E = g.gamma * mm * c ** 2
    return Result(E=fl(E), p=fl(g.gamma * mm * g.beta * c), KE=fl(E - mm * c ** 2))


def invariant_mass(particles):
    """√((ΣE)² − |Σp⃗c|²) for [(E, px, py, pz), …] in consistent units (e.g. MeV)."""
    E = sum(value(p[0]) for p in particles)
    P = [sum(value(p[i]) for p in particles) for i in (1, 2, 3)]
    M = sp.sqrt(E ** 2 - sum(q ** 2 for q in P))
    return Result(M=sp.nsimplify(M), M_value=fl(M))


def threshold(m_products, m_target, m_projectile):
    """Fixed-target threshold KE = ((Σm_f)² − (m_a + m_b)²)/(2m_b) (masses in energy units)."""
    S = sum(float(value(x)) for x in m_products)
    ma, mb = float(value(m_projectile)), float(value(m_target))
    return Result(threshold_KE=fl((S ** 2 - (ma + mb) ** 2) / (2 * mb)))


def doppler(f0=None, beta=None, approaching=True, angle=None):
    """Relativistic Doppler f = f₀√((1 + β)/(1 − β)) (approach), transverse f₀/γ."""
    b = float(value(beta))
    if angle is not None:
        th = math.radians(float(value(angle)))
        factor = 1 / (gamma(beta=b).gamma * (1 - b * math.cos(th)))
    else:
        factor = math.sqrt((1 + b) / (1 - b)) if approaching else math.sqrt((1 - b) / (1 + b))
    out = Result(factor=fl(factor), redshift_z=fl(1 / factor - 1))
    if f0 is not None:
        out["f"] = fl(float(value(f0)) * factor)
    return out


# --------------------------------------------------------------------------- general relativity

def einstein_tensor(g, coords):
    """Christoffel symbols, Ricci tensor and scalar (lb.advanced.Metric) and G_μν = R_μν − ½ g_μν R."""
    M = sf.advanced.Metric(g, coords)
    R = M.ricci()
    Rs = M.ricci_scalar()
    G = (R - M.g * Rs / 2).applyfunc(sp.simplify)
    return Result(metric=M.g, christoffel=M.christoffel(), ricci=R, ricci_scalar=Rs, einstein=G,
                  vacuum=G.is_zero_matrix, _metric=M)


def schwarzschild(M_kg=None, r=None, check=False):
    """Schwarzschild geometry: r_s = 2GM/c², gravitational time dilation √(1 − r_s/r), photon sphere,
    ISCO, and (check=True) the vacuum Einstein equations G_μν = 0 via the maths core's Metric."""
    G = 6.67430e-11
    out = Result()
    if check:
        g = "-(1 - R_s/r), 0, 0, 0; 0, 1/(1 - R_s/r), 0, 0; 0, 0, r^2, 0; 0, 0, 0, r^2 sin(theta)^2"
        e = einstein_tensor(g, "t r theta phi")
        out.update(ricci=e.ricci, einstein_is_zero=e.vacuum)
    if M_kg is not None:
        rs = 2 * G * float(value(M_kg)) / c ** 2
        out.update(r_s=fl(rs), photon_sphere=fl(1.5 * rs), ISCO=fl(3 * rs))
        if r is not None:
            rr = float(value(r))
            out.update(time_dilation=fl(math.sqrt(1 - rs / rr)), redshift_z=fl(1 / math.sqrt(1 - rs / rr) - 1),
                       escape_speed=fl(c * math.sqrt(rs / rr)))
    return out


def perihelion_precession(a, e, M_kg, T_orbit=None):
    """Δφ = 6πGM/(c²a(1 − e²)) per orbit (and per century with the period)."""
    G = 6.67430e-11
    d = 6 * math.pi * G * float(value(M_kg)) / (c ** 2 * float(value(a)) * (1 - float(value(e)) ** 2))
    out = Result(per_orbit_rad=fl(d), per_orbit_arcsec=fl(math.degrees(d) * 3600))
    if T_orbit is not None:
        n = 100 * 365.25 * 86400 / float(value(T_orbit))
        out["per_century_arcsec"] = fl(math.degrees(d) * 3600 * n)
    return out


def light_bending(M_kg, b):
    """Deflection 4GM/(c²b)."""
    G = 6.67430e-11
    d = 4 * G * float(value(M_kg)) / (c ** 2 * float(value(b)))
    return Result(deflection_rad=fl(d), deflection_arcsec=fl(math.degrees(d) * 3600))


def friedmann(Omega_m=0.3, Omega_L=0.7, Omega_r=0, H0=70, plot=False, show=True, save=None):
    """ΛCDM: age t₀ = ∫₀¹ da/(a H(a)), deceleration q₀, flat matter-only check a ∝ t^{2/3} (symbolic),
    and a(t) numerically."""
    from scipy.integrate import quad, solve_ivp
    H = float(value(H0)) * 1000 / 3.0856775814913673e22      # s⁻¹
    Om, OL, Or = (float(value(q)) for q in (Omega_m, Omega_L, Omega_r))
    Ok = 1 - Om - OL - Or
    E = lambda a: math.sqrt(Or / a ** 4 + Om / a ** 3 + Ok / a ** 2 + OL)
    age, _ = quad(lambda a: 1 / (a * E(a)), 1e-10, 1)
    Gyr = 3.15576e16
    out = Result(age_Gyr=fl(age / H / Gyr), Hubble_time_Gyr=fl(1 / H / Gyr), Omega_k=fl(Ok), q0=fl(Om / 2 + Or - OL),
                 matter_only="a(t) = (3H₀t/2)^{2/3}, t₀ = 2/(3H₀)", matter_only_age_Gyr=fl(2 / (3 * H) / Gyr))
    if plot:
        sol = solve_ivp(lambda t_, y: [y[0] * E(y[0])], (0, 3), [1e-3], max_step=0.01)
        plot_xy(sol.t, [sol.y[0]], xlabel="H₀t", ylabel="a(t)", title="Scale factor",
                show=show, save=save)
    return out


def hubble(v=None, d=None, H0=70, z=None):
    """v = H₀d (km/s, Mpc); low-z redshift v ≈ cz."""
    Hh = float(value(H0))
    out = Result()
    if z is not None:
        v = float(value(z)) * c / 1000
    if v is not None:
        out["d_Mpc"] = fl(float(value(v)) / Hh)
    if d is not None:
        out["v_km_s"] = fl(Hh * float(value(d)))
    return out

###############################################################################
# mathphys
###############################################################################
# Mathematical methods: special functions (Hermite, Laguerre, Legendre, Bessel, Chebyshev,
# spherical harmonics) with ODE, orthogonality and recurrence checks; Green's functions for
# two-point boundary problems; curvilinear vector operators from scale factors; Picard
# iteration; phase-plane analysis of 2-D systems; Jordan canonical form and matrix functions;
# convergence tests for series; Levi-Civita/rotation utilities.

_mathphys_x = sp.Symbol("x")


def special(name, n, m=0, check=True):
    """Special function of degree n: closed form, defining ODE residual, orthogonality (weight and
    interval) and the standard three-term recurrence check.

    name: hermite (physicists'), laguerre (associated with m), legendre (associated with m),
    chebyshev, bessel (series via lb.advanced.bessel), spherical_harmonic (Yₙᵐ).
    """
    nn = int(n)
    out = Result()
    if name == "hermite":
        f = sp.hermite(nn, _mathphys_x)
        ode = sp.diff(f, _mathphys_x, 2) - 2 * _mathphys_x * sp.diff(f, _mathphys_x) + 2 * nn * f
        w, a, b = sp.exp(-_mathphys_x ** 2), -sp.oo, sp.oo
        rec = sp.hermite(nn + 1, _mathphys_x) - (2 * _mathphys_x * f - 2 * nn * sp.hermite(nn - 1, _mathphys_x)) if nn > 0 else 0
        gen = "e^{2xt − t²} = Σ Hₙ(x) tⁿ/n!"
    elif name == "laguerre":
        f = sp.assoc_laguerre(nn, m, _mathphys_x)
        ode = _mathphys_x * sp.diff(f, _mathphys_x, 2) + (m + 1 - _mathphys_x) * sp.diff(f, _mathphys_x) + nn * f
        w, a, b = _mathphys_x ** m * sp.exp(-_mathphys_x), 0, sp.oo
        rec = (nn + 1) * sp.assoc_laguerre(nn + 1, m, _mathphys_x) - ((2 * nn + m + 1 - _mathphys_x) * f - (nn + m) * sp.assoc_laguerre(nn - 1, m, _mathphys_x)) if nn > 0 else 0
        gen = "e^{−xt/(1−t)}/(1 − t)^{m+1} = Σ Lₙᵐ(x) tⁿ"
    elif name == "legendre":
        f = sp.assoc_legendre(nn, m, _mathphys_x) if m else sp.legendre(nn, _mathphys_x)
        ode = (1 - _mathphys_x ** 2) * sp.diff(f, _mathphys_x, 2) - 2 * _mathphys_x * sp.diff(f, _mathphys_x) + (nn * (nn + 1) - m ** 2 / (1 - _mathphys_x ** 2)) * f
        w, a, b = 1, -1, 1
        rec = ((nn + 1) * sp.legendre(nn + 1, _mathphys_x) - ((2 * nn + 1) * _mathphys_x * f - nn * sp.legendre(nn - 1, _mathphys_x))) if (nn > 0 and not m) else 0
        gen = "(1 − 2xt + t²)^{−1/2} = Σ Pₙ(x) tⁿ"
        if not m:
            out["series"] = sf.advanced.legendre(nn)
    elif name == "chebyshev":
        f = sp.chebyshevt(nn, _mathphys_x)
        ode = (1 - _mathphys_x ** 2) * sp.diff(f, _mathphys_x, 2) - _mathphys_x * sp.diff(f, _mathphys_x) + nn ** 2 * f
        w, a, b = 1 / sp.sqrt(1 - _mathphys_x ** 2), -1, 1
        rec = sp.chebyshevt(nn + 1, _mathphys_x) - (2 * _mathphys_x * f - sp.chebyshevt(nn - 1, _mathphys_x)) if nn > 0 else 0
        gen = "Tₙ(cos θ) = cos nθ"
    elif name == "bessel":
        return sf.advanced.bessel(nn)
    elif name == "spherical_harmonic":
        th, ph = sp.symbols("theta phi", real=True)
        Y = sp.simplify(sp.Ynm(nn, m, th, ph).expand(func=True))
        norm = sp.simplify(sp.integrate(sp.integrate(sp.simplify(Y * sp.conjugate(Y)) * sp.sin(th), (th, 0, sp.pi)), (ph, 0, 2 * sp.pi)))
        return Result(Y=Y, normalisation=norm)
    else:
        raise ValueError(name)
    out.update(f=sp.expand(f), ode_residual=sp.simplify(ode), generating_function=gen)
    if check:
        g = {"hermite": sp.hermite, "laguerre": lambda k, v: sp.assoc_laguerre(k, m, v), "legendre": sp.legendre,
             "chebyshev": sp.chebyshevt}[name]
        if not (name == "legendre" and m):
            other = g(nn + 1, _mathphys_x)
            out["orthogonal_to_next"] = sp.simplify(sp.integrate(w * f * other, (_mathphys_x, a, b))) == 0
            out["norm_squared"] = sp.simplify(sp.integrate(w * f * f, (_mathphys_x, a, b)))
        out["recurrence_holds"] = sp.simplify(sp.expand(rec)) == 0
    return out


def green_function(p=1, q=0, interval=(0, 1), bc="dirichlet", f=None):
    """Green's function of (p y′)′ + q y = f(x) with homogeneous Dirichlet ends: built from two
    homogeneous solutions matched with the jump condition; optionally solve for f."""
    xi = sp.Symbol("xi", real=True)
    a, b = (value(v) for v in interval)
    P = value(p)
    Q = value(q)
    yf = sp.Function("y")
    hom = sp.dsolve(sp.diff(P * sp.diff(yf(_mathphys_x), _mathphys_x), _mathphys_x) + Q * yf(_mathphys_x), yf(_mathphys_x)).rhs
    C1, C2 = sp.symbols("C1 C2")
    y1, y2 = sp.diff(hom, C1), sp.diff(hom, C2)          # a basis of homogeneous solutions

    def vanishing_at(pt):
        u = sp.simplify(y1.subs(_mathphys_x, pt) * y2 - y2.subs(_mathphys_x, pt) * y1)
        if u == 0:
            u = y1 if y1.subs(_mathphys_x, pt) == 0 else y2
        return sp.simplify(u)

    u1, u2 = vanishing_at(a), vanishing_at(b)
    W = sp.simplify(u1 * sp.diff(u2, _mathphys_x) - u2 * sp.diff(u1, _mathphys_x))
    pW = sp.simplify(P * W)
    G_left = sp.simplify(u1 * u2.subs(_mathphys_x, xi) / pW.subs(_mathphys_x, xi))     # x < ξ
    G_right = sp.simplify(u1.subs(_mathphys_x, xi) * u2 / pW.subs(_mathphys_x, xi))    # x > ξ
    out = Result(u1=u1, u2=u2, pW=pW, G=sp.Piecewise((G_left, _mathphys_x < xi), (G_right, True)))
    if f is not None:
        F = value(f).xreplace({s_: xi for s_ in value(f).free_symbols if s_.name == "x"})
        y = sp.simplify(sp.integrate(G_right * F, (xi, a, _mathphys_x)) + sp.integrate(G_left * F, (xi, _mathphys_x, b)))
        out["solution"] = y
    return out


_SYSTEMS = {
    "cartesian": (("x", "y", "z"), ("1", "1", "1")),
    "cylindrical": (("rho", "phi", "z"), ("1", "rho", "1")),
    "spherical": (("r", "theta", "phi"), ("1", "r", "r sin(theta)")),
    "parabolic_cylindrical": (("u", "v", "z"), ("sqrt(u^2+v^2)", "sqrt(u^2+v^2)", "1")),
}


def curvilinear(system="spherical", scalar=None, vector=None, coords=None, scale=None):
    """Gradient, divergence, curl and Laplacian in orthogonal coordinates from scale factors hᵢ."""
    names, hs = (coords, scale) if coords is not None else _SYSTEMS[system]
    q = [sp.Symbol(nm, positive=True) if nm in ("r", "rho") else sp.Symbol(nm, real=True) for nm in names]

    def bind(e):
        e = value(e, vars=tuple(names)) if isinstance(e, str) else sp.sympify(e)
        return e.xreplace({s_: q[names.index(s_.name)] for s_ in e.free_symbols if s_.name in names})

    h = [bind(v) for v in hs]
    H = h[0] * h[1] * h[2]
    out = Result(scale_factors=h, volume_element=sp.simplify(H))
    if scalar is not None:
        f = bind(scalar)
        out["grad"] = [sp.simplify(sp.diff(f, q[i]) / h[i]) for i in range(3)]
        out["laplacian"] = sp.simplify(sum(sp.diff(H / h[i] ** 2 * sp.diff(f, q[i]), q[i]) for i in range(3)) / H)
    if vector is not None:
        A = [bind(c) for c in (vector if not isinstance(vector, str) else sf._vector(vector, tuple(names)))]
        A = [bind(c) for c in A]
        out["div"] = sp.simplify(sum(sp.diff(H / h[i] * A[i], q[i]) for i in range(3)) / H)
        curl = []
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            curl.append(sp.simplify((sp.diff(h[k] * A[k], q[j]) - sp.diff(h[j] * A[j], q[k])) / (h[j] * h[k])))
        out["curl"] = curl
    return out


def picard(f, x0=0, y0=1, n=3):
    """Picard iteration yₖ₊₁(x) = y₀ + ∫ f(t, yₖ(t)) dt from x₀."""
    tt = sp.Symbol("t")
    F = sf.ex(f, ("x", "y"))
    xs = next((s_ for s_ in F.free_symbols if s_.name == "x"), _mathphys_x)
    ys = next((s_ for s_ in F.free_symbols if s_.name == "y"), sp.Symbol("y"))
    yk = sp.nsimplify(value(y0))
    rows = [[0, yk]]
    for k in range(1, int(n) + 1):
        yk = sp.expand(value(y0) + sp.integrate(F.subs({ys: yk.subs(xs, tt) if hasattr(yk, "subs") else yk, xs: tt}), (tt, value(x0), xs)))
        rows.append([k, yk])
    return Result(iterates=Table(["k", "y_k(x)"], rows), last=yk)


def phase_plane(fx, fy, vars=("x", "y"), plot=False, window=(-3, 3), show=True, save=None):
    """Equilibria of ẋ = f(x, y), ẏ = g(x, y), Jacobian eigenvalues and classification
    (node/saddle/focus/centre, stable/unstable), with a stream plot."""
    X, Y = sp.symbols(vars, real=True)
    F = sf.ex(fx, vars).xreplace({s_: X for s_ in sf.ex(fx, vars).free_symbols if s_.name == vars[0]})
    F = F.xreplace({s_: Y for s_ in F.free_symbols if s_.name == vars[1]})
    G = sf.ex(fy, vars).xreplace({s_: X for s_ in sf.ex(fy, vars).free_symbols if s_.name == vars[0]})
    G = G.xreplace({s_: Y for s_ in G.free_symbols if s_.name == vars[1]})
    J = sp.Matrix([[sp.diff(F, X), sp.diff(F, Y)], [sp.diff(G, X), sp.diff(G, Y)]])
    eqs = sp.solve([F, G], [X, Y], dict=True)
    rows = []
    for e in eqs:
        Je = J.subs(e)
        evs = list(Je.eigenvals().keys())
        rows.append([f"({sp.sstr(e.get(X, X))}, {sp.sstr(e.get(Y, Y))})", [sp.simplify(v) for v in evs], _mathphys_classify(Je)])
    out = Result(jacobian=J, equilibria=Table(["point", "eigenvalues", "type"], rows))
    if plot:
        plt = _plt()
        fn = sp.lambdify((X, Y), [F, G], "numpy")
        a, b = (float(value(v)) for v in window)
        xs = np.linspace(a, b, 40)
        XX, YY = np.meshgrid(xs, xs)
        U, V = fn(XX, YY)
        U = np.broadcast_to(U, XX.shape)
        V = np.broadcast_to(V, XX.shape)
        fig, ax = plt.subplots(figsize=(5.8, 5.4))
        ax.streamplot(XX, YY, U, V, color=ACCENT, density=1.2, linewidth=0.9, arrowsize=0.9)
        for e in eqs:
            try:
                ax.plot(float(e.get(X, 0)), float(e.get(Y, 0)), "o", color=INK, markersize=6)
            except TypeError:
                pass
        ax.set_xlabel(vars[0])
        ax.set_ylabel(vars[1])
        _style(ax)
        _finish(fig, ax, "Phase portrait", None, show, save)
    return out


def _mathphys_classify(Jm):
    tr = sp.simplify(Jm.trace())
    det = sp.simplify(Jm.det())
    try:
        tr_, det_ = float(tr), float(det)
    except TypeError:
        return f"tr = {tr}, det = {det}"
    disc = tr_ ** 2 - 4 * det_
    if det_ < 0:
        return "saddle (unstable)"
    if det_ == 0:
        return "non-isolated / degenerate"
    if tr_ == 0:
        return "centre (linear: neutrally stable)"
    stab = "stable" if tr_ < 0 else "unstable"
    if disc > 0:
        return f"{stab} node"
    if disc == 0:
        return f"{stab} degenerate node"
    return f"{stab} focus (spiral)"


def jordan(A, func=None):
    """Jordan form A = P J P⁻¹, minimal polynomial, and f(A) for a function like 'exp(t x)' via the Jordan form."""
    M = sf.linalg.matrix(A)
    P, J = M.jordan_form()
    lam = sp.Symbol("lambda")
    charp = sp.factor(M.charpoly(lam).as_expr())
    out = Result(P=P, J=J, characteristic=charp, check=(P * J * P.inv() - M).applyfunc(sp.simplify).is_zero_matrix)
    blocks = []
    i = 0
    while i < J.rows:
        size = 1
        while i + size < J.rows and J[i + size - 1, i + size] == 1:
            size += 1
        blocks.append((J[i, i], size))
        i += size
    out["blocks"] = blocks
    mins = {}
    for ev, size in blocks:
        mins[ev] = max(mins.get(ev, 0), size)
    out["minimal_polynomial"] = sp.factor(sp.prod([(lam - ev) ** k for ev, k in mins.items()]))
    if func is not None:
        fx = value(func, vars=("x", "t"))
        xs = next((s_ for s_ in fx.free_symbols if s_.name == "x"), _mathphys_x)
        fJ = sp.zeros(J.rows)
        i = 0
        for ev, size in blocks:
            for r_ in range(size):
                for c_ in range(r_, size):
                    k = c_ - r_
                    fJ[i + r_, i + c_] = sp.diff(fx, xs, k).subs(xs, ev) / sp.factorial(k)
            i += size
        out["f_of_A"] = (P * fJ * P.inv()).applyfunc(sp.simplify)
    return out


def series_test(term, var="n", start=1):
    """Convergence of Σ aₙ: limit (divergence) test, ratio test, root test, integral/p-series hint and SymPy's verdict."""
    nn = sp.Symbol(var, positive=True, integer=True)
    a = sf.ex(term, (var,))
    a = a.xreplace({s_: nn for s_ in a.free_symbols if s_.name == var})
    lim = sp.limit(a, nn, sp.oo)
    ratio = sp.limit(sp.Abs(sp.simplify(a.subs(nn, nn + 1) / a)), nn, sp.oo)
    try:
        root = sp.limit(sp.Abs(a) ** (1 / nn), nn, sp.oo)
    except Exception:
        root = None
    S = sp.Sum(a, (nn, value(start), sp.oo))
    verdict = S.is_convergent()
    out = Result(term=a, nth_term_limit=lim, ratio_limit=ratio, root_limit=root, convergent=verdict)
    if ratio != 1 and ratio is not sp.nan:
        out["ratio_test"] = "converges" if ratio < 1 else "diverges"
    if verdict:
        val = S.doit()
        out["sum"] = val if not isinstance(val, sp.Sum) else None
    return out


def power_series_radius(coeff, var="n"):
    """Radius of convergence R = lim |aₙ/aₙ₊₁| for Σ aₙ xⁿ."""
    nn = sp.Symbol(var, positive=True, integer=True)
    a = sf.ex(coeff, (var,))
    a = a.xreplace({s_: nn for s_ in a.free_symbols if s_.name == var})
    return Result(R=sp.limit(sp.Abs(a / a.subs(nn, nn + 1)), nn, sp.oo))


def levi_civita_identity():
    """ε_ijk ε_imn = δ_jm δ_kn − δ_jn δ_km, verified over all index values."""
    ok = all(sum(sp.LeviCivita(i, j, k) * sp.LeviCivita(i, m_, n_) for i in range(3))
             == sp.KroneckerDelta(j, m_) * sp.KroneckerDelta(k, n_) - sp.KroneckerDelta(j, n_) * sp.KroneckerDelta(k, m_)
             for j in range(3) for k in range(3) for m_ in range(3) for n_ in range(3))
    return Result(identity="ε_ijk ε_imn = δ_jm δ_kn − δ_jn δ_km", verified=ok)


def rotation(axis="z", angle="theta"):
    """3-D rotation matrix about an axis, orthogonality and determinant."""
    th = value(angle)
    c_, s_ = sp.cos(th), sp.sin(th)
    R = {"x": sp.Matrix([[1, 0, 0], [0, c_, -s_], [0, s_, c_]]),
         "y": sp.Matrix([[c_, 0, s_], [0, 1, 0], [-s_, 0, c_]]),
         "z": sp.Matrix([[c_, -s_, 0], [s_, c_, 0], [0, 0, 1]])}[axis]
    return Result(R=R, orthogonal=(R.T * R).applyfunc(sp.simplify) == sp.eye(3), det=sp.simplify(R.det()))

###############################################################################
# formulas
###############################################################################
# Physics formulas from text: lb.formula("E = h c / lambda") recognises constants (h, c, G, k_B, …),
# splits run-together names (hc → h·c), solves for whichever variable you leave out, and works out the
# unit of the answer from the units you give. lb.load_formulas("physics.txt") reads a file of them and
# can chain them: give what you know, get everything that follows.

_FORMULA_CONSTANTS = {
    # name: (value, unit text, description)
    "h": (6.62607015e-34, "J s", "Planck constant"), "hbar": (1.054571817e-34, "J s", "reduced Planck constant"),
    "ħ": (1.054571817e-34, "J s", "reduced Planck constant"), "c": (299792458.0, "m/s", "speed of light"),
    "G": (6.67430e-11, "m^3/(kg s^2)", "gravitational constant"), "g": (9.80665, "m/s^2", "standard gravity"),
    "k_B": (1.380649e-23, "J/K", "Boltzmann constant"), "kB": (1.380649e-23, "J/K", "Boltzmann constant"),
    "N_A": (6.02214076e23, "1/mol", "Avogadro constant"), "R_gas": (8.314462618, "J/(mol K)", "gas constant"),
    "sigma_SB": (5.670374419e-8, "W/(m^2 K^4)", "Stefan–Boltzmann constant"),
    "eps0": (8.8541878128e-12, "F/m", "vacuum permittivity"), "epsilon_0": (8.8541878128e-12, "F/m", "vacuum permittivity"),
    "ε0": (8.8541878128e-12, "F/m", "vacuum permittivity"), "mu0": (1.25663706212e-6, "H/m", "vacuum permeability"),
    "mu_0": (1.25663706212e-6, "H/m", "vacuum permeability"), "μ0": (1.25663706212e-6, "H/m", "vacuum permeability"),
    "m_e": (9.1093837015e-31, "kg", "electron mass"), "m_p": (1.67262192369e-27, "kg", "proton mass"),
    "m_n": (1.67492749804e-27, "kg", "neutron mass"), "q_e": (1.602176634e-19, "C", "elementary charge"),
    "e_charge": (1.602176634e-19, "C", "elementary charge"), "a0": (5.29177210903e-11, "m", "Bohr radius"),
    "M_sun": (1.98847e30, "kg", "solar mass"), "R_sun": (6.957e8, "m", "solar radius"),
    "L_sun": (3.828e26, "W", "solar luminosity"), "M_earth": (5.9722e24, "kg", "Earth mass"),
    "R_earth": (6.3781e6, "m", "Earth radius"), "AU": (149597870700.0, "m", "astronomical unit"),
    "pc": (3.0856775814913673e16, "m", "parsec"), "ly": (9460730472580800.0, "m", "light year"),
}
_FN_WORDS = {"sin", "cos", "tan", "sec", "csc", "cot", "asin", "acos", "atan", "sinh", "cosh", "tanh", "exp", "log",
             "ln", "sqrt", "abs", "pi", "e", "arcsin", "arccos", "arctan", "log10", "log2"}
_GREEK = {"alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "theta", "iota", "kappa", "lambda", "lamda",
          "mu", "nu", "xi", "rho", "sigma", "tau", "upsilon", "phi", "chi", "psi", "omega", "Gamma", "Delta",
          "Theta", "Lambda", "Xi", "Sigma", "Phi", "Psi", "Omega"}
_NAMED_SI = ["N", "J", "W", "Pa", "V", "C", "F", "Ω", "H", "T", "Wb", "S", "Hz", "m", "kg", "s", "A", "K", "mol"]


def _formula_names(text, constants):
    """Identifiers in a formula, with run-together ones split into known pieces: 'hc' → h·c, 'mgh' → m·g·h.
    Kept whole: the left-hand side's name, ALL-CAPS names (KE, EMF), names with _ or digits, Greek names."""
    names = []
    lhs_name = text.split("=")[0].strip()
    for tok in re.findall(r"[A-Za-z_ħλμεθωρστφψαβγδΔΩΣ][A-Za-z0-9_ħλμεθωρστφψαβγδΔΩΣ]*", text):
        if tok in _FN_WORDS or tok in names:
            continue
        if (tok in constants or tok in _GREEK or len(tok) == 1 or "_" in tok or any(ch.isdigit() for ch in tok)
                or tok == lhs_name or tok.isupper()):
            names.append(tok)
            continue
        pieces, i = [], 0                     # greedy: longest known constant, else one letter
        while i < len(tok):
            hit = next((k for k in sorted(constants, key=len, reverse=True) if tok.startswith(k, i)), None)
            pieces.append(hit or tok[i])
            i += len(hit) if hit else 1
        names += [p_ for p_ in pieces if p_ not in names]
    return names


def _show_name(sym):
    return {"lamda": "λ", "lambda": "λ"}.get(str(sym), str(sym))


def _dims_text(d):
    if d is None:
        return ""
    if d == _D0:
        return ""
    for n in _NAMED_SI:
        if n in _UNITS and _UNITS[n][1] == d and _UNITS[n][0] == 1:
            return n
    num = [f"{u}^{p}" if p != 1 else u for u, p in zip(_DIM_NAMES, d) if p > 0]
    den = [f"{u}^{-p}" if p != -1 else u for u, p in zip(_DIM_NAMES, d) if p < 0]
    out = " ".join(num) or "1"
    if den:
        out += "/" + (den[0] if len(den) == 1 else "(" + " ".join(den) + ")")
    return out


def _value_dims(v):
    """(SI value, dimension or None if the input had no unit)."""
    if isinstance(v, Quantity):
        return v.si, v.dim
    if isinstance(v, str):
        m = _NUMBER.match(v)
        rest = m.group(3).strip() if m else ""
        if m and rest and rest not in _LONE_PREFIX and (m.group(2) or rest not in _AMBIGUOUS):
            if rest in ("°C", "degC", "°F", "degF"):
                return value(v), _dim(K=1)
            try:
                return value(v), _parse_unit(rest)[1]
            except UnitError:
                pass
    return value(v), None


def _expr_dims(e, dims):
    if e.is_Symbol:
        return dims.get(e)
    if e.is_number:
        return _D0
    if e.is_Mul:
        out = _D0
        for a in e.args:
            d = _expr_dims(a, dims)
            if d is None:
                return None
            out = tuple(x + y for x, y in zip(out, d))
        return out
    if e.is_Pow:
        d = _expr_dims(e.base, dims)
        if d is None or not e.exp.is_number:
            return None
        return tuple(x * e.exp for x in d)
    if e.is_Add:
        for a in e.args:
            d = _expr_dims(a, dims)
            if d is not None and not a.is_number:
                return d
        return None
    return _D0 if all(_expr_dims(a, dims) is not None for a in e.args) else None


class Formula:
    """A physics formula from text, solvable for any of its variables.

        f = lb.formula("E = h c / lambda")      # h, c recognised as constants (shown when printed)
        f(lambda_="500 nm")                     # → E = 3.97289e-19 J
        f(E="2 eV")                             # → λ = 6.19921e-07 m
        f.solve_for("lambda")                   # → λ = c·h/E

    A variable you pass always wins over a constant of the same name (f(h="2 m") treats h as a height).
    Write lambda as lambda_ (Python keyword) or λ; constants: lb.formula_constants().
    """

    def __init__(self, text, constants=True, name=None):
        raw = str(text).strip()
        m = re.match(r"^\s*([A-Za-z_][\w ]*?)\s*:\s*(.+)$", raw)
        if m and "=" in m.group(2):
            name, raw = name or m.group(1).strip(), m.group(2)
        from ._latex import from_latex, looks_like_latex
        if looks_like_latex(raw):                       # r"E = \frac{hc}{\lambda}" works as written
            self.latex = raw
            raw = from_latex(raw)
            if isinstance(raw, list):
                raise InputError(f"that LaTeX holds {len(raw)} formulas; give lb.load_formulas a list instead")
        if raw.count("=") != 1:
            raise InputError(f"{text!r}: a formula needs exactly one '=', like 'E = h c / lambda'")
        self.text, self.name = raw, name
        if constants is True:
            consts = dict(_FORMULA_CONSTANTS)
        elif constants in (False, None):
            consts = {}
        else:
            unknown = [c_ for c_ in constants if c_ not in _FORMULA_CONSTANTS]
            if unknown:
                raise InputError(f"unknown constant {unknown[0]!r}.{sf._did_you_mean(unknown[0], _FORMULA_CONSTANTS)}")
            consts = {c_: _FORMULA_CONSTANTS[c_] for c_ in constants}
        names = _formula_names(raw, consts)
        lhs, rhs = raw.split("=")
        try:
            self.lhs, self.rhs = ex(lhs, tuple(names)), ex(rhs, tuple(names))
        except InputError as err:
            raise type(err)(f"in formula {raw!r}: {err}") from None
        syms = sorted(self.lhs.free_symbols | self.rhs.free_symbols, key=lambda q: names.index(
            "lambda" if q.name == "lamda" and "lambda" in names else q.name) if (q.name in names or q.name == "lamda") else 99)
        self.constants = {q: consts[q.name] for q in syms if q.name in consts}
        self.variables = [q for q in syms if q not in self.constants]

    # -------------------------------------------------------------- helpers
    def _sym(self, key):
        k = str(key).rstrip("_")
        k = {"λ": "lamda", "lambda": "lamda"}.get(k, k)
        for q in list(self.variables) + list(self.constants):
            if q.name == k:
                return q
        names = [_show_name(q) for q in self.variables] + [q.name for q in self.constants]
        if any(q.name == "lamda" for q in self.variables):
            names.append("lambda_")
        raise InputError(f"{key!r} isn't in {self.text!r}.{sf._did_you_mean(key, names)} "
                         f"Its variables are {', '.join(_show_name(q) for q in self.variables)}")

    def solve_for(self, var):
        """Rearrange the formula for one variable (symbolically)."""
        q = self._sym(var)
        sols = sp.solve(sp.Eq(self.lhs, self.rhs), q)
        if not sols:
            raise InputError(f"can't rearrange {self.text!r} for {_show_name(q)}")
        return Result({_show_name(q): sols[0] if len(sols) == 1 else sols})

    def __call__(self, **given):
        """Give values for all variables but one (with units if you like); returns the missing one."""
        vals, dims = {}, {}
        for k, v in given.items():
            q = self._sym(k)
            vals[q], dims[q] = _value_dims(v)
        for q, (cv, unit_text, _) in self.constants.items():
            if q not in vals:
                vals[q], dims[q] = sp.Float(cv), _parse_unit(unit_text)[1]
        missing = [q for q in self.variables if q not in vals]
        if len(missing) != 1:
            names = ", ".join(_show_name(q) for q in self.variables)
            if not missing:
                return self.check(**given)
            raise InputError(f"give all but one of {names}; still missing "
                             f"{', '.join(_show_name(q) for q in missing)}")
        q = missing[0]
        eq = sp.Eq(self.lhs.subs(vals), self.rhs.subs(vals))
        sols = [s_ for s_ in sp.solve(eq, q)]
        if not sols:
            raise InputError(f"no value of {_show_name(q)} satisfies {self.text!r} with these inputs")
        nums = [complex(sp.N(s_)) for s_ in sols]
        real = [z.real for z in nums if abs(z.imag) < 1e-12 * max(1, abs(z.real))]
        pos = [r for r in real if r > 0]
        pick = pos or real
        symbolic = sp.solve(sp.Eq(self.lhs, self.rhs), q)
        d = _expr_dims(symbolic[0], dict(dims)) if symbolic else None
        wrap = (lambda r: Quantity(sp.Float(r, 15), d)) if d is not None and d != _D0 else float
        out = Result()
        if pick:
            out[_show_name(q)] = wrap(pick[0])
            if len(pick) > 1:
                out["other_roots"] = [wrap(r) for r in pick[1:]]
        else:
            out[_show_name(q)] = [complex(z) for z in nums]
        out["formula"] = (f"{_show_name(q)} = " + sp.sstr(symbolic[0]).replace("lamda", "λ").replace("**", "^")
                          .replace("*", "·")) if symbolic else self.text
        if self.constants:
            used = [f"{c_.name}" for c_ in self.constants if c_ not in {self._sym(k) for k in given}]
            if used:
                out["constants"] = ", ".join(used)
        return out

    def check(self, **given):
        """With every variable given: does the formula hold? (left side, right side, relative difference)"""
        vals = {self._sym(k): value(v) for k, v in given.items()}
        vals.update({q: sp.Float(c_[0]) for q, c_ in self.constants.items() if q not in vals})
        L, R = float(sp.N(self.lhs.subs(vals))), float(sp.N(self.rhs.subs(vals)))
        rel = abs(L - R) / max(abs(L), abs(R), 1e-300)
        return Result(left=L, right=R, relative_difference=rel, holds=rel < 1e-6)

    def __repr__(self):
        head = f"{self.name}: " if self.name else ""
        out = f"{head}{self.text}\n    variables: {', '.join(_show_name(q) for q in self.variables)}"
        if self.constants:
            out += "\n    constants: " + "; ".join(f"{q.name} = {c_[2]} ({c_[0]:.6g} {c_[1]})"
                                                  for q, c_ in self.constants.items())
        return out


def formula(text, constants=True, name=None):
    """A formula from text that you can solve for any variable: see Formula.

        f = lb.formula("E = h c / lambda")
        f(lambda_="500 nm")        # E = 3.97289e-19 J
        f(E="2 eV")                # λ = 6.19921e-07 m
    """
    return Formula(text, constants=constants, name=name)


def formula_constants():
    """The constants a formula recognises by name (pass constants=False to turn them off)."""
    return Table(["name", "value", "unit", "what"], [[k, v[0], v[1], v[2]] for k, v in _FORMULA_CONSTANTS.items()])


class FormulaSet(list):
    """Formulas loaded from a file. fs(**known) applies them repeatedly to find everything that follows;
    fs["photon"] picks one by label; fs.find("E") lists formulas that contain a variable."""

    def __getitem__(self, key):
        if isinstance(key, (int, slice)):
            return list.__getitem__(self, key)
        for f in self:
            if f.name == key:
                return f
        for f in self:
            if str(f.lhs) == key:
                return f
        labels = [f.name for f in self if f.name] + [str(f.lhs) for f in self]
        raise KeyError(f"no formula {key!r}.{sf._did_you_mean(key, labels)}")

    def find(self, var):
        return FormulaSet(f for f in self if any(_show_name(q) == var or q.name == var
                                                 for q in f.variables))

    def __call__(self, **known):
        """Chain the formulas: anything that can be worked out from what you gave (and from what that
        gives) is returned, with the formula used for each step."""
        have = {}
        for k, v in known.items():
            have[str(k).rstrip("_").replace("lambda", "λ")] = v
        steps = Table(["found", "value", "using"])
        progress = True
        while progress:
            progress = False
            for f in self:
                names = {_show_name(q): q for q in f.variables}
                missing = [n for n in names if n not in have]
                if len(missing) != 1:
                    continue
                args = {(n if n != "λ" else "lambda_"): have[n] for n in names if n in have}
                try:
                    r = f(**args)
                except InputError:
                    continue
                n = missing[0]
                val = r[n]
                have[n] = val
                steps.add(n, val, f.name or f.text)
                progress = True
        if not steps.rows:
            raise InputError("nothing new follows from those values: each formula still has two or more unknowns")
        out = Result({row[0]: row[1] for row in steps.rows})
        out["steps"] = steps
        return out

    def __repr__(self):
        return "\n".join(repr(f) for f in self) if self else "FormulaSet([])"


def load_formulas(path_or_text, constants=True):
    """Read formulas, one per line, from a file (or a multi-line string). '#' starts a comment;
    'label: E = h c / lambda' names one."""
    import os
    if isinstance(path_or_text, (list, tuple)):          # e.g. the result of lb.read_equations
        path_or_text = "\n".join(getattr(x, "line", None) or str(x) for x in path_or_text)
    src = str(path_or_text)
    if "\n" not in src and os.path.exists(src):
        with open(src, encoding="utf-8") as fh:
            src = fh.read()
    elif "\n" not in src and "=" not in src:
        raise InputError(f"no file {src!r} (and it isn't a formula either)")
    out = FormulaSet()
    for i, line in enumerate(src.splitlines(), 1):
        line = re.split(r"(?<!\\)#", line)[0].strip()
        if not line:
            continue
        try:
            out.append(Formula(line, constants=constants))
        except InputError as err:
            raise type(err)(f"line {i}: {err}") from None
    return out


###############################################################################
# astro
###############################################################################
# Astrophysics: orbits (Kepler, vis-viva, Hohmann, Hill/Roche), stars (Stefan–Boltzmann, Wien,
# magnitudes, distance modulus, parallax, mass–luminosity, lifetimes), compact objects (Schwarzschild,
# Eddington, Chandrasekhar, Hawking), star formation (Jeans), polytropes (Lane–Emden), exoplanets
# (transits, radial velocity) and redshift. Inputs take units: "1 AU", "1 M_sun", "5778 K", "10 pc".

_G = 6.67430e-11
_MSUN, _RSUN, _LSUN = 1.98847e30, 6.957e8, 3.828e26
_AU, _PC, _LY, _YR, _DAY = 149597870700.0, 3.0856775814913673e16, 9460730472580800.0, 31557600.0, 86400.0
_SIGMA_SB, _C_LIGHT, _HBAR, _KB = 5.670374419e-8, 299792458.0, 1.054571817e-34, 1.380649e-23
_MP, _MH, _SIGMA_T, _WIEN_B = 1.67262192369e-27, 1.6735575e-27, 6.6524587321e-29, 2.897771955e-3
_MSUN_BOL = 4.74            # absolute bolometric magnitude of the Sun (IAU 2015: 4.74)


def _astro_f(v, name=None):
    return float(value(v, name=name))


def _astro_mass(M):
    return _astro_f(M, "M")


def _astro_kepler(a=None, P=None, M="1 M_sun", m=0):
    """Kepler's third law P² = 4π² a³ / (G(M + m)): give a or P and get the other.

    kepler(a="1 AU")               → P ≈ 1 yr
    kepler(P="27.3 day", M="1 M_earth")   → the Moon's semi-major axis
    """
    Mt = _astro_mass(M) + _astro_f(m, "m")
    if (a is None) == (P is None):
        raise InputError("give exactly one of a (semi-major axis) or P (period)")
    if a is not None:
        av = _astro_f(a, "a")
        Pv = 2 * math.pi * math.sqrt(av ** 3 / (_G * Mt))
    else:
        Pv = _astro_f(P, "P")
        av = (_G * Mt * Pv ** 2 / (4 * math.pi ** 2)) ** (1 / 3)
    return Result(a_m=fl(av), a_AU=fl(av / _AU), P_s=fl(Pv), P_days=fl(Pv / _DAY), P_yr=fl(Pv / _YR),
                  mean_speed_m_s=fl(2 * math.pi * av / Pv))


def orbit(M, a, e=0, r=None):
    """Keplerian orbit about mass M: periapsis/apoapsis, speeds there (vis-viva v² = GM(2/r − 1/a)),
    period, specific energy and angular momentum; speed at radius r if given."""
    Mv, av, ev = _astro_mass(M), _astro_f(a, "a"), _astro_f(e, "e")
    if not 0 <= ev < 1:
        raise InputError(f"e = {ev}: a bound (elliptical) orbit needs 0 ≤ e < 1")
    mu = _G * Mv
    rp, ra = av * (1 - ev), av * (1 + ev)
    out = Result(r_peri_m=fl(rp), r_apo_m=fl(ra), v_peri_m_s=fl(math.sqrt(mu * (2 / rp - 1 / av))),
                 v_apo_m_s=fl(math.sqrt(mu * (2 / ra - 1 / av))),
                 P_s=fl(2 * math.pi * math.sqrt(av ** 3 / mu)), P_days=fl(2 * math.pi * math.sqrt(av ** 3 / mu) / _DAY),
                 energy_J_per_kg=fl(-mu / (2 * av)), h_m2_s=fl(math.sqrt(mu * av * (1 - ev ** 2))))
    if r is not None:
        rv = _astro_f(r, "r")
        if not rp * (1 - 1e-12) <= rv <= ra * (1 + 1e-12):
            raise InputError(f"r = {rv:.6g} m is outside the orbit ({rp:.6g} to {ra:.6g} m)")
        out["v_at_r_m_s"] = fl(math.sqrt(mu * (2 / rv - 1 / av)))
    return out


def escape_velocity(M, R):
    """v_esc = √(2GM/R) and circular orbit speed √(GM/R) at the surface (or any radius R)."""
    Mv, Rv = _astro_mass(M), _astro_f(R, "R")
    return Result(v_escape_m_s=fl(math.sqrt(2 * _G * Mv / Rv)), v_circular_m_s=fl(math.sqrt(_G * Mv / Rv)),
                  g_surface_m_s2=fl(_G * Mv / Rv ** 2))


def hohmann(r1, r2, M="1 M_sun"):
    """Hohmann transfer between circular orbits r1 → r2: the two burns Δv₁, Δv₂, total Δv and transfer time."""
    mu, a1, a2 = _G * _astro_mass(M), _astro_f(r1, "r1"), _astro_f(r2, "r2")
    at = (a1 + a2) / 2
    dv1 = math.sqrt(mu / a1) * (math.sqrt(2 * a2 / (a1 + a2)) - 1)
    dv2 = math.sqrt(mu / a2) * (1 - math.sqrt(2 * a1 / (a1 + a2)))
    tt = math.pi * math.sqrt(at ** 3 / mu)
    return Result(dv1_m_s=fl(dv1), dv2_m_s=fl(dv2), dv_total_m_s=fl(abs(dv1) + abs(dv2)),
                  transfer_time_s=fl(tt), transfer_time_days=fl(tt / _DAY))


def hill_sphere(a, m, M="1 M_sun", e=0):
    """Hill radius r_H ≈ a(1 − e) ∛(m / 3M): where a planet's gravity dominates its star's."""
    av, mv, Mv = _astro_f(a, "a"), _astro_mass(m), _astro_mass(M)
    rh = av * (1 - _astro_f(e, "e")) * (mv / (3 * Mv)) ** (1 / 3)
    return Result(r_Hill_m=fl(rh), r_Hill_AU=fl(rh / _AU))


def roche_limit(R, rho_primary, rho_satellite, rigid=True):
    """Roche limit d = R(2ρ_M/ρ_m)^{1/3} (rigid) or ≈ 2.44 R(ρ_M/ρ_m)^{1/3} (fluid satellite)."""
    Rv, rM, rm = _astro_f(R, "R"), _astro_f(rho_primary, "rho_primary"), _astro_f(rho_satellite, "rho_satellite")
    d = Rv * (2 * rM / rm) ** (1 / 3) if rigid else 2.44 * Rv * (rM / rm) ** (1 / 3)
    return Result(d_m=fl(d), d_in_primary_radii=fl(d / Rv))


def synodic_period(P1, P2):
    """1/S = |1/P₁ − 1/P₂|: time between successive alignments (e.g. oppositions)."""
    a, b = _astro_f(P1, "P1"), _astro_f(P2, "P2")
    if a == b:
        raise InputError("equal periods never realign (synodic period is infinite)")
    S = 1 / abs(1 / a - 1 / b)
    return Result(S=fl(S), S_in_units_of_P1=fl(S / a))


def star(L=None, R=None, T=None):
    """Stefan–Boltzmann L = 4πR²σT⁴: give any two of L, R, T (with units: '1 L_sun', '1 R_sun', '5778 K').
    Also Wien's peak wavelength and solar-unit values."""
    given = [x is not None for x in (L, R, T)]
    if sum(given) != 2:
        raise InputError("give exactly two of L (luminosity), R (radius) and T (surface temperature)")
    Lv = _astro_f(L, "L") if L is not None else None
    Rv = _astro_f(R, "R") if R is not None else None
    Tv = _astro_f(T, "T") if T is not None else None
    if Lv is None:
        Lv = 4 * math.pi * Rv ** 2 * _SIGMA_SB * Tv ** 4
    elif Rv is None:
        Rv = math.sqrt(Lv / (4 * math.pi * _SIGMA_SB * Tv ** 4))
    else:
        Tv = (Lv / (4 * math.pi * Rv ** 2 * _SIGMA_SB)) ** 0.25
    return Result(L_W=fl(Lv), L_Lsun=fl(Lv / _LSUN), R_m=fl(Rv), R_Rsun=fl(Rv / _RSUN), T_K=fl(Tv),
                  peak_wavelength_nm=fl(_WIEN_B / Tv * 1e9), M_bol=fl(_MSUN_BOL - 2.5 * math.log10(Lv / _LSUN)))


def _astro_magnitude(m=None, M=None, d=None, A=0):
    """Distance modulus m − M = 5 log₁₀(d / 10 pc) + A: give any two of m (apparent), M (absolute), d."""
    Av = _astro_f(A, "A")
    if sum(x is not None for x in (m, M, d)) != 2:
        raise InputError("give exactly two of m (apparent magnitude), M (absolute magnitude) and d (distance)")
    if d is None:
        mu = _astro_f(m, "m") - _astro_f(M, "M") - Av
        dv = 10 * _PC * 10 ** (mu / 5)
        mv, Mv = _astro_f(m, "m"), _astro_f(M, "M")
    else:
        dv = _astro_f(d, "d")
        mu = 5 * math.log10(dv / (10 * _PC))
        if m is None:
            Mv = _astro_f(M, "M")
            mv = Mv + mu + Av
        else:
            mv = _astro_f(m, "m")
            Mv = mv - mu - Av
    return Result(m=fl(mv), M=fl(Mv), distance_modulus=fl(mu), d_pc=fl(dv / _PC), d_ly=fl(dv / _LY), d_m=fl(dv))


def flux_ratio(m1, m2):
    """Brightness ratio F₁/F₂ = 10^{−0.4(m₁ − m₂)} from two magnitudes."""
    return Result(F1_over_F2=fl(10 ** (-0.4 * (_astro_f(m1) - _astro_f(m2)))))


def parallax(p):
    """Distance from parallax: d [pc] = 1 / p [arcsec]. p is in arcseconds, or give a unit:
    parallax(0.768), parallax("768.1 mas"), parallax("0.768 arcsec")."""
    pv = float(value(p, unit="arcsec", name="p"))
    if pv <= 0:
        raise InputError(f"parallax p = {pv}: must be positive (in arcseconds)")
    d = 1 / pv
    return Result(d_pc=fl(d), d_ly=fl(d * _PC / _LY), d_m=fl(d * _PC), d_AU=fl(d * _PC / _AU))


def flux(L, d):
    """Flux F = L / (4π d²) received at distance d."""
    Lv, dv = _astro_f(L, "L"), _astro_f(d, "d")
    return Result(F_W_m2=fl(Lv / (4 * math.pi * dv ** 2)))


def main_sequence(M):
    """Main-sequence scalings from mass (rough, for 0.5–20 M☉): L ≈ M^3.5, R ≈ M^0.8, lifetime
    ≈ 10¹⁰ yr (M/M☉)^{−2.5}, and T from Stefan–Boltzmann. Pass M as '2 M_sun' or in kg."""
    mm = _astro_mass(M) / _MSUN
    L, R = mm ** 3.5, mm ** 0.8
    T = (L * _LSUN / (4 * math.pi * (R * _RSUN) ** 2 * _SIGMA_SB)) ** 0.25
    return Result(L_Lsun=fl(L), R_Rsun=fl(R), T_K=fl(T), lifetime_yr=fl(1e10 * mm ** -2.5),
                  note="power-law scalings; real stars deviate at low and high mass")


def compact_object(M):
    """For mass M: Schwarzschild radius 2GM/c², photon sphere 1.5 r_s, ISCO 3 r_s, Eddington luminosity
    4πGMm_pc/σ_T, Hawking temperature ħc³/(8πGMk_B), and mean density inside r_s."""
    Mv = _astro_mass(M)
    rs = 2 * _G * Mv / _C_LIGHT ** 2
    LE = 4 * math.pi * _G * Mv * _MP * _C_LIGHT / _SIGMA_T
    TH = _HBAR * _C_LIGHT ** 3 / (8 * math.pi * _G * Mv * _KB)
    return Result(r_s_m=fl(rs), r_s_km=fl(rs / 1000), photon_sphere_m=fl(1.5 * rs), isco_m=fl(3 * rs),
                  L_Eddington_W=fl(LE), L_Eddington_Lsun=fl(LE / _LSUN), T_Hawking_K=fl(TH),
                  density_inside_r_s=fl(Mv / (4 / 3 * math.pi * rs ** 3)))


def chandrasekhar_limit(mu_e=2):
    """M_Ch = (ω₃⁰√(3π)/2)(ħc/G)^{3/2} / (μ_e m_H)² ≈ 5.83/μ_e² M☉ (ω₃⁰ = 2.01824, Lane–Emden n = 3)."""
    mu = _astro_f(mu_e, "mu_e")
    M = 2.01824 * math.sqrt(3 * math.pi) / 2 * (_HBAR * _C_LIGHT / _G) ** 1.5 / (mu * _MH) ** 2
    return Result(M_kg=fl(M), M_Msun=fl(M / _MSUN))


def jeans(T, n=None, rho=None, mu=2.33):
    """Jeans mass and length for a cloud at temperature T with number density n (per m³; '1e4 cm^-3'
    works) or mass density ρ; μ = mean molecular weight (2.33 for molecular gas). Free-fall time too."""
    Tv, muv = _astro_f(T, "T"), _astro_f(mu, "mu")
    if (n is None) == (rho is None):
        raise InputError("give exactly one of n (number density) or rho (mass density)")
    rv = _astro_f(rho, "rho") if rho is not None else _astro_f(n, "n") * muv * _MH
    cs2 = _KB * Tv / (muv * _MH)
    lam = math.sqrt(math.pi * cs2 / (_G * rv))
    MJ = 4 / 3 * math.pi * rv * (lam / 2) ** 3
    tff = math.sqrt(3 * math.pi / (32 * _G * rv))
    return Result(M_J_kg=fl(MJ), M_J_Msun=fl(MJ / _MSUN), lambda_J_m=fl(lam), lambda_J_pc=fl(lam / _PC),
                  t_freefall_s=fl(tff), t_freefall_yr=fl(tff / _YR), sound_speed_m_s=fl(math.sqrt(cs2)))


def lane_emden(n, plot=False, show=True, save=None):
    """Polytrope θ″ + (2/ξ)θ′ + θⁿ = 0, θ(0) = 1, θ′(0) = 0, solved numerically: first zero ξ₁,
    −ξ₁²θ′(ξ₁) (mass constant), central-to-mean density ρ_c/ρ̄ = −ξ₁/(3θ′(ξ₁))."""
    nv = _astro_f(n, "n")
    if not 0 <= nv < 5:
        raise InputError(f"n = {nv}: polytropes have a finite surface only for 0 ≤ n < 5")
    from scipy.integrate import solve_ivp

    def rhs(xi, y):
        th, dth = y
        return [dth, -max(th, 0) ** nv - 2 * dth / xi]
    x0 = 1e-6
    y0 = [1 - x0 ** 2 / 6, -x0 / 3]
    surface = lambda xi, y: y[0]
    surface.terminal, surface.direction = True, -1
    sol = solve_ivp(rhs, (x0, 50), y0, events=surface, rtol=1e-10, atol=1e-12, dense_output=True)
    xi1 = float(sol.t_events[0][0])
    dth1 = float(sol.y_events[0][0][1])
    out = Result(n=nv, xi_1=fl(xi1), mass_constant=fl(-xi1 ** 2 * dth1), rho_c_over_rho_mean=fl(-xi1 / (3 * dth1)))
    if plot:
        plt = _plt()
        xs = np.linspace(x0, xi1, 400)
        fig, ax = plt.subplots(figsize=(6.5, 4))
        ax.plot(xs, sol.sol(xs)[0], color=ACCENT, lw=2)
        ax.set_xlabel("ξ")
        ax.set_ylabel("θ(ξ)")
        _style(ax)
        _finish(fig, ax, f"Lane–Emden polytrope, n = {nv:g}", f"first zero ξ₁ = {xi1:.5f}", show, save)
        out["_plot"] = (fig, ax)
    return out


def transit(R_p, R_star="1 R_sun", P=None, M_star="1 M_sun", b=0):
    """Exoplanet transit: depth (R_p/R★)², and with the period P the orbit a (Kepler) and total
    duration T ≈ (P/π) asin(√((R★ + R_p)² − (bR★)²)/a)."""
    Rp, Rs = _astro_f(R_p, "R_p"), _astro_f(R_star, "R_star")
    out = Result(depth=fl((Rp / Rs) ** 2), depth_ppm=fl((Rp / Rs) ** 2 * 1e6))
    if P is not None:
        Pv = _astro_f(P, "P")
        a = (_G * _astro_mass(M_star) * Pv ** 2 / (4 * math.pi ** 2)) ** (1 / 3)
        bv = _astro_f(b, "b")
        chord = math.sqrt(max((Rs + Rp) ** 2 - (bv * Rs) ** 2, 0))
        T = Pv / math.pi * math.asin(min(chord / a, 1))
        out.update(a_m=fl(a), a_AU=fl(a / _AU), duration_s=fl(T), duration_h=fl(T / 3600),
                   transit_probability=fl(Rs / a))
    return out


def radial_velocity(m_p, P, M_star="1 M_sun", e=0, i=90):
    """Stellar radial-velocity semi-amplitude K = (2πG/P)^{1/3} m_p sin i / (M★ + m_p)^{2/3} / √(1 − e²).
    i in degrees."""
    mp, Pv, Ms = _astro_mass(m_p), _astro_f(P, "P"), _astro_mass(M_star)
    K = (2 * math.pi * _G / Pv) ** (1 / 3) * mp * math.sin(math.radians(_astro_f(i, "i"))) / \
        (Ms + mp) ** (2 / 3) / math.sqrt(1 - _astro_f(e, "e") ** 2)
    return Result(K_m_s=fl(K))


def redshift(z=None, v=None, wavelength_emitted=None, wavelength_observed=None, H0=70):
    """Redshift ↔ velocity (relativistic Doppler 1 + z = √((1 + β)/(1 − β))) ↔ wavelengths, and the
    Hubble-law distance v/H₀ (H₀ in km/s/Mpc; valid for z ≪ 1)."""
    if wavelength_emitted is not None and wavelength_observed is not None:
        z = _astro_f(wavelength_observed) / _astro_f(wavelength_emitted) - 1
    if z is None and v is None:
        raise InputError("give z, v, or both wavelengths")
    if z is not None:
        zv = _astro_f(z, "z")
        beta = ((1 + zv) ** 2 - 1) / ((1 + zv) ** 2 + 1)
    else:
        beta = _astro_f(v, "v") / _C_LIGHT
        if abs(beta) >= 1:
            raise InputError("v must be slower than light")
        zv = math.sqrt((1 + beta) / (1 - beta)) - 1
    vv = beta * _C_LIGHT
    d = vv / 1000 / _astro_f(H0, "H0")
    return Result(z=fl(zv), v_m_s=fl(vv), beta=fl(beta), v_classical_m_s=fl(zv * _C_LIGHT),
                  hubble_distance_Mpc=fl(d), hubble_distance_ly=fl(d * 1e6 * _PC / _LY))


def angular_size(D, d):
    """Angular diameter of an object of size D at distance d: θ = 2 atan(D / 2d), in rad, degrees, arcsec."""
    th = 2 * math.atan(_astro_f(D, "D") / (2 * _astro_f(d, "d")))
    return Result(theta_rad=fl(th), theta_deg=fl(math.degrees(th)), theta_arcsec=fl(math.degrees(th) * 3600))


def virial_mass(sigma, R, k=5):
    """Virial mass M ≈ k σ² R / G from velocity dispersion σ and radius R (k ≈ 5 for a uniform sphere)."""
    M = _astro_f(k) * _astro_f(sigma, "sigma") ** 2 * _astro_f(R, "R") / _G
    return Result(M_kg=fl(M), M_Msun=fl(M / _MSUN))


def tidal_acceleration(M, R, d):
    """Tidal stretch across a body of radius R at distance d from mass M: Δa ≈ 2GMR/d³."""
    return Result(delta_a_m_s2=fl(2 * _G * _astro_mass(M) * _astro_f(R, "R") / _astro_f(d, "d") ** 3))


###############################################################################
# toolkit namespaces: lb.circuits, lb.control, ... (also importable: lovebomb.circuits)
###############################################################################

def _toolkit(name, doc, members):
    mod = _types.ModuleType(f"lovebomb.{name}", doc)
    for key, obj in members.items():
        if callable(obj) and getattr(obj, '__name__', key) != key and not isinstance(obj, type):
            try:
                obj.__name__ = obj.__qualname__ = key
            except (AttributeError, TypeError):
                pass
        if inspect.isfunction(obj):
            obj = sf._friendly(obj, f"lb.{name}.{key}")
        elif isinstance(obj, type) and not issubclass(obj, (dict, BaseException)):
            sf._attr_hint(obj)
        setattr(mod, key, obj)
    mod.__all__ = list(members)
    mod.__getattr__ = sf._module_getattr(name, list(members))
    _sys.modules[mod.__name__] = mod
    return mod

control = _toolkit('control', "Control systems: transfer functions, time response and specifications, steady-state error,\nRouth–Hurwitz (special cases, K range), root locus, Bode/Nyquist/polar with margins,\nMason's gain formula, PID and lead/lag design, state space (e^{At}, controllability,\nobservability, pole placement, observers, Lyapunov) and describing functions.", {"TF": TF, "StateSpace": StateSpace, "ilaplace": ilaplace, "routh": routh, "mason": mason, "block_reduce": block_reduce, "pid": pid, "ziegler_nichols": ziegler_nichols, "ultimate_gain": ultimate_gain, "lead_design": lead_design, "lyapunov": lyapunov, "describing_function": describing_function, "limit_cycle": limit_cycle})
circuits = _toolkit('circuits', 'Circuits: SPICE-style netlists solved by modified nodal analysis (DC, AC phasors, Laplace),\nnetwork theorems, graph-theoretic loop analysis, two-ports, Foster/Cauer synthesis,\nbridges, three-phase and power-factor work.\n\nA netlist is one element per line (``*`` / ``#`` start a comment, ground is ``0`` or ``gnd``)::\n\n    R1 1 2 10k          resistor            C1 2 0 1u ic=5      capacitor (+ initial voltage)\n    L1 2 3 10m ic=0.2   inductor (+ initial current a→b)       K1 L1 L2 0.9   coupling\n    V1 1 0 12           voltage source (+ at the first node)    I1 0 2 2m      current 0 → 2 through it\n    E1 a b c d 10       VCVS  V(a,b) = 10 V(c,d)                G1 a b c d gm  VCCS  a → b\n    F1 a b V1 50        CCCS  50·I(V1)                          H1 a b V1 1k   CCVS\n    OA1 p n out         ideal op-amp (V+ = V−, no input current)\n\nValues take engineering suffixes (10k, 4.7u, 1M = mega, 5m = milli), symbols (R, gm) and,\nfor sources, expressions in t (``10 e^(-2t)``) or phasors (``230∠-30``).', {"Circuit": Circuit, "Element": Element, "TwoPort": TwoPort, "series": series, "parallel": parallel, "impedance": impedance, "delta_to_star": delta_to_star, "star_to_delta": star_to_delta, "resonance": resonance, "waveform": waveform, "complex_power": complex_power, "power_factor_correction": power_factor_correction, "three_phase": three_phase, "two_wattmeter": two_wattmeter, "unbalanced_star": unbalanced_star, "bridge_balance": bridge_balance, "wheatstone": wheatstone, "maxwell": maxwell, "hay": hay, "schering": schering, "wien": wien, "foster1": foster1, "foster2": foster2, "cauer1": cauer1, "cauer2": cauer2, "is_hurwitz": is_hurwitz, "is_positive_real": is_positive_real, "network_function": network_function, "GROUND": GROUND})
electronics = _toolkit('electronics', 'Electronics: diodes and load lines, rectifiers and filters, Zener regulation, BJT/MOSFET bias\n(BJTs solved as netlists with the large-signal model), small-signal and h-parameter amplifiers,\nop-amp stages, oscillators derived from the Barkhausen criterion, power amplifiers, 555 timers,\nfeedback, digital logic (Quine–McCluskey with steps, number codes, counter design) and data converters.', {"thermal_voltage": thermal_voltage, "diode": diode, "diode_circuit": diode_circuit, "rectifier": rectifier, "zener_regulator": zener_regulator, "bjt_dc": bjt_dc, "bjt_bias": bjt_bias, "hybrid_pi": hybrid_pi, "h_amplifier": h_amplifier, "ce_amplifier": ce_amplifier, "mosfet_bias": mosfet_bias, "jfet_bias": jfet_bias, "opamp": opamp, "opamp_specs": opamp_specs, "phase_shift_oscillator": phase_shift_oscillator, "wien_oscillator": wien_oscillator, "lc_oscillator": lc_oscillator, "crystal": _electronics_crystal, "power_amplifier": power_amplifier, "timer555": timer555, "feedback_amp": feedback_amp, "cutoff": cutoff, "miller": _electronics_miller, "quine_mccluskey": quine_mccluskey, "kmap": kmap, "convert": convert, "twos_complement": twos_complement, "gray": gray, "bcd": bcd, "hamming": hamming, "counter_design": counter_design, "adc_dac": adc_dac, "r2r_dac": r2r_dac})
signals = _toolkit('signals', 'Signals & systems, DSP and communications: energy/power, system properties, convolution\n(continuous and discrete), Fourier series/transform, sampling and aliasing, z-domain systems,\nDFT/FFT with steps, FIR window and IIR (Butterworth/Chebyshev, bilinear, impulse invariance)\ndesign, AM/FM/PCM, digital-modulation error rates, information theory, noise, antennas\nand wireless link budgets.', {"energy_power": energy_power, "system_properties": system_properties, "stability": stability, "convolve": convolve, "convolve_discrete": convolve_discrete, "fourier_series": fourier_series, "fourier_transform": fourier_transform, "sampling": sampling, "difference_equation": difference_equation, "z_system": z_system, "freq_response_z": freq_response_z, "dft": dft, "fft": fft, "fir_window": fir_window, "butterworth": butterworth, "chebyshev1": chebyshev1, "bilinear": bilinear, "impulse_invariance": impulse_invariance, "am": am, "fm": fm, "pcm": pcm, "delta_modulation": delta_modulation, "ber": ber, "ber_plot": ber_plot, "entropy": entropy, "huffman": huffman, "shannon_fano": shannon_fano, "channel": channel, "bsc_capacity": bsc_capacity, "shannon_capacity": shannon_capacity, "linear_block_code": linear_block_code, "crc": crc, "thermal_noise": thermal_noise, "friis_noise": friis_noise, "friis": friis, "radar_range": radar_range, "cellular": cellular, "hata": hata, "directivity": directivity, "dipole": dipole, "array_factor": array_factor, "polar_pattern": polar_pattern, "aperture": aperture, "n": _signals_n, "z": z})
em = _toolkit('em', "Electromagnetics: Coulomb fields and potentials, continuous charge distributions by\nintegration, Gauss/divergence and Maxwell-equation checks (lb.vector), capacitance and\ninductance, Biot–Savart, Faraday, Poynting, plane waves in lossy media, reflection,\ntransmission lines (Z_in, Γ, VSWR, stubs, Smith chart), waveguides and cavities,\nmethod of images, multipoles, Laplace's equation with Legendre series, magnetic circuits.", {"point_charges": point_charges, "force_between": force_between, "charge_distribution": charge_distribution, "gauss_law": gauss_law, "potential_field": potential_field, "maxwell_check": maxwell_check, "capacitance": capacitance, "inductance": inductance, "energy_density": energy_density, "biot_savart": biot_savart, "loop_axis_derivation": loop_axis_derivation, "force_on_wire": force_on_wire, "parallel_wires": parallel_wires, "faraday": _em_faraday, "magnetic_circuit": magnetic_circuit, "plane_wave": plane_wave, "wave_equation_check": wave_equation_check, "poynting": poynting, "reflection": reflection, "line_parameters": line_parameters, "transmission_line": transmission_line, "quarter_wave": quarter_wave, "single_stub": single_stub, "smith": smith, "waveguide": waveguide, "cavity": cavity, "circular_waveguide": circular_waveguide, "image_charge": image_charge, "multipole": multipole, "sphere_potential": sphere_potential})
power = _toolkit('power', 'Electrical machines, power electronics, power systems, drives, switchgear and measurements:\nDC machines, transformers (tests, regulation, all-day efficiency), induction motors (equivalent\ncircuit, torque–slip), synchronous machines (regulation, power angle, V-curves), controlled\nrectifiers and choppers by integration, inverter harmonics by Fourier series, per-unit, line\nconstants, ABCD models, sag, corona, string efficiency, Y-bus, Gauss–Seidel / Newton–Raphson\nload flow, symmetrical components and faults, swing equation and equal-area criterion,\neconomic dispatch, drive dynamics, restriking voltage, travelling waves, meter extension\nand error propagation.', {"dc_emf": dc_emf, "dc_machine": dc_machine, "dc_speed": dc_speed, "swinburne": swinburne, "transformer_emf": transformer_emf, "transformer_tests": transformer_tests, "transformer_performance": transformer_performance, "all_day_efficiency": all_day_efficiency, "autotransformer": autotransformer, "induction_motor": induction_motor, "slip_speed": slip_speed, "starting": starting, "alternator_regulation": alternator_regulation, "power_angle": power_angle, "v_curves": v_curves, "salient_pole": salient_pole, "controlled_rectifier": controlled_rectifier, "chopper": chopper, "inverter_harmonics": inverter_harmonics, "ac_voltage_controller": ac_voltage_controller, "per_unit": per_unit, "gmd_gmr": gmd_gmr, "line_constants": line_constants, "abcd_line": abcd_line, "line_performance": line_performance, "sag": sag, "corona": corona, "string_efficiency": string_efficiency, "cable": cable, "ybus": ybus, "load_flow": load_flow, "symmetrical_components": symmetrical_components, "fault": fault, "short_circuit_mva": short_circuit_mva, "swing_equation": swing_equation, "equal_area": equal_area, "economic_dispatch": economic_dispatch, "drive_dynamics": drive_dynamics, "motor_heating": motor_heating, "restriking_voltage": restriking_voltage, "current_chopping": current_chopping, "breaker_rating": breaker_rating, "travelling_wave": travelling_wave, "paschen": paschen, "load_curve": load_curve, "hydro": hydro, "wind": wind, "tariff": tariff, "meter_extension": meter_extension, "error_propagation": error_propagation, "wattmeter_3ph": wattmeter_3ph, "energy_meter": energy_meter})
mechanics = _toolkit('mechanics', "Engineering mechanics, strength of materials, machine dynamics and FEM: resultants and\nequilibrium, trusses (method of joints and the stiffness method), friction and belts,\ncomposite sections, kinematics, Mohr's circle (principal stresses as eigenvalues), beams by\nsingularity functions (SFD, BMD, slope, deflection), torsion, buckling, cylinders, springs,\nvibrations (free, damped, forced, transmissibility, 2-DOF), mechanisms (four-bar,\nslider–crank, gears, cams), flywheels, governors, balancing, gyroscopes, shaft and bearing\ndesign, and influence lines.", {"resultant": resultant, "equilibrium": _mechanics_equilibrium, "truss": truss, "truss_stiffness": truss_stiffness, "incline": incline, "belt": belt, "screw_jack": screw_jack, "section": section, "motion": motion, "projectile": projectile, "mohr": mohr, "strain_rosette": strain_rosette, "Beam": Beam, "bending_stress": bending_stress, "torsion": torsion, "euler_buckling": euler_buckling, "cylinder": cylinder, "spring": spring, "strain_energy": strain_energy, "sdof": sdof, "forced_response": forced_response, "log_decrement": log_decrement, "two_dof": two_dof, "whirling": whirling, "four_bar": four_bar, "slider_crank": slider_crank, "gears": gears, "gear_train": gear_train, "cam": cam, "flywheel": flywheel, "governor": governor, "balance": balance, "gyroscope": gyroscope, "shaft_design": shaft_design, "bearing_life": bearing_life, "fatigue": fatigue, "influence_line": influence_line, "fem_bar": fem_bar, "x": _mechanics_x})
thermal = _toolkit('thermal', 'Thermodynamics, heat transfer, fluid mechanics, turbomachines and refrigeration (ideal-gas and\nproperty-free calculations): processes and polytropic work, entropy change, air-standard cycles\n(Carnot, Otto, Diesel, dual, Brayton, Stirling) and vapour-compression COP, conduction through\ncomposite walls and cylinders, critical insulation radius, fins (ODE solved by lovebomb), lumped\ncapacitance, transient conduction (PDE by series), LMTD and ε-NTU exchangers, radiation;\nhydrostatics, Bernoulli, Reynolds number, Darcy/Colebrook friction, Hagen–Poiseuille,\npipes in series/parallel, boundary layers, dimensional analysis, pumps and turbines.', {"process": process, "entropy_change": entropy_change, "mixing_entropy": mixing_entropy, "carnot": carnot, "air_cycle": air_cycle, "otto_states": otto_states, "vapour_compression": vapour_compression, "psychrometry": psychrometry, "conduction": conduction, "critical_radius": critical_radius, "fin": fin, "lumped": lumped, "slab_transient": slab_transient, "lmtd": lmtd, "effectiveness_ntu": effectiveness_ntu, "radiation": radiation, "convection": convection, "hydrostatics": hydrostatics, "bernoulli": bernoulli, "venturi": venturi, "reynolds": reynolds, "friction_factor": friction_factor, "pipe_flow": pipe_flow, "pipes_parallel": pipes_parallel, "boundary_layer": boundary_layer, "drag": drag, "buckingham_pi": buckingham_pi, "pump": pump, "affinity": affinity, "pelton": pelton, "impulse_stage": impulse_stage, "compressor": compressor})
civil = _toolkit('civil', 'Civil engineering: soil phase relations, permeability, flow nets, Terzaghi consolidation (PDE by\nFourier series, degree of consolidation), settlement, shear strength (Mohr–Coulomb), earth pressure\n(Rankine/Coulomb), bearing capacity, slope stability (infinite slope); open-channel flow (Manning,\nnormal and critical depth, specific energy, hydraulic jump); hydrology (rational method, unit\nhydrograph convolution, Horton infiltration); traffic flow (Greenshields) and highway geometry;\nsurveying (traverse closure); project scheduling (CPM/PERT with probabilities).', {"phase_relations": phase_relations, "permeability": permeability, "flow_net": flow_net, "effective_stress": effective_stress, "consolidation": consolidation, "settlement": settlement, "mohr_coulomb": mohr_coulomb, "shear_tests": shear_tests, "earth_pressure": earth_pressure, "bearing_capacity": bearing_capacity, "infinite_slope": infinite_slope, "manning": manning, "specific_energy": specific_energy, "hydraulic_jump": hydraulic_jump, "best_section": best_section, "rational_method": rational_method, "unit_hydrograph": unit_hydrograph, "horton": horton, "phi_index": phi_index, "traffic": traffic, "sight_distance": sight_distance, "superelevation": superelevation, "traverse": traverse, "cpm": cpm, "crashing": crashing})
chemical = _toolkit('chemical', "Chemical engineering: material balances (linear systems), stoichiometry and conversion, vapour\npressure (Antoine, Clausius–Clapeyron), Raoult's-law VLE (bubble/dew points, flash, x–y diagram,\nrelative volatility), McCabe–Thiele distillation, reactor design (batch, CSTR, PFR, series/\nparallel, Levenspiel plots, multiple reactions A → B → C by lovebomb ODE systems), residence-time\ndistributions, diffusion and mass-transfer coefficients, and process-control models.", {"material_balance": material_balance, "mixer": mixer, "reaction_extent": reaction_extent, "combustion": combustion, "antoine": antoine, "clausius_clapeyron": clausius_clapeyron, "raoult": raoult, "flash": flash, "xy_diagram": xy_diagram, "mccabe_thiele": mccabe_thiele, "relative_volatility": relative_volatility, "rate_law_integrated": rate_law_integrated, "reactor": reactor, "reactors_in_series": reactors_in_series, "levenspiel": levenspiel, "series_reactions": series_reactions, "parallel_reactions": parallel_reactions, "arrhenius": arrhenius, "rtd": rtd, "diffusion": diffusion, "mass_transfer_coefficient": mass_transfer_coefficient, "absorption_ntu": absorption_ntu, "drying": drying, "first_order_process": first_order_process, "second_order_process": second_order_process, "cohen_coon": cohen_coon})
chemistry = _toolkit('chemistry', "Chemistry: electrochemistry (Nernst, cell EMF and ΔG/K, concentration cells, Kohlrausch, Debye–Hückel,\nButler–Volmer/Tafel, Faraday's laws, batteries and fuel cells, corrosion rates), solar-cell I–V and\nmaximum power, kinetics (integrated laws, half-lives, fits, Arrhenius/Eyring, steady-state and\nMichaelis–Menten-type mechanisms), equilibrium and thermochemistry, adsorption isotherms, Hückel\nmolecular orbitals, crystal-field splitting and magnetic moments, point-group character tables\nwith reduction of representations and IR/Raman activity, spectroscopy (Beer–Lambert), water\nhardness and polymer molecular weights.", {"nernst": nernst, "cell": cell, "concentration_cell": concentration_cell, "temperature_coefficient": temperature_coefficient, "kohlrausch": kohlrausch, "degree_of_dissociation": degree_of_dissociation, "ionic_strength": ionic_strength, "butler_volmer": butler_volmer, "tafel_fit": tafel_fit, "faraday": _chemistry_faraday, "battery": battery, "fuel_cell": fuel_cell, "corrosion_rate": corrosion_rate, "pourbaix_line": pourbaix_line, "solar_cell": solar_cell, "kinetics_fit": kinetics_fit, "half_life": half_life, "eyring": eyring, "steady_state": steady_state, "equilibrium": _chemistry_equilibrium, "ice_table": ice_table, "hess": hess, "adsorption": adsorption, "huckel": huckel, "particle_in_box_dye": particle_in_box_dye, "cfse": cfse, "character_table": character_table, "reduce_representation": reduce_representation, "beer_lambert": beer_lambert, "calibration": calibration, "ir_frequency": ir_frequency, "nmr_shift": nmr_shift, "mass_spec_isotopes": mass_spec_isotopes, "hardness": hardness, "edta_hardness": edta_hardness, "lime_soda": lime_soda, "polymer_mw": polymer_mw, "degree_of_polymerisation": degree_of_polymerisation, "carothers": carothers})
biology = _toolkit('biology', 'Quantitative biology: enzyme kinetics (Michaelis–Menten, Lineweaver–Burk/Eadie–Hofstee fits,\ninhibition, Hill), microbial growth (exponential, logistic, Monod, chemostat), population dynamics\n(Lotka–Volterra, competition, Leslie matrices) with equilibria and Jacobian stability (phase\nplane), epidemics (SIR/SEIR), Mendelian genetics with chi-square tests (lb.stats), Hardy–Weinberg,\nlinkage mapping, selection and genetic drift, membrane potentials (Nernst/GHK), FitzHugh–Nagumo,\npharmacokinetics, sequence statistics and biostatistics helpers.', {"michaelis_menten": michaelis_menten, "enzyme_fit": enzyme_fit, "hill": hill, "growth": growth, "chemostat": chemostat, "lotka_volterra": lotka_volterra, "competition": competition, "leslie": leslie, "sir": sir, "punnett": punnett, "chi_square": chi_square, "hardy_weinberg": hardy_weinberg, "linkage": linkage, "selection": selection, "genetic_drift": genetic_drift, "ne_effective": ne_effective, "nernst_potential": nernst_potential, "ghk": ghk, "fitzhugh_nagumo": fitzhugh_nagumo, "pharmacokinetics": pharmacokinetics, "sequence_stats": sequence_stats, "translate": translate, "jukes_cantor": jukes_cantor, "describe": describe, "t_test": t_test, "anova": anova})
earth = _toolkit('earth', "Earth and climate science: seismic wave speeds from elastic moduli, S–P epicentral distance and\ntriangulation, Snell's law through layers and refraction-survey depths, magnitudes and energy,\nradiometric dating and isochron regression, gravity anomalies (buried sphere/cylinder, Bouguer),\nisostasy, the barometric formula and scale height, lapse rates and potential temperature,\nClausius–Clapeyron saturation vapour pressure, Coriolis/geostrophic/thermal wind, radiative\nbalance and a layered greenhouse model, climate sensitivity, heat flow, and ocean waves.", {"seismic_velocities": seismic_velocities, "sp_distance": sp_distance, "locate_epicentre": locate_epicentre, "snell_layers": snell_layers, "refraction_survey": refraction_survey, "magnitude": magnitude, "gutenberg_richter": gutenberg_richter, "radiometric_age": radiometric_age, "isochron": isochron, "decay_series_equilibrium": decay_series_equilibrium, "gravity_anomaly": gravity_anomaly, "bouguer": bouguer, "isostasy": isostasy, "barometric": barometric, "lapse_rate": lapse_rate, "potential_temperature": potential_temperature, "saturation_vapour_pressure": saturation_vapour_pressure, "coriolis": coriolis, "geostrophic_wind": geostrophic_wind, "thermal_wind": thermal_wind, "rossby_number": rossby_number, "radiative_balance": radiative_balance, "leaky_greenhouse": leaky_greenhouse, "co2_forcing": co2_forcing, "energy_balance_model": energy_balance_model, "heat_flow": heat_flow, "ocean_wave": ocean_wave})
computing = _toolkit('computing', "Computing and data science: algorithm analysis (master theorem, recurrences solved by lovebomb,\ngrowth-rate comparison by limits, loop operation counts by summation), number representation\n(IEEE-754 decoding, machine epsilon, floating-point error), regression (least squares with normal\nequations, polynomial fits, R², logistic regression with symbolic gradients and Newton's method),\nPCA by eigen-decomposition, gradient descent on symbolic functions, Markov chains / PageRank,\nqueueing (lb.markov), information measures, confusion-matrix metrics and k-means.", {"master_theorem": master_theorem, "recurrence": recurrence, "compare_growth": compare_growth, "loop_count": loop_count, "ieee754": ieee754, "float_error": float_error, "least_squares": least_squares, "multiple_regression": multiple_regression, "logistic_regression": logistic_regression, "gradient_descent": gradient_descent, "pca": pca, "kmeans": kmeans, "confusion_metrics": confusion_metrics, "cross_entropy": cross_entropy, "pagerank": pagerank, "markov_chain": markov_chain, "queue": queue, "amdahl": amdahl, "cache_performance": cache_performance, "n": _computing_n})
quantum = _toolkit('quantum', 'Quantum mechanics: wave packets and operators, particle in a box, harmonic oscillator,\nhydrogen atom, angular momentum and spin (matrices, Clebsch–Gordan), commutators,\ntime-independent perturbation theory, the variational method, WKB, barriers and wells,\nthe Born approximation, time evolution and two-level systems, and quantum information\n(states, gates, circuits, Bell states, density matrices, entanglement).', {"de_broglie": de_broglie, "compton": compton, "photoelectric": photoelectric, "uncertainty": uncertainty, "normalize": normalize, "expectation": expectation, "check_schrodinger": check_schrodinger, "particle_in_box": particle_in_box, "harmonic_oscillator": harmonic_oscillator, "hydrogen": hydrogen, "finite_well": finite_well, "step_potential": step_potential, "tunneling": tunneling, "wkb": wkb, "commutator": commutator, "angular_momentum": angular_momentum, "pauli": pauli, "spin_measurement": spin_measurement, "clebsch_gordan": clebsch_gordan, "add_angular_momenta": add_angular_momenta, "perturbation": perturbation, "first_order": first_order, "variational": _quantum_variational, "born": born, "two_level": _quantum_two_level, "time_evolution": time_evolution, "ket": ket, "gate": gate, "circuit": circuit, "bell_states": bell_states, "density_matrix": density_matrix, "x": _quantum_x, "r": r, "hbar": hbar, "m": m})
classical = _toolkit('classical', 'Classical mechanics: Lagrangian and Hamiltonian mechanics (equations of motion, momenta,\ncyclic coordinates, energy), Poisson brackets, central forces and Kepler orbits, small\noscillations and normal modes, inertia tensors, rotating frames, Rutherford scattering,\nrockets, and the calculus of variations through lb.advanced.euler_lagrange.', {"lagrangian": lagrangian, "hamiltonian": hamiltonian, "poisson_bracket": poisson_bracket, "variational": _classical_variational, "central_force": central_force, "kepler": kepler, "orbit_from_energy": orbit_from_energy, "normal_modes": normal_modes, "coupled_pendulums": coupled_pendulums, "inertia_tensor": inertia_tensor, "rotating_frame": rotating_frame, "foucault": foucault, "rutherford": rutherford, "rocket": rocket, "reduced_mass": reduced_mass})
statmech = _toolkit('statmech', 'Thermal and statistical physics: partition functions → U, F, S, C_v; ideal and real gases\n(Sackur–Tetrode, van der Waals critical constants, Maxwell relations), Maxwell–Boltzmann speeds,\nBose–Einstein and Fermi–Dirac statistics, blackbody radiation, Einstein and Debye solids,\nthe 1-D Ising model by transfer matrix and mean-field theory, random walks.', {"partition_function": partition_function, "two_level": _statmech_two_level, "quantum_oscillator": quantum_oscillator, "sackur_tetrode": sackur_tetrode, "van_der_waals": van_der_waals, "maxwell_relations": maxwell_relations, "maxwell_boltzmann": maxwell_boltzmann, "occupancy": occupancy, "fermi_gas": fermi_gas, "bose_condensation": bose_condensation, "blackbody": blackbody, "einstein_solid": einstein_solid, "debye": debye, "ising_1d": ising_1d, "mean_field_ising": mean_field_ising, "random_walk": random_walk, "boltzmann_ratio": boltzmann_ratio, "T": T, "beta": beta})
solidstate = _toolkit('solidstate', 'Solid-state physics and devices: crystal structures (APF, density), Miller planes and\nd-spacings, Bragg diffraction with structure-factor selection rules, reciprocal lattices,\nphonon dispersion, free electrons, the Kronig–Penney model, semiconductors (nᵢ, Fermi\nlevel, conductivity, Hall effect, p–n junctions), magnetism (Curie, Langevin, Brillouin),\nsuperconductivity and dielectrics.', {"crystal": _solidstate_crystal, "lattice_constant": lattice_constant, "miller": _solidstate_miller, "plane_angle": plane_angle, "structure_factor": structure_factor, "bragg": bragg, "reciprocal_lattice": reciprocal_lattice, "phonons": phonons, "kronig_penney": kronig_penney, "semiconductor": semiconductor, "hall": hall, "pn_junction": pn_junction, "langevin": langevin, "curie_weiss": curie_weiss, "superconductor": superconductor, "clausius_mossotti": clausius_mossotti, "moseley": moseley})
optics = _toolkit('optics', "Optics, lasers and fibres: interference (Young, thin films, Newton's rings, Michelson),\ndiffraction (single slit, double slit, grating, resolving power), polarisation (Malus,\nBrewster, wave plates), geometrical optics (thin lenses, lensmaker, mirrors, ray-transfer\nmatrices), lasers (Einstein coefficients, Boltzmann populations, threshold gain, cavity\nmodes, coherence) and optical fibres (NA, V-number, modes, attenuation, dispersion).", {"young": young, "thin_film": thin_film, "antireflection": antireflection, "newton_rings": newton_rings, "michelson": michelson, "single_slit": single_slit, "double_slit": double_slit, "grating": grating, "resolving_power": resolving_power, "malus": malus, "brewster": brewster, "wave_plate": wave_plate, "specific_rotation": specific_rotation, "thin_lens": thin_lens, "mirror": mirror, "lensmaker": lensmaker, "lens_combination": lens_combination, "ray_matrix": ray_matrix, "einstein_coefficients": einstein_coefficients, "spontaneous_vs_stimulated": spontaneous_vs_stimulated, "population": population, "laser_threshold": laser_threshold, "cavity_modes": cavity_modes, "coherence": coherence, "gaussian_beam": gaussian_beam, "fiber": fiber, "attenuation": attenuation, "link_budget": link_budget})
atomic = _toolkit('atomic', "Atomic, molecular and nuclear physics: Bohr model and spectral series, quantum defects,\nLandé g and Zeeman patterns, LS term symbols with Hund's rules, fine structure, molecular\nrotation–vibration spectra, radioactive decay and Bateman chains (lovebomb ODE systems),\nthe semi-empirical mass formula, Q-values and thresholds, nuclear radii.", {"bohr": bohr, "spectral_line": spectral_line, "series_table": series_table, "quantum_defect": quantum_defect, "lande_g": lande_g, "zeeman": zeeman, "term_symbols": term_symbols, "fine_structure": fine_structure, "rotational": rotational, "vibrational": vibrational, "decay": decay, "bateman": bateman, "semf": semf, "binding_energy": binding_energy, "q_value": q_value, "nuclear_radius": nuclear_radius, "carbon_dating": carbon_dating})
relativity = _toolkit('relativity', 'Special and general relativity: Lorentz factors and transformations, velocity addition,\ntime dilation, length contraction, four-momentum and invariant mass, relativistic Doppler;\nmetrics through lb.advanced.Metric with the Einstein tensor, Schwarzschild geometry\n(vacuum check, horizon, time dilation, orbits, precession, light bending), and Friedmann\ncosmology.', {"gamma": gamma, "lorentz": lorentz, "boost_matrix": boost_matrix, "velocity_addition": velocity_addition, "time_dilation": time_dilation, "length_contraction": length_contraction, "energy_momentum": energy_momentum, "invariant_mass": invariant_mass, "threshold": threshold, "doppler": doppler, "einstein_tensor": einstein_tensor, "schwarzschild": schwarzschild, "perihelion_precession": perihelion_precession, "light_bending": light_bending, "friedmann": friedmann, "hubble": hubble})
mathphys = _toolkit('mathphys', "Mathematical methods: special functions (Hermite, Laguerre, Legendre, Bessel, Chebyshev,\nspherical harmonics) with ODE, orthogonality and recurrence checks; Green's functions for\ntwo-point boundary problems; curvilinear vector operators from scale factors; Picard\niteration; phase-plane analysis of 2-D systems; Jordan canonical form and matrix functions;\nconvergence tests for series; Levi-Civita/rotation utilities.", {"special": special, "green_function": green_function, "curvilinear": curvilinear, "picard": picard, "phase_plane": phase_plane, "jordan": jordan, "series_test": series_test, "power_series_radius": power_series_radius, "levi_civita_identity": levi_civita_identity, "rotation": rotation})
astro = _toolkit('astro', "Astrophysics: orbits (Kepler's third law, vis-viva, Hohmann transfers, Hill sphere, Roche limit),\nstars (Stefan–Boltzmann, Wien, magnitudes and distance modulus, parallax, flux, main-sequence scalings),\ncompact objects (Schwarzschild radius, Eddington luminosity, Chandrasekhar limit, Hawking temperature),\nstar formation (Jeans mass, free-fall time), polytropes (Lane–Emden), exoplanets (transits, radial\nvelocity), redshift and Hubble distance. Inputs take units: '1 AU', '1 M_sun', '5778 K', '10 pc'.", {"kepler": _astro_kepler, "orbit": orbit, "escape_velocity": escape_velocity, "hohmann": hohmann, "hill_sphere": hill_sphere, "roche_limit": roche_limit, "synodic_period": synodic_period, "star": star, "magnitude": _astro_magnitude, "flux_ratio": flux_ratio, "parallax": parallax, "flux": flux, "main_sequence": main_sequence, "compact_object": compact_object, "chandrasekhar_limit": chandrasekhar_limit, "jeans": jeans, "lane_emden": lane_emden, "transit": transit, "radial_velocity": radial_velocity, "redshift": redshift, "angular_size": angular_size, "virial_mass": virial_mass, "tidal_acceleration": tidal_acceleration})

TOOLKITS = ['control', 'circuits', 'electronics', 'signals', 'em', 'power', 'mechanics', 'thermal', 'civil', 'chemical', 'chemistry', 'biology', 'earth', 'computing', 'quantum', 'classical', 'statmech', 'solidstate', 'optics', 'atomic', 'relativity', 'astro', 'mathphys']
__all__ = ["const", "value", "vector", "phasor", "polar", "fl", "fn", "s", "t", "w", "j"] + TOOLKITS
__version__ = "0.1.0"
