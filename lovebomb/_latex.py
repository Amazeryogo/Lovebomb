"""LaTeX → the plain text lb.parse and lb.formula read. Written from scratch; no dependencies.

    from_latex(r"E = \\frac{hc}{\\lambda}")                 # 'E = (h c)/lambda'
    from_latex(r"\\frac{\\partial u}{\\partial t} = \\alpha \\frac{\\partial^2 u}{\\partial x^2}")   # 'u_t = alpha u_xx'
    from_latex(r"\\ddot{x} + \\omega^2 x = 0")              # "x'' + omega^2 x = 0"
"""
from __future__ import annotations

import re

from ._maths import InputError

_TOKEN = re.compile(r"\\[A-Za-z]+|\\.|\d+(?:\.\d+)?|\s+|.", re.S)

_GREEK = ("alpha beta gamma delta epsilon zeta eta theta iota kappa lambda mu nu xi omicron pi rho sigma tau "
          "upsilon phi chi psi omega Gamma Delta Theta Lambda Xi Pi Sigma Upsilon Phi Psi Omega").split()
_SYMBOLS = {**{g: g for g in _GREEK},
            "varepsilon": "epsilon", "varphi": "phi", "vartheta": "theta", "varrho": "rho", "varsigma": "sigma",
            "varpi": "pi", "ell": "l", "hbar": "hbar", "infty": "oo", "partial": "∂", "mathrm_d": "d",
            "imath": "i", "jmath": "j"}
_FUNCS = {"sin": "sin", "cos": "cos", "tan": "tan", "cot": "cot", "sec": "sec", "csc": "csc",
          "sinh": "sinh", "cosh": "cosh", "tanh": "tanh", "coth": "coth", "arcsin": "asin", "arccos": "acos",
          "arctan": "atan", "ln": "ln", "log": "log", "lg": "log", "exp": "exp", "max": "max", "min": "min",
          "det": "det", "sgn": "sign", "erf": "erf"}
_OPS = {"cdot": "*", "times": "*", "ast": "*", "div": "/", "approx": "=", "simeq": "=", "equiv": "=",
        "coloneqq": "=", "eqqcolon": "=", "to": "->", "prime": "'", "lbrace": "(", "rbrace": ")",
        "lvert": "|", "rvert": "|", "vert": "|", "lfloor": "floor(", "rfloor": ")", "lceil": "ceiling(",
        "rceil": ")", "{": "(", "}": ")", "|": "|", "%": "", "&": "", "$": "", "#": ""}
_SPACE = {",", ";", ":", "!", " ", "quad", "qquad", "enspace", "thinspace", "medspace", "thickspace", "displaystyle",
          "textstyle", "nonumber", "notag", "left", "right", "big", "Big", "bigg", "Bigg", "bigl", "bigr", "Bigl",
          "Bigr", "biggl", "biggr", "middle", "limits", "nolimits"}
_WRAPPERS = {"text", "mathrm", "mathbf", "mathit", "mathsf", "mathtt", "mathcal", "mathbb", "mathfrak",
             "boldsymbol", "bm", "vec", "mathbfit", "operatorname", "textrm", "textit", "textbf", "hat",
             "tilde", "bar", "overline", "widehat", "widetilde", "underline", "mbox"}
_DROP_WITH_ARG = {"label", "tag", "eqref", "ref", "hspace", "vspace", "phantom", "hphantom", "vphantom"}
_UNSUPPORTED = {
    "int": "integrals", "iint": "integrals", "iiint": "integrals", "oint": "integrals", "sum": "sums",
    "prod": "products", "lim": "limits", "nabla": "∇ (grad/div/curl: see lb.vector)",
    "leq": "inequalities", "le": "inequalities", "geq": "inequalities", "ge": "inequalities",
    "neq": "inequalities", "ne": "inequalities", "lt": "inequalities", "gt": "inequalities",
    "ll": "inequalities", "gg": "inequalities", "propto": "proportionality (∝ has no constant)",
    "langle": "bra-kets", "rangle": "bra-kets", "otimes": "tensor products", "binom": "binomials",
    "pmatrix": "matrices", "bmatrix": "matrices", "matrix": "matrices",
}


class _Reader:
    def __init__(self, tex):
        self.toks = [t for t in _TOKEN.findall(tex)]
        self.i = 0

    def peek(self, skip_space=True):
        j = self.i
        while skip_space and j < len(self.toks) and self.toks[j].isspace():
            j += 1
        return self.toks[j] if j < len(self.toks) else None

    def next(self, skip_space=True):
        while skip_space and self.i < len(self.toks) and self.toks[self.i].isspace():
            self.i += 1
        if self.i >= len(self.toks):
            return None
        t = self.toks[self.i]
        self.i += 1
        return t

    def group(self):
        """One argument: {…} (converted) or a single token."""
        t = self.next()
        if t is None:
            raise InputError("a command is missing its argument at the end of the LaTeX")
        if t == "{":
            depth, start = 1, self.i
            while self.i < len(self.toks):
                if self.toks[self.i] == "{":
                    depth += 1
                elif self.toks[self.i] == "}":
                    depth -= 1
                    if depth == 0:
                        inner = "".join(self.toks[start:self.i])
                        self.i += 1
                        return _convert(inner)
                self.i += 1
            raise InputError("a { in the LaTeX is never closed")
        self.i -= 1
        return _convert_tokens(self, one=True)

    def raw_group(self):
        """The text of a {…} argument, unconverted (for \\text{…} and \\begin{…})."""
        if self.peek() != "{":
            return self.next() or ""
        self.next()
        depth, start = 1, self.i
        while self.i < len(self.toks):
            if self.toks[self.i] == "{":
                depth += 1
            elif self.toks[self.i] == "}":
                depth -= 1
                if depth == 0:
                    out = "".join(self.toks[start:self.i])
                    self.i += 1
                    return out
            self.i += 1
        raise InputError("a { in the LaTeX is never closed")


def _wrap(s):
    """Brackets around s unless it is a single name, number or already bracketed."""
    s = s.strip()
    if re.fullmatch(r"[\w.']+|∂", s) or (s.startswith("(") and s.endswith(")") and _balanced(s[1:-1])):
        return s
    return f"({s})"


def _balanced(s):
    d = 0
    for c in s:
        d += c == "("
        d -= c == ")"
        if d < 0:
            return False
    return d == 0


_DERIV_NUM = re.compile(r"^(d|∂)\s*(?:\^\(?(\d+)\)?)?\s*(?:([A-Za-z][\w']*)\s*(?:\(([\w, ]*)\))?)?$")
_DERIV_DEN = re.compile(r"(d|∂)\s*([A-Za-z]\w*)\s*(?:\^\(?(\d+)\)?)?\s*")


def _derivative(num, den, r):
    """\\frac{dy}{dx}, \\frac{d^2 y}{dx^2}, \\frac{\\partial^2 u}{\\partial x \\partial t} → dy/dx, d^2y/dx^2, u_xt."""
    m = _DERIV_NUM.match(num.strip())
    if not m:
        return None
    pieces, pos, den = [], 0, den.strip()
    while pos < len(den):
        d = _DERIV_DEN.match(den, pos)
        if not d or d.group(1) != m.group(1):
            return None
        pieces.append((d.group(2), int(d.group(3) or 1)))
        pos = d.end()
    if not pieces:
        return None
    order = int(m.group(2) or 1)
    if sum(n for _, n in pieces) != order:
        return None
    fn = m.group(3)
    if fn is None:                                   # \frac{d}{dx} y: the operator form
        nxt = r.peek()
        if nxt is not None and re.fullmatch(r"[A-Za-z]", nxt):
            fn = r.next()
        else:
            raise InputError(f"a derivative operator d/d{pieces[0][0]} applied to an expression can't be written "
                             "as text: name the function, e.g. \\frac{dy}{dx}")
    if m.group(1) == "d":
        if len(pieces) != 1:
            return None
        x = pieces[0][0]
        return f"d{fn}/d{x}" if order == 1 else f"d^{order}{fn}/d{x}^{order}"
    vars_ = "".join(v * n for v, n in pieces)
    return f"{fn}_{vars_}" if all(len(v) == 1 for v, _ in pieces) else f"{fn}_{{{vars_}}}"


def _convert_tokens(r, one=False):
    out = []

    def emit(s, attach=False):
        if s == "":
            return
        if attach and out:
            out[-1] += s
        else:
            out.append(s)

    while True:
        t = r.next(skip_space=False)
        if t is None:
            break
        if t.isspace():
            continue
        if t == "}":
            raise InputError("a } in the LaTeX has no matching {")
        if t == "{":
            r.i -= 1
            g = r.group()                                  # {…} only groups; brackets only if a power follows
            emit(_wrap(g) if r.peek() in ("^", "_", "'") else g)
        elif t == "^":
            arg = r.group()
            emit("^" + (arg if re.fullmatch(r"[\w.]+", arg) else f"({arg})"), attach=True)
        elif t == "_":
            arg = r.group().replace(" ", "")
            arg = re.sub(r"[^\w]", "", arg)
            emit("_" + arg, attach=True)
        elif t == "'":
            emit("'", attach=True)
        elif t in ("(", "[") :
            emit("(", attach=bool(out) and bool(re.search(r"[A-Za-z_]\w*'*$", out[-1])) and not one)
        elif t in (")", "]"):
            emit(")", attach=True)
        elif t.startswith("\\"):
            name = t[1:]
            if name in _SPACE or (name and name in "{}" and False):
                if name in ("left", "right") and r.peek() in (".",):
                    r.next()
                continue
            if name == "\\":
                emit("\n")
            elif name in _UNSUPPORTED:
                hint = {"integrals": " (lb.calculus does integrals)", "sums": " (lb.calculus does sums)",
                        "limits": " (lb.calculus does limits)"}.get(_UNSUPPORTED[name], "")
                raise InputError(f"\\{name}: {_UNSUPPORTED[name]} can't be turned into an equation to solve{hint}")
            elif name in ("begin", "end"):
                env = r.raw_group().strip("*")
                if env in _UNSUPPORTED:
                    raise InputError(f"{env}: {_UNSUPPORTED[env]} aren't supported in text equations; "
                                     "use lb.linalg for matrices")
                if name == "begin" and env in ("array", "tabular", "alignat"):
                    r.raw_group()
                emit("\n")
            elif name in _DROP_WITH_ARG:
                r.raw_group()
            elif name in ("frac", "dfrac", "tfrac", "cfrac"):
                num, den = r.group(), r.group()
                d = _derivative(num, den, r)
                emit(d if d else f"{_wrap(num)}/{_wrap(den)}")
            elif name == "sqrt":
                if r.peek() == "[":
                    r.next()
                    idx = []
                    while r.peek() not in ("]", None):
                        idx.append(r.next(skip_space=False))
                    r.next()
                    emit(f"{_wrap(r.group())}^(1/{_wrap(_convert(''.join(idx)))})")
                else:
                    emit(f"sqrt({r.group()})")
            elif name in ("dot", "ddot", "dddot"):
                emit(r.group() + "'" * {"dot": 1, "ddot": 2, "dddot": 3}[name])
            elif name in ("mathrm", "text", "textrm", "operatorname", "mbox") and True:
                inner = r.raw_group().strip()
                if inner in ("d",):
                    emit("d")
                elif inner == "e":
                    emit("e")
                elif inner == "i":
                    emit("i")
                else:
                    emit(_convert(inner) if "\\" in inner else re.sub(r"\s+", "_", inner))
            elif name in _WRAPPERS:
                emit(r.group())
            elif name in _FUNCS:
                power = ""
                if r.peek() == "^":
                    r.next()
                    p = r.group()
                    power = "^" + (p if re.fullmatch(r"[\w.]+", p) else f"({p})")
                nxt = r.peek()
                if nxt in ("(", "\\left"):
                    emit(_FUNCS[name] + ("" if not power else ""))
                    if power:                       # \sin^2(x): read the bracket, then square it
                        arg = _bracketed(r)
                        out[-1] += f"({arg}){power}"
                else:
                    arg = _atom(r)
                    emit(f"{_FUNCS[name]}({arg}){power}" if arg else _FUNCS[name] + power)
            elif name in _SYMBOLS:
                emit(_SYMBOLS[name])
            elif name in _OPS:
                emit(_OPS[name])
            elif name == "pm" or name == "mp":
                raise InputError("± gives two equations: write one with + and one with -")
            else:
                raise InputError(f"\\{name} isn't something lovebomb can read yet")
        elif t == "~":
            continue
        elif t in ("$", "&"):
            continue
        else:
            emit(t)
        if one and out:
            break
    return _join(out)


def _bracketed(r):
    """Read (…) or \\left( … \\right) after a function name, converted."""
    t = r.next()
    if t == "\\left":
        t = r.next()
    depth, buf = 1, []
    while True:
        x = r.next(skip_space=False)
        if x is None:
            raise InputError("a ( in the LaTeX is never closed")
        if x in ("(", "["):
            depth += 1
        elif x in (")", "]"):
            depth -= 1
            if depth == 0:
                if buf and buf[-1] == "\\right":
                    buf.pop()
                break
        buf.append(x)
    return _convert("".join(buf))


def _atom(r):
    """The argument of \\sin x, \\ln 2x: the next name or number, with any implicit product (2x, \\omega t)."""
    parts = []
    while True:
        t = r.peek()
        if t is None or t in ("+", "-", "=", ")", "]", "}", ",", "\\right", "\\cdot", "\\times", "/", "\\\\"):
            break
        if t.startswith("\\") and t[1:] in _FUNCS:
            break
        if t == "{":
            parts.append(r.group())
            continue
        if parts and not re.fullmatch(r"[\w.]+|\\[A-Za-z]+|\^|_", t):
            break
        save = r.i
        piece = _convert_tokens(r, one=True)
        if not piece:
            r.i = save
            break
        if piece.startswith(("^", "_")) and parts:
            parts[-1] += piece
        else:
            parts.append(piece)
        if len(parts) >= 3:
            break
    return " ".join(parts)


def _join(out):
    s = ""
    for piece in out:
        if not s or piece == "\n" or s.endswith(("\n", "(", " ")) or piece.startswith((")", "^", "_", "'", "/")) \
                or s.endswith(("/", "^")):
            s += piece
        elif piece in ("+", "-", "=", "*", "->") or s.endswith(("+", "-", "=", "*", ">")):
            s += " " + piece
        else:
            s += " " + piece
    s = re.sub(r"[ \t]+", " ", s)
    s = re.sub(r" ?\* ?", " * ", s)
    return s.strip()


def _convert(tex):
    return _convert_tokens(_Reader(tex))


def from_latex(tex, split=False):
    """Turn LaTeX into the text lb.parse / lb.formula read.

        lb.from_latex(r"E = \\frac{hc}{\\lambda}")                          # 'E = (h c)/lambda'
        lb.from_latex(r"\\frac{d^2 y}{dx^2} + \\omega^2 y = 0")             # 'd^2y/dx^2 + omega^2 y = 0'
        lb.from_latex(r"\\frac{\\partial u}{\\partial t} = k \\frac{\\partial^2 u}{\\partial x^2}")   # 'u_t = k u_xx'
        lb.from_latex(r"F = G \\frac{m_1 m_2}{r^2}")                        # 'F = G (m_1 m_2)/r^2'

    $…$, \\[…\\], equation/align environments, \\left/\\right, spacing, \\label and \\tag are removed.
    Several equations (separated by \\\\ or in an align block) give a list; split=True always gives a list.
    lb.parse and lb.formula call this for you when the text looks like LaTeX.
    """
    if not isinstance(tex, str):
        raise InputError("from_latex needs a string of LaTeX")
    t = tex.strip()
    t = re.sub(r"^\$\$?|\$\$?$", "", t).strip()
    t = re.sub(r"^\\\[|\\\]$|^\\\(|\\\)$", "", t).strip()
    t = t.rstrip(" ,.;")
    try:
        text = _convert(t)
    except InputError as err:
        raise InputError(f"{err}\n    in: {tex.strip()}") from None
    lines = [re.sub(r"\s+", " ", ln).strip().rstrip(" ,.;") for ln in text.split("\n")]
    lines = [ln for ln in lines if ln]
    if not lines:
        raise InputError(f"no equation found in {tex!r}")
    return lines if (split or len(lines) > 1) else lines[0]


_LATEX_HINT = re.compile(r"\\[A-Za-z]|^\s*\$|\\\[")


def looks_like_latex(text):
    return isinstance(text, str) and bool(_LATEX_HINT.search(text))
