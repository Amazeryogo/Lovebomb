"""The process that runs lovebomb for the website. engine.py starts it; it is never imported by Flask.

It reads one JSON job per line on stdin and answers on stdout with one JSON object per line:
{"block": …} for each piece of the answer as it is ready, then {"done": true}. Because it is a
separate process, a calculation that never ends can simply be killed.
"""
from __future__ import annotations

import ast
import base64
import builtins
import inspect
import io
import json
import os
import re
import sys
import unicodedata
import warnings

MAX_TEXT = 12_000        # characters of plain output kept per block
MAX_ROWS = 200           # table rows kept
MAX_CELL = 400

lb = plt = reader = None          # loaded by main()


# --------------------------------------------------------------------------- guard rails

def lock_down():
    """Refuse the things a calculation never needs: writing files, starting programs, the network, and
    reading anything outside Python's own folders. A second line of defence behind lovebomb's parser;
    it is not a full sandbox."""
    import lovebomb
    import matplotlib
    roots = {sys.prefix, sys.base_prefix, os.path.dirname(lovebomb.__file__),
             matplotlib.get_cachedir(), matplotlib.get_configdir(), "/usr/share", "/usr/lib", "/System/Library"}
    roots |= {p for p in sys.path if p.endswith(("site-packages", "dist-packages"))}
    roots = tuple(os.path.realpath(r) + os.sep for r in roots if r)
    refused = ("subprocess.", "os.system", "os.exec", "os.posix_spawn", "os.spawn", "os.fork", "os.remove",
               "os.rename", "os.rmdir", "os.mkdir", "os.link", "os.symlink", "os.chmod", "os.chown", "os.truncate",
               "os.kill", "os.putenv", "os.startfile", "shutil.", "socket.", "urllib.", "ftplib.", "smtplib.", "pty.",
               "ctypes.dlopen", "ctypes.dlsym")
    write_bits = os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_TRUNC | os.O_APPEND

    def hook(event, args):
        if event == "open":
            path, _mode, flags = args
            if isinstance(path, int) or path == os.devnull:
                return
            if (flags or 0) & write_bits:
                raise PermissionError("the website doesn't let calculations write files")
            real = os.path.realpath(os.fsdecode(path))
            if not (real + os.sep).startswith(roots):
                raise PermissionError("the website doesn't let calculations read files")
        elif event in ("os.listdir", "os.scandir"):
            if not isinstance(args[0], int) and not (os.path.realpath(os.fsdecode(args[0] or ".")) + os.sep
                                                     ).startswith(roots):
                raise PermissionError("the website doesn't let calculations look through folders")
        elif event.startswith(refused):
            raise PermissionError("the website doesn't let calculations do that")

    for name in ("input", "breakpoint", "exit", "quit", "help"):
        if hasattr(builtins, name):
            delattr(builtins, name)
    sys.addaudithook(hook)


_CODE = re.compile(r"__|\b(?:import|exec|eval|compile|getattr|setattr|delattr|globals|locals|builtins|memoryview|"
                   r"subprocess)\b|\blambda\b[\s\w,*]*:|\b(?:open|vars|chr|type|dir)\s*[(\])]")


def check_text(v):
    """Refuse anything that looks like Python rather than maths, however deeply nested."""
    if isinstance(v, str):
        if _CODE.search(unicodedata.normalize("NFKC", v)):      # Python reads ｅｖａｌ as eval
            raise lb.InputError("that looks like Python code; only maths and values are accepted here")
    elif isinstance(v, dict):
        for k, x in v.items():
            check_text(k), check_text(x)
    elif isinstance(v, (list, tuple, set)):
        for x in v:
            check_text(x)
    return v


# --------------------------------------------------------------------------- answers → blocks

def clip(s, n=MAX_TEXT):
    s = str(s)
    return s if len(s) <= n else s[:n] + f"\n… ({len(s) - n:,} more characters)"


def tidy_mathml(m):
    """Small repairs to SymPy's MathML: unescaped < signs, hyphens for minus signs, names like f_x, and
    the bottom of d²y/dx², which it writes as d²x."""
    m = m.replace("<mo><</mo>", "<mo>&lt;</mo>").replace("<mo><=</mo>", "<mo>≤</mo>")
    m = m.replace("<mo>-</mo>", "<mo>−</mo>")
    m = m.replace("&dd;", "d").replace("&ExponentialE;", "e").replace("&ImaginaryI;", "i")
    m = re.sub(r"<mn>(\d+\.\d{6,})</mn>", lambda d: f"<mn>{float(d[1]):.6g}</mn>" if 1e-4 <= float(d[1]) < 1e6
               else d[0], m)                          # the text to copy keeps every digit
    m = re.sub(r"<mi>([^\W\d_]+)_(\w+)</mi>", r"<msub><mi>\1</mi><mi>\2</mi></msub>", m)
    return re.sub(r"(<mfrac><mrow>.*?</mrow><mrow>)<msup>(<mo>(?:d|&PartialD;|∂)</mo>)(<mn>\d+</mn>)</msup>(<mi>\w+</mi>)",
                  r"\1\2<msup>\4\3</msup>", m)


def mathml_of(expr):
    import sympy as sp
    m = sp.mathml(expr, printer="presentation")
    return tidy_mathml(f'<math xmlns="http://www.w3.org/1998/Math/MathML" display="block">{m}</math>')


def math_block(obj):
    """A formula: MathML for the page, plus the text form to copy back into lovebomb."""
    import sympy as sp
    if hasattr(obj, "mathml") and hasattr(obj, "equation"):
        text = str(obj.equation("text"))
        m = tidy_mathml(obj.mathml(display="block"))
    else:
        rel = isinstance(obj, sp.Equality)
        text = (f"{sp.sstr(obj.lhs)} = {sp.sstr(obj.rhs)}" if rel else sp.sstr(obj)).replace("**", "^")
        m = mathml_of(obj)
    if len(m) > 60_000:                               # too big to be readable as typeset maths
        return {"type": "text", "text": clip(text)}
    return {"type": "math", "mathml": m, "text": clip(text)}


def scalar(v):
    """A number the way lovebomb prints it: 18.6667  (= 56/3)."""
    return repr(lb.Result(v=v)).split(":", 1)[1].strip()


def blocks(v):
    """Any lovebomb answer as a list of simple blocks the page templates know how to draw."""
    import numpy as np
    import sympy as sp
    if v is None or is_figure(v):
        return []
    if isinstance(v, lb.Table):
        rows = [[clip(v._cell(c), MAX_CELL) for c in r] for r in v.rows[:MAX_ROWS]]
        return [{"type": "table", "title": str(v.title or ""), "columns": [str(c) for c in v.columns], "rows": rows,
                 "more": max(0, len(v.rows) - MAX_ROWS)}]
    if isinstance(v, dict) and not hasattr(v, "equation"):
        if not v:
            return [{"type": "text", "text": "(nothing)"}]
        return [{"type": "items", "items": [{"name": str(k), "blocks": blocks(x)} for k, x in v.items()
                                            if not str(k).startswith("_") and not is_figure(x)
                                            and not callable_only(x)]}]
    if hasattr(v, "mathml") and hasattr(v, "equation"):
        return [math_block(v)]
    if isinstance(v, (bool, np.bool_)):
        return [{"type": "value", "text": "yes" if v else "no"}]
    if isinstance(v, lb.Quantity):
        return [{"type": "value", "text": str(v)}]
    if isinstance(v, float) and getattr(v, "unit", None) is not None:      # 12.68%, 4,318,684.39
        return [{"type": "value", "text": str(v)}]
    if isinstance(v, (int, float, complex, np.number)):
        return [{"type": "value", "text": clip(scalar(v), 2000)}]
    if isinstance(v, sp.MatrixBase):
        return [math_block(v)]
    if isinstance(v, sp.Basic):
        if v.is_number:
            return [{"type": "value", "text": clip(scalar(v), 2000)}]
        return [math_block(v)]
    if isinstance(v, str):
        return [{"type": "text" if "\n" in v else "value", "text": clip(v)}]
    if isinstance(v, (list, tuple, set, frozenset)):
        seq = [x for x in v if not is_figure(x)]
        if not seq:
            return [] if len(v) else [{"type": "value", "text": "none"}]
        if type(v).__repr__ in (list.__repr__, tuple.__repr__, set.__repr__, frozenset.__repr__) or \
                all(hasattr(x, "mathml") for x in seq):
            if all(isinstance(x, (int, float, str, np.number)) or getattr(x, "is_number", False) for x in seq):
                shown = ", ".join(x if isinstance(x, str) else scalar(x).split("  (=")[0] for x in seq[:MAX_ROWS])
                return [{"type": "value", "text": clip(shown + (", …" if len(seq) > MAX_ROWS else ""))}]
            out = []
            for x in seq[:40]:
                out += blocks(x)
            return out
    if isinstance(v, np.ndarray):
        return [{"type": "text", "text": clip(np.array2string(v, precision=6, threshold=400))}]
    if type(v).__repr__ is object.__repr__:           # nothing to print: show what it holds
        return blocks({k: x for k, x in vars(v).items() if isinstance(x, (sp.Basic, sp.MatrixBase, str, int, float, tuple))}
                      if hasattr(v, "__dict__") else type(v).__name__)
    return [{"type": "text", "text": clip(repr(v))}]


def is_figure(x):
    """A matplotlib object, or an array or tuple holding nothing else: shown as a picture, not as text."""
    if type(x).__module__.startswith(("matplotlib", "mpl_toolkits")):
        return True
    if type(x).__name__ == "ndarray" and x.dtype == object:
        x = list(x.flat)
    return isinstance(x, (list, tuple)) and len(x) > 0 and all(is_figure(i) for i in x)


def callable_only(x):
    return inspect.isfunction(x) or inspect.ismethod(x)


def figures():
    """Every figure drawn since the last call, as pictures; then forget them."""
    out = []
    for n in plt.get_fignums()[:8]:
        fig = plt.figure(n)
        three_d = any(hasattr(a, "get_zlim") for a in fig.axes)
        heavy = three_d or any(a.collections or a.images for a in fig.axes)
        kind = "png" if heavy else "svg"
        buf = io.BytesIO()
        fig.savefig(buf, format=kind, dpi=150, bbox_inches="tight")
        mime = "image/png" if kind == "png" else "image/svg+xml"
        titles = [a.get_title() for a in fig.axes if a.get_title()]
        out.append({"type": "figure", "src": f"data:{mime};base64,{base64.b64encode(buf.getvalue()).decode()}",
                    "alt": "Plot" + (f" of {titles[0]}".replace("$", "") if titles else "")})
    plt.close("all")
    return out


def first_lines(err):
    text = str(err).strip() or type(err).__name__
    if isinstance(err, KeyError) and len(err.args) == 1:
        text = str(err.args[0])
    return clip(text, 1500)


def error(err):
    return {"type": "error", "text": first_lines(err)}


# --------------------------------------------------------------------------- form text → Python values

_PLAIN = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)(e[-+]?\d+)?$", re.I)


def to_arg(text):
    """What someone typed in a form box → the value to pass: 9.81 is a number, [1, 2] a list, 5 mm a string."""
    t = text.strip()
    if _PLAIN.match(t):
        return ast.literal_eval(t.lstrip("+")) if not re.match(r"^[-+]?0\d", t) else float(t)
    if t in ("True", "False", "None"):
        return ast.literal_eval(t)
    if t[:1] in "[({'\"":
        try:
            return ast.literal_eval(t)
        except (ValueError, SyntaxError, MemoryError, RecursionError):
            pass
    return t


# --------------------------------------------------------------------------- the workspace

_NUM = r"[-−+]?\s*(?:\d+\.?\d*(?:e[-+]?\d+)?|\.\d+)?\s*(?:pi|π)?(?:\s*/\s*\d+)?"
_RANGE = re.compile(rf"^\s*([^\W\d]\w*)\s*(?:=|from|in)\s*({_NUM})\s*(?:\.\.+|…|to)\s*({_NUM})\s*$")
_PARAM = re.compile(r"^\s*([^\W\d]\w*)\s*=\s*([-−+]?(?:\d+\.?\d*(?:e[-+]?\d+)?|\.\d+))\s*$")
_COND = re.compile(rf"^\s*[^\W\d]\w*'*\s*\(\s*{_NUM}\s*\)\s*=[^=]+$")
_START = re.compile(r"^\s*([^\W\d]\w*)(_t)?\s*\(\s*([^\W\d]\w*)\s*,\s*0\s*\)\s*=\s*(.+)$")


def top_split(line):
    """Split on commas outside brackets."""
    out, depth, cur = [], 0, ""
    for ch in line:
        depth += (ch in "([{") - (ch in ")]}")
        if ch == "," and depth == 0:
            out.append(cur)
            cur = ""
        else:
            cur += ch
    return out + [cur]


def read_lines(text):
    """Sort the lines of a workspace into problems (with their conditions), parameter values and ranges."""
    problems, params, ranges, notes = [], {}, {}, []
    for raw in text.splitlines():
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        m = _RANGE.match(line)
        if m and m.group(2).strip() and m.group(3).strip():
            ranges[m.group(1)] = [m.group(2), m.group(3)]
            continue
        parts = [p.strip() for p in top_split(line) if p.strip()]
        if parts and all(_PARAM.match(p) for p in parts):
            for p in parts:
                k, v = _PARAM.match(p).groups()
                params[k] = float(v.replace("−", "-"))
            continue
        if parts and all(_COND.match(p) for p in parts):
            if problems:
                problems[-1]["conds"] += parts
            else:
                notes.append(f"{line}: write a condition under the equation it belongs to")
            continue
        m = _START.match(line)
        if m and problems:
            problems[-1]["start"]["ic_t" if m.group(2) else "ic"] = m.group(4)
            continue
        problems.append({"text": line, "conds": [], "start": {}})
    return problems, params, ranges, notes


def number(text):
    return float(lb.value(text.replace("−", "-").strip()))


def attempt(emit, title, fn):
    """Run one step; a step that fails says why without stopping the rest."""
    try:
        got = fn()
        body = blocks(got) + figures()
    except Exception as err:
        plt.close("all")
        body = [error(err)]
    if body:
        emit({"type": "section", "title": title, "blocks": body})


def quiet_attempt(emit, title, fn):
    """The same for extras nobody asked for: say nothing if they don't work out."""
    try:
        body = blocks(fn()) + figures()
    except Exception:
        plt.close("all")
        return
    if body:
        emit({"type": "section", "title": title, "blocks": body})


def job_workspace(job, emit):
    text = check_text(job["text"])
    problems, params, ranges, notes = read_lines(text)
    ranges = {k: [number(a), number(b)] for k, (a, b) in ranges.items()}
    for n in notes:
        emit({"type": "error", "text": n})
    if not problems:
        emit({"type": "note", "text": "Write an equation or a function to begin, for example y'' + y = 0."})
        return
    curves = []
    for p in problems:
        emit({"type": "problem", "text": p["text"]})
        try:
            if ";" in p["text"]:
                obj = lb.system(*[s.strip() for s in p["text"].split(";") if s.strip()])
            else:
                obj = lb.parse(p["text"])
        except Exception as err:
            emit(error(err))
            continue
        solve_one(obj, p, params, ranges, emit, curves)
    if len(curves) > 1:
        names = {f.vars[0].name for f in curves}
        if len(names) == 1:
            v = names.pop()
            emit({"type": "problem", "text": "All functions together", "plain": True})
            attempt(emit, "", lambda: lb.plot(*curves, show=False, **{v: ranges.get(v, [-5, 5])},
                                              **{q.name: params.get(q.name, 1.0) for f in curves for q in f.params}))


def solve_one(obj, p, params, ranges, emit, curves):
    kind = type(obj).__name__
    names = [str(getattr(v, "name", v)) for v in getattr(obj, "vars", ())] or [str(getattr(obj, "var", "x"))]
    wanted = {str(q) for q in getattr(obj, "params", ())}
    given = {k: v for k, v in params.items() if k in wanted}
    filled = {k: params.get(k, 1.0) for k in wanted}
    span = {k: v for k, v in ranges.items() if k in names}
    guessed = sorted(k for k in wanted if k not in params)
    ask = (f"Drawn with {', '.join(k + ' = 1' for k in guessed)}. Add a line such as "
           f"“{guessed[0]} = 2” to change it.") if guessed else ""

    def drew(fn):
        attempt(emit, "Plot", fn)
        if ask:
            emit({"type": "note", "text": ask})

    if kind == "Fn":
        emit(dict(math_block(obj), kind="Function"))
        if not obj.vars:
            return emit({"type": "section", "title": "Value", "blocks": blocks(obj.expr)})
        if obj.undefined_functions:
            return emit({"type": "note", "text": f"{', '.join(map(str, obj.undefined_functions))} isn't defined yet. "
                                                 "Define it on an earlier line to go further."})
        fixed = {k: v for k, v in params.items() if k in names}
        if len(names) == 1:
            curves.append(obj)
            attempt(emit, "Zeros", lambda: obj.solution())
            drew(lambda: obj.plot(show=False, **span, **filled))
            attempt(emit, "Derivative", lambda: obj.diff())
            quiet_attempt(emit, "Over this range", lambda: facts(obj, span, filled))
            quiet_attempt(emit, "Integral", lambda: integral(obj))
        else:
            attempt(emit, "Derivatives", lambda: [obj.diff(v) for v in names])
            drew(lambda: obj.plot(show=False, **span, **fixed, **filled))
    elif kind == "Relation":
        emit(dict(math_block(obj), kind="Equation"))
        attempt(emit, "Solution", lambda: obj.solution(**given))
        if len(names) <= 2:
            quiet_attempt(emit, "Plot", lambda: obj.plot(show=False, **span, **filled))
            if ask:
                emit({"type": "note", "text": ask})
    elif kind == "ODE":
        emit(dict(math_block(obj), kind="Differential equation"))
        ics = ", ".join(p["conds"]) or None
        attempt(emit, "Solution", lambda: obj.solution(ics, timeout=8, **given))
        if ics:
            drew(lambda: obj.plot(ics=ics, show=False, **(span or {names[0]: [0, 10]}), **filled))
        else:
            emit({"type": "note", "text": "Add conditions on the next line, for example "
                                          "“y(0) = 1, y'(0) = 0”, to fix the constants and plot it."})
    elif kind == "PDE":
        emit(dict(math_block(obj), kind="Partial differential equation"))
        attempt(emit, "Solution", lambda: obj.solution(**given))
        if p["start"]:
            time = next((v for v in names if v == "t"), names[-1])
            full = {v: span.get(v, [0, 1]) for v in names}
            drew(lambda: obj.plot(show=False, time=time, nx=61, nt=61, **p["start"], **full, **filled))
        else:
            emit({"type": "note", "text": "Add a starting shape on the next line, for example "
                                          "“u(x, 0) = sin(pi x)”, to plot how it changes."})
    elif kind == "ODESystem":
        emit({"type": "text", "text": clip(repr(obj))})
        ics = ", ".join(p["conds"]) or None
        quiet_attempt(emit, "Solution", lambda: obj.solution(ics, **given))
        if ics:
            drew(lambda: obj.plot(ics, show=False, **(span or {names[0]: [0, 10]}), **filled))
        else:
            emit({"type": "note", "text": "Add starting values on the next line, for example “x(0) = 1, y(0) = 0”."})
    else:
        for b in blocks(obj):
            emit(b)


def facts(obj, span, filled):
    d = obj.describe(**span, **filled)
    return {k.replace("_", " "): v for k, v in d.items()
            if k not in ("equation", "free", "fixed", "ranges", "zeros", "derivative") and v is not None and v != []}


def integral(obj):
    f = obj.integrate()
    return None if "Integral" in str(f) else f


# --------------------------------------------------------------------------- formulas, circuits, beams

def var_name(sym):
    return "lambda" if str(sym) in ("lamda", "lambda") else str(sym)


def job_formula(job, emit):
    f = lb.formula(check_text(job["text"]))
    emit({"type": "formula", "mathml": mathml_of(__import__("sympy").Eq(f.lhs, f.rhs, evaluate=False)),
          "variables": [var_name(v) for v in f.variables],
          "constants": [{"name": var_name(k), "value": f"{v[0]:.10g} {v[1]}", "what": v[2]}
                        for k, v in f.constants.items()]})
    known = {k: check_text(v) for k, v in (job.get("known") or {}).items() if str(v).strip()}
    if not known:
        return
    out = f(**{(k + "_" if k == "lambda" else k): to_arg(v) for k, v in known.items()})
    unit = (job.get("unit") or "").strip()
    for k, v in list(out.items()):
        if isinstance(v, lb.Quantity) or (isinstance(v, float) and k not in ("formula", "constants")):
            shown = v.to(unit) if unit and isinstance(v, lb.Quantity) else v
            emit({"type": "answer", "name": str(k), "text": str(shown) if isinstance(shown, lb.Quantity)
                  else scalar(shown)})
            unit = ""
        elif k not in ("formula", "constants"):
            emit({"type": "items", "items": [{"name": str(k).replace("_", " "), "blocks": blocks(v)}]})


def job_circuit(job, emit):
    c = lb.circuits.Circuit(check_text(job["netlist"]))
    mode = job.get("mode", "dc")
    if mode == "ac":
        for b in blocks(c.ac(f=lb.value(check_text(job.get("f") or "1 kHz")))):
            emit(b)
    elif mode == "transient":
        targets = [t.strip() for t in re.split(r"[;\s]+(?![^(]*\))", check_text(job.get("targets") or "")) if t.strip()]
        if not targets:
            raise lb.InputError("say what to plot, for example V(2) or I(L1)")
        end = float(lb.value(check_text(job.get("end") or "0.01")))
        got = c.transient(*targets)
        emit({"type": "section", "title": "Response", "blocks": blocks(got)})
        c.transient = lambda *a, **k: got             # plot() asks for it again, and it can take seconds
        attempt(emit, "Plot", lambda: c.plot(*targets, t=[0, end], show=False))
    else:
        for b in blocks(c.dc()):
            emit(b)


_AT = r"(?:at|@)\s*(?:x\s*=\s*)?(.+)"
_LOAD = [("point", re.compile(rf"^point\s+(.+?)\s+{_AT}$", re.I)),
         ("moment", re.compile(rf"^moment\s+(.+?)\s+{_AT}$", re.I)),
         ("udl", re.compile(r"^(?:udl|uniform)\s+(.+?)(?:\s+from\s+(.+?)\s+to\s+(.+))?$", re.I)),
         ("uvl", re.compile(r"^(?:uvl|varying)\s+(.+?)\s*->\s*(.+?)(?:\s+from\s+(.+?)\s+to\s+(.+))?$", re.I))]


def job_beam(job, emit):
    check_text(job)
    span = to_arg(job.get("span") or "")
    left, right = to_arg(job.get("left") or "0"), to_arg(job.get("right") or "") if job.get("right") else span
    supports = {"cantilever": ("fixed", 0)}.get(job.get("supports"), ("pin", left, "roller", right))
    b = lb.mechanics.Beam(span, supports=supports)
    n = 0
    for raw in (job.get("loads") or "").splitlines():
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        for name, rx in _LOAD:
            m = rx.match(line)
            if m:
                getattr(b, name)(*[to_arg(g) for g in m.groups() if g is not None])
                n += 1
                break
        else:
            raise lb.InputError(f"can't read the load {line!r}. Write 'point 10 kN at 2 m', "
                                "'udl 4 kN/m from 0 m to 6 m', 'uvl 0 -> 4 kN/m' or 'moment 5 kN m at 4 m'")
    if not n:
        raise lb.InputError("add at least one load, for example 'point 10 kN at 2 m'")
    given = b.solve()
    fixed = job.get("supports") == "cantilever"
    names = {"R_a": "Upward force at the wall" if fixed else "Reaction at the pin", "R_b": "Reaction at the roller",
             "M_a": "Moment at the wall", "V": "Shear force", "M": "Bending moment", "M_max": "Largest moment",
             "at": "Largest moment at x", "slope": "Slope", "deflection": "Deflection",
             "EI_y_max": "Largest deflection × EI", "y_max": "Largest deflection", "y_max_at": "Largest deflection at x",
             "contraflexure": "Moment is zero at x"}
    attempt(emit, "Diagrams", lambda: b.plot(show=False))
    if isinstance(span, str):
        emit({"type": "note", "text": "Everything below is in newtons and metres."})
    for x in blocks({names.get(k, k): v for k, v in given.items()}):
        emit(x)


# --------------------------------------------------------------------------- the toolkits

HIDDEN = {"show", "save", "ax"}
# These read text as Python expressions, so a public form must not reach them.
NOT_ON_THE_WEB = {("discrete", "quantified")}


def listed(tk, name):
    fn = getattr(getattr(lb, tk, None), name, None)
    return inspect.isfunction(fn) and tk in lb.TOOLKITS and tk != "algebra" and (tk, name) not in NOT_ON_THE_WEB \
        and name in getattr(lb, tk).__all__ and not name.startswith("_")


def describe_tool(tk, name):
    fn = getattr(getattr(lb, tk), name)
    fields = []
    for p in inspect.signature(fn).parameters.values():
        if p.name in HIDDEN:
            continue
        kind = {p.VAR_POSITIONAL: "list", p.VAR_KEYWORD: "named"}.get(p.kind, "value")
        need = p.default is p.empty and kind == "value"
        flag = isinstance(p.default, bool)
        fields.append({"name": p.name, "kind": "flag" if flag else kind, "required": need,
                       "default": "" if need or p.default is None or p.default is p.empty else
                       (p.default if flag else str(p.default))})
    return {"toolkit": tk, "name": name, "doc": inspect.getdoc(fn) or "", "fields": fields}


def job_catalog(job, emit):
    out = []
    for tk in lb.TOOLKITS:
        mod = getattr(lb, tk)
        tools = [describe_tool(tk, n) for n in mod.__all__ if listed(tk, n)]
        if tools:
            out.append({"name": tk, "tools": tools})
    emit({"type": "catalog", "toolkits": out})


def job_tool(job, emit):
    tk, name = job["toolkit"], job["name"]
    if not listed(tk, name):
        raise lb.InputError(f"{tk}.{name} isn't available on the website")
    fn = getattr(getattr(lb, tk), name)
    given = {k: v for k, v in job["args"].items() if isinstance(v, bool) or str(v).strip()}
    args, kwargs, call = [], {}, []
    for p in inspect.signature(fn).parameters.values():
        if p.name in HIDDEN:
            if p.name == "show":
                kwargs["show"] = False
            continue
        if p.kind == p.VAR_KEYWORD:
            for line in str(given.get(p.name, "")).splitlines():
                if line.strip():
                    if "=" not in line:
                        raise lb.InputError(f"write one 'name = value' per line, not {line.strip()!r}")
                    k, v = line.split("=", 1)
                    if not k.strip().isidentifier() or k.strip() in HIDDEN:
                        raise lb.InputError(f"{k.strip()!r} can't be used as a name here")
                    kwargs[k.strip()] = to_arg(v)
                    call.append(f"{k.strip()}={kwargs[k.strip()]!r}")
            continue
        if p.name not in given:
            if p.default is p.empty and p.kind != p.VAR_POSITIONAL:
                raise lb.InputError(f"{p.name} is needed")
            continue
        raw = given[p.name]
        if p.kind == p.VAR_POSITIONAL:
            vals = [to_arg(x) for x in str(raw).splitlines() if x.strip()]
            args += vals
            call += [repr(v) for v in vals]
            continue
        v = raw if isinstance(raw, bool) else to_arg(str(raw))
        if p.kind in (p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD) and not kwargs.keys() - {"show"}:
            args.append(v)
            call.append(repr(v))
            if len(args) != len([q for q in list(inspect.signature(fn).parameters.values())
                                 [:list(inspect.signature(fn).parameters).index(p.name) + 1]]):
                args.pop(), call.pop()                 # an earlier one was left blank: pass this by name
                kwargs[p.name] = v
                call.append(f"{p.name}={v!r}")
        else:
            kwargs[p.name] = v
            call.append(f"{p.name}={v!r}")
    check_text(args), check_text(kwargs)
    emit({"type": "call", "text": f"lb.{tk}.{name}({', '.join(call)})"})
    got = fn(*args, **kwargs)
    body = blocks(got) + figures()
    for b in body or [{"type": "note", "text": "That ran, but gave nothing back."}]:
        emit(b)


# --------------------------------------------------------------------------- reading PDFs and pictures

def job_read(job, emit):
    data = base64.b64decode(job["data"])
    eqs = lb.read_equations(data, pages=job.get("pages") or None, layout=job.get("layout") or "auto",
                             recognizer=reader)
    out = []
    for e in eqs[:100]:
        buf = io.BytesIO()
        e.image.save(buf, "PNG")
        out.append({"label": e.label, "page": e.page, "latex": e.latex, "text": e.text, "problem": e.problem,
                    "src": "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()})
    emit({"type": "equations", "items": out})


JOBS = {"workspace": job_workspace, "formula": job_formula, "circuit": job_circuit, "beam": job_beam,
        "catalog": job_catalog, "tool": job_tool, "read": job_read}


def limit_cpu(seconds):
    """If the web server dies mid-calculation, the system still ends this process once it has used this much
    more CPU time, even inside one endless multiplication. (lovebomb uses SIGALRM itself.)"""
    try:
        import resource
    except ImportError:                               # Windows
        return
    if seconds:
        used = resource.getrusage(resource.RUSAGE_SELF)
        _, hard = resource.getrlimit(resource.RLIMIT_CPU)
        resource.setrlimit(resource.RLIMIT_CPU, (int(used.ru_utime + used.ru_stime + seconds) + 1, hard))


def main():
    global lb, plt, reader
    # Keep the real stdout for answers only; anything a library prints goes to stderr.
    answers = os.fdopen(os.dup(1), "w", encoding="utf-8")
    os.dup2(2, 1)
    jobs = os.fdopen(os.dup(0), encoding="utf-8")
    os.dup2(os.open(os.devnull, os.O_RDONLY), 0)
    sys.dont_write_bytecode = True
    warnings.filterwarnings("ignore")
    import matplotlib
    matplotlib.use("Agg")
    matplotlib.rcParams["svg.hashsalt"] = "lovebomb"
    matplotlib.rcParams["figure.max_open_warning"] = 0
    import matplotlib.pyplot as pyplot
    import lovebomb
    lb, plt = lovebomb, pyplot
    plt.show = lambda *a, **k: None

    def send(obj):
        answers.write(json.dumps(obj, ensure_ascii=False) + "\n")
        answers.flush()

    if "--reader" in sys.argv:                        # loads its model before the rules come down
        try:
            import pypdfium2  # noqa: F401
            from pix2tex.cli import LatexOCR
            reader = LatexOCR()
        except Exception as err:
            send({"ready": False, "why": first_lines(err)})
            return
    lock_down()
    limit = float(os.environ.get("LOVEBOMB_CPU_LIMIT", "0"))
    try:
        import resource
        if sys.platform == "linux" and "--reader" not in sys.argv:
            resource.setrlimit(resource.RLIMIT_AS, (4 << 30, 4 << 30))
    except (ImportError, ValueError, OSError):
        pass
    send({"ready": True})
    for line in jobs:
        job = json.loads(line)
        lb.forget()                                   # nothing is carried over from the last visitor
        plt.close("all")
        limit_cpu(limit)
        try:
            JOBS[job["job"]](job, lambda b: send({"block": b}))
        except Exception as err:
            send({"block": error(err)})
        send({"done": True})


if __name__ == "__main__":
    main()
