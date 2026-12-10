"""Run every ```python block in the wiki and write its real output underneath.

    python wiki/build.py                 # rebuild the whole wiki (science pages here, maths pages in maths/)
    python wiki/build.py 05-*.md         # just some pages
    python wiki/build.py "maths/0*.md"   # just some maths pages
    python wiki/build.py --check         # fail if any example errors or its output changed (writes nothing)

Output goes between <!-- out --> and <!-- /out --> markers, so re-running replaces it.
A block fenced as ```python raises is expected to fail; its error message is shown.
Each page runs in a fresh namespace (registry of named functions emptied) inside a temporary folder.
lovebomb is imported from the repo root (the folder above this one), so nothing needs installing.
--check compares numbers with a small tolerance, so last-digit floating-point noise between machines
or library versions doesn't count as a change.
"""
from __future__ import annotations

import ast
import contextlib
import io
import os
import re
import sys
import tempfile
import traceback
import warnings
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))          # use the lovebomb in this repo, installed or not
import lovebomb  # noqa: E402

WIKIS = ["*.md", "maths/*.md"]                # science pages here, maths pages in wiki/maths/

BLOCK = re.compile(r"```python( raises)?\n(.*?)```\n(\n?<!-- out -->.*?<!-- /out -->\n)?", re.S)
MAX_LINES = 45


def _run_block(code, ns, expect_error):
    buf = io.StringIO()
    result = None
    with contextlib.redirect_stdout(buf), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            tree = ast.parse(code)
            last = tree.body[-1] if tree.body and isinstance(tree.body[-1], ast.Expr) else None
            body = tree.body[:-1] if last else tree.body
            exec(compile(ast.Module(body=body, type_ignores=[]), "<wiki>", "exec"), ns)
            if last:
                result = eval(compile(ast.Expression(last.value), "<wiki>", "eval"), ns)
            if expect_error:
                raise AssertionError("block marked `raises` did not raise")
        except Exception as exc:  # noqa: BLE001
            if not expect_error or isinstance(exc, AssertionError):
                raise
            print(f"{type(exc).__name__}: {exc}")
    text = buf.getvalue()
    if result is not None and not _is_plot_return(result):
        text += repr(result) + "\n"
    lines = text.rstrip("\n").splitlines()
    if len(lines) > MAX_LINES:
        lines = lines[:MAX_LINES] + [f"… ({len(lines) - MAX_LINES} more lines)"]
    return "\n".join(lines)


def _is_plot_return(r):
    return isinstance(r, tuple) and any(isinstance(v, matplotlib.figure.Figure) for v in r)


_NUMBER = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?")


def _same(a, b, rel=1e-6, abs_=1e-9):
    """Equal text, except that numbers only have to agree to a tolerance (floating-point noise)."""
    if a == b:
        return True
    if _NUMBER.sub("#", a) != _NUMBER.sub("#", b):
        return False
    for x, y in zip(_NUMBER.findall(a), _NUMBER.findall(b)):
        if x == y:
            continue
        fx, fy = float(x), float(y)
        if abs(fx - fy) > max(abs_, rel * max(abs(fx), abs(fy))):
            return False
    return True


def build_page(path, check=False):
    src = path.read_text()
    stem = path.stem
    ns = {"__name__": "__wiki__"}
    lovebomb.forget()
    plt.close("all")
    counter = [0]
    out_parts, pos = [], 0
    cwd = os.getcwd()
    with tempfile.TemporaryDirectory() as tmp:
        os.chdir(tmp)
        try:
            for m in BLOCK.finditer(src):
                expect_error, code = bool(m.group(1)), m.group(2)
                try:
                    text = _run_block(code, ns, expect_error)
                except Exception:
                    raise RuntimeError(f"{path.name}: example failed:\n{code}\n{traceback.format_exc()}") from None
                pieces = []
                if text.strip():
                    pieces.append("```text\n" + text + "\n```")
                for num in plt.get_fignums():
                    counter[0] += 1
                    name = f"{stem}-{counter[0]}.png"
                    if not check:                     # --check never writes anything
                        plt.figure(num).savefig(path.parent / "images" / name, dpi=80, bbox_inches="tight")
                    pieces.append(f"![plot](images/{name})")
                plt.close("all")
                out_parts.append(src[pos:m.end(2)] + "```\n")
                if pieces:
                    out_parts.append("\n<!-- out -->\n" + "\n\n".join(pieces) + "\n<!-- /out -->\n")
                pos = m.end()
        finally:
            os.chdir(cwd)
    out_parts.append(src[pos:])
    new = "".join(out_parts)
    if check:
        return _same(new, src)
    path.write_text(new)
    return True


def main(argv):
    check = "--check" in argv
    names = [a for a in argv if not a.startswith("--")]
    pages = sorted({p for n in (names or WIKIS) for p in HERE.glob(n)}, key=lambda p: (p.parent != HERE, str(p)))
    for d in {p.parent for p in pages}:
        (d / "images").mkdir(exist_ok=True)
    stale = []
    for p in pages:
        ok = build_page(p, check=check)
        rel = p.relative_to(HERE)
        print(f"{'ok   ' if ok else 'STALE'} {rel}")
        if not ok:
            stale.append(str(rel))
    if check and stale:
        sys.exit(f"outputs out of date: {', '.join(stale)} (run python wiki/build.py)")
    if not check and not names:               # full rebuild: drop images no page uses any more
        for d in {p.parent for p in pages}:
            used = set(re.findall(r"images/([\w.-]+\.png)", "".join(p.read_text() for p in pages if p.parent == d)))
            for img in (d / "images").glob("*.png"):
                if img.name not in used:
                    img.unlink()


if __name__ == "__main__":
    main(sys.argv[1:])
