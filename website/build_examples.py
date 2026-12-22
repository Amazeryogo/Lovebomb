"""Collect worked inputs for the toolkit forms from lovebomb's wiki into examples.json.

    python build_examples.py [path/to/wiki]

Only needed when the wiki changes; the site itself just reads examples.json.
"""
import ast
import inspect
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
import lovebomb as lb  # noqa: E402
import worker  # noqa: E402

worker.lb = lb
PER_TOOL = 3


def as_text(v):
    """The text to type for a value, or None if the form would read it back differently."""
    text = v if isinstance(v, str) else repr(v)
    back = worker.to_arg(text)
    return text if type(back) is type(v) and back == v else None


def fields_of(fn, args, kwargs):
    out, left = {}, list(args)
    for p in inspect.signature(fn).parameters.values():
        if p.kind == p.VAR_POSITIONAL:
            lines, left = [as_text(v) for v in left], []
            if None in lines or any("\n" in x for x in lines):
                return None
            if lines:
                out[p.name] = "\n".join(lines)
        elif p.kind == p.VAR_KEYWORD:
            lines = [(k, as_text(v)) for k, v in kwargs.items()]
            if any(v is None or "\n" in v for _, v in lines):
                return None
            if lines:
                out[p.name] = "\n".join(f"{k} = {v}" for k, v in lines)
            kwargs = {}
        else:
            if left and p.kind != p.KEYWORD_ONLY:
                v = left.pop(0)
            elif p.name in kwargs:
                v = kwargs.pop(p.name)
            else:
                continue
            if p.name in worker.HIDDEN:
                continue
            if isinstance(p.default, bool):
                if not isinstance(v, bool):
                    return None
                out[p.name] = v
            else:
                out[p.name] = as_text(v)
                if out[p.name] is None:
                    return None
    return None if left or kwargs else out


def main(wiki):
    found = {}
    for page in sorted(wiki.rglob("*.md")):
        names = {}
        for code in re.findall(r"```python\n(.*?)```", page.read_text(encoding="utf-8"), re.S):
            try:
                tree = ast.parse(code)
            except SyntaxError:
                continue
            for node in ast.walk(tree):               # la = lb.linalg
                if isinstance(node, ast.Assign) and isinstance(node.value, ast.Attribute) \
                        and getattr(node.value.value, "id", "") == "lb" and isinstance(node.targets[0], ast.Name):
                    names[node.targets[0].id] = node.value.attr
            for node in ast.walk(tree):
                if not (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)):
                    continue
                owner = node.func.value
                tk = owner.attr if isinstance(owner, ast.Attribute) and getattr(owner.value, "id", "") == "lb" else \
                    names.get(getattr(owner, "id", ""))
                tk = getattr(lb, "_ALIASES", {}).get(tk, tk)
                if not tk or not worker.listed(tk, node.func.attr):
                    continue
                try:
                    args = [ast.literal_eval(a) for a in node.args]
                    kwargs = {k.arg: ast.literal_eval(k.value) for k in node.keywords}
                    got = fields_of(getattr(getattr(lb, tk), node.func.attr), args, kwargs)
                except (ValueError, TypeError, SyntaxError):
                    continue
                key = f"{tk}.{node.func.attr}"
                if got and got not in found.setdefault(key, []) and len(found[key]) < PER_TOOL:
                    found[key].append(got)
    found = {k: v for k, v in sorted(found.items()) if v}
    (HERE / "examples.json").write_text(json.dumps(found, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    total = sum(worker.listed(tk, n) for tk in lb.TOOLKITS for n in getattr(lb, tk).__all__)
    print(f"examples for {len(found)} of {total} tools")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parent / "wiki")
