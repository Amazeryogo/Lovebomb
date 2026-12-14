"""Read the equations in a PDF or an image, as text lovebomb can use. Everything runs on your machine.

    eqs = lb.read_equations("paper.pdf")      # every displayed equation, with its number and page
    eqs                                       # a table: label, page, equation
    eqs[0].parse()                            # → an Fn / ODE / PDE / Relation
    eqs["2.14"].formula()(lambda_="500 nm")   # equation (2.14) as a formula to solve
    eqs["2.14"].show()                        # the picture it was read from
    eqs.save("paper_equations.txt")           # one per line; lb.load / lb.load_formulas read it back

How it works:
  1. PDF pages are rendered to pictures (pypdfium2).
  2. The equations are found on each page (written here, with numpy): lines of ink are grouped into blocks,
     and a block that is set apart and centred, unlike a paragraph, is a displayed equation. A number at
     the right margin, like (2.14), is cut off and kept as the label. Photos and single equations are
     split into lines instead.
  3. Each equation picture is read into LaTeX by pix2tex (LaTeX-OCR, an open-source model, MIT licence).
  4. The LaTeX is turned into lovebomb's text (lb.from_latex).

pip install "lovebomb[ocr]" installs pix2tex and pypdfium2. The first use downloads pix2tex's model
weights (about 100 MB); after that nothing leaves your computer.
"""
from __future__ import annotations

import io
import os
import re

import numpy as np

from ._latex import from_latex
from ._maths import InputError, Table

_IMAGE_EXT = {".png", ".jpg", ".jpeg", ".gif", ".webp", ".bmp", ".tif", ".tiff"}


class Equation:
    """One equation read from a document. .latex as printed, .text for lb.parse, .parse(), .formula()."""

    def __init__(self, latex, label="", page=None, description="", box=None, image=None):
        self.latex, self.label, self.page, self.description = latex, label, page, description
        self.box, self.image = box, image          # where it was on the page, and the cropped picture
        try:
            conv = from_latex(latex)
            self.text = conv if isinstance(conv, str) else "; ".join(conv)
            self.problem = None
        except InputError as err:
            self.text, self.problem = None, str(err).splitlines()[0]

    @property
    def line(self):
        """'label: text', the form lb.load and lb.load_formulas read (labels made into names)."""
        if self.text is None:
            return None
        name = re.sub(r"\W+", "_", self.label).strip("_")
        name = ("eq_" + name) if name and not name[0].isalpha() else name
        return f"{name}: {self.text}" if name else self.text

    def parse(self, **kw):
        from ._maths import parse
        if self.text is None:
            raise InputError(f"equation {self.label or ''} can't be used as text: {self.problem}\n    {self.latex}")
        return parse(self.text, **kw)

    def formula(self, **kw):
        from ._engineering import formula
        if self.text is None:
            raise InputError(f"equation {self.label or ''} can't be used as text: {self.problem}\n    {self.latex}")
        return formula(self.text, name=self.label or None, **kw)

    def show(self):
        """The picture this equation was read from, to check the reading against."""
        if self.image is None:
            raise InputError("no picture kept for this equation")
        return self.image

    def __repr__(self):
        where = f" (p. {self.page})" if self.page else ""
        head = f"({self.label}){where}  " if self.label else (where.strip() + "  " if where else "")
        body = self.text if self.text is not None else f"{self.latex}   [not usable as text: {self.problem}]"
        return f"{head}{body}"


class Equations(list):
    """The equations read from a document. eqs[0], eqs["2.14"] (by label), eqs.save(path),
    eqs.parse() (all that can be parsed), eqs.formulas() (as a FormulaSet you can chain)."""

    def __getitem__(self, key):
        if isinstance(key, str):
            for e in self:
                if e.label == key or e.label.strip("()") == key.strip("()"):
                    return e
            labels = ", ".join(e.label for e in self if e.label) or "none"
            raise KeyError(f"no equation labelled {key!r}; the labels are {labels}")
        out = list.__getitem__(self, key)
        return Equations(out) if isinstance(key, slice) else out

    def table(self):
        return Table(["label", "page", "equation"],
                     [[e.label, e.page or "", e.text if e.text is not None else "✗ " + e.latex] for e in self])

    def __repr__(self):
        return repr(self.table()) if self else "(no equations found)"

    def parse(self, **kw):
        """Every equation that converts, as lovebomb objects (others are skipped, with a warning)."""
        import warnings
        out = []
        for e in self:
            try:
                out.append(e.parse(**kw))
            except Exception as err:
                warnings.warn(f"skipped {e.label or e.latex}: {str(err).splitlines()[0]}", stacklevel=2)
        return out

    def formulas(self, **kw):
        from ._engineering import FormulaSet, formula
        return FormulaSet(formula(e.text, name=e.label or None, **kw) for e in self if e.text and e.text.count("=") == 1)

    def save(self, path):
        """Write 'label: equation' lines (LaTeX as a comment for any that don't convert)."""
        with open(path, "w", encoding="utf-8") as fh:
            for e in self:
                fh.write((e.line if e.line else f"# could not convert ({e.problem}): {e.latex}") + "\n")
        return path



# --------------------------------------------------------------------------- reading pictures

_RECOGNIZER = [None]


def _pix2tex():
    """pix2tex's LaTeX-OCR model, loaded once (its weights download on first use)."""
    if _RECOGNIZER[0] is None:
        try:
            from pix2tex.cli import LatexOCR
        except ImportError:
            raise InputError('reading equations from pictures needs the optional extra: pip install "lovebomb[ocr]"'
                             ) from None
        model = LatexOCR()
        _RECOGNIZER[0] = lambda img: model(img)
    return _RECOGNIZER[0]


def _pdf_pages(data, pages, dpi):
    try:
        import pypdfium2 as pdfium
    except ImportError:
        raise InputError('reading PDFs needs the optional extra: pip install "lovebomb[ocr]"') from None
    pdf = pdfium.PdfDocument(data)
    n = len(pdf)
    wanted = _page_list(pages, n)
    for i in wanted:
        yield i + 1, pdf[i].render(scale=dpi / 72).to_pil()


def _page_list(pages, n):
    if pages is None:
        return list(range(n))
    if isinstance(pages, int):
        pages = [pages]
    if isinstance(pages, str):
        out = []
        for part in pages.replace(" ", "").split(","):
            if "-" in part:
                a, b = part.split("-", 1)
                out += list(range(int(a), int(b or n) + 1))
            elif part:
                out.append(int(part))
        pages = out
    bad = [p for p in pages if not 1 <= p <= n]
    if bad:
        raise InputError(f"page {bad[0]} doesn't exist; the PDF has {n} page{'s' if n != 1 else ''}")
    return [p - 1 for p in pages]


def _otsu(gray):
    """Threshold that best splits ink from paper (Otsu's method)."""
    hist = np.bincount(gray.ravel(), minlength=256).astype(float)
    total = hist.sum()
    levels = np.arange(256)
    w0 = np.cumsum(hist)
    m0 = np.cumsum(hist * levels)
    w1 = total - w0
    with np.errstate(divide="ignore", invalid="ignore"):
        between = (m0[-1] * w0 / total - m0) ** 2 / (w0 * w1 / total)
    between[~np.isfinite(between)] = 0
    return int(np.argmax(between))


def _ink(img):
    """Boolean array: True where there is ink. Light-on-dark pictures (blackboards) are flipped."""
    gray = np.asarray(img.convert("L"), dtype=np.uint8)
    t = _otsu(gray)
    ink = gray <= t
    if ink.mean() > 0.5:
        ink = ~ink
    return ink


def _runs(mask, min_gap=1):
    """[(start, end)] of True runs in a 1-D mask, joining runs separated by fewer than min_gap False."""
    idx = np.flatnonzero(mask)
    if idx.size == 0:
        return []
    breaks = np.flatnonzero(np.diff(idx) > min_gap)
    starts = np.r_[idx[0], idx[breaks + 1]]
    ends = np.r_[idx[breaks], idx[-1]] + 1
    return list(zip(starts.tolist(), ends.tolist()))


def find_equations(img, layout="auto"):
    """Where the equations are in a picture: [(box, number_box or None)], boxes as (left, top, right, bottom).

    layout: "page" (a page of a document: only displayed, centred equations), "lines" (every line is an
    equation: photos, slides, a list of formulas), "single" (the whole picture is one equation) or "auto".
    """
    ink = _ink(img)
    h, w = ink.shape
    rows = ink.sum(1) > max(1, 0.002 * w)
    lines = _runs(rows)
    lines = [(a, b) for a, b in lines if b - a >= 3]
    if not lines:
        return []
    heights = np.array([b - a for a, b in lines])
    lh = float(np.median(heights))
    # join pieces of one line (fraction bars, exponents, numerators) separated by small gaps
    blocks = []
    for a, b in lines:
        if blocks and a - blocks[-1][1] < 0.45 * lh:
            blocks[-1] = (blocks[-1][0], b)
        else:
            blocks.append((a, b))
    spans = []
    for a, b in blocks:
        cols = ink[a:b].any(0)
        segs = _runs(cols, min_gap=max(2, int(0.6 * lh)))
        spans.append(segs)

    if layout == "auto":
        layout = "single" if len(blocks) == 1 else ("page" if len(blocks) >= 8 else "lines")
    if layout == "single":
        a, b = blocks[0][0], blocks[-1][1]
        cols = np.flatnonzero(ink[a:b].any(0))
        return [((int(cols[0]), a, int(cols[-1]) + 1, b), None)]

    lefts = np.array([s[0][0] for s in spans])
    rights = np.array([s[-1][1] for s in spans])
    body_l, body_r = float(np.percentile(lefts, 10)), float(np.percentile(rights, 90))
    body_w = max(body_r - body_l, 1.0)
    out = []
    for (a, b), segs in zip(blocks, spans):
        number = None
        x0, x1 = segs[0][0], segs[-1][1]
        if len(segs) >= 2:
            last = segs[-1]
            gap = last[0] - segs[-2][1]
            narrow_piece = last[1] - last[0] < 0.15 * body_w
            right_side = last[0] > body_l + 0.66 * body_w
            looks_like_number = narrow_piece and right_side and gap > 0.08 * body_w and (b - a) <= 5 * lh
            if looks_like_number and (layout == "page" or gap > 0.12 * w):
                number = (last[0], a, last[1], b)
                x1 = segs[-2][1]
        if layout == "page":
            centre = (x0 + x1) / 2
            indented = x0 > body_l + 0.06 * body_w
            centred = abs(centre - (body_l + body_r) / 2) < 0.12 * body_w
            narrow = (x1 - x0) < 0.85 * body_w
            tall_enough = (b - a) <= 5 * lh
            if not (indented and centred and narrow and tall_enough):
                continue
        pad = max(3, int(0.35 * lh))
        box = (max(0, x0 - pad), max(0, a - pad), min(w, x1 + pad), min(h, b + pad))
        if number:
            number = (max(0, number[0] - pad), max(0, a - pad), min(w, number[2] + pad), min(h, b + pad))
        out.append((box, number))
    return out


_NUMBER_LATEX = re.compile(r"^\s*\\?\(?\s*\(?\s*([0-9A-Za-z]+(?:[.\-][0-9A-Za-z]+)*)\s*\)?\s*\\?\)?\s*$")
_TRAILING_NUMBER = re.compile(r"(?:\\q?quad|\\,|\;|~|\s)*\(\s*(\d+(?:\.\d+)*[a-z]?)\s*\)\s*$")


def _clean_label(latex):
    """'(2.14)', '[2,14]', '\\scriptstyle(2.14)' → '2.14'."""
    t = re.sub(r"\\(?:left|right|mathrm|text|scriptstyle|displaystyle|textstyle)\b|[{}]|\\ ", "", latex or "")
    t = t.replace("[", "(").replace("]", ")").strip()
    t = re.sub(r"(?<=\d),(?=\d)", ".", t)
    m = _NUMBER_LATEX.match(t)
    return m.group(1) if m else ""


def _clean_latex(latex):
    """pix2tex output → one equation: drop trailing punctuation and a number written into the line."""
    t = (latex or "").strip()
    label = ""
    m = _TRAILING_NUMBER.search(t)
    if m and "=" in t[:m.start()]:
        label, t = m.group(1), t[:m.start()]
    t = re.sub(r"(\\[,;! ]|\\q?quad|\\$|\s|[.,;])+$", "", t)
    return t, label


def _clean_crop(crop, scale=1.0):
    """Dark ink on a white page with a margin round it: how pix2tex reads best (boards get flipped)."""
    from PIL import Image, ImageOps
    g = np.where(_ink(crop), 0, 255).astype(np.uint8)
    im = Image.fromarray(g)
    if scale != 1:
        im = im.resize((max(1, int(im.width * scale)), max(1, int(im.height * scale))), Image.LANCZOS)
    return ImageOps.expand(im, border=max(4, int(0.25 * im.height)), fill=255).convert("RGB")


def _sensible(latex):
    """A reading worth keeping: brackets balance and it converts to an equation."""
    t = latex or ""
    for o, c in ("()", "{}", "[]"):
        if t.count(o) != t.count(c):
            return False
    try:
        from_latex(_clean_latex(t)[0])
    except InputError as err:
        return "can't be turned into" in str(err)          # integrals etc.: a real reading, just not usable
    except Exception:
        return False
    return True


def _read_crop(read, crop):
    """Read a crop; if the reading is garbled, try again at other sizes and keep the first sensible one."""
    first = None
    for attempt in (lambda: _clean_crop(crop), lambda: _clean_crop(crop, 1.5), lambda: crop,
                    lambda: _clean_crop(crop, 0.75)):
        latex = read(attempt())
        first = latex if first is None else first
        if _sensible(latex):
            return latex
    return first


def read_equations(source, *, pages=None, layout="auto", dpi=200, recognizer=None, keep_all=False):
    """Read the equations in a PDF or an image (PNG, JPEG, …), on your own computer.

        eqs = lb.read_equations("notes.pdf")                 # numbered display equations, page by page
        eqs = lb.read_equations("board.jpg", layout="lines") # every line of a photo
        eqs = lb.read_equations("eq.png")                    # a picture of one equation
        eqs[0].parse(); eqs["3.2"].formula(); eqs["3.2"].show(); eqs.save("eqs.txt")

    source:     a file path, raw bytes, or a PIL image.
    pages:      for a PDF: "3-5", 7 or [2, 7] (default: all).
    layout:     "page" (displayed equations in a document), "lines" (each line is an equation),
                "single" (the whole picture is one), or "auto" (a guess from the picture).
    dpi:        resolution PDF pages are rendered at (higher reads small type better, slower).
    recognizer: a function picture → LaTeX, to use another reader instead of pix2tex.
    keep_all:   also keep lines without '=' (expressions, not equations).

    Each equation keeps its LaTeX (.latex), its picture (.show()) and its place (.page, .box), so you
    can check the reading. Reading is done by pix2tex; install with pip install "lovebomb[ocr]".
    """
    images = list(_load(source, pages, dpi))
    read = recognizer or _pix2tex()
    found = Equations()
    for page, img in images:
        for box, number_box in find_equations(img, layout=layout if len(images) == 1 or layout != "auto" else "page"):
            crop = img.crop(box)
            latex, label = _clean_latex(_read_crop(read, crop) if recognizer is None else read(crop))
            if number_box is not None:
                num = img.crop(number_box)
                tries = (num,) if recognizer is not None else (num, _clean_crop(num, 1.5), _clean_crop(num))
                for t in tries:
                    got = _clean_label(read(t))
                    if got:
                        label = got
                        break
            if not latex or ("=" not in latex and "\\approx" not in latex and not keep_all):
                continue
            found.append(Equation(latex, label, page if len(images) > 1 or _is_pdf(source) else None,
                                  box=box, image=crop))
    return found


def _is_pdf(source):
    if isinstance(source, (bytes, bytearray)):
        return bytes(source[:4]) == b"%PDF"
    return isinstance(source, (str, os.PathLike)) and os.fspath(source).lower().endswith(".pdf")


def _load(source, pages, dpi):
    from PIL import Image
    if isinstance(source, Image.Image):
        yield 1, source.convert("RGB")
        return
    if isinstance(source, (bytes, bytearray)):
        data = bytes(source)
        if data[:4] == b"%PDF":
            yield from _pdf_pages(data, pages, dpi)
            return
        try:
            yield 1, Image.open(io.BytesIO(data)).convert("RGB")
        except Exception:
            raise InputError("those bytes aren't a PDF or a picture lovebomb can open") from None
        return
    path = os.fspath(source)
    if not os.path.exists(path):
        raise InputError(f"no file {path!r}")
    ext = os.path.splitext(path)[1].lower()
    if ext == ".pdf":
        with open(path, "rb") as fh:
            yield from _pdf_pages(fh.read(), pages, dpi)
    elif ext in _IMAGE_EXT:
        yield 1, Image.open(path).convert("RGB")
    else:
        raise InputError(f"{os.path.basename(path)}: can read .pdf and pictures ({', '.join(sorted(_IMAGE_EXT))}), "
                         f"not {ext or 'this'}")
