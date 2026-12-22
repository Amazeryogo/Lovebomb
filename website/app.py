"""lovebomb in the browser: a small Flask site around the lovebomb package.

    python app.py            # http://127.0.0.1:8000

Flask never runs a calculation itself. Every request becomes a job for engine.py's worker processes,
which answer with simple blocks (a formula, a table, a plot …) that templates/_blocks.html draws.
"""
from __future__ import annotations

import base64
import json
import os
import re
import threading
from pathlib import Path
from urllib.parse import urlsplit

from flask import Flask, abort, render_template, request
from markupsafe import Markup

from engine import Busy, Pool, Unavailable

HERE = Path(__file__).resolve().parent
MAX_INPUT = 4000                       # characters in any one box

app = Flask(__name__)
app.config.update(
    MAX_CONTENT_LENGTH=12 * 1024 * 1024,
    MAX_FORM_MEMORY_SIZE=256 * 1024,
    WORKERS=int(os.environ.get("LOVEBOMB_WORKERS", "2")),
    TIME_LIMIT=float(os.environ.get("LOVEBOMB_TIME_LIMIT", "20")),
    READ_TIME_LIMIT=float(os.environ.get("LOVEBOMB_READ_TIME_LIMIT", "180")),
)

NAV = [("workspace", "Workspace"), ("formula", "Formulas"), ("circuit", "Circuits"), ("beam", "Beams"),
       ("finance", "Finance"), ("tools", "Toolkits"), ("read", "Read a document")]

WORKSPACE_EXAMPLES = [
    ("Two functions", "f(x) = x^2 - 2\ng(x) = f(x)^3\nx = -2..2"),
    ("Damped oscillator", "y'' + 0.4y' + 4y = 0\ny(0) = 1, y'(0) = 0\nx = 0..20"),
    ("Heat equation", "u_t = k u_xx\nu(x, 0) = sin(pi x)\nk = 0.1\nt = 0..2"),
    ("Predator and prey", "x' = x - x y; y' = x y - y\nx(0) = 2, y(0) = 1\nt = 0..20"),
    ("A surface", "f(x, y) = x y exp(-x^2 - y^2)\nx = -2..2\ny = -2..2"),
    ("A curve", "x^2 + y^2 = 1\nx = -2..2\ny = -2..2"),
    ("From LaTeX", "\\frac{dy}{dx} = -k y\ny(0) = 1\nk = 0.5"),
]
FORMULA_EXAMPLES = [
    ("Photon energy", "E = hc/lambda", {"lambda": "500 nm"}, "eV"),
    ("Kinetic energy", "E = 1/2 m v^2", {"m": "1200 kg", "v": "90 km/h"}, "kJ"),
    ("Pendulum", "T = 2 pi sqrt(L/g)", {"T": "2 s", "g": "9.81 m/s^2"}, "cm"),
]
CIRCUIT_EXAMPLES = [
    ("Voltage divider", {"netlist": "V1 1 0 10\nR1 1 2 1k\nR2 2 0 2.2k", "mode": "dc"}),
    ("RC low-pass", {"netlist": "V1 1 0 10\nR1 1 2 1k\nC1 2 0 1u", "mode": "ac", "f": "159 Hz"}),
    ("Capacitor charging", {"netlist": "V1 1 0 10\nR1 1 2 1k\nC1 2 0 1u", "mode": "transient",
                            "targets": "V(2)", "end": "5 ms"}),
]
BEAM_EXAMPLES = [
    ("Simply supported", {"span": "6 m", "supports": "simple", "loads": "point 10 kN at 2 m\nudl 4 kN/m"}),
    ("Overhang", {"span": "8 m", "supports": "simple", "left": "0 m", "right": "6 m",
                  "loads": "point 5 kN at 8 m\nudl 3 kN/m from 0 m to 6 m"}),
    ("Cantilever", {"span": "3 m", "supports": "cantilever", "loads": "point 2 kN at 3 m"}),
]


# --------------------------------------------------------------------------- calculations

_lock = threading.RLock()             # the catalogue starts the pool while it is being made
_state = {}


def shared(name, make):
    """Something made once, on first use, and kept."""
    if name not in _state:
        with _lock:
            if name not in _state:
                _state[name] = make()
    return _state[name]


def pool():
    return shared("pool", lambda: Pool(app.config["WORKERS"], limit=app.config["TIME_LIMIT"]))


def reader():
    return shared("reader", lambda: Pool(1, flags=("--reader",), limit=app.config["READ_TIME_LIMIT"]))


def compute(job, where=pool):
    try:
        return where().run(job)
    except Busy:
        return [{"type": "error", "text": "The server is busy with other calculations. Try again in a moment."}]
    except Unavailable as err:
        return [{"type": "error", "text": f"This isn't available on this server. {err}".strip()}]


def catalog():
    def make():
        for b in pool().run({"job": "catalog"}, timeout=60):
            if b["type"] == "catalog":
                return {tk["name"]: {t["name"]: t for t in tk["tools"]} for tk in b["toolkits"]}
        raise RuntimeError("the list of toolkits couldn't be read")
    return shared("catalog", make)


def tool_examples():
    return shared("examples", lambda: json.loads((HERE / "examples.json").read_text(encoding="utf-8")))


# --------------------------------------------------------------------------- requests and answers

def field(name, default=""):
    text = request.form.get(name, default).replace("\r\n", "\n")
    if len(text) > MAX_INPUT:
        abort(413)
    return text


def answer(blocks, page, **context):
    """The answer alone when the page's script asks, otherwise the whole page around it."""
    if request.headers.get("X-Fragment"):
        return render_template("_answer.html", blocks=blocks)
    return render_template(page, blocks=blocks, **context)


@app.before_request
def same_site_only():
    """Other websites can't make a visitor's browser start calculations here."""
    origin = request.headers.get("Origin")
    if request.method == "POST" and origin and urlsplit(origin).netloc != request.host:
        abort(403)


@app.after_request
def headers(resp):
    resp.headers["Content-Security-Policy"] = ("default-src 'none'; style-src 'self'; script-src 'self'; "
                                               "img-src 'self' data:; connect-src 'self'; form-action 'self'; "
                                               "base-uri 'none'; frame-ancestors 'none'")
    resp.headers["X-Content-Type-Options"] = "nosniff"
    resp.headers["Referrer-Policy"] = "same-origin"
    return resp


_TAG = re.compile(r"<[^>]*>?")
_OK_TAG = re.compile(r'</?(?:math|mrow|mi|mn|mo|ms|mtext|mfrac|msqrt|mroot|msup|msub|msubsup|munder|mover|munderover|'
                     r'mtable|mtr|mtd|mfenced|mspace|mstyle|mpadded|menclose)(?: [a-z]+="[^"<>]*")*\s*/?>')
_BAD_ATTR = re.compile(r' (?:on\w*|href|src|style|class|id)=', re.I)


@app.template_filter("mathml")
def mathml(text):
    """MathML from the worker, let through only if it is nothing but MathML."""
    if all(_OK_TAG.fullmatch(t) and not _BAD_ATTR.search(t) for t in _TAG.findall(text)):
        return Markup(text)
    return text                                       # Jinja escapes it


@app.template_filter("words")
def words(text):
    return str(text).replace("_", " ")


SUBJECTS = {"linalg": "Linear algebra", "pde_tools": "Partial differential equations", "stats": "Statistics",
            "markov": "Markov chains", "discrete": "Discrete maths", "numbertheory": "Number theory",
            "optimize": "Optimization", "advanced": "Advanced topics", "em": "Electromagnetism",
            "statmech": "Statistical mechanics", "solidstate": "Solid state", "mathphys": "Mathematical physics",
            "atomic": "Atomic and nuclear", "civil": "Civil engineering", "chemical": "Chemical engineering",
            "vector": "Vector calculus", "earth": "Earth and climate", "astro": "Astrophysics"}


@app.template_filter("subject")
def subject(tk):
    return SUBJECTS.get(tk) or words(tk).capitalize()


TITLES = {"npv": "Net present value", "irr": "Internal rate of return", "wacc": "Cost of capital (WACC)", "capm": "CAPM",
          "apt": "Arbitrage pricing (APT)", "garch": "GARCH", "cva": "Credit valuation adjustment (CVA)", "ito": "Itô's lemma",
          "black_scholes": "Black–Scholes", "hjm_drift": "HJM drift", "kelly": "Kelly criterion", "gordon": "Gordon growth",
          "put_call_parity": "Put–call parity", "monte_carlo_option": "Monte Carlo option", "gamblers_ruin": "Gambler's ruin"}


@app.template_filter("title_words")
def title_words(name):
    return TITLES.get(name) or words(name).capitalize()


@app.template_filter("label")
def label(text):
    """The name of a result: V_CE with a subscript, mean_speed as two words."""
    m = re.fullmatch(r"([A-Za-z]|[α-ωΑ-Ω]|EI|[a-z]{2,7}(?=_[A-Z\d]))_(\w{1,4})", str(text))
    return Markup("{}<sub>{}</sub>").format(*m.groups()) if m else words(text)


@app.context_processor
def common():
    here = request.endpoint
    if here in ("tool", "toolkit"):
        here = "finance" if (request.view_args or {}).get("tk") == "finance" else "tools"
    return {"here": here, "nav": NAV, "limit": app.config["TIME_LIMIT"]}


def error_page(code, text):
    if request.headers.get("X-Fragment"):
        return render_template("_answer.html", blocks=[{"type": "error", "text": text}]), code
    return render_template("message.html", title=text), code


@app.errorhandler(403)
def forbidden(_):
    return error_page(403, "That request came from another website, so it was refused.")


@app.errorhandler(404)
def missing(_):
    return error_page(404, "There is no page here.")


@app.errorhandler(413)
def too_big(_):
    return error_page(413, f"That is too long. Boxes take up to {MAX_INPUT:,} characters and files up to 12 MB.")


@app.errorhandler(500)
def broke(_):
    return error_page(500, "Something went wrong on the server. The details are in its log.")


# --------------------------------------------------------------------------- pages

@app.route("/", methods=["GET", "POST"])
def workspace():
    if request.method == "POST":
        text = field("text")
        return answer(compute({"job": "workspace", "text": text}), "workspace.html", text=text,
                      examples=WORKSPACE_EXAMPLES)
    return render_template("workspace.html", text=request.args.get("text", WORKSPACE_EXAMPLES[0][1])[:MAX_INPUT],
                           examples=WORKSPACE_EXAMPLES)


@app.route("/formulas", methods=["GET", "POST"])
def formula():
    form = {"text": "", "known": {}, "unit": ""}
    blocks = None
    if request.method == "POST":
        form = {"text": field("text").strip(), "unit": field("unit"),
                "known": {k[2:]: field(k) for k in request.form if k.startswith("v:")}}
        # The boxes belong to the formula they were made for; a changed formula starts afresh.
        if form["text"] != field("made_for").strip():
            form["known"] = {}
        blocks = compute({"job": "formula", **form}) if form["text"] else \
            [{"type": "error", "text": "Write a formula first, for example E = m c^2."}]
    else:
        pick = request.args.get("example", type=int)
        if pick is not None and 0 <= pick < len(FORMULA_EXAMPLES):
            _, text, known, unit = FORMULA_EXAMPLES[pick]
            form = {"text": text, "known": known, "unit": unit}
            blocks = compute({"job": "formula", **form})
    info = next((b for b in blocks or [] if b["type"] == "formula"), None)
    return render_template("formula.html", form=form, blocks=blocks, info=info, examples=FORMULA_EXAMPLES)


def form_page(page, job, names, examples, blank):
    """Circuits and beams: a form whose fields go straight to the job of the same name."""
    if request.method == "POST":
        form = {n: field(n) for n in names}
        return answer(compute({"job": job, **form}), page, form=form, examples=examples)
    pick = request.args.get("example", type=int)
    form = examples[pick][1] if pick is not None and 0 <= pick < len(examples) else blank
    return render_template(page, form={**dict.fromkeys(names, ""), **form}, examples=examples)


@app.route("/circuits", methods=["GET", "POST"])
def circuit():
    return form_page("circuit.html", "circuit", ("netlist", "mode", "f", "targets", "end"), CIRCUIT_EXAMPLES,
                     CIRCUIT_EXAMPLES[0][1])


@app.route("/beams", methods=["GET", "POST"])
def beam():
    return form_page("beam.html", "beam", ("span", "supports", "left", "right", "loads"), BEAM_EXAMPLES,
                     BEAM_EXAMPLES[0][1])


FINANCE = [
    ("Time value of money", {
        "present_value": "What money received later is worth today",
        "future_value": "What an amount grows to, and how long it takes to double",
        "effective_rate": "The true yearly rate behind a quoted APR",
        "real_rate": "The return left after inflation",
        "perpetuity": "The value of a payment that never ends, level or growing",
        "annuity": "The value of a fixed number of payments, level or growing",
        "loan": "The monthly payment (EMI), total interest and yearly balance"}),
    ("Capital budgeting", {
        "project": "NPV, IRR, payback and profitability index in one go",
        "npv": "Today's value of a list of cash flows",
        "irr": "The discount rate at which a project breaks even",
        "wacc": "The average return that lenders and shareholders require",
        "free_cash_flow": "Cash left after tax and investment",
        "equivalent_annual_cost": "Compare machines that last for different times",
        "option_to_wait": "Invest today, or wait and see?"}),
    ("Bonds and the yield curve", {
        "bond": "Price or yield, duration, convexity, and the effect of a rate change",
        "bootstrap": "The zero-coupon curve hidden in coupon bonds",
        "forward_rates": "The future rates that a spot curve implies",
        "tax_equivalent_yield": "The taxable yield that matches a tax-free one"}),
    ("Shares", {
        "gordon": "Price from a steadily growing dividend, or the return a price implies",
        "dividend_discount": "Price from a few forecast dividends, then steady growth",
        "growth_opportunities": "How much of a share price is paying for growth"}),
    ("Forwards and hedging", {
        "forward_price": "The fair forward price, and the arbitrage if the quote is off",
        "hedge_ratio": "How many futures contracts reduce risk the most",
        "leveraged_return": "What borrowing does to the return on equity"}),
    ("Options", {
        "black_scholes": "European call and put prices with all the Greeks",
        "binomial": "Price on a tree, European or American, with the hedge",
        "implied_volatility": "The volatility that a market price implies",
        "put_call_parity": "The missing price, or the arbitrage between two prices",
        "strategy": "Draw the profit of any mix of options and shares",
        "monte_carlo_option": "Price European, Asian and knock-out options by simulation",
        "implied_density": "The probabilities hidden in option prices"}),
    ("Portfolios", {
        "efficient_frontier": "The least risky and the best risk-for-return mixes",
        "portfolio": "Return, risk and Sharpe ratio, and where the risk comes from",
        "diversification": "How risk falls as you add assets, and where it stops",
        "risk_parity": "Weights that give every asset the same share of the risk",
        "capm": "The return that an asset's market risk calls for, and its alpha",
        "beta": "Alpha and beta from past returns",
        "apt": "Expected return from several risk factors",
        "factor_covariance": "Covariances and correlations from a factor model"}),
    ("Risk and volatility", {
        "value_at_risk": "How bad a bad day can be, and the average loss beyond it",
        "returns": "Mean, volatility, Sharpe ratio and worst fall of a series",
        "expected_return": "Mean and spread of a return over scenarios",
        "kelly": "The bet size with the fastest long-run growth",
        "pooling": "Why insurers want many independent policies",
        "garch": "Long-run volatility, and how fast a shock fades",
        "mean_reversion": "Mean, half-life and spread of an AR(1) process"}),
    ("Stochastic calculus", {
        "ito": "The drift and diffusion of a function of a random process",
        "simulate": "Paths of Brownian motion, GBM, Vasicek and CIR",
        "gamblers_ruin": "The chance of reaching a target before going broke",
        "market_price_of_risk": "The change of measure behind risk-neutral pricing",
        "hjm_drift": "The forward-rate drift that rules out arbitrage"}),
    ("Credit, execution and recovery", {
        "credit_spread": "Default chance from a CDS spread, or the reverse",
        "cva": "The cost of a counterparty that may default",
        "optimal_execution": "How fast to sell a large position (Almgren–Chriss)",
        "ross_recovery": "Real-world probabilities from state prices"}),
    ("The wider economy", {
        "taylor_rule": "The policy rate that inflation and output suggest",
        "debt_dynamics": "The path of government debt as a share of GDP",
        "money_multiplier": "The most that lending can multiply reserves"}),
]


@app.route("/finance")
def finance():
    return render_template("finance.html", groups=FINANCE)


def search(query):
    """Tools whose name or description has every word, best matches first."""
    want = [w for w in re.split(r"\W+", query.lower()) if w]
    hits = []
    for tk, tools in catalog().items():
        for name, t in tools.items():
            title, doc = f"{tk} {name}".lower().replace("_", " "), t["doc"].lower()
            if want and all(w in title or w in doc for w in want):
                hits.append((-sum(2 * (w in name.lower()) + (w in title) for w in want), tk, name, t))
    return [h[1:] for h in sorted(hits, key=lambda h: h[:3])]


@app.route("/toolkits")
def tools():
    query = request.args.get("q", "").strip()[:100]
    return render_template("tools.html", catalog=catalog(), query=query, hits=search(query)[:60] if query else [])


@app.route("/toolkits/<tk>")
def toolkit(tk):
    if tk not in catalog():
        abort(404)
    return render_template("toolkit.html", tk=tk, tools=catalog()[tk])


@app.route("/toolkits/<tk>/<name>", methods=["GET", "POST"])
def tool(tk, name):
    t = catalog().get(tk, {}).get(name) or abort(404)
    examples = tool_examples().get(f"{tk}.{name}", [])
    if request.method == "POST":
        args = {}
        for f in t["fields"]:
            if f["kind"] == "flag":
                on = field("a:" + f["name"]) == "yes"
                if on != f["default"]:
                    args[f["name"]] = on
            elif field("a:" + f["name"]).strip():
                args[f["name"]] = field("a:" + f["name"])
        return answer(compute({"job": "tool", "toolkit": tk, "name": name, "args": args}), "tool.html", t=t,
                      values=args, examples=examples)
    pick = request.args.get("example", default=0, type=int)
    values = examples[pick] if 0 <= pick < len(examples) else {}
    if tk == "finance":                               # ['10%', '6%'] reads better as 10%, 6%
        values = {k: re.sub(r"['\"]", "", v[1:-1]) if isinstance(v, str) and re.fullmatch(r"\[[^\[\]]*\]", v) else v
                  for k, v in values.items()}
    return render_template("tool.html", t=t, values=values, examples=examples)


@app.route("/read", methods=["GET", "POST"])
def read():
    blocks = None
    if request.method == "POST":
        file = request.files.get("file")
        data = file.read() if file else b""
        if not data:
            blocks = [{"type": "error", "text": "Choose a PDF or a picture first."}]
        else:
            layout = field("layout")
            blocks = compute({"job": "read", "data": base64.b64encode(data).decode(), "pages": field("pages").strip(),
                              "layout": layout if layout in ("page", "lines", "single") else "auto"}, reader)
        return answer(blocks, "read.html")
    return render_template("read.html")


if __name__ == "__main__":
    app.run(host="127.0.0.1", port=int(os.environ.get("PORT", "8000")), debug=False, threaded=True)
