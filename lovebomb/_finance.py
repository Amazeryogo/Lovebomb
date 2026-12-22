"""Financial mathematics → ``lb.finance``.

Time value of money, bonds and the yield curve, shares, forwards, options (Black–Scholes, trees, implied
volatility), portfolios and the CAPM, risk (VaR, expected shortfall, GARCH), capital budgeting, and
stochastic calculus (Itô's lemma, simulated SDEs, HJM drift, Ross recovery, credit valuation).

Inputs are read the way they are written: rates as ``"9%"`` or ``0.09``, amounts as ``1e6``, ``"₹20,00,000"``,
``"2 crore"`` or ``"$1.5 million"``, times in years or as ``"6 months"``. These are textbook formulas, not advice.
"""
from __future__ import annotations

import ast
import math
import re

import numpy as np
import sympy as sp
from scipy import optimize as _opt
from scipy.stats import norm as _norm

from . import _engineering as _eng
from . import _maths as sf
from ._maths import InputError, Result, Table

# --------------------------------------------------------------------------- reading inputs

_SCALE = {"k": 1e3, "thousand": 1e3, "lakh": 1e5, "lakhs": 1e5, "lac": 1e5, "crore": 1e7, "crores": 1e7, "cr": 1e7,
          "m": 1e6, "mn": 1e6, "million": 1e6, "bn": 1e9, "b": 1e9, "billion": 1e9, "tn": 1e12, "trillion": 1e12}
_CURRENCY = re.compile(r"₹|\$|€|£|¥|\b(?:rs\.?|inr|usd|eur|gbp|jpy)(?=[\s\d]|$)", re.I)
_YEARS = {"y": 1, "yr": 1, "yrs": 1, "year": 1, "years": 1, "month": 1 / 12, "months": 1 / 12, "mo": 1 / 12,
          "week": 1 / 52, "weeks": 1 / 52, "day": 1 / 365, "days": 1 / 365, "d": 1 / 365, "quarter": .25, "quarters": .25}
_WORDS = {"annually": 1, "yearly": 1, "semiannually": 2, "semi-annually": 2, "half-yearly": 2, "quarterly": 4,
          "monthly": 12, "weekly": 52, "daily": 365, "continuous": math.inf, "continuously": math.inf}


class Rate(float):
    """A number that prints as a percentage: 0.1268 shows as 12.68%."""
    unit = "%"

    def __repr__(self):
        return f"{float(self) * 100:.4g}%"

    __str__ = __repr__


_GROUPED = re.compile(r"\D*(?:\d{1,3}(?:,\d{3})+|\d{1,2}(?:,\d{2})*,\d{3})(?:\.\d+)?\D*")   # 1,000,000 or 10,00,000


def _uncomma(t, name):
    """Drop thousands separators; a comma anywhere else, as in 5,5%, is refused and never guessed at."""
    if "," in t and not _GROUPED.fullmatch(t):
        raise InputError(f"the comma in {name} = {t!r} isn't a thousands separator. Write 5.5 with a point, or a list like 5, 5")
    return t.replace(",", "")


def _number(v, name):
    if isinstance(v, str):
        try:
            v = _eng.value(_uncomma(v, name), name=name)
        except InputError:
            raise
        except Exception:
            raise InputError(f"{name} = {v!r} isn't a number") from None
    try:
        out = float(v)
    except (TypeError, ValueError):
        raise InputError(f"{name} must be a number, not {v!r}") from None
    if not math.isfinite(out):
        raise InputError(f"{name} must be a finite number")
    return out


_WHOLE = {"p", "probabilities", "conf", "retention", "recovery", "returns", "data", "reserve_ratio"}   # 1 is fine here


def _rate(v, name="r"):
    """'9%' or 0.09 → 0.09. A bare 9 is almost always a slip for 9%, so it is refused."""
    if isinstance(v, str):
        m = re.fullmatch(r"\s*([-+−]?[\d.,]+(?:e[-+]?\d+)?)\s*(%|percent|per cent|bps?|basis points)\s*", v, re.I)
        if m:
            return _number(m[1].replace("−", "-"), name) / (100 if m[2][0] == "%" or m[2].lower().startswith("per")
                                                             else 1e4)
    out = _number(v, name)
    if (abs(out) > 1 or abs(out) == 1 and name not in _WHOLE) and not isinstance(v, Rate):
        raise InputError(f"{name} = {out:g} would mean {out * 100:g}%. Write '{out:g}%' or {out / 100:g}"
                         f" (or '{out * 100:g}%' if you do mean that)")
    return out


def _share(v, name):
    """A weight, or any number that may also be written as a percentage; it can be more than 1."""
    return _rate(v, name) if isinstance(v, str) and "%" in v else _number(v, name)


def _money(v, name="amount"):
    if isinstance(v, str):
        t = _uncomma(_CURRENCY.sub("", v.replace("−", "-")).strip(), name)
        m = re.fullmatch(r"([-+]?\s*(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d+)?)\s*([a-z]*)", t, re.I)
        if m and (not m[2] or m[2].lower() in _SCALE):
            return float(m[1].replace(" ", "")) * _SCALE.get(m[2].lower(), 1)
        raise InputError(f"can't read {name} = {v!r} as an amount. Write 2000000, '₹20,00,000', '20 lakh' or '$2 million'")
    return _number(v, name)


def _time(v, name="T"):
    """Years, from a number or '6 months', '90 days', '1.5 years'."""
    if isinstance(v, str):
        m = re.fullmatch(r"\s*([\d.]+(?:\s*/\s*[\d.]+)?)\s*([a-z]*)\s*", v, re.I)
        if not m or m[2] and m[2].lower() not in _YEARS:
            raise InputError(f"can't read {name} = {v!r} as a time. Write years as a number, or '6 months', '90 days'")
        a, _, b = m[1].partition("/")
        out = float(a) / float(b or 1) * _YEARS.get(m[2].lower(), 1)
    else:
        out = _number(v, name)
    if out < 0:
        raise InputError(f"{name} can't be negative")
    return out


def _positive(x, name):
    if not x > 0:
        raise InputError(f"{name} must be more than 0")
    return x


def _per_year(m):
    if isinstance(m, str) and m.strip().lower() in _WORDS:
        return _WORDS[m.strip().lower()]
    if m == math.inf:
        return m
    return _positive(_number(m, "m"), "m")


def _items(v, name):
    """A list, or text such as '-1000, 300, 400' or '[-1000, 300]'."""
    if isinstance(v, str):
        t = v.strip()
        if t[:1] in "[(":
            try:
                v = ast.literal_eval(t)
            except (ValueError, SyntaxError):
                t = t[1:-1]
        if isinstance(v, str):                        # keep ₹1,00,000 whole, but split -1000,300,400
            spaced = re.search(r";|\n|,\s|[₹$€£¥]", t)
            v = [x for x in re.split(r";|\n|,\s+|,(?=[-+₹$€£¥])", t) if x.strip()]
            if not spaced or any("," in x and not _GROUPED.fullmatch(x) for x in v):
                v = [y for x in v for y in x.split(",") if y.strip()]
            if len(v) == 1 and re.search(r"\s", t.strip()) and not re.search(r"[a-z₹$€£]", t, re.I):
                v = t.split()
    if isinstance(v, (int, float)):
        v = [v]
    out = list(v)
    if not out:
        raise InputError(f"{name} is empty")
    return out


def _amounts(v, name="cashflows"):
    return np.array([_money(x, name) for x in _items(v, name)], float)


def _rates(v, name):
    return np.array([_rate(x, name) for x in _items(v, name)], float)


def _matrix(v, name, conv=_number):
    if isinstance(v, str):
        t = v.strip()
        v = ast.literal_eval(t) if t[:1] in "[(" else [r.replace(",", " ").split() for r in re.split(r";|\n", t) if r.strip()]
    if not isinstance(v, np.ndarray) and not isinstance(v[0], (list, tuple, np.ndarray)):
        v = [v]
    try:
        return np.array([[conv(x, name) for x in row] for row in v], float)
    except ValueError as exc:
        if isinstance(exc, InputError):
            raise
        raise InputError(f"every row of {name} must have the same length") from None


def _corr(corr, n):
    """One number for every pair, or a full matrix."""
    if isinstance(corr, (int, float)) or isinstance(corr, str) and re.fullmatch(r"\s*[-+]?[\d.]+\s*", corr):
        c = _number(corr, "corr")
        out = np.full((n, n), c)
        np.fill_diagonal(out, 1)
    else:
        out = _matrix(corr, "corr")
    if out.shape != (n, n) or not np.allclose(out, out.T) or not np.allclose(np.diag(out), 1):
        raise InputError(f"corr must be one number or a symmetric {n}×{n} matrix with 1 on the diagonal")
    if np.abs(out).max() > 1 or np.linalg.eigvalsh(out).min() < -1e-9:
        raise InputError("those correlations can't all hold at once (the matrix isn't positive semidefinite)")
    return out


def _kind(kind):
    k = str(kind).strip().lower()
    if k not in ("call", "put"):
        raise InputError(f"kind must be 'call' or 'put', not {kind!r}")
    return k


class Amount(float):
    """Money: prints with thousands separators and two decimals, 4,318,684.39 (whole amounts without .00)."""
    unit = ""

    def __repr__(self):
        x = float(self)
        if x and abs(x) < 1:
            return f"{x:.4g}"
        t = f"{x:,.2f}"
        return t[:-3] if t.endswith(".00") else t

    __str__ = __repr__


def _m(x):
    x = float(x)
    return Amount(0.0 if abs(x) < 1e-9 else x)


def _finish(fig, plt, show, save):
    fig.tight_layout()
    if save:
        fig.savefig(save, dpi=150)
    if show:
        plt.show()


# --------------------------------------------------------------------------- time value of money

def _growth(r, T, m):
    m = _per_year(m)
    return math.exp(r * T) if m == math.inf else (1 + r / m) ** (m * T)


def present_value(amount, r, T, m=1):
    """What an amount received T years from now is worth today: PV = C/(1 + r/m)^{mT}.

    m: compounding periods a year, or "continuous" (PV = C e^{−rT}).
    """
    g = _growth(_rate(r), _time(T), m)
    return Result(present_value=_m(_money(amount) / g), discount_factor=float(f"{1 / g:.6g}"))


def future_value(amount, r, T, m=1):
    """What an amount grows to in T years: FV = P(1 + r/m)^{mT}, or P e^{rT} with m="continuous"."""
    rr, P = _rate(r), _money(amount)
    g = _growth(rr, _time(T), m)
    one = _growth(rr, 1, m)
    return Result(future_value=_m(P * g), interest=_m(P * (g - 1)),
                  years_to_double=float(f"{math.log(2) / math.log(one):.4g}") if one > 1 else None)


def effective_rate(apr, m=12):
    """Effective annual rate of a quoted APR: EAR = (1 + APR/m)^m − 1 (e^{APR} − 1 when continuous)."""
    return Result(effective_rate=Rate(_growth(_rate(apr, "apr"), 1, m) - 1))


def real_rate(nominal, inflation):
    """Fisher equation 1 + i = (1 + r)(1 + π): the return after inflation."""
    i, p = _rate(nominal, "nominal"), _rate(inflation, "inflation")
    return Result(real_rate=Rate((1 + i) / (1 + p) - 1), rough_rule=Rate(i - p))


def perpetuity(C, r, g=0):
    """A payment C a year from now, forever, growing at g: PV = C/(r − g)."""
    rr, gg = _rate(r), _rate(g, "g")
    if rr <= gg:
        raise InputError(f"r ({Rate(rr)}) must be more than g ({Rate(gg)}), or the value is infinite")
    return Result(present_value=_m(_money(C, "C") / (rr - gg)))


def annuity(C, r, n, g=0):
    """n payments, the first C one period from now, growing at g: PV = C/(r − g)·[1 − ((1 + g)/(1 + r))ⁿ]."""
    c, rr, gg, nn = _money(C, "C"), _rate(r), _rate(g, "g"), _positive(_number(n, "n"), "n")
    pv = c * nn / (1 + rr) if abs(rr - gg) < 1e-14 else c / (rr - gg) * (1 - ((1 + gg) / (1 + rr)) ** nn)
    return Result(present_value=_m(pv), future_value=_m(pv * (1 + rr) ** nn))


def loan(principal, apr, years, per_year=12, plot=False, show=True, save=None):
    """Loan or mortgage payment (EMI): C = P r/(1 − (1 + r)^{−n}), with a year-by-year table.

    loan("₹20,00,000", "9%", 20)   → 17,995 a month
    """
    P, k = _positive(_money(principal, "principal"), "principal"), int(_per_year(per_year))
    r, n = _rate(apr, "apr") / k, round(_time(years, "years") * k)
    if n < 1:
        raise InputError("the loan must last at least one payment")
    C = P / n if r == 0 else P * r / (1 - (1 + r) ** -n)
    bal, rows, paid_i, paid_p = P, [], 0.0, 0.0
    curve = [P]
    for t in range(1, n + 1):
        i = bal * r
        bal, paid_i, paid_p = bal - (C - i), paid_i + i, paid_p + C - i
        curve.append(max(bal, 0))
        if t % k == 0 or t == n:
            rows.append([math.ceil(t / k), _m(paid_i), _m(paid_p), _m(bal if bal > 1e-6 * P else 0)])
            paid_i = paid_p = 0.0
    if plot:
        _eng.plot_xy(np.arange(n + 1) / k, [curve], xlabel="years", ylabel="still owed", title="Loan balance",
                     show=show, save=save)
    return Result(payment=_m(C), payments=n, total_paid=_m(C * n), total_interest=_m(C * n - P),
                  first_payment_interest=_m(P * r),
                  schedule=Table(["year", "interest", "principal", "balance"], rows))


# --------------------------------------------------------------------------- capital budgeting

def _npv(cf, r):
    return float(sum(c / (1 + r) ** t for t, c in enumerate(cf)))


def _irrs(cf):
    """Every rate above −100% at which NPV is zero."""
    roots = np.roots(np.trim_zeros(cf[::-1], "f"))    # polynomial in x = 1/(1 + r)
    xs = sorted({round(float(x.real), 12) for x in roots if abs(x.imag) < 1e-9 and x.real > 1e-9}, reverse=True)
    return [1 / x - 1 for x in xs]


def npv(cashflows, r):
    """Net present value Σ C_t/(1 + r)^t; the first cash flow is today (usually negative)."""
    return Result(npv=_m(_npv(_amounts(cashflows), _rate(r))))


def irr(cashflows):
    """Internal rate of return: the discount rate that makes NPV zero. Lists every one if there are several."""
    rs = _irrs(_amounts(cashflows))
    if not rs:
        raise InputError("no rate makes the NPV of these cash flows zero; they need both a negative and a positive one")
    out = Result(irr=Rate(rs[0]) if len(rs) == 1 else [Rate(x) for x in rs])
    if len(rs) > 1:
        out["note"] = "more than one IRR, because the cash flows change sign more than once: use NPV"
    return out


def project(cashflows, r, plot=False, show=True, save=None):
    """Judge a project: NPV, IRR, payback, discounted payback, profitability index.

    project([-1000, 300, 400, 500, 200], "10%")   → NPV 115.57, IRR 15.3%, payback 2.6 years
    """
    cf, rr = _amounts(cashflows), _rate(r)
    if cf[0] >= 0:
        raise InputError("start with the money put in today as a negative number, for example -1000")

    def payback(flows):
        total = 0.0
        for t, c in enumerate(flows):
            if total < 0 <= total + c:
                return float(f"{t - 1 + -total / c:.4g}")
            total += c
        return None

    v, rs = _npv(cf, rr), _irrs(cf)
    disc = [c / (1 + rr) ** t for t, c in enumerate(cf)]
    if plot:
        hi = max(0.3, 2 * rr, *(1.6 * x for x in rs)) if rs else max(0.3, 2 * rr)
        xs = np.linspace(0, hi, 200)
        _eng.plot_xy(xs * 100, [[_npv(cf, x) for x in xs]], xlabel="discount rate (%)", ylabel="NPV",
                     title="NPV against the discount rate", show=show, save=save)
    return Result(npv=_m(v), irr=[Rate(x) for x in rs] if len(rs) > 1 else Rate(rs[0]) if rs else None,
                  payback_years=payback(cf), discounted_payback_years=payback(disc),
                  profitability_index=float(f"{(v - cf[0]) / -cf[0]:.4g}"),
                  decision="accept (NPV > 0)" if v > 0 else "reject (NPV < 0)" if v < 0 else "indifferent")


def equivalent_annual_cost(cost, r, n, yearly=0):
    """The annuity with the same present value as buying for `cost`, running for n years at `yearly`."""
    rr, nn = _rate(r), _positive(_number(n, "n"), "n")
    f = 1 / nn if rr == 0 else rr / (1 - (1 + rr) ** -nn)
    return Result(equivalent_annual_cost=_m(_money(cost, "cost") * f + _money(yearly, "yearly")))


def free_cash_flow(EBIT, tax, depreciation=0, capex=0, change_nwc=0):
    """FCF = EBIT(1 − t) + depreciation − capital spending − change in net working capital."""
    t, dep = _rate(tax, "tax"), _money(depreciation, "depreciation")
    return Result(free_cash_flow=_m(_money(EBIT, "EBIT") * (1 - t) + dep - _money(capex, "capex")
                                    - _money(change_nwc, "change_nwc")), depreciation_tax_shield=_m(t * dep))


def wacc(equity, debt, r_equity, r_debt, tax=0):
    """Weighted average cost of capital E/(D+E)·r_E + D/(D+E)·r_D(1 − t). equity and debt: amounts or shares."""
    E, D = (_rate(x, n) if isinstance(x, str) and "%" in x else _money(x, n) for x, n in
            ((equity, "equity"), (debt, "debt")))
    w = E / _positive(E + D, "equity + debt")
    return Result(wacc=Rate(w * _rate(r_equity, "r_equity") + (1 - w) * _rate(r_debt, "r_debt") * (1 - _rate(tax, "tax"))),
                  equity_weight=Rate(w), debt_weight=Rate(1 - w))


def option_to_wait(cost, value_now, up, down, r, q=0.5):
    """Invest today or wait a period? Compare value_now − cost with [q·max(up − cost, 0) + (1 − q)·max(down − cost, 0)]/(1 + r)."""
    I, qq = _money(cost, "cost"), _rate(q, "q")
    now = _money(value_now, "value_now") - I
    wait = (qq * max(_money(up, "up") - I, 0) + (1 - qq) * max(_money(down, "down") - I, 0)) / (1 + _rate(r))
    return Result(npv_now=_m(now), npv_wait=_m(wait), option_value=_m(wait - max(now, 0)),
                  decision="wait" if wait > max(now, 0) else "invest now" if now > 0 else "don't invest")


# --------------------------------------------------------------------------- bonds and the yield curve

def bond(face, coupon, years, y=None, price=None, freq=1, dy=None, plot=False, show=True, save=None):
    """Bond price from its yield, or yield from its price, with duration and convexity.

    bond(1000, "6%", 5, y="7%")            → price 959.00, Macaulay duration 4.45
    bond(1000, "6%", 5, price=959)         → yield to maturity
    bond(1000, "6%", 5, y="7%", dy="1%")   → what a 1-point rise does: estimated and exact

    coupon: yearly rate; freq: payments a year (the yield is then compounded the same way).
    """
    F, c, f = _positive(_money(face, "face"), "face"), _rate(coupon, "coupon"), int(_per_year(freq))
    n = round(_time(years, "years") * f)
    if n < 1 or abs(n / f - _time(years, "years")) > 1e-6:
        raise InputError("years must be a whole number of coupon periods")
    t = np.arange(1, n + 1)
    cf = np.full(n, F * c / f)
    cf[-1] += F
    P = lambda yy: float((cf / (1 + yy / f) ** t).sum())
    if (y is None) == (price is None):
        raise InputError("give exactly one of y (the yield) or price")
    if y is None:
        p = _positive(_money(price, "price"), "price")
        try:
            yy = _opt.brentq(lambda x: P(x) - p, -0.99 * f, 10 * f, xtol=1e-14)
        except ValueError:
            raise InputError("no yield gives that price") from None
    else:
        yy = _rate(y, "y")
        p = P(yy)
    pv = cf / (1 + yy / f) ** t
    D = float((t / f * pv).sum() / p)
    mod = D / (1 + yy / f)
    conv = float((t * (t + 1) * pv).sum() / (p * f ** 2 * (1 + yy / f) ** 2))
    out = Result(price=_m(p), yield_to_maturity=Rate(yy), macaulay_duration=float(f"{D:.4g}"),
                 modified_duration=float(f"{mod:.4g}"), convexity=float(f"{conv:.4g}"),
                 trades="at par" if abs(p - F) < 5e-7 * F else "at a discount" if p < F else "at a premium")
    if dy is not None:
        d = _rate(dy, "dy")
        out.update(change_by_duration=_m(-mod * d * p), change_with_convexity=_m((-mod * d + conv * d * d / 2) * p),
                   exact_change=_m(P(yy + d) - p), new_price=_m(P(yy + d)))
    if plot:
        xs = np.linspace(max(0, yy - 0.05), yy + 0.05, 200)
        _eng.plot_xy(xs * 100, [[P(x) for x in xs], p * (1 - mod * (xs - yy))], labels=["price", "duration estimate"],
                     xlabel="yield (%)", ylabel="price", title="Price against yield", show=show, save=save)
    return out


def forward_rates(spot):
    """Forward rates hidden in a spot curve: (1 + r_t)^t = (1 + r_{t−1})^{t−1}(1 + f). spot: rates for years 1, 2, 3…"""
    r = _rates(spot, "spot")
    g = [(1 + x) ** (k + 1) for k, x in enumerate(r)]
    return Table(["from year", "to year", "spot rate", "forward rate"],
                 [[k, k + 1, Rate(x), Rate(g[k] / (g[k - 1] if k else 1) - 1)] for k, x in enumerate(r)])


def bootstrap(coupons, prices=None, face=100, plot=False, show=True, save=None):
    """Zero-coupon (spot) curve from bonds maturing in 1, 2, 3 … years, one maturity at a time.

    bootstrap(["5%", "6%"])   → z₁ = 5%, z₂ = 6.030%   (prices default to face value)
    """
    c, F = _rates(coupons, "coupons"), _money(face, "face")
    p = np.full(len(c), F) if prices is None else _amounts(prices, "prices")
    if len(p) != len(c):
        raise InputError("give one price for each coupon")
    df, rows = [], []
    for k in range(len(c)):
        d = (p[k] - F * c[k] * sum(df)) / (F * (1 + c[k]))
        if d <= 0:
            raise InputError(f"the {k + 1}-year price isn't possible: it is worth less than its earlier coupons")
        fwd = (df[-1] if df else 1) / d - 1
        df.append(d)
        rows.append([k + 1, Rate(d ** (-1 / (k + 1)) - 1), float(f"{d:.6g}"), Rate(fwd)])
    if plot:
        _eng.plot_xy([r[0] for r in rows], [[r[1] * 100 for r in rows], [r[3] * 100 for r in rows]],
                     labels=["spot", "forward"], xlabel="years", ylabel="%", title="Yield curve", show=show, save=save)
    return Table(["years", "spot rate", "discount factor", "forward rate"], rows)


def tax_equivalent_yield(y, tax):
    """The taxable yield that matches a tax-free one: y/(1 − t)."""
    return Result(tax_equivalent_yield=Rate(_rate(y, "y") / (1 - _rate(tax, "tax"))))


# --------------------------------------------------------------------------- shares

def gordon(D1, r=None, g=0, price=None):
    """Gordon growth model P = D₁/(r − g): the price, or the required return r = D₁/P + g if price is given."""
    d, gg = _money(D1, "D1"), _rate(g, "g")
    if (r is None) == (price is None):
        raise InputError("give exactly one of r (the required return) or price")
    if r is None:
        p = _positive(_money(price, "price"), "price")
        return Result(required_return=Rate(d / p + gg), dividend_yield=Rate(d / p))
    rr = _rate(r)
    if rr <= gg:
        raise InputError(f"r ({Rate(rr)}) must be more than g ({Rate(gg)}), or the price is infinite")
    return Result(price=_m(d / (rr - gg)), dividend_yield=Rate(rr - gg))


def dividend_discount(dividends, r, g=0):
    """Multi-stage dividend discount model: the listed dividends (years 1, 2 …), then growth at g forever."""
    d, rr, gg = _amounts(dividends, "dividends"), _rate(r), _rate(g, "g")
    if rr <= gg:
        raise InputError("r must be more than g")
    n = len(d)
    first = sum(x / (1 + rr) ** (k + 1) for k, x in enumerate(d))
    end = d[-1] * (1 + gg) / (rr - gg)
    return Result(price=_m(first + end / (1 + rr) ** n), value_of_listed_dividends=_m(first), terminal_value=_m(end))


def growth_opportunities(EPS, r, retention, ROE):
    """Price with growth g = b·ROE, and how much of it is the present value of growth opportunities (PVGO)."""
    e, rr, b, roe = _money(EPS, "EPS"), _rate(r), _rate(retention, "retention"), _rate(ROE, "ROE")
    g = b * roe
    if rr <= g:
        raise InputError(f"growth b·ROE = {Rate(g)} must be less than r = {Rate(rr)}")
    p, flat = e * (1 - b) / (rr - g), e / rr
    return Result(growth=Rate(g), price=_m(p), price_without_growth=_m(flat), PVGO=_m(p - flat),
                  price_earnings=float(f"{p / e:.4g}"))


# --------------------------------------------------------------------------- forwards and leverage

def forward_price(S, r, T, q=0, storage=0, quoted=None, m="continuous"):
    """Cost of carry F = S e^{(r − q + u)T}. q: dividend, convenience or foreign interest yield; storage: u.

    m=1 compounds yearly instead. With `quoted`, says how to lock in a profit if the market price is off.
    """
    s, t = _positive(_money(S, "S"), "S"), _time(T)
    F = s * _growth(_rate(r) - _rate(q, "q") + _rate(storage, "storage"), t, m)
    out = Result(forward_price=_m(F), curve="contango (F > S)" if F > s * (1 + 1e-12) else
                 "backwardation (F < S)" if F < s * (1 - 1e-12) else "flat")
    if quoted is not None:
        gap = _money(quoted, "quoted") - F
        out["profit_at_expiry"] = _m(abs(gap))
        out["arbitrage"] = "none" if abs(gap) < 0.005 else \
            "borrow, buy the asset, sell the forward" if gap > 0 else "sell the asset short, lend, buy the forward"
    return out


def hedge_ratio(rho, sigma_spot, sigma_futures, exposure=None, contract=None):
    """Minimum-variance hedge h* = ρ σ_S/σ_F, and the number of contracts for an exposure."""
    h = _number(rho, "rho") * _rate(sigma_spot, "sigma_spot") / _positive(_rate(sigma_futures, "sigma_futures"), "sigma_futures")
    out = Result(hedge_ratio=float(f"{h:.4g}"), risk_left=Rate(math.sqrt(max(0, 1 - _number(rho, "rho") ** 2))))
    if exposure is not None:
        size = h * _money(exposure, "exposure")
        out["hedge_size"] = _m(size)
        if contract is not None:
            out["contracts"] = round(size / _money(contract, "contract"))
    return out


def leveraged_return(leverage, r_assets, r_debt):
    """Return on equity with leverage L = assets/equity: L·r_A − (L − 1)·r_D."""
    L = _number(leverage, "leverage")
    if L < 1:
        raise InputError("leverage is assets/equity, so it is at least 1")
    return Result(return_on_equity=Rate(L * _rate(r_assets, "r_assets") - (L - 1) * _rate(r_debt, "r_debt")),
                  asset_fall_that_wipes_out_equity=Rate(1 / L))


# --------------------------------------------------------------------------- options

def _bs(S, K, r, sig, T, q, kind):
    if T == 0 or sig == 0:
        f = S * math.exp(-q * T) - K * math.exp(-r * T)
        return max(f, 0) if kind == "call" else max(-f, 0)
    d1 = (math.log(S / K) + (r - q + sig ** 2 / 2) * T) / (sig * math.sqrt(T))
    d2 = d1 - sig * math.sqrt(T)
    w = 1 if kind == "call" else -1
    return w * (S * math.exp(-q * T) * _norm.cdf(w * d1) - K * math.exp(-r * T) * _norm.cdf(w * d2))


def _opt_inputs(S, K, r, T, q):
    return (_positive(_money(S, "S"), "S"), _positive(_money(K, "K"), "K"), _rate(r), _time(T), _rate(q, "q"))


def black_scholes(S, K, r, sigma, T, q=0, plot=False, show=True, save=None):
    """Black–Scholes price of a European call and put, with the Greeks.

    C = S e^{−qT} N(d₁) − K e^{−rT} N(d₂),  d₁ = [ln(S/K) + (r − q + σ²/2)T]/(σ√T),  d₂ = d₁ − σ√T

    black_scholes(100, 100, "5%", "20%", 1)   → call 10.45, put 5.57

    vega and rho are per 1 percentage point, theta is per day. q: dividend yield.
    """
    s, k, rr, t, qq = _opt_inputs(S, K, r, T, q)
    sig = _positive(_rate(sigma, "sigma"), "sigma")
    _positive(t, "T")
    rt = sig * math.sqrt(t)
    d1 = (math.log(s / k) + (rr - qq + sig ** 2 / 2) * t) / rt
    d2, dq, dr = d1 - rt, math.exp(-qq * t), math.exp(-rr * t)
    pdf, N = _norm.pdf(d1), _norm.cdf
    decay = -s * dq * pdf * sig / (2 * math.sqrt(t))
    rows = [["price", _bs(s, k, rr, sig, t, qq, "call"), _bs(s, k, rr, sig, t, qq, "put")],
            ["delta", dq * N(d1), -dq * N(-d1)], ["gamma", dq * pdf / (s * rt), dq * pdf / (s * rt)],
            ["vega (per 1%)", s * dq * pdf * math.sqrt(t) / 100, s * dq * pdf * math.sqrt(t) / 100],
            ["theta (per day)", (decay - rr * k * dr * N(d2) + qq * s * dq * N(d1)) / 365,
             (decay + rr * k * dr * N(-d2) - qq * s * dq * N(-d1)) / 365],
            ["rho (per 1%)", k * t * dr * N(d2) / 100, -k * t * dr * N(-d2) / 100]]
    if plot:
        xs = np.linspace(max(1e-9, k * math.exp(-3 * rt)), k * math.exp(3 * rt), 300)
        _eng.plot_xy(xs, [[_bs(x, k, rr, sig, t, qq, "call") for x in xs], [_bs(x, k, rr, sig, t, qq, "put") for x in xs],
                          np.maximum(xs - k, 0), np.maximum(k - xs, 0)],
                     labels=["call", "put", "call at expiry", "put at expiry"], xlabel="share price", ylabel="option value",
                     title="Black–Scholes value", show=show, save=save,
                     styles=[{}, {}, {"linestyle": "--", "linewidth": 1, "color": "#777"}, {"linestyle": ":", "linewidth": 1.2, "color": "#777"}])
    return Result(call=float(f"{rows[0][1]:.6g}"), put=float(f"{rows[0][2]:.6g}"), d1=float(f"{d1:.6g}"), d2=float(f"{d2:.6g}"),
                  chance_call_is_exercised=Rate(N(d2)),
                  greeks=Table(["", "call", "put"], [[a, float(f"{b:.5g}"), float(f"{c:.5g}")] for a, b, c in rows]))


def implied_volatility(price, S, K, r, T, kind="call", q=0):
    """The volatility at which Black–Scholes gives the market price."""
    s, k, rr, t, qq = _opt_inputs(S, K, r, T, q)
    p, kd = _money(price, "price"), _kind(kind)
    lo, hi = _bs(s, k, rr, 0, _positive(t, "T"), qq, kd), (s * math.exp(-qq * t) if kd == "call" else k * math.exp(-rr * t))
    if not lo < p < hi:
        raise InputError(f"a {kd} like this must cost between {_m(lo)!r} and {_m(hi)!r}, or there is an arbitrage")
    return Result(implied_volatility=Rate(_opt.brentq(lambda v: _bs(s, k, rr, v, t, qq, kd) - p, 1e-9, 50, xtol=1e-13)))


def put_call_parity(S, K, r, T, call=None, put=None, m="continuous"):
    """C − P = S − K e^{−rT}: the missing price, or the arbitrage if both are given. m=1 discounts yearly."""
    s, k = _money(S, "S"), _money(K, "K")
    pv = k / _growth(_rate(r), _time(T), m)
    if call is None and put is None:
        raise InputError("give call, put or both")
    if put is None:
        return Result(put=_m(_money(call, "call") - s + pv))
    if call is None:
        return Result(call=_m(_money(put, "put") + s - pv))
    gap = _money(call, "call") - _money(put, "put") - (s - pv)
    return Result(call_minus_put=_m(_money(call, "call") - _money(put, "put")), should_be=_m(s - pv), profit_today=_m(abs(gap)),
                  arbitrage="none" if abs(gap) < 0.005 else
                  f"sell the call, buy the put and the share, borrow {_m(pv)!r}" if gap > 0 else
                  f"buy the call, sell the put and the share, lend {_m(pv)!r}")


def binomial(S, K, r, u=None, d=None, steps=1, kind="call", american=False, sigma=None, T=None):
    """Option price on a binomial tree, by risk-neutral probability q = (1 + r − d)/(u − d).

    binomial(100, 100, "5%", u=1.2, d=0.8)                            r is per step
    binomial(100, 100, "5%", sigma="20%", T=1, steps=200, american=True, kind="put")

    With sigma and T the tree is Cox–Ross–Rubinstein: u = e^{σ√Δt}, d = 1/u, r continuous and yearly.
    """
    s, k, rr, n, kd = _money(S, "S"), _money(K, "K"), _rate(r), int(_number(steps, "steps")), _kind(kind)
    if not 1 <= n <= 5000:
        raise InputError("steps must be between 1 and 5000")
    if sigma is not None:
        if T is None:
            raise InputError("give T with sigma")
        dt = _positive(_time(T), "T") / n
        uu = math.exp(_positive(_rate(sigma, "sigma"), "sigma") * math.sqrt(dt))
        dd, R = 1 / uu, math.exp(rr * dt)
    elif u is None or d is None:
        raise InputError("give u and d (the up and down factors), or sigma and T")
    else:
        uu, dd, R = _number(u, "u"), _number(d, "d"), 1 + rr
    if not dd < R < uu:
        raise InputError(f"there is an arbitrage unless d < 1 + r < u, but d = {dd:.4g}, 1 + r = {R:.4g}, u = {uu:.4g}")
    if n * max(math.log(uu), -math.log(dd) if dd > 0 else 0) > 600:
        raise InputError("the tree's prices get too large or small to hold; use fewer steps")
    q = (R - dd) / (uu - dd)
    w = 1 if kd == "call" else -1
    pay = lambda i: np.maximum(w * (s * uu ** np.arange(i, -1, -1.0) * dd ** np.arange(0, i + 1.0) - k), 0)
    V, delta = pay(n), None
    for i in range(n - 1, -1, -1):
        if i == 0:
            delta = (V[0] - V[1]) / (s * (uu - dd))
            borrow = (dd * V[0] - uu * V[1]) / ((uu - dd) * R)
        V = (q * V[:-1] + (1 - q) * V[1:]) / R
        if american:
            V = np.maximum(V, pay(i))
    return Result(price=float(f"{V[0]:.6g}"), risk_neutral_probability=float(f"{q:.6g}"), u=float(f"{uu:.6g}"),
                  d=float(f"{dd:.6g}"), shares_to_hold=float(f"{delta:.5g}"),
                  **({"borrow": _m(borrow)} if borrow >= 0 else {"lend": _m(-borrow)}))


def strategy(legs, plot=True, show=True, save=None):
    """Profit at expiry of a mix of options and shares.

    strategy("buy call 100 at 10; sell call 120 at 4")        a bull spread
    strategy("buy share at 100; buy put 95 at 3")             a protective put

    Each leg: buy/sell [how many] call/put STRIKE at PREMIUM, or buy/sell [how many] share at PRICE.
    """
    rx = re.compile(r"(buy|sell|long|short)\s+(?:([\d.]+)\s+)?(?:(call|put)s?\s+([\d.]+)|shares?|stock)\s+(?:at|@|for)\s+([\d.]+)", re.I)
    out = []
    for leg in (re.split(r"[;\n]", legs) if isinstance(legs, str) else legs):
        if not leg.strip():
            continue
        m = rx.fullmatch(re.sub(r"(?<=\d),(?=\d{2,3})", "", _CURRENCY.sub("", leg)).strip())
        if not m:
            raise InputError(f"can't read {leg.strip()!r}. Write 'buy call 100 at 10' or 'sell 2 put 90 at 3' or 'buy share at 100'")
        out.append(((1 if m[1].lower() in ("buy", "long") else -1) * float(m[2] or 1), (m[3] or "share").lower(),
                    float(m[4] or 0), float(m[5])))
    if not out:
        raise InputError("give at least one leg, for example 'buy call 100 at 10'")

    def profit(x):
        x = np.asarray(x, float)
        return sum(n * ((np.maximum(x - k, 0) if t == "call" else np.maximum(k - x, 0) if t == "put" else x) - p)
                   for n, t, k, p in out)

    slope = sum(n for n, t, _, _ in out if t in ("call", "share"))
    pts = sorted({0.0} | {k for _, t, k, _ in out if t != "share"})
    vals = [float(profit(x)) for x in pts]
    far = pts[-1] + 1
    zero = []
    for a, b in zip(pts, pts[1:]):
        pa, pb = float(profit(a)), float(profit(b))
        if pa * pb < 0:
            zero.append(a - pa * (b - a) / (pb - pa))
        elif pa == 0:
            zero.append(a)
    if vals[-1] == 0:
        zero.append(pts[-1])
    elif slope and -vals[-1] / slope > 0:
        zero.append(pts[-1] - vals[-1] / slope)
    if plot:
        marks = [k for k in pts if k] + zero + [p for _, t, _, p in out if t == "share"]
        lo, hi = min(marks or [far]), max(marks or [far])
        pad = max(0.25 * hi, hi - lo)
        xs = np.unique(np.concatenate([np.linspace(max(0, lo - pad), hi + pad, 300), [k for k in pts if k]]))
        _eng.plot_xy(xs, [profit(xs), np.zeros_like(xs)], labels=["profit", None], xlabel="share price at expiry",
                     ylabel="profit", title="Profit at expiry", show=show, save=save,
                     styles=[{}, {"linewidth": .8, "color": "#777"}])
    return Result(cost_today=_m(sum(n * p for n, _, _, p in out)), break_even=[_m(z) for z in zero] or None,
                  most_you_can_make="unlimited" if slope > 0 else _m(max(vals)),
                  most_you_can_lose="unlimited" if slope < 0 else _m(max(0, -min(vals))))


def implied_density(strikes, prices, r, T, plot=False, show=True, save=None):
    """Breeden–Litzenberger: the risk-neutral density hidden in call prices, q(K) = e^{rT} ∂²C/∂K².

    Each butterfly (long K−h, short two K, long K+h) must cost at least 0, or there is an arbitrage.
    """
    K, C, g = _amounts(strikes, "strikes"), _amounts(prices, "prices"), math.exp(_rate(r) * _time(T))
    if len(K) != len(C) or len(K) < 3 or (np.diff(K) <= 0).any():
        raise InputError("give at least 3 strikes in increasing order, and one call price for each")
    slope = np.diff(C) / np.diff(K)
    fly = np.diff(slope) * np.minimum(np.diff(K)[1:], np.diff(K)[:-1])      # cost of each butterfly
    bad = fly < -1e-5 * np.abs(C).max()               # anything smaller is rounding in the prices
    dens = g * np.diff(slope) / ((K[2:] - K[:-2]) / 2)
    if plot:
        _eng.plot_xy(K[1:-1], [dens], xlabel="share price at expiry", ylabel="density", title="Risk-neutral density",
                     show=show, save=save)
    return Result(density=Table(["strike", "density"], [[float(a), float(f"{b:.4g}")] for a, b in zip(K[1:-1], dens)]),
                  probability_between_strikes=Rate(g * (slope[-1] - slope[0])),
                  arbitrage="none" if not bad.any() else
                  "yes: call prices aren't convex near " + ", ".join(f"{k:g}" for k, x in zip(K[1:-1], bad) if x))


# --------------------------------------------------------------------------- risk and return

def returns(data, prices=False, rf=0, per_year=1):
    """Statistics of a series of returns (or prices with prices=True): means, volatility, Sharpe, worst fall.

    per_year: observations a year, to annualise the volatility and Sharpe ratio (252 for daily, 12 monthly).
    """
    if prices:
        p = _amounts(data, "data")
        r = p[1:] / p[:-1] - 1
    else:
        r = _rates(data, "data")
    if len(r) < 2:
        raise InputError("give at least two returns")
    k, f = _per_year(per_year), _rate(rf, "rf")
    wealth = np.concatenate([[1], np.cumprod(1 + r)])
    sd = float(r.std(ddof=1))
    out = Result(arithmetic_mean=Rate(r.mean()), geometric_mean=Rate(wealth[-1] ** (1 / len(r)) - 1),
                 volatility=Rate(sd), total_return=Rate(wealth[-1] - 1),
                 max_drawdown=Rate(float((1 - wealth / np.maximum.accumulate(wealth)).max())))
    if k != 1:
        out["annual_volatility"] = Rate(sd * math.sqrt(k))
    if sd:
        out["sharpe_ratio"] = float(f"{(r.mean() * k - f) / (sd * math.sqrt(k)):.4g}")
    return out


def expected_return(returns, probabilities):
    """Mean and standard deviation of a return over scenarios: E[R] = Σ pR, σ² = Σ p(R − E[R])²."""
    r, p = _rates(returns, "returns"), _rates(probabilities, "probabilities")
    if len(r) != len(p) or abs(p.sum() - 1) > 1e-6 or (p < 0).any():
        raise InputError("give one probability for each return; they must add up to 1")
    m = float(r @ p)
    return Result(expected_return=Rate(m), variance=float(f"{p @ (r - m) ** 2:.6g}"), standard_deviation=Rate(math.sqrt(p @ (r - m) ** 2)))


def value_at_risk(value, sigma=None, mu=0, conf=0.99, periods=1, returns=None):
    """Value at Risk and expected shortfall: the loss exceeded only 1 − conf of the time, and the average beyond it.

    Normal returns: VaR = V(z σ√h − μh). Or pass past `returns` to read it from history instead.
    value_at_risk("1 crore", "1.5%")   → one-day 99% VaR 3.49 lakh
    """
    V, c, h = _money(value, "value"), _rate(conf, "conf"), _positive(_number(periods, "periods"), "periods")
    if not 0.5 < c < 1:
        raise InputError("conf is a level such as 0.95 or '99%'")
    if returns is not None:
        L = np.sort(-_rates(returns, "returns"))[::-1]
        k = max(1, math.ceil(len(L) * (1 - c) - 1e-9))
        return Result(VaR=_m(V * L[k - 1] * math.sqrt(h)), expected_shortfall=_m(V * L[:k].mean() * math.sqrt(h)),
                      method=f"history: loss number {k} of {len(L)}")
    if sigma is None:
        raise InputError("give sigma (the volatility per period), or past returns")
    s, m, z = _rate(sigma, "sigma") * math.sqrt(h), _rate(mu, "mu") * h, float(_norm.ppf(c))
    return Result(VaR=_m(V * (z * s - m)), expected_shortfall=_m(V * (s * _norm.pdf(z) / (1 - c) - m)), z=float(f"{z:.4g}"),
                  method="normal returns")


def kelly(mu=None, r=0, sigma=None, p=None, odds=1):
    """Bet size with the fastest long-run growth: f* = (μ − r)/σ² for an asset, p − (1 − p)/b for a bet at odds b."""
    if p is not None:
        pp, b = _rate(p, "p"), _positive(_number(odds, "odds"), "odds")
        f = pp - (1 - pp) / b
        grow = pp * math.log(1 + f * b) + (1 - pp) * math.log(1 - f) if 0 < f < 1 else 0.0
    else:
        if mu is None or sigma is None:
            raise InputError("give mu and sigma for an asset, or p (and odds) for a bet")
        ex, s = _rate(mu, "mu") - _rate(r), _positive(_rate(sigma, "sigma"), "sigma")
        f, grow = ex / s ** 2, _rate(r) + ex ** 2 / (2 * s ** 2)
    return Result(kelly_fraction=Rate(f), half_kelly=Rate(f / 2), growth_rate=Rate(grow),
                  note="don't bet: the edge is not in your favour" if f <= 0 else "practitioners often use half")


def pooling(p, loss, n):
    """Insurance: n independent policies, each losing `loss` with probability p. The average loss has SD σ/√n."""
    pp, L, N = _rate(p, "p"), _money(loss, "loss"), _positive(_number(n, "n"), "n")
    sd = L * math.sqrt(pp * (1 - pp))
    return Result(expected_loss=_m(pp * L), sd_one_policy=_m(sd), sd_of_average=_m(sd / math.sqrt(N)))


def garch(omega, alpha, beta, sigma0=None, horizon=0, per_year=252):
    """GARCH(1,1) σ²ₜ = ω + α r²ₜ₋₁ + β σ²ₜ₋₁: long-run volatility ω/(1 − α − β), half-life of a shock, forecast."""
    w, a, b = _number(omega, "omega"), _number(alpha, "alpha"), _number(beta, "beta")
    if min(w, a, b) < 0 or a + b >= 1:
        raise InputError("omega, alpha and beta can't be negative, and alpha + beta must be less than 1")
    v = w / (1 - a - b)
    out = Result(long_run_volatility=Rate(math.sqrt(v)), annual_volatility=Rate(math.sqrt(v * _per_year(per_year))),
                 persistence=float(f"{a + b:.6g}"), half_life=float(f"{math.log(.5) / math.log(a + b):.4g}") if a + b else 0.0)
    if sigma0 is not None:
        h = int(_number(horizon, "horizon")) or 10
        v0 = _rate(sigma0, "sigma0") ** 2
        out["forecast"] = Table(["periods ahead", "volatility"],
                                [[k, Rate(math.sqrt(v + (a + b) ** k * (v0 - v)))] for k in range(0, h + 1, max(1, h // 10))])
    return out


def mean_reversion(phi, c=0, sigma=None):
    """AR(1) process Xₜ = c + φXₜ₋₁ + ε: long-run mean, half-life ln ½/ln|φ| and standard deviation."""
    f = _number(phi, "phi")
    if abs(f) >= 1:
        return Result(stationary=False, note="a random walk or worse: shocks never fade")
    out = Result(stationary=True, mean=float(f"{_number(c, 'c') / (1 - f):.6g}"),
                 half_life=float(f"{math.log(.5) / math.log(abs(f)):.4g}") if f else 0.0)
    if sigma is not None:
        out["standard_deviation"] = float(f"{_number(sigma, 'sigma') / math.sqrt(1 - f * f):.6g}")
    return out


# --------------------------------------------------------------------------- portfolios

def _assets(mu, sigma, corr):
    m, s = _rates(mu, "mu"), _rates(sigma, "sigma")
    if len(m) != len(s) or len(m) < 2:
        raise InputError("give an expected return and a volatility for each of two or more assets")
    if (s <= 0).any():
        raise InputError("every volatility must be more than 0")
    return m, s, _corr(corr, len(m)) * np.outer(s, s)


def _solve(cov, b):
    if np.linalg.cond(cov) > 1e12:
        raise InputError("these assets duplicate each other (perfect correlation), so the best mix isn't unique")
    return np.linalg.solve(cov, b)


def portfolio(weights, mu, sigma, corr=0, rf=0):
    """Return, volatility, Sharpe ratio and each asset's share of the risk, w_i(Σw)_i/σ_p².

    portfolio([0.5, 0.5], ["10%", "6%"], ["20%", "10%"], corr=0.2)   → 8%, 12.0%
    corr: one number for every pair, or a matrix.
    """
    m, s, cov = _assets(mu, sigma, corr)
    w = np.array([_share(x, "weights") for x in _items(weights, "weights")])
    if len(w) != len(m) or abs(w.sum() - 1) > 1e-6:
        raise InputError("give one weight for each asset; they must add up to 1")
    var = float(w @ cov @ w)
    sd = math.sqrt(max(var, 0))
    share = w * (cov @ w) / var if var > 1e-18 else np.zeros(len(w))
    return Result(expected_return=Rate(w @ m), volatility=Rate(sd), weighted_average_volatility=Rate(np.abs(w) @ s),
                  sharpe_ratio=float(f"{(w @ m - _rate(rf, 'rf')) / sd:.4g}") if sd > 1e-9 else None,
                  risk=Table(["asset", "weight", "share of risk"], [[k + 1, Rate(a), Rate(b)] for k, (a, b) in enumerate(zip(w, share))]))


def efficient_frontier(mu, sigma, corr=0, rf=None, risk_aversion=None, plot=True, show=True, save=None):
    """Markowitz: the minimum-variance portfolio Σ⁻¹1/(1ᵀΣ⁻¹1) and, with rf, the tangency portfolio ∝ Σ⁻¹(μ − r_f 1).

    risk_aversion A also gives the best share to hold in the tangency portfolio, y* = (E[R] − r_f)/(Aσ²).
    Negative weights are short sales.
    """
    m, s, cov = _assets(mu, sigma, corr)
    one = np.ones(len(m))
    x, y = _solve(cov, one), _solve(cov, m)
    A, B, C = one @ x, one @ y, m @ y
    stat = lambda w: (float(w @ m), math.sqrt(float(w @ cov @ w)))
    gmv = x / A
    rows = [["minimum variance", gmv]]
    out = Result()
    if rf is not None:
        f = _rate(rf, "rf")
        z = _solve(cov, m - f)
        if z.sum() <= 1e-12:
            raise InputError(f"no tangency portfolio: rf must be below the minimum-variance return, {Rate(stat(gmv)[0])}")
        tan = z / z.sum()
        rows.append(["tangency", tan])
        e, sd = stat(tan)
        out["best_sharpe_ratio"] = float(f"{(e - f) / sd:.4g}")
        if risk_aversion is not None:
            out["share_in_tangency"] = Rate((e - f) / (_positive(_number(risk_aversion, "risk_aversion"), "risk_aversion") * sd ** 2))
    out["portfolios"] = Table(["portfolio", *[f"asset {k + 1}" for k in range(len(m))], "return", "volatility"],
                              [[n, *map(Rate, w), Rate(stat(w)[0]), Rate(stat(w)[1])] for n, w in rows])
    if plot:
        plt = _eng._plt()
        fig, ax = plt.subplots(figsize=(7, 4.2))
        det = A * C - B * B
        top, low = max(m.max(), stat(rows[-1][1])[0]), min(m.min(), stat(gmv)[0])
        span = top - low or 0.02
        if det > 1e-9 * A * C:
            tr = np.linspace(low - .15 * span, top + .15 * span, 300)
            sd_ = np.sqrt((A * tr ** 2 - 2 * B * tr + C) / det)
            up = tr >= stat(gmv)[0]
            ax.plot(sd_[up] * 100, tr[up] * 100, color=_eng.ACCENT, linewidth=2, label="efficient frontier")
            ax.plot(sd_[~up] * 100, tr[~up] * 100, color=_eng.ACCENT, linewidth=1, linestyle="--")
        ax.scatter(s * 100, m * 100, color="#555", zorder=3)
        for k in range(len(m)):
            ax.annotate(f"asset {k + 1}", (s[k] * 100, m[k] * 100), xytext=(6, -10), textcoords="offset points", fontsize=9)
        for (n, w), c in zip(rows, ("#3a9e4f", "#eb6834")):
            ax.scatter([stat(w)[1] * 100], [stat(w)[0] * 100], color=c, zorder=4, label=n)
        if rf is not None:
            hi = max(s.max(), sd) * 1.1
            ax.plot([0, hi * 100], [f * 100, (f + (e - f) / sd * hi) * 100], color="#eb6834", linewidth=1, label="capital market line")
        ax.set(xlabel="volatility (%)", ylabel="expected return (%)", title="Efficient frontier")
        ax.set_xlim(left=0)
        ax.legend(frameon=False, fontsize=9)
        ax.grid(alpha=.25)
        _finish(fig, plt, show, save)
    return out


def diversification(sigma, rho, n=(1, 10, 30, 100)):
    """Volatility of n equally weighted assets with the same σ and correlation ρ: σ²/n + (1 − 1/n)ρσ² → ρσ²."""
    s, p = _rate(sigma, "sigma"), _number(rho, "rho")
    if not 0 <= p <= 1:
        raise InputError("rho must be between 0 and 1")
    ns = [int(_number(x, "n")) for x in _items(n, "n")]
    return Result(table=Table(["assets", "volatility"], [[k, Rate(s * math.sqrt((1 + (k - 1) * p) / _positive(k, "n")))] for k in ns]),
                  limit=Rate(s * math.sqrt(p)))


def risk_parity(sigma, corr=0):
    """Weights that give every asset the same share of the portfolio's risk."""
    s = _rates(sigma, "sigma")
    if (s <= 0).any() or len(s) < 2:
        raise InputError("give two or more volatilities, all more than 0")
    cov = _corr(corr, len(s)) * np.outer(s, s)
    n = len(s)
    scale = 1 / s                                     # minimise ½yᵀΣy − Σ ln y (convex), in units of 1/σ
    C = cov * np.outer(scale, scale)
    got = _opt.minimize(lambda v: .5 * np.exp(v) @ C @ np.exp(v) - v.sum(), np.full(n, -.5 * math.log(n)),
                        jac=lambda v: np.exp(v) * (C @ np.exp(v)) - 1, method="BFGS", options={"gtol": 1e-10})
    w = np.exp(got.x) * scale
    w /= w.sum()
    sd = math.sqrt(w @ cov @ w)
    return Result(volatility=Rate(sd), weights=Table(["asset", "weight", "share of risk"],
                                                     [[k + 1, Rate(a), Rate(a * b / sd ** 2)] for k, (a, b) in enumerate(zip(w, cov @ w))]))


def capm(rf, market, beta=None, cov=None, var=None, expected=None):
    """CAPM required return E[R] = r_f + β(E[R_M] − r_f). β can come from cov/var; `expected` gives alpha.

    capm("4%", "10%", beta=1.3, expected="14%")   → 11.8% required, alpha 2.2%
    """
    f, m = _rate(rf, "rf"), _rate(market, "market")
    if beta is None:
        if cov is None or var is None:
            raise InputError("give beta, or cov and var to work it out")
        b = _number(cov, "cov") / _positive(_number(var, "var"), "var")
    else:
        b = _number(beta, "beta")
    need = f + b * (m - f)
    out = Result(beta=float(f"{b:.6g}"), required_return=Rate(need))
    if expected is not None:
        a = _rate(expected, "expected") - need
        out["alpha"] = Rate(a)
        out["verdict"] = "above the line (underpriced)" if a > 1e-12 else "below the line (overpriced)" if a < -1e-12 else "on the line"
    return out


def beta(asset, market, rf=0, plot=False, show=True, save=None):
    """Alpha and beta by regressing an asset's returns on the market's: R − r_f = α + β(R_M − r_f) + ε."""
    y, x = _rates(asset, "asset") - _rate(rf, "rf"), _rates(market, "market") - _rate(rf, "rf")
    if len(x) != len(y) or len(x) < 3:
        raise InputError("give the same number of returns for both, at least 3")
    dx = x - x.mean()
    if dx @ dx == 0:
        raise InputError("the market returns are all the same")
    b = float(dx @ y / (dx @ dx))
    a = float(y.mean() - b * x.mean())
    e = y - a - b * x
    sst = float(((y - y.mean()) ** 2).sum())
    s2 = float(e @ e) / (len(x) - 2)
    if plot:
        plt = _eng._plt()
        fig, ax = plt.subplots(figsize=(7, 4.2))
        ax.scatter(x * 100, y * 100, color=_eng.ACCENT)
        g = np.array([x.min(), x.max()])
        ax.plot(g * 100, (a + b * g) * 100, color="#eb6834", linewidth=2)
        ax.set(xlabel="market excess return (%)", ylabel="asset excess return (%)", title=f"beta = {b:.3g}")
        ax.grid(alpha=.25)
        _finish(fig, plt, show, save)
    return Result(beta=float(f"{b:.6g}"), alpha=Rate(a), beta_standard_error=float(f"{math.sqrt(s2 / (dx @ dx)):.4g}"),
                  r_squared=float(f"{1 - e @ e / sst:.4g}") if sst else None, specific_risk=Rate(math.sqrt(s2)))


def apt(rf, betas, premiums):
    """Arbitrage pricing theory: E[R] = r_f + Σ β_k λ_k over several factors."""
    b, l = np.array([_number(x, "betas") for x in _items(betas, "betas")]), _rates(premiums, "premiums")
    if len(b) != len(l):
        raise InputError("give one premium for each beta")
    return Result(expected_return=Rate(_rate(rf, "rf") + b @ l),
                  factors=Table(["factor", "beta", "premium", "adds"], [[k + 1, float(x), Rate(y), Rate(x * y)] for k, (x, y) in enumerate(zip(b, l))]))


def factor_covariance(B, omega, specific):
    """Covariance of returns from a factor model: Σ = B Ω Bᵀ + D. B: a row per asset; specific: specific variances."""
    b, o = _matrix(B, "B"), _matrix(omega, "omega")
    d = np.array([_number(x, "specific") for x in _items(specific, "specific")])
    if o.shape != (b.shape[1],) * 2 or len(d) != len(b):
        raise InputError("omega must be factors × factors, and specific needs one number per asset")
    S = b @ o @ b.T + np.diag(d)
    sd = np.sqrt(np.diag(S))
    f = lambda M: sp.Matrix(len(M), len(M), lambda i, j: sp.Float(float(f"{M[i, j]:.6g}")))
    return Result(covariance=f(S), correlation=f(S / np.outer(sd, sd)), volatility=[Rate(x) for x in sd])


# --------------------------------------------------------------------------- stochastic calculus

def ito(f, drift, diffusion, x="X", t="t"):
    """Itô's lemma: for dX = μ dt + σ dW, df = (f_t + μ f_x + ½σ² f_xx) dt + σ f_x dW.

    ito("ln(S)", "mu S", "sigma S", x="S")   → drift μ − σ²/2, diffusion σ
    """
    F, mu, sig = (sf.ex(v, (x, t)) for v in (f, drift, diffusion))
    names = {s.name: s for e in (F, mu, sig) for s in e.free_symbols}
    X, tt = names.get(x, sp.Symbol(x)), names.get(t, sp.Symbol(t))
    pos = sp.Symbol(x, positive=True)
    clean = lambda e: sp.simplify(e.subs(X, pos)).subs(pos, X)
    a = clean(sp.diff(F, tt) + mu * sp.diff(F, X) + sig ** 2 * sp.diff(F, X, 2) / 2)
    b = clean(sig * sp.diff(F, X))
    return Result(drift=a, diffusion=b, ito_term=clean(sig ** 2 * sp.diff(F, X, 2) / 2), martingale=bool(a == 0))


def simulate(model="gbm", x0=100, T=1, mu=0, sigma="20%", kappa=1, theta=None, paths=5, steps=250, seed=0,
             plot=True, show=True, save=None):
    """Simulated paths of a stochastic model, with the exact mean and standard deviation at time T.

    gbm      dS = μS dt + σS dW            shares (exact steps)
    vasicek  dr = κ(θ − r) dt + σ dW       interest rates, spreads (exact steps)
    cir      dr = κ(θ − r) dt + σ√r dW     rates that stay positive (Euler–Maruyama)
    brownian dX = μ dt + σ dW
    """
    kd, TT = str(model).strip().lower(), _positive(_time(T), "T")
    kd = {"ou": "vasicek", "ornstein-uhlenbeck": "vasicek", "bm": "brownian"}.get(kd, kd)
    if kd not in ("gbm", "vasicek", "cir", "brownian"):
        raise InputError(f"model must be 'gbm', 'vasicek', 'cir' or 'brownian', not {model!r}")
    n, p = int(_number(steps, "steps")), int(_number(paths, "paths"))
    if not (1 <= n <= 5000 and 1 <= p <= 10000 and n * p <= 5_000_000):
        raise InputError("use at most 5000 steps and 10000 paths (5 million points in all)")
    level = lambda v, name: _rate(v, name) if isinstance(v, str) and "%" in v else _money(v, name)
    read = _share if kd == "brownian" else _rate
    x, m, s, k = level(x0, "x0"), read(mu, "mu"), read(sigma, "sigma"), _number(kappa, "kappa")
    th = x if theta is None else level(theta, "theta")
    dt, Z = TT / n, np.random.default_rng(int(seed)).standard_normal((n, p))
    X = np.empty((n + 1, p))
    X[0] = x
    if kd == "gbm":
        X[1:] = x * np.exp(np.cumsum((m - s * s / 2) * dt + s * math.sqrt(dt) * Z, axis=0))
        mean, sd = x * math.exp(m * TT), x * math.exp(m * TT) * math.sqrt(math.expm1(s * s * TT))
    elif kd == "brownian":
        X[1:] = x + np.cumsum(m * dt + s * math.sqrt(dt) * Z, axis=0)
        mean, sd = x + m * TT, s * math.sqrt(TT)
    else:
        _positive(k, "kappa")
        e, eT = math.exp(-k * dt), math.exp(-k * TT)
        mean = th + (x - th) * eT
        if kd == "vasicek":
            step = s * math.sqrt((1 - e * e) / (2 * k))
            for i in range(n):
                X[i + 1] = th + (X[i] - th) * e + step * Z[i]
            sd = s * math.sqrt((1 - eT * eT) / (2 * k))
        else:
            if x < 0 or th < 0:
                raise InputError("x0 and theta can't be negative in the CIR model")
            for i in range(n):
                X[i + 1] = X[i] + k * (th - np.maximum(X[i], 0)) * dt + s * np.sqrt(np.maximum(X[i], 0) * dt) * Z[i]
            X = np.maximum(X, 0)
            sd = s * math.sqrt(x * (eT - eT * eT) / k + th * (1 - eT) ** 2 / (2 * k))
    if plot:
        _eng.plot_xy(np.linspace(0, TT, n + 1), list(X[:, :min(p, 50)].T), xlabel="years", ylabel="value",
                     title={"gbm": "Geometric Brownian motion", "cir": "Cox–Ingersoll–Ross", "vasicek": "Vasicek (Ornstein–Uhlenbeck)",
                            "brownian": "Brownian motion"}[kd], show=show, save=save, styles=[{"linewidth": 1.1}] * min(p, 50))
    out = Result(mean=float(f"{mean:.6g}"), standard_deviation=float(f"{sd:.6g}"), simulated_mean=float(f"{X[-1].mean():.6g}"))
    if p > 1:
        out["simulated_sd"] = float(f"{X[-1].std(ddof=1):.6g}")
    return out


def monte_carlo_option(S, K, r, sigma, T, kind="call", style="european", barrier=None, paths=20000, steps=50, seed=0):
    """Option price by simulation, with its standard error. style: "european", "asian" (average price) or
    "knock-out" (worthless once the price touches the barrier, watched at each step)."""
    s, k, rr, t, _ = _opt_inputs(S, K, r, T, 0)
    kd, st, sig = _kind(kind), str(style).lower(), _positive(_rate(sigma, "sigma"), "sigma")
    n, p = int(_number(steps, "steps")), int(_number(paths, "paths"))
    if st not in ("european", "asian", "knock-out"):
        raise InputError("style must be 'european', 'asian' or 'knock-out'")
    if not (1 <= n and 100 <= p and n * p <= 5_000_000):
        raise InputError("use at least 100 paths, and paths × steps of at most 5 million")
    if st == "knock-out" and barrier is None:
        raise InputError("give the barrier for a knock-out option")
    dt = _positive(t, "T") / n
    Z = np.random.default_rng(int(seed)).standard_normal((n, (p + 1) // 2))
    Z = np.concatenate([Z, -Z], axis=1)               # antithetic pairs halve the noise
    X = s * np.exp(np.cumsum((rr - sig * sig / 2) * dt + sig * math.sqrt(dt) * Z, axis=0))
    end = X.mean(axis=0) if st == "asian" else X[-1]
    pay = np.maximum(end - k if kd == "call" else k - end, 0) * math.exp(-rr * t)
    if st == "knock-out":
        b = _money(barrier, "barrier")
        pay = np.where((X >= b).any(axis=0) if b > s else (X <= b).any(axis=0), 0, pay)
    pair = pay.reshape(2, -1).mean(axis=0)
    out = Result(price=float(f"{pair.mean():.5g}"), standard_error=float(f"{pair.std(ddof=1) / math.sqrt(len(pair)):.2g}"))
    if st == "european":
        out["black_scholes"] = float(f"{_bs(s, k, rr, sig, t, 0, kd):.6g}")
    return out


def gamblers_ruin(start, target, p=0.5):
    """Bet 1 at a time until you reach `target` or 0: chance of winning, and the expected number of bets."""
    a, N, pp = _number(start, "start"), _number(target, "target"), _rate(p, "p")
    if not 0 <= a <= N or not N or not 0 < pp < 1:
        raise InputError("start must be between 0 and target, and p between 0 and 1")
    if abs(pp - .5) < 1e-12:
        win, bets = a / N, a * (N - a)
    else:
        L = math.log((1 - pp) / pp)
        win = math.expm1(L * a) / math.expm1(L * N) if L * N < 700 else math.exp(L * (a - N))
        bets = (a - N * win) / (1 - 2 * pp)
    return Result(chance_of_winning=Rate(win), chance_of_ruin=Rate(1 - win), expected_bets=float(f"{bets:.6g}"))


def market_price_of_risk(mu, r, sigma):
    """Girsanov: θ = (μ − r)/σ turns dS = μS dt + σS dW into dS = rS dt + σS dW̃ under the pricing measure."""
    th = (_rate(mu, "mu") - _rate(r)) / _positive(_rate(sigma, "sigma"), "sigma")
    return Result(theta=float(f"{th:.6g}"))


def hjm_drift(sigma, t="t", T="T"):
    """Heath–Jarrow–Morton: the forward-rate drift no-arbitrage forces, α(t,T) = σ(t,T)∫ₜᵀ σ(t,u) du.

    hjm_drift("sigma")                        Ho–Lee:     σ²(T − t)
    hjm_drift("sigma exp(-kappa (T - t))")    Hull–White
    """
    sig = sf.ex(sigma, (t, T))
    names = {s.name: s for s in sig.free_symbols}
    tt, TT, u = names.get(t, sp.Symbol(t)), names.get(T, sp.Symbol(T)), sp.Symbol("u", real=True)
    a = sig * sp.integrate(sig.subs(TT, u), (u, tt, TT))
    tau = sp.Symbol("tau", positive=True)             # most models depend only on T − t, and read best that way
    b = sp.factor(sp.simplify(a.subs(tt, TT - tau)))
    return Result(drift=sp.factor(sp.simplify(a)) if b.has(TT) else b.subs(tau, TT - tt))


# --------------------------------------------------------------------------- credit, execution, recovery

def credit_spread(spread=None, hazard=None, recovery=0.4, T=None, fx_jump=None):
    """Credit default swaps: s ≈ (1 − R)h. Give the spread or the hazard rate; T gives the chance of default.

    fx_jump J (e.g. "-20%") gives the spread in a currency that jumps by J on default: (1 + J)s.
    """
    R = _rate(recovery, "recovery")
    if (spread is None) == (hazard is None) or not 0 <= R < 1:
        raise InputError("give exactly one of spread or hazard, and a recovery below 1")
    h = _rate(spread, "spread") / (1 - R) if hazard is None else _rate(hazard, "hazard")
    out = Result(spread=Rate(h * (1 - R)), hazard_rate=Rate(h))
    if T is not None:
        out["chance_of_default"] = Rate(-math.expm1(-h * _time(T)))
    if fx_jump is not None:
        out["quanto_spread"] = Rate((1 + _rate(fx_jump, "fx_jump")) * h * (1 - R))
    return out


def cva(exposure, spread, r=0, recovery=0.4, step=1):
    """Credit valuation adjustment CVA ≈ (1 − R) Σ DF·EE·PD. exposure: expected exposure at the end of each step (years)."""
    EE, R, rr, h = _amounts(exposure, "exposure"), _rate(recovery, "recovery"), _rate(r), None
    h, dt = _rate(spread, "spread") / (1 - R), _positive(_time(step, "step"), "step")
    rows, total = [], 0.0
    for k, e in enumerate(EE, 1):
        pd = math.exp(-h * (k - 1) * dt) - math.exp(-h * k * dt)
        df = math.exp(-rr * k * dt)
        total += (1 - R) * df * e * pd
        rows.append([float(f"{k * dt:.4g}"), _m(e), Rate(pd), float(f"{df:.5g}"), _m((1 - R) * df * e * pd)])
    return Result(CVA=_m(total), table=Table(["years", "exposure", "chance of default", "discount factor", "adds"], rows))


def optimal_execution(X, T, sigma, eta, risk_aversion=0, steps=10, plot=True, show=True, save=None):
    """Almgren–Chriss: sell X by time T, trading impact cost against risk. x(t) = X sinh κ(T − t)/sinh κT, κ² = λσ²/η.

    With no risk aversion it is a straight line (TWAP); more risk aversion sells sooner. T, sigma and eta use the same time unit.
    """
    x, TT, n = _money(X, "X"), _positive(_number(T, "T"), "T"), int(_positive(_number(steps, "steps"), "steps"))
    lam = _number(risk_aversion, "risk_aversion")
    if lam < 0:
        raise InputError("risk_aversion can't be negative")
    k = math.sqrt(lam * _number(sigma, "sigma") ** 2 / _positive(_number(eta, "eta"), "eta"))

    def hold(t):
        t = np.asarray(t, float)
        if k * TT < 1e-8:
            return x * (1 - t / TT)
        return x * np.exp(-k * t) * -np.expm1(-2 * k * (TT - t)) / -math.expm1(-2 * k * TT)

    ts = np.linspace(0, TT, min(n, 200) + 1)
    h = hold(ts)
    if plot:
        xs = np.linspace(0, TT, 200)
        _eng.plot_xy(xs, [hold(xs), x * (1 - xs / TT)], labels=["optimal", "constant rate (TWAP)"], xlabel="time", ylabel="still to sell",
                     title="Optimal execution", show=show, save=save, styles=[{}, {"linestyle": "--", "linewidth": 1, "color": "#777"}])
    return Result(kappa=float(f"{k:.6g}"), half_of_it_sold_by=float(f"{_opt.brentq(lambda t: float(hold(t)) / x - .5, 0, TT):.4g}"),
                  schedule=Table(["time", "still to sell", "sell in this step"],
                                 [[float(f"{t:.6g}"), _m(a), _m(b) if b is not None else ""] for t, a, b in zip(ts, h, [*(h[:-1] - h[1:]), None])]))


def ross_recovery(P):
    """Ross recovery theorem: real-world probabilities from a matrix of state prices, using Perron–Frobenius (Pz = δz)."""
    A = _matrix(P, "P")
    if A.shape[0] != A.shape[1] or (A < 0).any():
        raise InputError("P must be a square matrix of prices, none negative")
    if (np.linalg.matrix_power(A + np.eye(len(A)), len(A)) <= 0).any():
        raise InputError("every state must be reachable from every other")
    vals, vecs = np.linalg.eig(A)
    k = int(np.argmax(vals.real))
    d, z = float(vals[k].real), np.abs(vecs[:, k].real)
    F = A * z[None, :] / (d * z[:, None])
    m = lambda M: sp.Matrix(M.shape[0], M.shape[1], lambda i, j: sp.Float(float(f"{M[i, j]:.5g}")))
    return Result(discount_factor=float(f"{d:.6g}"), real_probabilities=m(F), risk_neutral_probabilities=m(A / A.sum(axis=1, keepdims=True)),
                  marginal_utility=[float(f"{v:.5g}") for v in z[0] / z])


# --------------------------------------------------------------------------- the wider economy

def taylor_rule(inflation, output_gap=0, neutral="2%", target="2%"):
    """Taylor rule for the policy rate: i = r* + π + ½(π − π*) + ½(output gap)."""
    p = _rate(inflation, "inflation")
    return Result(policy_rate=Rate(_rate(neutral, "neutral") + p + .5 * (p - _rate(target, "target")) + .5 * _rate(output_gap, "output_gap")))


def debt_dynamics(debt, interest, growth, deficit=0, years=10):
    """Government debt as a share of GDP: b' = b(1 + i)/(1 + g) + d. i and g both nominal; d: primary deficit/GDP."""
    b, i, g, d = _share(debt, "debt"), \
        _rate(interest, "interest"), _rate(growth, "growth"), _rate(deficit, "deficit")
    n, rows = int(_number(years, "years")), [[0, Rate(b)]]
    if not 1 <= n <= 200:
        raise InputError("years must be between 1 and 200")
    for k in range(1, n + 1):
        b = b * (1 + i) / (1 + g) + d
        rows.append([k, Rate(b)])
    return Result(first_year_change=Rate(rows[1][1] - rows[0][1]), rough_rule=Rate((i - g) * rows[0][1] + d),
                  steady_primary_balance=Rate((i - g) / (1 + g) * rows[0][1]), path=Table(["year", "debt / GDP"], rows))


def money_multiplier(reserve_ratio, deposit=None):
    """The most bank lending can multiply reserves: 1/rr."""
    k = 1 / _positive(_rate(reserve_ratio, "reserve_ratio"), "reserve_ratio")
    out = Result(multiplier=float(f"{k:.6g}"))
    if deposit is not None:
        out["most_deposits"] = _m(k * _money(deposit, "deposit"))
    return out


_DOC = """Financial mathematics: time value of money, loans, bonds (yield, duration, convexity), the yield curve,
shares, forwards, options (Black–Scholes and Greeks, trees, implied volatility, strategies), portfolios,
CAPM and APT, Value at Risk, GARCH, capital budgeting, Itô's lemma, simulated SDEs, HJM, credit and Ross recovery."""

_NAMES = ["present_value", "future_value", "effective_rate", "real_rate", "perpetuity", "annuity", "loan",
          "npv", "irr", "project", "equivalent_annual_cost", "free_cash_flow", "wacc", "option_to_wait",
          "bond", "forward_rates", "bootstrap", "tax_equivalent_yield",
          "gordon", "dividend_discount", "growth_opportunities", "forward_price", "hedge_ratio", "leveraged_return",
          "black_scholes", "implied_volatility", "put_call_parity", "binomial", "strategy", "implied_density",
          "monte_carlo_option", "returns", "expected_return", "value_at_risk", "kelly", "pooling", "garch", "mean_reversion",
          "portfolio", "efficient_frontier", "diversification", "risk_parity", "capm", "beta", "apt", "factor_covariance",
          "ito", "simulate", "gamblers_ruin", "market_price_of_risk", "hjm_drift",
          "credit_spread", "cva", "optimal_execution", "ross_recovery", "taylor_rule", "debt_dynamics", "money_multiplier"]

toolkit = _eng._toolkit("finance", _DOC, {n: globals()[n] for n in _NAMES})
if "finance" not in _eng.TOOLKITS:
    _eng.finance = toolkit
    _eng.TOOLKITS.append("finance")
