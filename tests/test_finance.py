"""lb.finance against the worked examples of a finance course pack, plus identities that must always hold."""
import math

import numpy as np
import pytest
import sympy as sp

import lovebomb as lb

F = lb.finance


def close(a, b, tol=5e-3):
    return abs(float(a) - b) <= tol * max(1e-12, abs(b))


def test_reads_what_people_write():
    for r in ("9%", 0.09, "0.09", "900 bps"):
        assert close(F.loan("₹20,00,000", r, 20).payment, 17994.52, 1e-6)
    for p in (2e6, "20 lakh", "2,000,000", "$2 million", "0.2 crore"):
        assert close(F.loan(p, "9%", "20 years").payment, 17994.52, 1e-6)
    assert close(F.black_scholes(100, 100, "5%", "20%", "6 months").call, 6.8887, 1e-4)
    assert F.npv("-₹1,00,000, 50000, ₹70,000", "10%").npv == F.npv([-100000, 50000, 70000], 0.1).npv
    with pytest.raises(lb.InputError, match="800%"):
        F.present_value(100, 8, 5)
    with pytest.raises(lb.InputError):
        F.present_value("lots", "8%", 5)


def test_commas_are_never_guessed_at():
    want = F.npv([-1000, 300, 400, 500], "10%").npv
    for text in ("-1000, 300, 400, 500", "-1000,300,400,500", "[-1000, 300, 400, 500]", "-1000; 300; 400; 500", "-1000 300 400 500",
                 "-1,000, 300, 400, 500", "-₹1,000,₹300,₹400,₹500", "-1000,300, 400,500"):
        assert F.npv(text, "10%").npv == want, text
    assert close(F.expected_return("10%,12%", "0.5,0.5").expected_return, 0.11)
    for bad in (lambda: F.present_value("1,5", "8%", 5), lambda: F.present_value(100, "5,5%", 5), lambda: F.present_value(100, 1, 5)):
        with pytest.raises(lb.InputError):
            bad()


def test_short_positions_and_absolute_volatility():
    assert close(F.portfolio([1.5, -0.5], ["10%", "6%"], ["20%", "10%"]).expected_return, 0.12)
    assert close(F.portfolio(["150%", "-50%"], ["10%", "6%"], ["20%", "10%"]).expected_return, 0.12)
    assert close(F.simulate("brownian", x0=0, sigma=3, T=4, plot=False).standard_deviation, 6)
    assert close(F.debt_dynamics(1.2, "5%", "5%").path.rows[-1][1], 1.2)
    with pytest.raises(lb.InputError, match="fewer steps"):
        F.binomial(100, 100, "5%", u=1.5, d=0.8, steps=5000)


def test_time_value():
    assert close(F.present_value(100000, "8%", 5).present_value, 68058, 1e-5)
    assert close(F.effective_rate("12%").effective_rate, 0.1268, 1e-3)
    assert close(F.future_value(1000, "6%", 10).future_value, 1790.85, 1e-5)
    assert close(F.future_value(1000, "6%", 10, m="continuous").future_value, 1822.12, 1e-5)
    assert close(F.real_rate("7%", "5%").real_rate, 0.0190, 3e-3)
    assert close(F.perpetuity(5, "10%", "4%").present_value, 83.33, 1e-4)
    assert close(F.annuity(1000, "5%", 10).present_value, 7721.73, 1e-6)
    assert close(F.annuity(100, "5%", 10, g="5%").present_value, 1000 / 1.05)
    m = F.loan(200000, "6%", 30)
    assert close(m.payment, 1199.10, 1e-5) and close(m.first_payment_interest, 1000) and m.schedule.rows[-1][-1] == 0


def test_projects():
    p = F.project([-1000, 300, 400, 500, 200], "10%")
    assert close(p.npv, 115.57, 1e-4) and close(p.irr, 0.153) and close(p.payback_years, 2.6) and close(p.profitability_index, 1.12)
    assert close(F.npv([-500] + [150] * 5, "12%").npv, 40.7)
    assert [round(float(x), 6) for x in F.irr([-100, 230, -132]).irr] == [0.1, 0.2]
    assert close(F.wacc("60%", "40%", "12%", "7%", tax="25%").wacc, 0.093)
    w = F.option_to_wait(100, 110, 150, 70, "10%")
    assert close(w.npv_now, 10) and close(w.npv_wait, 22.73, 1e-3) and w.decision == "wait"


def test_bonds_and_curve():
    b = F.bond(1000, "6%", 5, y="7%", dy="1%")
    assert close(b.price, 959.00, 1e-5) and close(b.macaulay_duration, 4.45) and close(b.modified_duration, 4.16)
    assert close(b.convexity, 22.4) and close(b.change_by_duration, -39.90, 1e-3)
    assert close(b.change_with_convexity, -38.83, 1e-3) and close(b.exact_change, -38.85, 1e-3)
    b = F.bond(100, "6%", 3, y="5%")
    assert close(b.price, 102.72, 1e-4) and close(b.macaulay_duration, 2.836, 1e-3) and close(b.convexity, 10.09, 1e-3)
    assert close(F.bond(1000, "6%", 5, price=F.bond(1000, "6%", 5, y="7%", freq=2).price, freq=2).yield_to_maturity, 0.07, 1e-9)
    assert close(F.bootstrap(["5%", "6%"]).rows[1][1], 0.0603, 1e-3)
    assert close(F.forward_rates(["5%", "6%"]).rows[1][3], 0.0701, 1e-3)
    assert close(F.tax_equivalent_yield("3%", "35%").tax_equivalent_yield, 0.04615, 1e-3)


def test_shares_and_forwards():
    assert close(F.gordon(20, "12%", "5%").price, 285.71, 1e-4)
    assert close(F.gordon(20, g="5%", price=285.7142857).required_return, 0.12, 1e-6)
    g = F.growth_opportunities(10, "12%", "60%", "15%")
    assert close(g.price, 133.33, 1e-4) and close(g.PVGO, 50)
    assert close(F.dividend_discount([4, 4 * 1.09], "12%", "9%").price, 133.33, 1e-4)
    f = F.forward_price(100, "6%", 1, quoted=108, m=1)
    assert close(f.forward_price, 106) and close(f.profit_at_expiry, 2) and "sell the forward" in f.arbitrage
    assert close(F.forward_price(5000, "5%", "6 months", q="1.5%").forward_price, 5088.27, 1e-5)
    assert close(F.leveraged_return(10, "5%", "3%").return_on_equity, 0.23)


def test_options():
    o = F.black_scholes(100, 100, "5%", "20%", 1)
    assert close(o.call, 10.4506, 1e-5) and close(o.put, 5.5735, 1e-4) and close(o.d1, 0.35) and close(o.d2, 0.15)
    b = F.binomial(100, 100, "5%", u=1.2, d=0.8)
    assert close(b.price, 11.90, 1e-3) and close(b.risk_neutral_probability, 0.625) and close(b.borrow, 38.10, 1e-3)
    assert close(F.binomial(100, 105, "5%", u=1.2, d=0.9).price, 7.14, 1e-3)
    assert close(F.binomial(100, 100, "5%", u=1.2, d=0.8, kind="put").price, 7.14, 1e-3)
    with pytest.raises(lb.InputError, match="arbitrage"):
        F.binomial(100, 100, "5%", u=1.04, d=0.9)
    p = F.put_call_parity(50, 50, "5%", 1, call=6, put=3, m=1)
    assert close(p.profit_today, 0.62) and "sell the call" in p.arbitrage
    assert close(F.implied_volatility(10.4506, 100, 100, "5%", 1).implied_volatility, 0.2, 1e-4)
    # an American call without dividends is worth the European one; an American put is worth more
    kw = dict(sigma="20%", T=1, steps=500)
    assert close(F.binomial(100, 100, "5%", american=True, **kw).price, 10.45, 1e-3)
    assert close(F.binomial(100, 100, "5%", american=True, kind="put", **kw).price, 6.09, 2e-3)


def test_greeks_match_numerical_derivatives():
    base = dict(S=100, K=95, r=0.04, sigma=0.3, T=0.75, q=0.02)
    from lovebomb._finance import _bs
    f = lambda kind, **c: _bs(*[{**base, **c}[k] for k in ("S", "K", "r", "sigma", "T", "q")], kind)
    g = {row[0].split(" ")[0]: row[1:] for row in F.black_scholes(**base).greeks.rows}
    for i, kind in enumerate(("call", "put")):
        d = lambda k, h: (f(kind, **{k: base[k] + h}) - f(kind, **{k: base[k] - h})) / (2 * h)
        assert close(g["delta"][i], d("S", 1e-3), 1e-4) and close(g["vega"][i], d("sigma", 1e-5) / 100, 1e-4)
        assert close(g["rho"][i], d("r", 1e-5) / 100, 1e-4) and close(g["theta"][i], -d("T", 1e-5) / 365, 1e-4)
        gamma = (f(kind, S=100.1) - 2 * f(kind) + f(kind, S=99.9)) / 0.01
        assert close(g["gamma"][i], gamma, 1e-3)


def test_strategy_and_implied_density():
    s = F.strategy("buy call 100 at 10; sell call 120 at 4", plot=False)
    assert close(s.most_you_can_make, 14) and close(s.most_you_can_lose, 6) and close(s.break_even[0], 106)
    s = F.strategy("buy call 100 at 10\nbuy put 100 at 6", plot=False)
    assert [float(x) for x in s.break_even] == [84, 116] and s.most_you_can_make == "unlimited"
    assert F.strategy("sell call 100 at 10", plot=False).most_you_can_lose == "unlimited"
    s = F.strategy("buy share at 100; buy put 95 at 3", plot=False)
    assert close(s.most_you_can_lose, 8) and close(s.break_even[0], 103)
    K = list(range(20, 301, 2))
    d = F.implied_density(K, [F.black_scholes(100, k, "5%", "20%", 1).call for k in K], "5%", 1)
    assert d.arbitrage == "none" and close(d.probability_between_strikes, 1, 1e-3)
    assert "yes" in F.implied_density([90, 100, 110], [15, 14, 5], 0, 1).arbitrage


def test_portfolios():
    A = (["10%", "6%"], ["20%", "10%"])
    p = F.portfolio(["50%", "50%"], *A, corr=0.2)
    assert close(p.expected_return, 0.08) and close(p.volatility, 0.1204, 1e-3) and close(sum(r[2] for r in p.risk.rows), 1, 1e-9)
    e = F.efficient_frontier(*A, corr=0.2, rf="3%", risk_aversion=4, plot=False)
    gmv, tan = e.portfolios.rows
    assert close(gmv[1], 0.143) and close(gmv[3], 0.0657) and close(gmv[4], 0.0956, 1e-3)
    assert close(tan[1], 0.387) and close(tan[3], 0.0755) and close(e.best_sharpe_ratio, 0.42) and close(e.share_in_tangency, 0.98)
    assert close(F.efficient_frontier(["8%", "12%"], ["15%", "25%"], 0.2, plot=False).portfolios.rows[0][1], 0.786)
    d = F.diversification("40%", 0.3)
    assert [round(float(r[1]), 3) for r in d.table.rows] == [0.4, 0.243, 0.227, 0.222] and close(d.limit, 0.219)
    r = F.risk_parity(["20%", "10%", "5%"], corr=0.3).weights.rows
    assert all(close(x[2], 1 / 3, 1e-6) for x in r) and close(sum(x[1] for x in r), 1, 1e-9)
    with pytest.raises(lb.InputError, match="can't all hold"):
        F.portfolio([.4, .3, .3], [.1] * 3, [.2] * 3, corr=-0.9)


def test_capm_and_beta():
    c = F.capm("4%", "10%", beta=1.3, expected="14%")
    assert close(c.required_return, 0.118) and close(c.alpha, 0.022)
    assert close(F.capm("4%", "9%", cov=0.052, var=0.04).required_return, 0.105)
    m = np.array([.01, -.02, .03, .015, -.01])
    b = F.beta(list(0.002 + 1.4 * m), list(m))
    assert close(b.beta, 1.4, 1e-6) and close(b.alpha, 0.002, 1e-6) and close(b.r_squared, 1)


def test_risk():
    v = F.value_at_risk("1 crore", "1.5%")
    assert close(v.VaR, 3.49e5) and close(F.value_at_risk("1 crore", "1.5%", periods=10).VaR, 11.0e5)
    assert close(F.value_at_risk("10 lakh", "20%", mu="10%", conf="95%").VaR, 2.29e5)
    h = F.value_at_risk(100, returns=[-.05, -.04, .01, .02, .03, .01, 0, .02, .01, .02], conf="80%")
    assert close(h.VaR, 4) and close(h.expected_shortfall, 4.5)
    e = F.expected_return(["30%", "10%", "-20%"], [.25, .5, .25])
    assert close(e.expected_return, 0.075) and close(e.standard_deviation, 0.1785, 1e-3)
    r = F.returns(["50%", "-50%"])
    assert close(r.total_return, -0.25) and close(r.max_drawdown, 0.5) and abs(r.arithmetic_mean) < 1e-12
    assert close(F.pooling("1%", 100000, 10000).sd_of_average, 99.5)
    g = F.garch(2e-6, 0.08, 0.90)
    assert close(g.long_run_volatility, 0.01) and close(g.annual_volatility, 0.159) and close(g.half_life, 34.3)
    assert close(F.mean_reversion(0.6).half_life, 1.36)
    assert close(F.kelly(p="60%").kelly_fraction, 0.2) and close(F.kelly("8%", "3%", "20%").kelly_fraction, 1.25)


def test_stochastic_calculus():
    mu, s, S = (next(x for x in F.ito("ln(S)", "mu S", "sigma S", x="S")[k].free_symbols if x.name == n)
                for k, n in (("drift", "mu"), ("diffusion", "sigma"), ("ito_term", "sigma")))
    r = F.ito("ln(S)", "mu S", "sigma S", x="S")
    assert sp.simplify(r.drift - (mu - s ** 2 / 2)) == 0 and r.diffusion == s
    r = F.ito("x^2 - t", 0, 1, x="x")
    assert r.drift == 0 and r.martingale is True
    d = F.hjm_drift("sigma").drift
    v = {x.name: x for x in d.free_symbols}
    assert sp.simplify(d - v["sigma"] ** 2 * (v["T"] - v["t"])) == 0
    d = F.hjm_drift("sigma exp(-k (T - t))").drift
    v = {x.name: x for x in d.free_symbols}
    tau = v["T"] - v["t"]
    assert sp.simplify(d - v["sigma"] ** 2 / v["k"] * (sp.exp(-v["k"] * tau) - sp.exp(-2 * v["k"] * tau))) == 0
    assert close(F.gamblers_ruin(50, 100, 0.49).chance_of_winning, 0.119) and F.gamblers_ruin(50, 100).expected_bets == 2500


@pytest.mark.parametrize("model, kw", [("gbm", dict(mu="5%")), ("vasicek", dict(x0=.03, theta=.05, sigma=.02, kappa=2)),
                                       ("cir", dict(x0=.03, theta=.05, sigma=.1, kappa=2)), ("brownian", dict(x0=0, sigma=1))])
def test_simulations_agree_with_theory(model, kw):
    r = F.simulate(model, paths=10000, steps=250, plot=False, **kw)
    assert abs(r.simulated_mean - r.mean) < 4 * r.standard_deviation / 100 and close(r.simulated_sd, r.standard_deviation, 0.04)


def test_monte_carlo_option():
    r = F.monte_carlo_option(100, 100, "5%", "20%", 1)
    assert abs(r.price - r.black_scholes) < 4 * r.standard_error
    asian = F.monte_carlo_option(100, 100, "5%", "20%", 1, style="asian").price
    knock = F.monte_carlo_option(100, 100, "5%", "20%", 1, style="knock-out", barrier=120).price
    assert knock < asian < r.price


def test_credit_execution_recovery_and_policy():
    c = F.credit_spread(spread="120 bps", recovery="40%", T=5, fx_jump="-20%")
    assert close(c.hazard_rate, 0.02) and close(c.chance_of_default, 1 - math.exp(-.1)) and close(c.quanto_spread, 0.0096)
    assert close(F.cva([10] * 5, "2%", recovery="40%").CVA, 0.6 * 10 * (1 - math.exp(-5 / 30)))
    e = F.optimal_execution(1000, 1, sigma=1, eta=1, plot=False).schedule.rows
    assert all(close(x[2], 100) for x in e[:-1]) and e[-1][1] == 0
    assert F.optimal_execution(1000, 1, sigma=1, eta=1, risk_aversion=9, plot=False).half_of_it_sold_by < 0.3
    Freal, z, delta = np.array([[.6, .4], [.3, .7]]), np.array([1, 1.25]), 0.95
    P = delta * Freal * z[:, None] / z[None, :]       # p_ij = δ f_ij φ_j/φ_i with φ = 1/z
    r = F.ross_recovery(P)
    assert close(r.discount_factor, delta, 1e-6) and np.allclose(np.array(r.real_probabilities.tolist(), float), Freal, atol=1e-4)
    assert close(F.taylor_rule("3%", "1%").policy_rate, 0.06) and close(F.taylor_rule("2%").policy_rate, 0.04)
    assert F.money_multiplier("10%").multiplier == 10
    d = F.debt_dynamics("60%", "7%", "5%", deficit="1%")
    assert close(d.first_year_change, .6 * 1.07 / 1.05 + .01 - .6)
