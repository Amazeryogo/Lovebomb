# 26 · Finance

**Use it for** loans and present value, capital budgeting, bonds and yield curves, forwards and options, portfolios, risk, stochastic calculus and credit. These are textbook formulas, not advice.

Write rates as `"9%"` or `0.09`, amounts as `2000000`, `"₹20,00,000"` or `"20 lakh"`, and times in years or as `"6 months"`. A bare `9` as a rate is refused, because it would mean 900%.

## Time value of money

```python
import lovebomb as lb

F = lb.finance
F.present_value(100000, "8%", 5)
```

<!-- out -->
```text
present_value: 68,058.32
discount_factor: 0.680583
```
<!-- /out -->

```python
F.loan("₹20,00,000", "9%", 20)
```

<!-- out -->
```text
payment: 17,994.52
payments: 240
total_paid: 4,318,684.59
total_interest: 2,318,684.59
first_payment_interest: 15,000
schedule:
    year  interest    principal   balance
    ────  ──────────  ──────────  ────────────
       1  178,480.02  37,454.21   1,962,545.79
       2  174,966.56  40,967.67   1,921,578.12
       3  171,123.51  44,810.72   1,876,767.40
       4  166,919.96  49,014.27   1,827,753.13
       5  162,322.08  53,612.15   1,774,140.98
       6  157,292.89  58,641.34   1,715,499.64
       7  151,791.93  64,142.30   1,651,357.34
       8  145,774.94  70,159.29   1,581,198.04
       9  139,193.51  76,740.72   1,504,457.33
      10  131,994.70  83,939.53   1,420,517.80
      11  124,120.60  91,813.63   1,328,704.16
      12  115,507.84  100,426.39  1,228,277.78
      13  106,087.16  109,847.07  1,118,430.70
      14  95,782.74   120,151.49  998,279.22
      15  84,511.70   131,422.53  866,856.69
      16  72,183.36   143,750.86  723,105.83
      17  58,698.54   157,235.69  565,870.14
      18  43,948.75   171,985.48  393,884.66
      19  27,815.33   188,118.90  205,765.75
      20  10,168.47   205,765.75  0
```
<!-- /out -->

```python
F.effective_rate("12%", m="monthly")
```

<!-- out -->
```text
effective_rate: 12.68%
```
<!-- /out -->

```python
F.future_value(1000, "6%", 10, m="continuous")
```

<!-- out -->
```text
future_value: 1,822.12
interest: 822.12
years_to_double: 11.55
```
<!-- /out -->

```python
F.real_rate("7%", "5%")
```

<!-- out -->
```text
real_rate: 1.905%
rough_rule: 2%
```
<!-- /out -->

```python
F.perpetuity(5, "10%", g="4%")
```

<!-- out -->
```text
present_value: 83.33
```
<!-- /out -->

```python
F.annuity(1000, "5%", 10)
```

<!-- out -->
```text
present_value: 7,721.73
future_value: 12,577.89
```
<!-- /out -->

## Capital budgeting

```python
F.project([-1000, 300, 400, 500, 200], "10%")
```

<!-- out -->
```text
npv: 115.57
irr: 15.32%
payback_years: 2.6
discounted_payback_years: 3.154
profitability_index: 1.116
decision: accept (NPV > 0)
```
<!-- /out -->

```python
F.npv([-500, 150, 150, 150, 150, 150], "12%")
```

<!-- out -->
```text
npv: 40.72
```
<!-- /out -->

```python
F.irr([-100, 230, -132])
```

<!-- out -->
```text
irr: [10%, 20%]
note: more than one IRR, because the cash flows change sign more than once: use NPV
```
<!-- /out -->

```python
F.equivalent_annual_cost(10000, "10%", 5, yearly=800)
```

<!-- out -->
```text
equivalent_annual_cost: 3,437.97
```
<!-- /out -->

```python
F.free_cash_flow(500, "25%", depreciation=80, capex=120, change_nwc=20)
```

<!-- out -->
```text
free_cash_flow: 315
depreciation_tax_shield: 20
```
<!-- /out -->

```python
F.wacc("60%", "40%", "12%", "7%", tax="25%")
```

<!-- out -->
```text
wacc: 9.3%
equity_weight: 60%
debt_weight: 40%
```
<!-- /out -->

```python
F.option_to_wait(100, 110, 150, 70, "10%")
```

<!-- out -->
```text
npv_now: 10
npv_wait: 22.73
option_value: 12.73
decision: wait
```
<!-- /out -->

## Bonds and the yield curve

Give the yield to get the price, or the price to get the yield. `dy` shows what a change in yield does.

```python
F.bond(1000, "6%", 5, y="7%", dy="1%")
```

<!-- out -->
```text
price: 959
yield_to_maturity: 7%
macaulay_duration: 4.452
modified_duration: 4.161
convexity: 22.41
trades: at a discount
change_by_duration: -39.90
change_with_convexity: -38.83
exact_change: -38.85
new_price: 920.15
```
<!-- /out -->

```python
F.bootstrap(["5%", "6%", "6.5%"])
```

<!-- out -->
```text
years  spot rate  discount factor  forward rate
─────  ─────────  ───────────────  ────────────
    1  5%                0.952381  5%
    2  6.03%             0.889488  7.071%
    3  6.556%            0.826553  7.614%
```
<!-- /out -->

```python
F.forward_rates(["5%", "6%"])
```

<!-- out -->
```text
from year  to year  spot rate  forward rate
─────────  ───────  ─────────  ────────────
        0        1  5%         5%
        1        2  6%         7.01%
```
<!-- /out -->

```python
F.tax_equivalent_yield("3%", "35%")
```

<!-- out -->
```text
tax_equivalent_yield: 4.615%
```
<!-- /out -->

## Shares and forwards

```python
F.gordon(20, "12%", g="5%")
```

<!-- out -->
```text
price: 285.71
dividend_yield: 7%
```
<!-- /out -->

```python
F.dividend_discount([2, 2.5, 3], "12%", g="5%")
```

<!-- out -->
```text
price: 37.94
value_of_listed_dividends: 5.91
terminal_value: 45
```
<!-- /out -->

```python
F.growth_opportunities(10, "12%", "60%", "15%")
```

<!-- out -->
```text
growth: 9%
price: 133.33
price_without_growth: 83.33
PVGO: 50
price_earnings: 13.33
```
<!-- /out -->

```python
F.forward_price(5000, "5%", "6 months", q="1.5%", quoted=5150)
```

<!-- out -->
```text
forward_price: 5,088.27
curve: contango (F > S)
profit_at_expiry: 61.73
arbitrage: borrow, buy the asset, sell the forward
```
<!-- /out -->

```python
F.hedge_ratio(0.9, "20%", "25%", exposure="1 crore", contract="5 lakh")
```

<!-- out -->
```text
hedge_ratio: 0.72
risk_left: 43.59%
hedge_size: 7,200,000
contracts: 14
```
<!-- /out -->

```python
F.leveraged_return(10, "5%", "3%")
```

<!-- out -->
```text
return_on_equity: 23%
asset_fall_that_wipes_out_equity: 10%
```
<!-- /out -->

## Options

```python
F.black_scholes(100, 100, "5%", "20%", 1)
```

<!-- out -->
```text
call: 10.4506
put: 5.57353
d1: 0.35
d2: 0.15
chance_call_is_exercised: 55.96%
greeks:
                          call         put
    ───────────────  ─────────  ──────────
    price               10.451      5.5735
    delta              0.63683    -0.36317
    gamma             0.018762    0.018762
    vega (per 1%)      0.37524     0.37524
    theta (per day)  -0.017573  -0.0045421
    rho (per 1%)       0.53232     -0.4189
```
<!-- /out -->

An American put on a 200-step tree:

```python
F.binomial(100, 100, "5%", sigma="20%", T=1, steps=200, kind="put", american=True)
```

<!-- out -->
```text
price: 6.08638
risk_neutral_probability: 0.505304
u: 1.01424
d: 0.985957
shares_to_hold: -0.41134
lend: 47.22
```
<!-- /out -->

```python
F.strategy("buy call 100 at 10; sell call 120 at 4", show=False)
```

<!-- out -->
```text
cost_today: 6
break_even: [106]
most_you_can_make: 14
most_you_can_lose: 6
```

![plot](images/26-Finance-1.png)
<!-- /out -->

```python
F.implied_volatility(10.45, 100, 100, "5%", 1)
```

<!-- out -->
```text
implied_volatility: 20%
```
<!-- /out -->

```python
F.put_call_parity(50, 50, "5%", 1, call=6, put=3, m=1)
```

<!-- out -->
```text
call_minus_put: 3
should_be: 2.38
profit_today: 0.619
arbitrage: sell the call, buy the put and the share, borrow 47.62
```
<!-- /out -->

```python
F.implied_density([80, 90, 100, 110, 120], [24.6, 16.7, 10.5, 6, 3.2], "5%", 1)
```

<!-- out -->
```text
density:
    strike  density
    ──────  ───────
        90  0.01787
       100  0.01787
       110  0.01787
probability_between_strikes: 53.61%
arbitrage: none
```
<!-- /out -->

```python
F.monte_carlo_option(100, 100, "5%", "20%", 1, style="asian")
```

<!-- out -->
```text
price: 5.8959
standard_error: 0.04
```
<!-- /out -->

## Portfolios

```python
F.efficient_frontier(["10%", "6%"], ["20%", "10%"], corr=0.2, rf="3%", risk_aversion=4, show=False)
```

<!-- out -->
```text
best_sharpe_ratio: 0.4214
share_in_tangency: 97.66%
portfolios:
    portfolio         asset 1  asset 2  return  volatility
    ────────────────  ───────  ───────  ──────  ──────────
    minimum variance  14.29%   85.71%   6.571%  9.562%
    tangency          38.67%   61.33%   7.547%  10.79%
```

![plot](images/26-Finance-2.png)
<!-- /out -->

```python
F.portfolio(["50%", "50%"], ["10%", "6%"], ["20%", "10%"], corr=0.2, rf="3%")
```

<!-- out -->
```text
expected_return: 8%
volatility: 12.04%
weighted_average_volatility: 15%
sharpe_ratio: 0.4152
risk:
    asset  weight  share of risk
    ─────  ──────  ─────────────
        1  50%     75.86%
        2  50%     24.14%
```
<!-- /out -->

```python
F.diversification("40%", 0.3)
```

<!-- out -->
```text
table:
    assets  volatility
    ──────  ──────────
         1  40%
        10  24.33%
        30  22.74%
       100  22.16%
limit: 21.91%
```
<!-- /out -->

```python
F.risk_parity(["20%", "10%", "5%"], corr=0.3)
```

<!-- out -->
```text
volatility: 6.26%
weights:
    asset  weight  share of risk
    ─────  ──────  ─────────────
        1  14.29%  33.33%
        2  28.57%  33.33%
        3  57.14%  33.33%
```
<!-- /out -->

```python
F.capm("4%", "10%", beta=1.3, expected="14%")
```

<!-- out -->
```text
beta: 1.3
required_return: 11.8%
alpha: 2.2%
verdict: above the line (underpriced)
```
<!-- /out -->

```python
F.beta(["2%", "-3%", "5%", "1%", "-1%"], ["1.5%", "-2%", "3%", "1%", "-1%"])
```

<!-- out -->
```text
beta: 1.5
alpha: 0.05%
beta_standard_error: 0.1291
r_squared: 0.9783
specific_risk: 0.5164%
```
<!-- /out -->

```python
F.apt("4%", [1.1, 0.5, -0.3], ["6%", "2%", "3%"])
```

<!-- out -->
```text
expected_return: 10.7%
factors:
    factor  beta  premium  adds
    ──────  ────  ───────  ─────
         1   1.1  6%       6.6%
         2   0.5  2%       1%
         3  -0.3  3%       -0.9%
```
<!-- /out -->

```python
F.factor_covariance([[1, 0.2], [0.8, -0.1], [1.2, 0.4]], [[0.04, 0], [0, 0.01]], [0.02, 0.03, 0.01])
```

<!-- out -->
```text
covariance:
    ⎡0.0604  0.0318  0.0488⎤
    ⎢                      ⎥
    ⎢0.0318  0.0557  0.038 ⎥
    ⎢                      ⎥
    ⎣0.0488  0.038   0.0692⎦
correlation:
    ⎡  1.0     0.548253  0.754829⎤
    ⎢                            ⎥
    ⎢0.548253    1.0     0.612073⎥
    ⎢                            ⎥
    ⎣0.754829  0.612073    1.0   ⎦
volatility: [24.58%, 23.6%, 26.31%]
```
<!-- /out -->

## Risk

```python
F.value_at_risk("1 crore", "1.5%")
```

<!-- out -->
```text
VaR: 348,952.18
expected_shortfall: 399,782.13
z: 2.326
method: normal returns
```
<!-- /out -->

```python
F.returns(["10%", "-5%", "12%", "3%", "-8%", "15%"], rf="3%")
```

<!-- out -->
```text
arithmetic_mean: 4.5%
geometric_mean: 4.138%
volatility: 9.439%
total_return: 27.54%
max_drawdown: 8%
sharpe_ratio: 0.1589
```
<!-- /out -->

```python
F.expected_return(["30%", "10%", "-20%"], [0.25, 0.5, 0.25])
```

<!-- out -->
```text
expected_return: 7.5%
variance: 0.031875
standard_deviation: 17.85%
```
<!-- /out -->

```python
F.kelly(mu="8%", r="3%", sigma="20%")
```

<!-- out -->
```text
kelly_fraction: 125%
half_kelly: 62.5%
growth_rate: 6.125%
note: practitioners often use half
```
<!-- /out -->

```python
F.pooling("1%", 100000, 10000)
```

<!-- out -->
```text
expected_loss: 1,000
sd_one_policy: 9,949.87
sd_of_average: 99.50
```
<!-- /out -->

```python
F.garch(0.000002, 0.08, 0.9)
```

<!-- out -->
```text
long_run_volatility: 1%
annual_volatility: 15.87%
persistence: 0.98
half_life: 34.31
```
<!-- /out -->

```python
F.mean_reversion(0.6)
```

<!-- out -->
```text
stationary: True
mean: 0
half_life: 1.357
```
<!-- /out -->

## Stochastic calculus

Itô's lemma for the logarithm of a share price that follows geometric Brownian motion:

```python
F.ito("ln(S)", "mu S", "sigma S", x="S")
```

<!-- out -->
```text
drift:
         2
        σ 
    μ - ──
        2 
diffusion: σ
ito_term:
      2 
    -σ  
    ────
     2  
martingale: False
```
<!-- /out -->

```python
F.hjm_drift("sigma exp(-kappa (T - t))")
```

<!-- out -->
```text
drift:
     2 ⎛ κ⋅(T - t)    ⎞  -2⋅κ⋅(T - t)
    σ ⋅⎝ℯ          - 1⎠⋅ℯ            
    ─────────────────────────────────
                    κ                
```
<!-- /out -->

```python
F.simulate("gbm", x0=100, T=1, mu="8%", sigma="20%", paths=8, show=False)
```

<!-- out -->
```text
mean: 108.329
standard_deviation: 21.8842
simulated_mean: 98.4285
simulated_sd: 16.9244
```

![plot](images/26-Finance-3.png)
<!-- /out -->

```python
F.gamblers_ruin(50, 100, p=0.49)
```

<!-- out -->
```text
chance_of_winning: 11.92%
chance_of_ruin: 88.08%
expected_bets: 1904.13
```
<!-- /out -->

```python
F.market_price_of_risk("8%", "3%", "20%")
```

<!-- out -->
```text
theta: 0.25
```
<!-- /out -->

## Credit, execution and recovery

```python
F.credit_spread(spread="120 bps", recovery="40%", T=5, fx_jump="-20%")
```

<!-- out -->
```text
spread: 1.2%
hazard_rate: 2%
chance_of_default: 9.516%
quanto_spread: 0.96%
```
<!-- /out -->

```python
F.cva([5, 8, 9, 6, 3], "2%", r="3%")
```

<!-- out -->
```text
CVA: 0.5293
table:
    years  exposure  chance of default  discount factor     adds
    ─────  ────────  ─────────────────  ───────────────  ───────
        1         5  3.278%                     0.97045  0.09544
        2         8  3.171%                     0.94176   0.1433
        3         9  3.067%                     0.91393   0.1514
        4         6  2.966%                     0.88692  0.09471
        5         3  2.869%                     0.86071  0.04445
```
<!-- /out -->

```python
F.optimal_execution(1000000, 1, 0.3, 0.1, risk_aversion=5, steps=5, show=False)
```

<!-- out -->
```text
kappa: 2.12132
half_of_it_sold_by: 0.3079
schedule:
    time  still to sell  sell in this step
    ────  ─────────────  ─────────────────
       0  1,000,000      358,494.16
     0.2  641,505.84     241,280.61
     0.4  400,225.23     168,152.96
     0.6  232,072.28     125,749.58
     0.8  106,322.70     106,322.70
       1  0
```

![plot](images/26-Finance-4.png)
<!-- /out -->

```python
F.ross_recovery([[0.57, 0.304], [0.35625, 0.665]])
```

<!-- out -->
```text
discount_factor: 0.95
real_probabilities:
    ⎡0.6  0.4⎤
    ⎢        ⎥
    ⎣0.3  0.7⎦
risk_neutral_probabilities:
    ⎡0.65217  0.34783⎤
    ⎢                ⎥
    ⎣0.34884  0.65116⎦
marginal_utility: [1.0, 0.8]
```
<!-- /out -->

## The wider economy

```python
F.taylor_rule("3%", output_gap="1%")
```

<!-- out -->
```text
policy_rate: 6%
```
<!-- /out -->

```python
F.debt_dynamics("60%", "7%", "5%", deficit="1%", years=5)
```

<!-- out -->
```text
first_year_change: 2.143%
rough_rule: 2.2%
steady_primary_balance: 1.143%
path:
    year  debt / GDP
    ────  ──────────
       0  60%
       1  62.14%
       2  64.33%
       3  66.55%
       4  68.82%
       5  71.13%
```
<!-- /out -->

```python
F.money_multiplier("10%", deposit=1000)
```

<!-- out -->
```text
multiplier: 10
most_deposits: 10,000
```
<!-- /out -->

