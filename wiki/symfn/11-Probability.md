# 11 · Probability

Everything is in `sf.probability`.

**Use this for** Bayes' theorem, random variables defined by a pmf or pdf (including finding the constant k), expectation, variance, moments, MGFs and CDFs, the standard distributions, joint distributions with marginals, covariance, correlation and independence, regression and rank correlation, and random processes (autocorrelation, stationarity, power spectral density).

## Bayes' theorem

Three machines make 30%, 45% and 25% of the output with defect rates of 3%, 2% and 1%. Given a defective item, which machine made it?

```python
import symfn as sf
P = sf.probability

P.bayes([0.3, 0.45, 0.25], [0.03, 0.02, 0.01], names=["A", "B", "C"]).table
```

<!-- out -->
```text
event  P(A)  P(B|A)  P(A)P(B|A)  P(A|B)
─────  ────  ──────  ──────────  ──────
    A  3/10   3/100      9/1000   18/41
    B  9/20    1/50      9/1000   18/41
    C   1/4   1/100       1/400    5/41
```
<!-- /out -->

## Discrete random variables

Find k, then everything else:

```python
X = P.discrete_rv({0: "0", 1: "k", 2: "2k", 3: "2k", 4: "3k", 5: "k^2", 6: "2k^2", 7: "7k^2 + k"})
X.k, X.mean, X.variance
```

<!-- out -->
```text
(1/10, 183/50, 8511/2500)
```
<!-- /out -->

```python
X.table
```

<!-- out -->
```text
x  P(X = x)    F(x)
─  ────────  ──────
0         0       0
1      1/10    1/10
2       1/5    3/10
3       1/5     1/2
4      3/10     4/5
5     1/100  81/100
6      1/50  83/100
7    17/100       1
```
<!-- /out -->

```python
X.prob(None, 5), X.prob(2, 4)          # P(X ≤ 5), P(2 ≤ X ≤ 4)
```

<!-- out -->
```text
(81/100, 7/10)
```
<!-- /out -->

From a formula:

```python
Y = P.discrete_rv("k x", values=[1, 2, 3, 4])
Y.k, Y.mean, Y.moment(2), Y.mgf
```

<!-- out -->
```text
(1/10, 3, 10, (4*exp(3*t) + 3*exp(2*t) + 2*exp(t) + 1)*exp(t)/10)
```
<!-- /out -->

## Continuous random variables

```python
Z = P.continuous_rv("k x e^(-x)", (0, "oo"))
Z.k, Z.mean, Z.variance, Z.mgf
```

<!-- out -->
```text
(1, 2, 2, (t - 1)**(-2))
```
<!-- /out -->

```python
Z.prob(0, 1), Z.cdf
```

<!-- out -->
```text
(1 - 2*exp(-1), Piecewise((0, x < 0), ((-x + exp(x) - 1)*exp(-x), True)))
```
<!-- /out -->

A piecewise (triangular) pdf:

```python
W = P.continuous_rv([("x", 0, 1), ("2 - x", 1, 2)])
W.mean, W.variance, W.prob("1/2", "3/2")
```

<!-- out -->
```text
(1, 1/6, 3/4)
```
<!-- /out -->

## Standard distributions

Each has its mean, variance and MGF, plus `prob`, `pmf` or `pdf`, `cdf` and `plot`:

```python
b = P.binomial(10, 0.5)
b.mean, b.variance, b.mgf, round(b.prob(8, 10), 5)
```

<!-- out -->
```text
(5, 5/2, (exp(t) + 1)**10/1024, 0.05469)
```
<!-- /out -->

```python
P.poisson(2).prob(None, 2), P.exponential(0.5).mean, P.uniform(0, 4).variance
```

<!-- out -->
```text
(0.6766764161830634, 2, 4/3)
```
<!-- /out -->

```python
n = P.normal(50, 10)
round(n.prob(40, 60), 5), n.z(65), n.mgf
```

<!-- out -->
```text
(0.68269, 1.5, exp(50*t*(t + 1)))
```
<!-- /out -->

```python
P.binomial(20, 0.3).plot()
```

<!-- out -->
![plot](images/11-Probability-1.png)
<!-- /out -->

```python
P.normal(0, 1).plot()
```

<!-- out -->
![plot](images/11-Probability-2.png)
<!-- /out -->

## Joint distributions

A discrete joint table (rows = X values, columns = Y values):

```python
J = P.joint_discrete([["2k", "3k", "k"], ["k", "k", "2k"], ["k", "2k", "k"]], [0, 1, 2], [0, 1, 2])
J.k, J.marginal_x, J.covariance, J.independent
```

<!-- out -->
```text
(1/14, {0: 3/7, 1: 2/7, 2: 2/7}, 1/14, False)
```
<!-- /out -->

Continuous:

```python
K = P.joint_continuous("k(x + y)", (0, 1), (0, 1))
K.k, K.marginal_x, K.covariance, K.correlation
```

<!-- out -->
```text
(1, x + 1/2, -1/144, -1/11)
```
<!-- /out -->

```python
P.joint_continuous("4 x y", (0, 1), (0, 1)).independent
```

<!-- out -->
```text
True
```
<!-- /out -->

## Correlation and regression

```python
R = P.regression([1, 2, 3, 4, 5], [2, 4, 5, 4, 5])
R.r, R.y_on_x, R.x_on_y
```

<!-- out -->
```text
(0.7745966692414834, Eq(y, 0.6*x + 2.2), Eq(x, 1.0*y - 1.0))
```
<!-- /out -->

Spearman's rank correlation (tied ranks are averaged):

```python
P.rank_correlation([68, 64, 75, 50, 64, 80, 75, 40, 55, 64], [62, 58, 68, 45, 81, 60, 68, 48, 50, 70]).rho
```

<!-- out -->
```text
0.5555978981153942
```
<!-- /out -->

## Random processes

X(t) = A cos(ωt + θ) with θ uniform on (0, 2π):

```python
P.random_process("A cos(w t + theta)", {"theta": ("uniform", 0, "2pi")})
```

<!-- out -->
```text
mean: 0
autocorrelation:
     2         
    A ⋅cos(τ⋅w)
    ───────────
         2     
wide_sense_stationary: True
power:
     2
    A 
    ──
    2 
psd:
       2                      
    π⋅A ⋅(δ(ω - w) + δ(ω + w))
    ──────────────────────────
                2             
```
<!-- /out -->

White noise:

```python
P.white_noise("N0")
```

<!-- out -->
```text
autocorrelation:
    N₀⋅δ(τ)
    ───────
       2   
psd:
    N₀
    ──
    2 
note: 'flat PSD at all frequencies; samples at different times are uncorrelated'
```
<!-- /out -->
