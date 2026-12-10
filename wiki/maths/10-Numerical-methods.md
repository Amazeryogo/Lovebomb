# 10 · Numerical methods

Everything is in `lb.numerical`. Every method returns its iteration table, laid out the way you'd write it in an exam.

**Use this for** roots of algebraic and transcendental equations, interpolation with equal and unequal intervals, numerical differentiation and integration, and step-by-step solutions of dy/dx = f(x, y).

## Roots of equations

```python
import lovebomb as lb
N = lb.numerical

r = N.bisection("x^3 - x - 1", 1, 2, tol=1e-3)
print("root ≈", r.root)
r.table
```

<!-- out -->
```text
root ≈ 1.3251953125
 n        a        b  c = (a+b)/2         f(c)
──  ───────  ───────  ───────────  ───────────
 1        1        2          1.5        0.875
 2        1      1.5         1.25    -0.296875
 3     1.25      1.5        1.375     0.224609
 4     1.25    1.375       1.3125   -0.0515137
 5   1.3125    1.375      1.34375    0.0826111
 6   1.3125  1.34375      1.32812     0.014576
 7   1.3125  1.32812      1.32031   -0.0187106
 8  1.32031  1.32812      1.32422  -0.00212795
 9  1.32422  1.32812      1.32617   0.00620883
10  1.32422  1.32617       1.3252   0.00203665
```
<!-- /out -->

```python
N.regula_falsi("x^3 - 2x - 5", 2, 3).table
```

<!-- out -->
```text
 n        a  b        c          f(c)
──  ───────  ─  ───────  ────────────
 1        2  3  2.05882       -0.3908
 2  2.05882  3  2.08126     -0.147204
 3  2.08126  3  2.08964    -0.0546765
 4  2.08964  3  2.09274    -0.0202029
 5  2.09274  3  2.09388   -0.00745051
 6  2.09388  3  2.09431   -0.00274567
 7  2.09431  3  2.09446   -0.00101157
 8  2.09446  3  2.09452  -0.000372653
 9  2.09452  3  2.09454  -0.000137276
10  2.09454  3  2.09455   -5.05686e-5
11  2.09455  3  2.09455   -1.86279e-5
12  2.09455  3  2.09455   -6.86195e-6
13  2.09455  3  2.09455   -2.52773e-6
```
<!-- /out -->

```python
N.newton_raphson("x log10(x) - 1.2", 2.5)
```

<!-- out -->
```text
root: 2.74065
formula: xₙ₊₁ = xₙ − (x*log(x)/log(10) - 1.2)/(log(x)/log(10) + 1/log(10))
table:
    n       xₙ        f(xₙ)    f'(xₙ)     xₙ₊₁
    ─  ───────  ───────────  ────────  ───────
    0      2.5     -0.20515  0.832234  2.74651
    1  2.74651   0.00511256  0.873075  2.74065
    2  2.74065   2.71304e-6  0.872148  2.74065
    3  2.74065  7.66498e-13  0.872147  2.74065
```
<!-- /out -->

```python
N.secant("cos x - x e^x", 0, 1).root, N.fixed_point("cos x", 0.5).root
```

<!-- out -->
```text
(0.5177573636823997, 0.7390851372357778)
```
<!-- /out -->

## Finite differences and interpolation

```python
N.difference_table([1, 2, 3, 4, 5], [1, 8, 27, 64, 125]).table
```

<!-- out -->
```text
x    y  Δy  Δ^2y  Δ^3y  Δ^4y
─  ───  ──  ────  ────  ────
1    1   7    12     6     0
2    8  19    18     6
3   27  37    24
4   64  61
5  125
```
<!-- /out -->

Newton's forward and backward formulas (equal intervals):

```python
years, pop = [1891, 1901, 1911, 1921, 1931], [46, 66, 81, 93, 101]
N.newton_forward(years, pop, at=1895).value_float, N.newton_backward(years, pop, at=1925).value_float
```

<!-- out -->
```text
(54.8528, 96.8368)
```
<!-- /out -->

Lagrange and divided differences (unequal intervals):

```python
N.lagrange_interpolation([5, 6, 9, 11], [12, 13, 14, 16], at=10)
```

<!-- out -->
```text
polynomial:
     3      2             
    x    7⋅x    557⋅x   23
    ── - ──── + ───── - ──
    20    6      60     2 
value: 14.6667  (= 44/3)
value_float: 14.6667
```
<!-- /out -->

```python
N.divided_difference([4, 5, 7, 10, 11, 13], [48, 100, 294, 900, 1210, 2028], at=8).table
```

<!-- out -->
```text
 x     y   Δ1  Δ2  Δ3  Δ4  Δ5
──  ────  ───  ──  ──  ──  ──
 4    48   52  15   1   0   0
 5   100   97  21   1   0
 7   294  202  27   1
10   900  310  33
11  1210  409
13  2028
```
<!-- /out -->

## Numerical differentiation

```python
xs = [1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6]
ys = [7.989, 8.403, 8.781, 9.129, 9.451, 9.750, 10.031]
print("dy/dx   at 1.1:", N.derivative_from_table(xs, ys, at=1.1).value_float)
print("d²y/dx² at 1.1:", N.derivative_from_table(xs, ys, at=1.1, order=2).value_float)
```

<!-- out -->
```text
dy/dx   at 1.1: 3.9485
d²y/dx² at 1.1: -3.5894444444444447
```
<!-- /out -->

## Numerical integration

From a function (the exact value and the error are shown when SymPy can integrate it):

```python
for rule in (N.trapezoidal, N.simpson_13, N.simpson_38):
    r = rule("1/(1 + x^2)", 0, 1, 6)
    print(f"{r.rule:12} {r.value:.8f}   error {r.error:.2e}")
```

<!-- out -->
```text
trapezoidal  0.78424077   error 1.16e-03
Simpson 1/3  0.78539795   error 2.18e-07
Simpson 3/8  0.78539586   error 2.30e-06
```
<!-- /out -->

From tabulated values:

```python
N.simpson_13(([0, 0.5, 1, 1.5, 2], [1, 0.8, 0.5, 0.31, 0.2])).value
```

<!-- out -->
```text
1.1066666666666667
```
<!-- /out -->

## ODEs: dy/dx = f(x, y)

Taylor series method:

```python
N.taylor_method("x^2 + y^2", 0, 1, 0.1, steps=1, order=4).table
```

<!-- out -->
```text
n    x        y  y'  y''  y'''  y''''
─  ───  ───────  ──  ───  ────  ─────
0    0        1   1    2     8     28
1  0.1  1.11145
```
<!-- /out -->

Euler and modified Euler (with the exact solution for comparison, when SymPy finds one):

```python
N.euler("x + y", 0, 1, 0.1, 3).table
```

<!-- out -->
```text
n    x      y  f(x,y)    exact
─  ───  ─────  ──────  ───────
0    0      1       1        1
1  0.1    1.1     1.2  1.11034
2  0.2   1.22    1.42  1.24281
3  0.3  1.362          1.39972
```
<!-- /out -->

```python
N.modified_euler("x + y", 0, 1, 0.1, 2).table
```

<!-- out -->
```text
n    x        y  predictor  corrector    exact
─  ───  ───────  ─────────  ─────────  ───────
0    0        1        1.1       1.11        1
1  0.1     1.11      1.231    1.24205  1.11034
2  0.2  1.24205                        1.24281
```
<!-- /out -->

Fourth-order Runge–Kutta, with k₁ to k₄:

```python
N.rk4("x + y^2", 0, 1, 0.1, 2).table
```

<!-- out -->
```text
n    x        y        k1        k2        k3        k4
─  ───  ───────  ────────  ────────  ────────  ────────
0    0        1       0.1   0.11525  0.116857  0.134737
1  0.1  1.11649  0.134655  0.155143  0.157579  0.182326
2  0.2  1.27356
```
<!-- /out -->

Predictor–corrector methods use four starting values (computed by RK4 unless you give them):

```python
N.milne("x - y^2", 0, 0, 0.2, 1, start=[0, 0.02, 0.0795, 0.1762])
```

<!-- out -->
```text
x: 0.8
y: 0.304601
starting_values: [(0.0, 0.0), (0.2, 0.02), (0.4, 0.0795), (0.6000000000000001, 0.1762)]
table:
    n    x  predicted  corrected
    ─  ───  ─────────  ─────────
    4  0.8   0.304914   0.304601
```
<!-- /out -->

```python
N.adams_bashforth("x^2 (1 + y)", 1, 1, 0.1, 1, start=[1, 1.233, 1.548, 1.979]).table
```

<!-- out -->
```text
n    x  predicted  corrected
─  ───  ─────────  ─────────
4  1.4     2.5723    2.57495
```
<!-- /out -->
