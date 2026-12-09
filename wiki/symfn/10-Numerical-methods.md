# 10 · Numerical methods

Everything is in `sf.numerical`. Every method returns its iteration table, laid out the way you'd write it in an exam.

**Use this for** roots of algebraic and transcendental equations, interpolation with equal and unequal intervals, numerical differentiation and integration, and step-by-step solutions of dy/dx = f(x, y).

## Roots of equations

```python
import symfn as sf
N = sf.numerical

r = N.bisection("x^3 - x - 1", 1, 2, tol=1e-3)
print("root ≈", r.root)
r.table
```

<!-- out -->
```text
root ≈ 1.3251953125
 n          a          b  c = (a+b)/2           f(c)
──  ─────────  ─────────  ───────────  ─────────────
 1          1          2          1.5          0.875
 2          1        1.5         1.25      -0.296875
 3       1.25        1.5        1.375     0.22460938
 4       1.25      1.375       1.3125   -0.051513672
 5     1.3125      1.375      1.34375    0.082611084
 6     1.3125    1.34375     1.328125    0.014575958
 7     1.3125   1.328125    1.3203125   -0.018710613
 8  1.3203125   1.328125    1.3242188  -0.0021279454
 9  1.3242188   1.328125    1.3261719   0.0062088296
10  1.3242188  1.3261719    1.3251953   0.0020366507
```
<!-- /out -->

```python
N.regula_falsi("x^3 - 2x - 5", 2, 3).table
```

<!-- out -->
```text
 n          a  b          c            f(c)
──  ─────────  ─  ─────────  ──────────────
 1          2  3  2.0588235     -0.39079992
 2  2.0588235  3  2.0812637     -0.14720406
 3  2.0812637  3  2.0896392    -0.054676503
 4  2.0896392  3  2.0927396    -0.020202866
 5  2.0927396  3  2.0938837   -0.0074505059
 6  2.0938837  3  2.0943055   -0.0027456728
 7  2.0943055  3  2.0944608   -0.0010115739
 8  2.0944608  3  2.0945181  -0.00037265283
 9  2.0945181  3  2.0945392  -0.00013727634
10  2.0945392  3   2.094547  -5.0568641e-05
11   2.094547  3  2.0945498  -1.8627937e-05
12  2.0945498  3  2.0945509  -6.8619484e-06
13  2.0945509  3  2.0945513  -2.5277252e-06
```
<!-- /out -->

```python
N.newton_raphson("x log10(x) - 1.2", 2.5)
```

<!-- out -->
```text
root: 2.740646096
formula: 'xₙ₊₁ = xₙ − (x*log(x)/log(10) - 1.2)/(log(x)/log(10) + 1/log(10))'
table:
    n         xₙ          f(xₙ)      f'(xₙ)       xₙ₊₁
    ─  ─────────  ─────────────  ──────────  ─────────
    0        2.5    -0.20514998  0.83223449   2.746505
    1   2.746505    0.005112562  0.87307488  2.7406492
    2  2.7406492  2.7130449e-06  0.87214793  2.7406461
    3  2.7406461  7.6649798e-13  0.87214744  2.7406461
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
value: 44/3
value_float: 14.66666667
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
n    x      y  f(x,y)      exact
─  ───  ─────  ──────  ─────────
0    0      1       1          1
1  0.1    1.1     1.2  1.1103418
2  0.2   1.22    1.42  1.2428055
3  0.3  1.362          1.3997176
```
<!-- /out -->

```python
N.modified_euler("x + y", 0, 1, 0.1, 2).table
```

<!-- out -->
```text
n    x        y  predictor  corrector      exact
─  ───  ───────  ─────────  ─────────  ─────────
0    0        1        1.1       1.11          1
1  0.1     1.11      1.231    1.24205  1.1103418
2  0.2  1.24205                        1.2428055
```
<!-- /out -->

Fourth-order Runge–Kutta, with k₁ to k₄:

```python
N.rk4("x + y^2", 0, 1, 0.1, 2).table
```

<!-- out -->
```text
n    x          y          k1          k2          k3          k4
─  ───  ─────────  ──────────  ──────────  ──────────  ──────────
0    0          1         0.1     0.11525  0.11685706  0.13473697
1  0.1  1.1164918  0.13465541  0.15514287  0.15757871  0.18232558
2  0.2  1.2735625                                                
```
<!-- /out -->

Predictor–corrector methods use four starting values (computed by RK4 unless you give them):

```python
N.milne("x - y^2", 0, 0, 0.2, 1, start=[0, 0.02, 0.0795, 0.1762])
```

<!-- out -->
```text
x: 0.8
y: 0.3046014309
starting_values: [(0.0, 0.0), (0.2, 0.02), (0.4, 0.0795), (0.6000000000000001, 0.1762)]
table:
    n    x   predicted   corrected
    ─  ───  ──────────  ──────────
    4  0.8  0.30491397  0.30460143
```
<!-- /out -->

```python
N.adams_bashforth("x^2 (1 + y)", 1, 1, 0.1, 1, start=[1, 1.233, 1.548, 1.979]).table
```

<!-- out -->
```text
n    x  predicted  corrected
─  ───  ─────────  ─────────
4  1.4  2.5722974  2.5749473
```
<!-- /out -->
