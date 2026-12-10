# 08 · Laplace, Fourier and Z transforms

Everything is in `lb.transforms`. Inside these functions, `u(t - a)` (or `H(t - a)`) is the unit step and `delta(t - a)` is the Dirac delta. Piecewise functions are lists of `(expression, from, to)` pieces.

**Use this for** Laplace transforms and their inverses, periodic functions, convolution, solving ODEs by Laplace with the working shown, Fourier series (full and half range) with plots, harmonic analysis of tabulated data, Parseval, Fourier transforms (complex, sine, cosine), and Z-transforms.

## Laplace transforms

```python
import lovebomb as lb
T = lb.transforms

for f in ["t^2 e^(-3t)", "e^(-t) sin(2t)", "t sin(a t)", "cosh(3t)", "u(t - 2) (t - 2)", "delta(t - 3)"]:
    print(f"{f:18} → {T.laplace(f)}")
```

<!-- out -->
```text
t^2 e^(-3t)        → 2/(s + 3)**3
e^(-t) sin(2t)     → 2/((s + 1)**2 + 4)
t sin(a t)         → 2*a*s/(a**2 + s**2)**2
cosh(3t)           → s/(s**2 - 9)
u(t - 2) (t - 2)   → exp(-2*s)/s**2
delta(t - 3)       → exp(-3*s)
```
<!-- /out -->

## Inverse Laplace

```python
for F in ["(s + 3)/(s^2 + 6s + 13)", "1/(s (s^2 + 4))", "e^(-2s)/s^2", "1/((s - 1)(s + 2)^2)"]:
    print(f"{F:24} → {T.inverse_laplace(F)}")
```

<!-- out -->
```text
(s + 3)/(s^2 + 6s + 13)  → exp(-3*t)*cos(2*t)
1/(s (s^2 + 4))          → 1/4 - cos(2*t)/4
e^(-2s)/s^2              → (t - 2)*Heaviside(t - 2)
1/((s - 1)(s + 2)^2)     → -t*exp(-2*t)/3 + exp(t)/9 - exp(-2*t)/9
```
<!-- /out -->

## Periodic functions

A square wave of period 2a:

```python
T.laplace_periodic([("1", 0, "a"), ("-1", "a", "2a")], "2a")
```

<!-- out -->
```text
transform:
        ⎛a⋅s⎞
    tanh⎜───⎟
        ⎝ 2 ⎠
    ─────────
        s    
formula: F(s) = 1/(1 − e^(−sT)) ∫₀ᵀ e^(−st) f(t) dt
```
<!-- /out -->

## Convolution

```python
T.convolution("t", "e^t")
```

<!-- out -->
```text
convolution:
          t    
    -t + ℯ  - 1
transform:
        1     
    ──────────
     2        
    s ⋅(s - 1)
```
<!-- /out -->

## Solving ODEs by Laplace transform

```python
T.solve_laplace("y'' + 4y' + 3y = e^(-t)", "y(0)=1, y'(0)=1")
```

<!-- out -->
```text
transformed_equation:
       2                           1  
    Y⋅s  + 4⋅Y⋅s + 3⋅Y - s - 5 = ─────
                                 s + 1
Y_s:
          3           7           1     
    - ───────── + ───────── + ──────────
      4⋅(s + 3)   4⋅(s + 1)            2
                              2⋅(s + 1) 
solution:
              -t      -t      -3⋅t
           t⋅ℯ     7⋅ℯ     3⋅ℯ    
    y(t) = ───── + ───── - ───────
             2       4        4   
```
<!-- /out -->

A forcing term switched on at t = π:

```python
T.solve_laplace("y'' + y = u(t - pi)", "y(0)=0, y'(0)=0").solution
```

<!-- out -->
```text
Eq(y(t), (cos(t) + 1)*Heaviside(t - pi))
```
<!-- /out -->

## Fourier series

Over (−π, π) by default. The general aₙ and bₙ are given with n a positive integer:

```python
fs = T.fourier_series("x^2")
fs.a0, fs.an, fs.bn
```

<!-- out -->
```text
(2*pi**2/3, 4*(-1)**n/n**2, 0)
```
<!-- /out -->

A piecewise function, with the first few coefficients and a plot of the partial sum:

```python
fs = T.fourier_series([("-pi", "-pi", 0), ("x", 0, "pi")], terms=8)
fs.table
```

<!-- out -->
```text
n          aₙ         bₙ
─  ──────────  ─────────
1    -0.63662          3
2           0       -0.5
3  -0.0707355          1
4           0      -0.25
5  -0.0254648        0.6
6           0  -0.166667
7  -0.0129922   0.428571
8           0     -0.125
```
<!-- /out -->

```python
fs.plot()
```

<!-- out -->
![plot](images/08-Transforms-1.png)
<!-- /out -->

Any interval of length 2L:

```python
T.fourier_series("x", interval=(0, 2), terms=3).table
```

<!-- out -->
```text
n  aₙ         bₙ
─  ──  ─────────
1   0   -0.63662
2   0   -0.31831
3   0  -0.212207
```
<!-- /out -->

## Half-range series

```python
T.half_range_series("x", "pi", "sine").bn, T.half_range_series("x", 2, "cosine").an
```

<!-- out -->
```text
(-2*(-1)**n/n, 4*((-1)**n - 1)/(pi**2*n**2))
```
<!-- /out -->

```python
T.half_range_series("x (pi - x)", "pi", "sine", terms=6).plot()
```

<!-- out -->
![plot](images/08-Transforms-2.png)
<!-- /out -->

## Harmonic analysis (from a table of values)

```python
T.harmonic_analysis([0, 60, 120, 180, 240, 300, 360],
                    [1.98, 1.30, 1.05, 1.30, -0.88, -0.25, 1.98], harmonics=2, degrees=True)
```

<!-- out -->
```text
a0: 1.5
table:
    k        aₖ         bₖ  amplitude
    ─  ────────  ─────────  ─────────
    1  0.373333    1.00459    1.07172
    2      0.89  -0.109697   0.896735
note: f(x) ≈ a₀/2 + Σ aₖ cos kωx + bₖ sin kωx
```
<!-- /out -->

## Parseval's identity

```python
T.parseval("x", ("-pi", "pi"))
```

<!-- out -->
```text
lhs: 6.57974  (= 2·pi^2/3)
rhs: 6.57974  (= 2·pi^2/3)
lhs_value: 6.57974
rhs_partial: 6.55979
```
<!-- /out -->

## Fourier transforms

The convention used is F(s) = ∫ f(x) e^{isx} dx:

```python
T.fourier_transform([("1", "-a", "a")])          # rectangular pulse
```

<!-- out -->
```text
2*sin(a*s)/s
```
<!-- /out -->

```python
T.fourier_transform("e^(-a|x|)"), T.fourier_transform("e^(-x^2/2)")
```

<!-- out -->
```text
(2*a/(a**2 + s**2), sqrt(2)*sqrt(pi)*exp(-s**2/2))
```
<!-- /out -->

```python
T.fourier_transform("e^(-a x)", kind="sine"), T.fourier_transform("e^(-a x)", kind="cosine")
```

<!-- out -->
```text
(s/(a**2 + s**2), a/(a**2 + s**2))
```
<!-- /out -->

```python
T.inverse_fourier_transform("2a/(a^2 + s^2)")
```

<!-- out -->
```text
exp(-a*x)
```
<!-- /out -->

## Z-transforms

```python
for f in ["a^n", "n", "n^2", "cos(a n)", "sin(a n)", "n a^n", "u(n - 3)", "delta(n - 2)"]:
    print(f"{f:10} → {T.z_transform(f)}")
```

<!-- out -->
```text
a^n        → z/(-a + z)
n          → z/(z - 1)**2
n^2        → z*(z + 1)/(z - 1)**3
cos(a n)   → z*(z - cos(a))/(z**2 - 2*z*cos(a) + 1)
sin(a n)   → z*sin(a)/(z**2 - 2*z*cos(a) + 1)
n a^n      → a*z/(-a + z)**2
u(n - 3)   → 1/(z**2*(z - 1))
delta(n - 2) → z**(-2)
```
<!-- /out -->

The inverse, by residues:

```python
T.inverse_z("z/((z - 1)(z - 2))")
```

<!-- out -->
```text
f_n:
     n    
    2  - 1
f_0: 0
note: valid for n ≥ 0
```
<!-- /out -->

```python
T.inverse_z("z^2/((z - 1)(z - 1/2))").f_n
```

<!-- out -->
```text
2 - 1/2**n
```
<!-- /out -->
