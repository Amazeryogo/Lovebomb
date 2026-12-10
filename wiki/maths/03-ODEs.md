# 03 · Ordinary differential equations

**Use this for** solving first- and higher-order ODEs with or without initial/boundary conditions, finding the CF and PI, identifying the equation type, systems of ODEs, orthogonal trajectories, and getting a numerical solution when there's no closed form.

## Solving

```python
import lovebomb as lb

ode = lb.parse("y'' + 3y' + 2y = sin(x)")
ode.solution()
```

<!-- out -->
```text
           -2⋅x       -x   sin(x)   3⋅cos(x)
y(x) = C₁⋅ℯ     + C₂⋅ℯ   + ────── - ────────
                             10        10   
```
<!-- /out -->

Initial conditions as a string or a dict:

```python
ode.solution(ics="y(0)=0, y'(0)=1")
```

<!-- out -->
```text
                              -x      -2⋅x
       sin(x)   3⋅cos(x)   3⋅ℯ     6⋅ℯ    
y(x) = ────── - ──────── + ───── - ───────
         10        10        2        5   
```
<!-- /out -->

```python
ode.solution(ics={"y(0)": 1, "y'(0)": 0})
```

<!-- out -->
```text
                              -x      -2⋅x
       sin(x)   3⋅cos(x)   5⋅ℯ     6⋅ℯ    
y(x) = ────── - ──────── + ───── - ───────
         10        10        2        5   
```
<!-- /out -->

Boundary conditions at two points work the same way:

```python
lb.parse("y'' + y = 0").solution(ics="y(0)=0, y(pi/2)=2")
```

<!-- out -->
```text
y(x) = 2⋅sin(x)
```
<!-- /out -->

The independent variable comes from the text (`y(t)`, `dy/dt`), or defaults to x:

```python
lb.parse("y''(t) + w^2 y(t) = 0").solution()
```

<!-- out -->
```text
y(t) = C₁⋅sin(t⋅w) + C₂⋅cos(t⋅w)
```
<!-- /out -->

Parameters can stay symbolic or be given values:

```python
decay = lb.parse("dN/dt = -k N")
decay.solution(), decay.solution(ics="N(0)=N0", k=0.5)
```

<!-- out -->
```text
(           -k⋅t
N(t) = C₁⋅ℯ    ,            -0.5⋅t
N(t) = N₀⋅ℯ      )
```
<!-- /out -->

## What kind of equation is it?

```python
for s in ["y' + y/x = x^3 y^3",
          "(x^2 - 4x y - 2y^2) + (y^2 - 4x y - 2x^2) y' = 0",
          "y' + 2y = e^x",
          "x^2 y'' - 4x y' + 6y = x^4",
          "y'' - 4y' + 4y = e^(2x)"]:
    print(f"{s:48} {lb.parse(s).types}")
```

<!-- out -->
```text
y' + y/x = x^3 y^3                               ['Bernoulli']
(x^2 - 4x y - 2y^2) + (y^2 - 4x y - 2x^2) y' = 0 ['exact', 'homogeneous']
y' + 2y = e^x                                    ['exact', 'linear (1st order)', 'Bernoulli', 'reducible to linear', 'linear, constant coefficients', 'solvable by variation of parameters']
x^2 y'' - 4x y' + 6y = x^4                       ['Cauchy–Euler']
y'' - 4y' + 4y = e^(2x)                          ['linear, constant coefficients', 'solvable by variation of parameters']
```
<!-- /out -->

You can ask for a particular method:

```python
lb.parse("y'' + y = sec x").solution(hint="nth_linear_constant_coeff_variation_of_parameters")
```

<!-- out -->
```text
y(x) = (C₁ + x)⋅sin(x) + (C₂ + log(cos(x)))⋅cos(x)
```
<!-- /out -->

## Complementary function and particular integral

```python
o = lb.parse("y'' - 4y' + 4y = e^(2x) + x^2")
o.complementary_function()
```

<!-- out -->
```text
                    2⋅x
y(x) = (C₁ + C₂⋅x)⋅ℯ   
```
<!-- /out -->

```python
o.particular_integral()
```

<!-- out -->
```text
        2  2⋅x    2        
       x ⋅ℯ      x    x   3
y(x) = ─────── + ── + ─ + ─
          2      4    2   8
```
<!-- /out -->

## Cauchy–Euler and Legendre linear equations

```python
lb.parse("x^2 y'' - 4x y' + 6y = x^4").solution()
```

<!-- out -->
```text
          ⎛             2⎞
        2 ⎜            x ⎟
y(x) = x ⋅⎜C₁ + C₂⋅x + ──⎟
          ⎝            2 ⎠
```
<!-- /out -->

SymPy can't solve Legendre's (ax + b)ⁿ form, so lovebomb substitutes ax + b = eᶻ itself:

```python
leg = lb.parse("(2x+3)^2 y'' - 2(2x+3) y' - 12 y = 6x")
leg.types, leg.solution()
```

<!-- out -->
```text
(['Legendre linear'],                          ⎛               3          ⎞
       16⋅C₁ + (2⋅x + 3)⋅⎝16⋅C₂⋅(2⋅x + 3)  - 6⋅x + 3⎠
y(x) = ──────────────────────────────────────────────
                        16⋅(2⋅x + 3)                 )
```
<!-- /out -->

## Families of solutions

Arbitrary constants become parameters, so you can pick members of the family:

```python
gen = lb.parse("y'' + y = 0").solution()
gen.params
```

<!-- out -->
```text
(C1, C2)
```
<!-- /out -->

```python
gen.plot([0, 10], C1=1, C2=0)
```

<!-- out -->
![plot](images/03-ODEs-1.png)
<!-- /out -->

## Numerical solutions

When there's no closed form (or you just want numbers), `plot` and `solve_numeric` integrate with SciPy:

```python
vdp = lb.parse("x'' - mu(1 - x^2) x' + x = 0", func="x", vars="t")
vdp.plot("x(0)=2, x'(0)=0", [0, 30], mu=2)
```

<!-- out -->
![plot](images/03-ODEs-2.png)
<!-- /out -->

```python
import numpy as np
ts, xs = vdp.solve_numeric("x(0)=2, x'(0)=0", t=(0, 1), mu=2, n=5)
np.column_stack((ts, xs)).round(4)          # columns: t, x(t)
```

<!-- out -->
```text
array([[0.    , 2.    ],
       [0.25  , 1.9597],
       [0.5   , 1.8839],
       [0.75  , 1.7955],
       [1.    , 1.698 ]])
```
<!-- /out -->

A non-linear first-order equation:

```python
lb.parse("y' = y^2 - x").plot("y(0)=0", [0, 6])
```

<!-- out -->
![plot](images/03-ODEs-3.png)
<!-- /out -->

## Systems of ODEs

```python
s = lb.system("x' = 3x + 4y", "y' = -4x + 3y")
s.solution(ics="x(0)=1, y(0)=0")
```

<!-- out -->
```text
        3⋅t         
x(t) = ℯ   ⋅cos(4⋅t)

         3⋅t         
y(t) = -ℯ   ⋅sin(4⋅t)
```
<!-- /out -->

```python
damped = lb.system("x' = y", "y' = -x - 0.3y")
damped.plot("x(0)=2, y(0)=0", [0, 20], phase=True)
```

<!-- out -->
![plot](images/03-ODEs-4.png)
<!-- /out -->

## Orthogonal trajectories

```python
lb.orthogonal_trajectories("y = c x^2")
```

<!-- out -->
```text
family_ode:
    d          2⋅y(x)
    ──(y(x)) = ──────
    dx           x   
trajectory_ode:
    d           -x   
    ──(y(x)) = ──────
    dx         2⋅y(x)
trajectories: [Eq(y(x), -sqrt(C1 - 2*x**2)/2), Eq(y(x), sqrt(C1 - 2*x**2)/2)]
```
<!-- /out -->

```python
lb.orthogonal_trajectories("r = c(1 + cos theta)", polar=True).trajectories
```

<!-- out -->
```text
Eq(r(theta), C1*sin(theta/2)**2)
```
<!-- /out -->

## Use case: an RL circuit

L di/dt + R i = E, switched on at t = 0:

```python
rl = lb.parse("L di/dt + R i = E", func="i")
i = rl.solution(ics="i(0)=0")
i
```

<!-- out -->
```text
              -R⋅t 
              ─────
                L  
       E   E⋅ℯ     
i(t) = ─ - ────────
       R      R    
```
<!-- /out -->

```python
i.plot([0, 0.05], L=0.1, R=10, E=12)
```

<!-- out -->
![plot](images/03-ODEs-5.png)
<!-- /out -->

See also: solving with Laplace transforms in [08 Transforms](08-Transforms.md), and Euler/RK4 tables in [10 Numerical methods](10-Numerical-methods.md).
