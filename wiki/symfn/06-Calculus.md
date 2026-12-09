# 06 · Calculus

Everything is in `sf.calculus`. Integration limits are `(variable, lower, upper)` tuples, innermost first.

**Use this for** mean value theorems, Taylor and Maclaurin series, curvature, evolutes and involutes, total derivatives, Euler's theorem, Jacobians, maxima and minima, Lagrange multipliers, improper and multiple integrals, changing the order or the variables of integration, and area, volume, centre of gravity and moment of inertia.

## Mean value theorems

```python
import symfn as sf
c = sf.calculus

c.rolle("x^2 - 5x + 6", 2, 3)
```

<!-- out -->
```text
continuous: True
differentiable: True
f_a: 0
f_b: 0
f_a_equals_f_b: True
applicable: True
c: [5/2]
```
<!-- /out -->

```python
c.lagrange_mvt("x^3", 1, 2).c, c.cauchy_mvt("e^x", "e^-x", 0, 1).c
```

<!-- out -->
```text
([sqrt(21)/3], [1/2])
```
<!-- /out -->

## Taylor and Maclaurin series

```python
c.taylor("log(1 + x)", about=0, n=4).table
```

<!-- out -->
```text
k  f⁽ᵏ⁾(a)    term
─  ───────  ──────
0        0       0
1        1       x
2       -1  -x^2/2
3        2   x^3/3
4       -6  -x^4/4
```
<!-- /out -->

```python
c.taylor("sin x", about="pi/4", n=3).polynomial
```

<!-- out -->
```text
-sqrt(2)*(x - pi/4)**3/12 - sqrt(2)*(x - pi/4)**2/4 + sqrt(2)*(x - pi/4)/2 + sqrt(2)/2
```
<!-- /out -->

```python
c.maclaurin("e^x sin x", n=5).polynomial
```

<!-- out -->
```text
-x**5/30 + x**3/3 + x**2 + x
```
<!-- /out -->

Two variables (total degree n):

```python
c.taylor("e^x cos y", about=(0, "pi/2"), n=2).polynomial
```

<!-- out -->
```text
-x*(y - pi/2) - y + pi/2
```
<!-- /out -->

## Curvature

For an explicit curve y = f(x):

```python
c.curvature("x^2", at=1)
```

<!-- out -->
```text
radius:
    5⋅√5
    ────
     2  
curvature:
    2⋅√5
    ────
     25 
centre: [-4, 7/2]
```
<!-- /out -->

Parametric, polar and implicit forms:

```python
c.curvature(parametric=("a cos t", "b sin t"), at=0).radius
```

<!-- out -->
```text
b**2/a
```
<!-- /out -->

```python
c.curvature(polar="a(1 + cos theta)").radius
```

<!-- out -->
```text
2*a*Abs(sqrt(2*cos(theta) + 2))/3
```
<!-- /out -->

```python
c.curvature(implicit="x^3 + y^3 - 3a x y", at=("3a/2", "3a/2")).radius
```

<!-- out -->
```text
3*sqrt(2)*a/16
```
<!-- /out -->

## Evolutes and involutes

```python
c.evolute(parametric=("a t^2", "2 a t")).cartesian
```

<!-- out -->
```text
Eq(-4*X**3 + 24*X**2*a - 48*X*a**2 + 27*Y**2*a + 32*a**3, 0)
```
<!-- /out -->

```python
c.involute(("a cos t", "a sin t")).involute
```

<!-- out -->
```text
(a*(t*sin(t) + cos(t)), a*(-t*cos(t) + sin(t)))
```
<!-- /out -->

## Partial differentiation

```python
c.total_derivative("x^2 y", t="t", x="e^t", y="sin t")
```

<!-- out -->
```text
chain_rule: 'df/dt = (∂f/∂t)(dt/dt) + (∂f/∂x)(dx/dt) + (∂f/∂y)(dy/dt)'
in_terms_of_vars:
      ⎛                t⎞
    x⋅⎝x⋅cos(t) + 2⋅y⋅ℯ ⎠
derivative:
                         2⋅t
    (2⋅sin(t) + cos(t))⋅ℯ   
```
<!-- /out -->

```python
c.implicit_derivative("x^3 + y^3 - 3x y", order=2)
```

<!-- out -->
```text
dy_dx:
     2    
    x  - y
    ──────
         2
    x - y 
d2y_dx2:
          ⎛ 3            3    ⎞
    2⋅x⋅y⋅⎝x  - 3⋅x⋅y + y  + 1⎠
    ───────────────────────────
     3      2  2        4    6 
    x  - 3⋅x ⋅y  + 3⋅x⋅y  - y  
```
<!-- /out -->

Euler's theorem on homogeneous functions:

```python
c.euler_homogeneous("x^3 + y^3 + 3x^2 y")
```

<!-- out -->
```text
homogeneous: True
degree: 3
first_order:
       3      2        3
    3⋅x  + 9⋅x ⋅y + 3⋅y 
expected:
       3      2        3
    3⋅x  + 9⋅x ⋅y + 3⋅y 
verified: True
second_order:
       3       2        3
    6⋅x  + 18⋅x ⋅y + 6⋅y 
second_verified: True
```
<!-- /out -->

When sin u is homogeneous:

```python
c.euler_homogeneous("asin((x^2 + y^2)/(x + y))", through="sin").formula
```

<!-- out -->
```text
'x·uₓ + y·uᵧ = tan(u)'
```
<!-- /out -->

Jacobians:

```python
c.jacobian(["r cos theta", "r sin theta"], "r theta").determinant
```

<!-- out -->
```text
r
```
<!-- /out -->

```python
c.jacobian(["x + y", "x y", "x^2 + y^2"][:2], "x y")
```

<!-- out -->
```text
matrix:
    ⎡1  1⎤
    ⎢    ⎥
    ⎣y  x⎦
determinant: x - y
functionally_dependent: False
```
<!-- /out -->

## Maxima and minima

```python
c.extrema("x^3 + y^3 - 3x - 12y + 20").table
```

<!-- out -->
```text
   point   f                   test        nature
────────  ──  ─────────────────────  ────────────
(-1, -2)  38   rt − s² = 72, r = -6       maximum
 (-1, 2)   6  rt − s² = -72, r = -6  saddle point
 (1, -2)  34   rt − s² = -72, r = 6  saddle point
  (1, 2)   2    rt − s² = 72, r = 6       minimum
```
<!-- /out -->

With a constraint (Lagrange multipliers):

```python
c.lagrange_multipliers("x^2 + y^2 + z^2", "x + y + z - 3").table
```

<!-- out -->
```text
    point  λ  f
─────────  ─  ─
(1, 1, 1)  2  3
```
<!-- /out -->

```python
c.lagrange_multipliers("x y z", "x + y + z - 12").max
```

<!-- out -->
```text
(64, (4, 4, 4))
```
<!-- /out -->

## Integrals

```python
c.integral("x^2 e^x"), c.integral("x y", ("y", 0, "x"), ("x", 0, 1))
```

<!-- out -->
```text
((x**2 - 2*x + 2)*exp(x), 1/8)
```
<!-- /out -->

```python
c.improper("1/(1 + x^2)", "-oo", "oo"), c.improper("1/x", 1, "oo").converges
```

<!-- out -->
```text
(value: π
converges: True, False)
```
<!-- /out -->

## Beta and gamma functions

```python
c.beta(2, 3).value, c.gamma("5/2").value, c.wallis(4, 2)
```

<!-- out -->
```text
(1/12, 3*sqrt(pi)/4, pi/32)
```
<!-- /out -->

## Changing the order of integration

The region is split into strips where needed:

```python
r = c.change_order("x y", ("y", "x^2", "2 - x"), ("x", 0, 1))
r.regions, r.value_original, r.agree
```

<!-- out -->
```text
('∫[y=0..1] ∫[x=0..sqrt(y)] + ∫[y=1..2] ∫[x=0..2 - y]', 3/8, True)
```
<!-- /out -->

```python
c.change_order("x", ("y", 0, "4 - x^2"), ("x", -2, 2)).regions
```

<!-- out -->
```text
'∫[y=0..4] ∫[x=-sqrt(4 - y)..sqrt(4 - y)]'
```
<!-- /out -->

## Changing variables

Polar:

```python
c.change_variables("e^(-(x^2+y^2))", ("r", 0, "oo"), ("theta", 0, "pi/2"), to="polar")
```

<!-- out -->
```text
jacobian: r
integrand:
         2
       -r 
    r⋅ℯ   
value:
    π
    ─
    4
```
<!-- /out -->

Spherical (x = r sinθ cosφ, y = r sinθ sinφ, z = r cosθ):

```python
c.change_variables("1", ("r", 0, "a"), ("theta", 0, "pi"), ("phi", 0, "2pi"), to="spherical").value
```

<!-- out -->
```text
4*pi*a**3/3
```
<!-- /out -->

## Applications

```python
c.area(("y", "x^2", "x"), ("x", 0, 1))
```

<!-- out -->
```text
1/6
```
<!-- /out -->

```python
c.area(("r", 0, "a(1 + cos theta)"), ("theta", 0, "2pi"))      # cardioid
```

<!-- out -->
```text
3*pi*a**2/2
```
<!-- /out -->

```python
c.volume(("z", 0, "1 - x - y"), ("y", 0, "1 - x"), ("x", 0, 1))
```

<!-- out -->
```text
1/6
```
<!-- /out -->

```python
c.centroid(("y", 0, "sqrt(a^2 - x^2)"), ("x", "-a", "a")).centroid     # semicircle
```

<!-- out -->
```text
(0, 4*a/(3*pi))
```
<!-- /out -->

```python
c.moment_of_inertia(("y", 0, "b"), ("x", 0, "a"), axis="x", density="rho")
```

<!-- out -->
```text
a*b**3*rho/3
```
<!-- /out -->
