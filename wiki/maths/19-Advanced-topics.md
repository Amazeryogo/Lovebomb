# 19 · Advanced topics

Everything is in `lb.advanced`.

**Use this for** the calculus of variations (Euler–Lagrange, Beltrami, isoperimetric problems), tensor analysis (metrics, Christoffel symbols, geodesics, curvature, transforming components), finite elements and Galerkin's method, Legendre and Bessel functions, and Sturm–Liouville eigenvalue problems.

## Calculus of variations

The shortest path between two points:

```python
import lovebomb as lb
A = lb.advanced

r = A.euler_lagrange("sqrt(1 + y'^2)", bcs="y(0)=0, y(1)=1")
r.euler_lagrange_equation, r.extremal
```

<!-- out -->
```text
(Eq(-Derivative(y(x), (x, 2))/(Derivative(y(x), x)**2 + 1)**(3/2), 0), y(x) = x)
```
<!-- /out -->

A functional with an explicit x:

```python
A.euler_lagrange("y'^2 - y^2 + 2 x y", bcs="y(0)=0, y(pi/2)=0").extremal
```

<!-- out -->
```text
           π⋅sin(x)
y(x) = x - ────────
              2    
```
<!-- /out -->

When F has no explicit x, the Beltrami first integral is given too (the minimal surface of revolution):

```python
A.euler_lagrange("y sqrt(1 + y'^2)").beltrami_first_integral
```

<!-- out -->
```text
Eq(y(x)/sqrt(Derivative(y(x), x)**2 + 1), C)
```
<!-- /out -->

Isoperimetric: extremise ∫y′² dx with ∫y dx fixed (a multiplier λ appears):

```python
A.euler_lagrange("y'^2", constraint="y", bcs="y(0)=0, y(1)=0").extremal
```

<!-- out -->
```text
          2      
       λ⋅x    λ⋅x
y(x) = ──── - ───
        4      4 
```
<!-- /out -->

## Tensor analysis

Plane polar coordinates:

```python
m = A.Metric("1 0; 0 r^2", "r theta")
m.line_element(), m.christoffel(), m.ricci_scalar()
```

<!-- out -->
```text
(Eq(ds**2, dr**2 + dtheta**2*r**2), {'Γ^r_thetatheta': -r, 'Γ^theta_rtheta': 1/r}, 0)
```
<!-- /out -->

```python
m.geodesic_equations()
```

<!-- out -->
```text
[Eq(-r(s)*Derivative(theta(s), s)**2 + Derivative(r(s), (s, 2)), 0), Eq(Derivative(theta(s), (s, 2)) + 2*Derivative(r(s), s)*Derivative(theta(s), s)/r(s), 0)]
```
<!-- /out -->

The sphere, from its embedding in ℝ³:

```python
s = A.metric_from_embedding(["a sin(theta) cos(phi)", "a sin(theta) sin(phi)", "a cos(theta)"], "theta phi")
s.g, s.christoffel(), s.ricci_scalar()
```

<!-- out -->
```text
(Matrix([
[a**2,                  0],
[   0, a**2*sin(theta)**2]]), {'Γ^theta_phiphi': -sin(2*theta)/2, 'Γ^phi_thetaphi': 1/tan(theta)}, 2/a**2)
```
<!-- /out -->

```python
s.riemann()
```

<!-- out -->
```text
{'R^theta_phithetaphi': sin(theta)**2, 'R^phi_thetathetaphi': -1}
```
<!-- /out -->

Christoffel symbols of the first kind:

```python
s.christoffel(kind=1)
```

<!-- out -->
```text
{'[thetaphi, phi]': a**2*sin(2*theta)/2, '[phiphi, theta]': -a**2*sin(2*theta)/2}
```
<!-- /out -->

Transforming a contravariant vector from polar (r, θ) to Cartesian (x, y):

```python
m.transform_vector(["1", "0"], "x y", ["sqrt(x^2 + y^2)", "atan2(y, x)"])
```

<!-- out -->
```text
[x/sqrt(x**2 + y**2), y/sqrt(x**2 + y**2)]
```
<!-- /out -->

## Finite elements (1-D)

Solve −u″ = 1 on [0, 1] with u(0) = u(1) = 0 using 4 linear elements:

```python
f = A.fem_1d(p="1", q="0", f="1", domain=(0, 1), bc=(0, 0), elements=4)
f.table
```

<!-- out -->
```text
node     x  u (FEM)  u (exact)
────  ────  ───────  ─────────
   0     0        0          0
   1  0.25  0.09375    0.09375
   2   0.5    0.125      0.125
   3  0.75  0.09375    0.09375
   4     1        0          0
```
<!-- /out -->

```python
f.stiffness, f.load
```

<!-- out -->
```text
(Matrix([
[ 4, -4,  0,  0,  0],
[-4,  8, -4,  0,  0],
[ 0, -4,  8, -4,  0],
[ 0,  0, -4,  8, -4],
[ 0,  0,  0, -4,  4]]), [1/8, 1/4, 1/4, 1/4, 1/8])
```
<!-- /out -->

With a reaction term, −u″ + u = x:

```python
A.fem_1d(p="1", q="1", f="x", elements=4).table
```

<!-- out -->
```text
node     x    u (FEM)  u (exact)
────  ────  ─────────  ─────────
   0     0          0          0
   1  0.25  0.0352125  0.0350476
   2   0.5  0.0568595  0.0565906
   3  0.75  0.0505186  0.0502758
   4     1          0          0
```
<!-- /out -->

## Galerkin's method

Approximate y″ + y + x = 0 with y(0) = y(1) = 0, using trial functions that already satisfy the boundary conditions:

```python
A.galerkin("y'' + y + x = 0", ["x(1 - x)", "x^2 (1 - x)"])
```

<!-- out -->
```text
coefficients: {'c1': 71/369, 'c2': 7/41}
approximation:
      ⎛      2           ⎞
    x⋅⎝- 63⋅x  - 8⋅x + 71⎠
    ──────────────────────
             369          
exact:
         sin(x)
    -x + ──────
         sin(1)
at_midpoint: (0.06944444444444445, 0.06974696366227456)
```
<!-- /out -->

## Legendre polynomials

```python
A.legendre(3)
```

<!-- out -->
```text
polynomial:
       3      
    5⋅x    3⋅x
    ──── - ───
     2      2 
rodrigues_matches: True
norm: 0.285714  (= 2/7)
ode: (1 − x²)y'' − 2xy' + 12y = 0
```
<!-- /out -->

```python
A.legendre_series("|x|", 5)
```

<!-- out -->
```text
coefficients: [0.5, 0, 0.625, 0, -0.1875]
series:
    P₀   5⋅P₂   3⋅P₄
    ── + ──── - ────
    2     8      16 
polynomial:
           4        2      
      105⋅x    105⋅x    15 
    - ────── + ────── + ───
       128       64     128
```
<!-- /out -->

## Bessel functions

```python
A.bessel(0, terms=4).series
```

<!-- out -->
```text
-x**6/2304 + x**4/64 - x**2/4 + 1
```
<!-- /out -->

```python
A.bessel("1/2").closed_form
```

<!-- out -->
```text
sqrt(2)*sin(x)/(sqrt(pi)*sqrt(x))
```
<!-- /out -->

## Sturm–Liouville problems

−y″ = λy with y(0) = y(π) = 0 has λₙ = n²:

```python
sl = A.sturm_liouville(interval=(0, "pi"), modes=4)
sl.table
```

<!-- out -->
```text
n  λₙ (numerical)
─  ──────────────
1        0.999998
2         3.99996
3         8.99982
4         15.9994
```
<!-- /out -->

```python
sl.plot()
```

<!-- out -->
![plot](images/19-Advanced-topics-1.png)
<!-- /out -->

A Cauchy–Euler problem, −(x y′)′ = λ y / x on [1, e], has λₙ = (nπ)²:

```python
A.sturm_liouville(p="x", q="0", w="1/x", interval=(1, "e"), modes=3).eigenvalues
```

<!-- out -->
```text
[9.869581527972837, 39.47798187750106, 88.82416834491362]
```
<!-- /out -->
