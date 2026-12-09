# 04 · Partial differential equations

**Use this for** classifying second-order PDEs, separable solutions of the heat, wave and Laplace equations, numerical solutions you can see, forming PDEs by eliminating constants or functions, and first-order PDEs by Lagrange's and Charpit's methods.

## Writing PDEs

Subscript, Leibniz and ∂ notations all work. The time variable t goes last:

```python
import symfn as sf

heat = sf.parse("u_t = k u_xx")
wave = sf.parse("∂²u/∂t² = c² ∂²u/∂x²")
lap  = sf.parse("u_xx + u_yy = 0")
heat, wave.vars, lap.vars
```

<!-- out -->
```text
(                 2          
∂               ∂           
──(u(x, t)) = k⋅───(u(x, t))
∂t                2         
                ∂x          , (x, t), (x, y))
```
<!-- /out -->

## Classification (B² − 4AC)

```python
heat.type, wave.type, lap.type
```

<!-- out -->
```text
('parabolic', 'hyperbolic', 'elliptic')
```
<!-- /out -->

## Separation of variables

The separation constant is −λ², which gives the textbook forms:

```python
heat.solution()
```

<!-- out -->
```text
                                           2  
                                       -k⋅λ ⋅t
u(x, t) = (C₁⋅sin(λ⋅x) + C₂⋅cos(λ⋅x))⋅ℯ       
  [separable solutions (product form); λ is the separation constant. Superpose over λ and fit boundary conditions for a specific solution]
```
<!-- /out -->

```python
wave.solution()
```

<!-- out -->
```text
u(x, t) = (C₁⋅sin(λ⋅x) + C₂⋅cos(λ⋅x))⋅(C₃⋅sin(c⋅λ⋅t) + C₄⋅cos(c⋅λ⋅t))
  [separable solutions (product form); λ is the separation constant. Superpose over λ and fit boundary conditions for a specific solution]
```
<!-- /out -->

```python
lap.solution()
```

<!-- out -->
```text
                                      ⎛    -λ⋅y       λ⋅y⎞
u(x, y) = (C₁⋅sin(λ⋅x) + C₂⋅cos(λ⋅x))⋅⎝C₃⋅ℯ     + C₄⋅ℯ   ⎠
  [separable solutions (product form); λ is the separation constant. Superpose over λ and fit boundary conditions for a specific solution]
```
<!-- /out -->

First-order linear PDEs go to SymPy's general solver (F is an arbitrary function):

```python
sf.parse("u_t + c u_x = 0").solution()
```

<!-- out -->
```text
u(x, t) = F(-c⋅t + x)
  [general solution; F is an arbitrary function]
```
<!-- /out -->

A member of a separable family can be plotted by giving its constants:

```python
heat.solution().plot([0, 1], [0, 0.5], C1=1, C2=0, lamda="pi", k=0.1)
```

<!-- out -->
![plot](images/04-PDEs-1.png)
<!-- /out -->

## Numerical solutions (method of lines)

Give an initial condition and ranges (space first, then time). The ends are held at their initial values unless you say otherwise:

```python
heat.plot("sin(pi x) + 0.5 sin(3 pi x)", [0, 1], [0, 0.3], k=0.1)
```

<!-- out -->
![plot](images/04-PDEs-2.png)
<!-- /out -->

Other views: `kind="heatmap"` or `kind="lines"` (snapshots in time):

```python
wave.plot("exp(-200(x - 0.5)^2)", [0, 1], [0, 1], c=1, kind="heatmap")
```

<!-- out -->
![plot](images/04-PDEs-3.png)
<!-- /out -->

Boundary conditions: `(left, right)` values or expressions in t, `"periodic"`, or `"neumann"` (insulated ends):

```python
heat.plot("x", [0, 1], [0, 0.5], k=0.1, bc=("0", "sin(10 t)"), kind="lines")
```

<!-- out -->
![plot](images/04-PDEs-4.png)
<!-- /out -->

```python
burgers = sf.parse("u_t + u u_x = nu u_xx")
burgers.plot("sin(2 pi x)", [0, 1], [0, 0.4], nu=0.01, bc="periodic", kind="lines")
```

<!-- out -->
![plot](images/04-PDEs-5.png)
<!-- /out -->

The numbers themselves:

```python
x, t, U = heat.solve_numeric("sin(pi x)", x=(0, 1), t=(0, 0.5), k=0.1, nx=11, nt=3)
U.round(4)
```

<!-- out -->
```text
array([[0.    , 0.309 , 0.5878, 0.809 , 0.9511, 1.    , 0.9511, 0.809 ,
        0.5878, 0.309 , 0.    ],
       [0.    , 0.2419, 0.4602, 0.6334, 0.7446, 0.7829, 0.7446, 0.6334,
        0.4602, 0.2419, 0.    ],
       [0.    , 0.1894, 0.3603, 0.4959, 0.583 , 0.613 , 0.583 , 0.4959,
        0.3603, 0.1894, 0.    ]])
```
<!-- /out -->

## Forming PDEs (eliminating constants or functions)

Notation: p = z_x, q = z_y, r = z_xx, s = z_xy, t = z_yy.

```python
P = sf.pde_tools
P.form_pde("z = (x - a)^2 + (y - b)^2").pde
```

<!-- out -->
```text
Eq(z, p**2/4 + q**2/4)
```
<!-- /out -->

```python
P.form_pde("z = a x + b y + a b").pde
```

<!-- out -->
```text
Eq(z, p*q + p*x + q*y)
```
<!-- /out -->

```python
P.form_pde("z = f(x^2 - y^2)").pde
```

<!-- out -->
```text
Eq(p*y + q*x, 0)
```
<!-- /out -->

```python
P.form_pde("z = f(x + a y) + g(x - a y)").pde
```

<!-- out -->
```text
Eq(a**2*r - t, 0)
```
<!-- /out -->

```python
P.form_pde("z = y f(x) + x g(y)").pde
```

<!-- out -->
```text
Eq(z, p*x + q*y - s*x*y)
```
<!-- /out -->

```python
P.form_pde("f(x^2 + y^2, z - x y) = 0")
```

<!-- out -->
```text
pde:
                   2    2
    p⋅y - q⋅x = - x  + y 
order: 1
P: 2⋅y
Q: -2⋅x
R:
         2      2
    - 2⋅x  + 2⋅y 
notation: 'p = ∂z/∂x, q = ∂z/∂y, r = ∂²z/∂x², s = ∂²z/∂x∂y, t = ∂²z/∂y²'
```
<!-- /out -->

## Lagrange's linear equation Pp + Qq = R

```python
P.lagrange("y z", "z x", "x y")
```

<!-- out -->
```text
auxiliary: 'dx/(y*z) = dy/(x*z) = dz/(x*y)'
integrals: [Eq(-x**2 + y**2, c1), Eq(-x**2 + z**2, c2)]
general_solution: 'φ(-x**2 + y**2, -x**2 + z**2) = 0'
```
<!-- /out -->

```python
P.lagrange("y - z", "z - x", "x - y")
```

<!-- out -->
```text
auxiliary: 'dx/(y - z) = dy/(-x + z) = dz/(x - y)'
integrals: [Eq(x + y + z, c1), Eq(x**2 + y**2 + z**2, c2)]
general_solution: 'φ(x + y + z, x**2 + y**2 + z**2) = 0'
```
<!-- /out -->

```python
P.lagrange("x (y - z)", "y (z - x)", "z (x - y)").general_solution
```

<!-- out -->
```text
'φ(x + y + z, x*y*z) = 0'
```
<!-- /out -->

## Charpit's method (non-linear first order)

The standard forms are recognised and solved; the auxiliary equations are always given:

```python
P.charpit("p q = 1")
```

<!-- out -->
```text
charpit_equations: 'dp/(0) = dq/(0) = dz/(-2*p*q) = dx/(-q) = dy/(-p)'
form: 'I: f(p, q) = 0'
complete_integral: [Eq(z, a*x + c + y/a)]
```
<!-- /out -->

```python
P.charpit("z = p x + q y + p q")
```

<!-- out -->
```text
charpit_equations: 'dp/(0) = dq/(0) = dz/(p*(q + x) + q*(p + y)) = dx/(q + x) = dy/(p + y)'
form: 'IV (Clairaut)'
complete_integral: z = a⋅b + a⋅x + b⋅y
```
<!-- /out -->

```python
P.charpit("p - x^2 = q + y^2").complete_integral
```

<!-- out -->
```text
Eq(z, a*x + a*y + b + x**3/3 - y**3/3)
```
<!-- /out -->

```python
P.charpit("z^2 (p^2 + q^2 + 1) = 1").complete_integral
```

<!-- out -->
```text
Eq(z**2, -(C1**2 + 2*C1*(a*y + x) - a**2 + (a*y + x)**2 - 1)/(a**2 + 1))
```
<!-- /out -->
