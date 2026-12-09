# 20 · Mathematical methods

**Use it for** the special functions, Green's functions, coordinate systems, nonlinear ODE qualitative analysis, matrix canonical forms and series that physics courses use. (symfn itself covers transforms, PDEs, complex analysis and more.)

## Special functions

Each comes with its ODE residual, orthogonality against the next degree and the recurrence check:

```python
import lovebomb as lb

lb.mathphys.special("hermite", 3)
```

<!-- out -->
```text
f:
       3       
    8⋅x  - 12⋅x
ode_residual: 0
generating_function: 'e^{2xt − t²} = Σ Hₙ(x) tⁿ/n!'
orthogonal_to_next: True
norm_squared: 48⋅√π
recurrence_holds: True
```
<!-- /out -->

```python
lb.mathphys.special("laguerre", 2, 1)
```

<!-- out -->
```text
f:
     2          
    x           
    ── - 3⋅x + 3
    2           
ode_residual: 0
generating_function: 'e^{−xt/(1−t)}/(1 − t)^{m+1} = Σ Lₙᵐ(x) tⁿ'
orthogonal_to_next: True
norm_squared: 3
recurrence_holds: True
```
<!-- /out -->

```python
lb.mathphys.special("chebyshev", 3).f, lb.mathphys.special("spherical_harmonic", 1, 1)
```

<!-- out -->
```text
(4*x**3 - 3*x, Y:
         ⅈ⋅φ        
    -√6⋅ℯ   ⋅sin(θ) 
    ────────────────
          4⋅√π      
normalisation: 1)
```
<!-- /out -->

## Green's functions

```python
lb.mathphys.green_function()
```

<!-- out -->
```text
u1: x
u2: x - 1
pW: 1
G:
    ⎧x⋅(ξ - 1)  for x < ξ
    ⎨                    
    ⎩ξ⋅(x - 1)  otherwise
```
<!-- /out -->

```python
lb.mathphys.green_function(f="1").solution, lb.mathphys.green_function(q="1", interval=(0, "pi/2")).G
```

<!-- out -->
```text
(x*(x - 1)/2, Piecewise((-sin(x)*cos(xi), x < xi), (-sin(xi)*cos(x), True)))
```
<!-- /out -->

## Curvilinear coordinates

```python
lb.mathphys.curvilinear("spherical", scalar="1/r", vector="[r^2, 0, 0]")
```

<!-- out -->
```text
scale_factors: [1, r, r*sin(theta)]
volume_element:
     2       
    r ⋅sin(θ)
grad: [-1/r**2, 0, 0]
laplacian: 0
div: 4⋅r
curl: [0, 0, 0]
```
<!-- /out -->

```python
lb.mathphys.curvilinear("cylindrical", scalar="rho^2 cos(phi)")
```

<!-- out -->
```text
scale_factors: [1, rho, 1]
volume_element: ρ
grad: [2*rho*cos(phi), -rho*sin(phi), 0]
laplacian: 3⋅cos(φ)
```
<!-- /out -->

## Picard iteration

```python
lb.mathphys.picard("x + y", 0, 1, 3)
```

<!-- out -->
```text
iterates:
    k                        y_k(x)
    ─  ────────────────────────────
    0                             1
    1                 x^2/2 + x + 1
    2           x^3/6 + x^2 + x + 1
    3  x^4/24 + x^3/3 + x^2 + x + 1
last:
     4    3             
    x    x     2        
    ── + ── + x  + x + 1
    24   3              
```
<!-- /out -->

## Phase planes

```python
lb.mathphys.phase_plane("x(3 - x - 2y)", "y(2 - x - y)", plot=True, window=(0, 3.5))
```

<!-- out -->
```text
jacobian:
    ⎡-2⋅x - 2⋅y + 3      -2⋅x    ⎤
    ⎢                            ⎥
    ⎣      -y        -x - 2⋅y + 2⎦
equilibria:
     point                   eigenvalues               type
    ──────  ────────────────────────────  ─────────────────
    (0, 0)                        [3, 2]      unstable node
    (0, 2)                      [-1, -2]        stable node
    (1, 1)  [-sqrt(2) - 1, -1 + sqrt(2)]  saddle (unstable)
    (3, 0)                      [-1, -3]        stable node
```

![plot](images/20-Mathematical-methods-1.png)
<!-- /out -->

```python
lb.mathphys.phase_plane("y", "-sin(x)")
```

<!-- out -->
```text
jacobian:
    ⎡   0     1⎤
    ⎢          ⎥
    ⎣-cos(x)  0⎦
equilibria:
      point  eigenvalues                               type
    ───────  ───────────  ─────────────────────────────────
     (0, 0)      [-I, I]  centre (linear: neutrally stable)
    (pi, 0)      [-1, 1]                  saddle (unstable)
```
<!-- /out -->

## Jordan form and matrix functions

```python
lb.mathphys.jordan("[[2,1,0],[0,2,0],[0,0,3]]", func="exp(t x)")
```

<!-- out -->
```text
P:
    ⎡1  0  0⎤
    ⎢       ⎥
    ⎢0  1  0⎥
    ⎢       ⎥
    ⎣0  0  1⎦
J:
    ⎡2  1  0⎤
    ⎢       ⎥
    ⎢0  2  0⎥
    ⎢       ⎥
    ⎣0  0  3⎦
characteristic:
                   2
    (λ - 3)⋅(λ - 2) 
check: True
blocks: [(2, 2), (3, 1)]
minimal_polynomial:
                   2
    (λ - 3)⋅(λ - 2) 
f_of_A:
    ⎡ 2⋅t     2⋅t      ⎤
    ⎢ℯ     t⋅ℯ      0  ⎥
    ⎢                  ⎥
    ⎢        2⋅t       ⎥
    ⎢ 0     ℯ       0  ⎥
    ⎢                  ⎥
    ⎢               3⋅t⎥
    ⎣ 0      0     ℯ   ⎦
```
<!-- /out -->

## Series

```python
lb.mathphys.series_test("1/n^2"), lb.mathphys.series_test("n!/n^n").ratio_limit, lb.mathphys.power_series_radius("1/n!")
```

<!-- out -->
```text
(term:
    1 
    ──
     2
    n 
nth_term_limit: 0
ratio_limit: 1
root_limit: 1
convergent: True
sum:
     2
    π 
    ──
    6 , exp(-1), R: ∞)
```
<!-- /out -->

## Tensors

```python
lb.mathphys.levi_civita_identity(), lb.mathphys.rotation("x")
```

<!-- out -->
```text
(identity: 'ε_ijk ε_imn = δ_jm δ_kn − δ_jn δ_km'
verified: True, R:
    ⎡1    0        0   ⎤
    ⎢                  ⎥
    ⎢0  cos(θ)  -sin(θ)⎥
    ⎢                  ⎥
    ⎣0  sin(θ)  cos(θ) ⎦
orthogonal: True
det: 1)
```
<!-- /out -->
