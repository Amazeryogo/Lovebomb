# 14 · Classical mechanics

**Use it for** analytical mechanics: Lagrangians written with primes, Hamiltonians, Poisson brackets, orbits and small oscillations.

## Lagrangian mechanics

```python
import lovebomb as lb

lb.classical.lagrangian("m/2 (r'^2 + r^2 theta'^2) + k/r", "r theta")
```

<!-- out -->
```text
L:
             ⎛                2             2⎞
             ⎜ 2    ⎛d       ⎞    ⎛d       ⎞ ⎟
           m⋅⎜r (t)⋅⎜──(θ(t))⎟  + ⎜──(r(t))⎟ ⎟
     k       ⎝      ⎝dt      ⎠    ⎝dt      ⎠ ⎠
    ──── + ───────────────────────────────────
    r(t)                    2                 
equations: [Eq(k/r(t)**2 - m*r(t)*Derivative(theta(t), t)**2 + m*Derivative(r(t), (t, 2)), 0), Eq(m*(r(t)*Derivative(theta(t), (t, 2)) + 2*Derivative(r(t), t)*Derivative(theta(t), t))*r(t), 0)]
momenta:
    p_r:
          d       
        m⋅──(r(t))
          dt      
    p_theta:
           2    d       
        m⋅r (t)⋅──(θ(t))
                dt      
cyclic: ['theta']
conserved: ['p_theta', 'energy function h = Σ q′ ∂L/∂q′ − L']
energy_function:
           ⎛                2             2⎞     
           ⎜ 2    ⎛d       ⎞    ⎛d       ⎞ ⎟     
         m⋅⎜r (t)⋅⎜──(θ(t))⎟  + ⎜──(r(t))⎟ ⎟⋅r(t)
           ⎝      ⎝dt      ⎠    ⎝dt      ⎠ ⎠     
    -k + ────────────────────────────────────────
                            2                    
    ─────────────────────────────────────────────
                        r(t)                     
```
<!-- /out -->

## Hamiltonian mechanics

```python
lb.classical.hamiltonian("m/2 (r'^2 + r^2 theta'^2) + k/r", "r theta")
```

<!-- out -->
```text
H:
            2         2
      k   pᵣ    pₜₕₑₜₐ 
    - ─ + ─── + ───────
      r   2⋅m        2 
                2⋅m⋅r  
equations: [Eq(r', p_r/m), Eq(p_r', -k/r**2 + p_theta**2/(m*r**3)), Eq(theta', p_theta/(m*r**2)), Eq(p_theta', 0)]
```
<!-- /out -->

```python
lb.classical.poisson_bracket("x p_y - y p_x", "y p_z - z p_y", "x y z")
```

<!-- out -->
```text
p_x*z - p_z*x
```
<!-- /out -->

## Calculus of variations

```python
lb.classical.variational("sqrt(1 + y'^2)", bcs="y(0)=0, y(1)=1")
```

<!-- out -->
```text
lagrangian:
         _________________
        ╱           2     
       ╱  ⎛d       ⎞      
      ╱   ⎜──(y(x))⎟  + 1 
    ╲╱    ⎝dx      ⎠      
euler_lagrange_equation:
          2                 
         d                  
        -───(y(x))          
           2                
         dx                 
    ──────────────────── = 0
                     3/2    
    ⎛          2    ⎞       
    ⎜⎛d       ⎞     ⎟       
    ⎜⎜──(y(x))⎟  + 1⎟       
    ⎝⎝dx      ⎠     ⎠       
beltrami_first_integral:
              1               
    ────────────────────── = C
         _________________    
        ╱           2         
       ╱  ⎛d       ⎞          
      ╱   ⎜──(y(x))⎟  + 1     
    ╲╱    ⎝dx      ⎠          
```
<!-- /out -->

## Central forces

```python
lb.classical.central_force("-k/r")
```

<!-- out -->
```text
V_eff:
             2  
      k     l   
    - ─ + ──────
      r        2
          2⋅m⋅r 
circular_radius: [l**2/(k*m)]
stable: True
radial_frequency:
     2  
    k ⋅m
    ────
      3 
     l  
binet: "u'' + u = k*m/l**2"
```
<!-- /out -->

```python
lb.classical.kepler(a="1.496e11", M="1.989e30", e=0.0167), lb.classical.orbit_from_energy("-1/4", 1, 1, 1)
```

<!-- out -->
```text
(T: 31554200
r_peri: 1.47102e+11
r_apo: 1.52098e+11
v_peri: 30290.6
v_apo: 29295.5, e:
    √2
    ──
    2 
p: 1
orbit: 'ellipse')
```
<!-- /out -->

## Small oscillations

From a Lagrangian (expanded about equilibrium):

```python
lb.classical.normal_modes(L="m/2 (x1'^2 + x2'^2) - k/2 (x1^2 + (x2-x1)^2 + x2^2)", coords="x1 x2")
```

<!-- out -->
```text
T:
    ⎡m  0⎤
    ⎢    ⎥
    ⎣0  m⎦
V:
    ⎡2⋅k  -k ⎤
    ⎢        ⎥
    ⎣-k   2⋅k⎦
characteristic: (k - m⋅ω²)⋅(3⋅k - m⋅ω²) = 0
modes:
                          ω    shape
    ───────────────────────  ───────
            sqrt(k)/sqrt(m)   [1, 1]
    sqrt(3)*sqrt(k)/sqrt(m)  [1, -1]
```
<!-- /out -->

```python
lb.classical.coupled_pendulums()
```

<!-- out -->
```text
T:
    ⎡ 2        ⎤
    ⎢l ⋅m   0  ⎥
    ⎢          ⎥
    ⎢       2  ⎥
    ⎣ 0    l ⋅m⎦
V:
    ⎡           2         2    ⎤
    ⎢g⋅l⋅m + k⋅l      -k⋅l     ⎥
    ⎢                          ⎥
    ⎢       2                 2⎥
    ⎣   -k⋅l       g⋅l⋅m + k⋅l ⎦
characteristic:
     2                                        
    l ⋅m⋅(g - l⋅ω²)⋅(g⋅m + 2⋅k⋅l - l⋅m⋅ω²) = 0
modes:
                    ω    shape
    ─────────────────  ───────
      sqrt(g)/sqrt(l)   [1, 1]
    sqrt(g/l + 2*k/m)  [1, -1]
```
<!-- /out -->

## Rigid bodies and rotating frames

```python
lb.classical.inertia_tensor([(1, (1, 0, 0)), (1, (0, 1, 0)), (2, (1, 1, 0))])
```

<!-- out -->
```text
I:
    ⎡3   -2  0⎤
    ⎢         ⎥
    ⎢-2  3   0⎥
    ⎢         ⎥
    ⎣0   0   6⎦
principal:
    moment        axis
    ──────  ──────────
         1   [1, 1, 0]
         5  [-1, 1, 0]
         6   [0, 0, 1]
```
<!-- /out -->

```python
lb.classical.rotating_frame((0, 0, "Omega"), ("x", "y", 0), ("v_x", "v_y", 0), "m"), lb.classical.foucault(45)
```

<!-- out -->
```text
(coriolis: [2*Omega*m*v_y, -2*Omega*m*v_x, 0]
centrifugal: [Omega**2*m*x, Omega**2*m*y, 0], rate_rad_s: 5.1563e-05
period_hours: 33.8485)
```
<!-- /out -->

## Scattering and rockets

```python
lb.classical.rutherford(2, 79, 5, theta=60), lb.classical.rocket(3000, 500, 100)
```

<!-- out -->
```text
(closest_approach_headon: 4.55029e-14
b: 3.94066e-14
dsigma_dOmega: 2.07051e-27, delta_v: 4828.31)
```
<!-- /out -->
