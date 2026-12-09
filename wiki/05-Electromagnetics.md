# 05 · Electromagnetics

**Use it for** electrostatics and magnetostatics, Maxwell's equations, waves, transmission lines and waveguides.

## Point charges and continuous distributions

```python
import lovebomb as lb

lb.em.point_charges([("1n", (0, 0, 0)), ("-2n", (1, 0, 0))], (0, 1, 0))
```

<!-- out -->
```text
E: [6.35516, 2.63239, 0.0]
E_magnitude: 6.87877
V: -3.72277
```
<!-- /out -->

Continuous distributions are integrated symbolically:

```python
lb.em.charge_distribution("ring")
```

<!-- out -->
```text
E_z:
          a⋅λ⋅z      
    ─────────────────
                  3/2
         ⎛ 2    2⎞   
    2⋅ε₀⋅⎝a  + z ⎠   
in_terms_of_Q:
            Q⋅z        
    ───────────────────
                    3/2
           ⎛ 2    2⎞   
    4⋅π⋅ε₀⋅⎝a  + z ⎠   
max_at: [sqrt(2)*a/2]
```
<!-- /out -->

```python
lb.em.charge_distribution("disk")
```

<!-- out -->
```text
E_z:
            ρₛ⋅z           ρₛ 
    - ───────────────── + ────
              _________   2⋅ε₀
             ╱  2    2        
      2⋅ε₀⋅╲╱  a  + z         
a_to_infinity:
     ρₛ 
    ────
    2⋅ε₀
```
<!-- /out -->

## Gauss, potentials, Maxwell

```python
lb.em.gauss_law("[x^2, y^2, z^2]", ("box", (0, 1), (0, 1), (0, 1)))
```

<!-- out -->
```text
divergence: 2⋅x + 2⋅y + 2⋅z
volume_integral: 3
surface_integral: 3
faces: [1, 0, 1, 0, 1, 0]
verified: True
rho_v: 2⋅x + 2⋅y + 2⋅z
```
<!-- /out -->

```python
lb.em.potential_field("x^2 - y^2")
```

<!-- out -->
```text
E: [-2*x, 2*y, 0]
laplacian: 0
rho_over_eps0: 0
satisfies_laplace: True
```
<!-- /out -->

`maxwell_check` substitutes the fields into the curl equations (symfn's `curl`) and solves for what makes them hold:

```python
lb.em.maxwell_check(E="[0, E0 cos(w t - k z), 0]", H="[-H0 cos(w t - k z), 0, 0]")
```

<!-- out -->
```text
div_E: 0
div_H: 0
faraday_residual: [(E0*k - H0*mu*w)*sin(k*z - t*w), 0, 0]
ampere_residual: [0, (-E0*epsilon*w + H0*k)*sin(k*z - t*w), 0]
conditions: [{H0: E0*sqrt(epsilon)/sqrt(mu), k: sqrt(epsilon)*sqrt(mu)*w}]
satisfied: False
```
<!-- /out -->

```python
lb.em.poynting("[0, E0 cos(w t - k z), 0]", "[-H0 cos(w t - k z), 0, 0]")
```

<!-- out -->
```text
S: [0, 0, E0*H0*cos(k*z - t*w)**2]
```
<!-- /out -->

## Capacitance, inductance, Biot–Savart, Faraday

```python
lb.em.capacitance("coaxial", eps_r=2.25, a="0.5m", b="1.75m", L=1), lb.em.inductance("solenoid", N=500, A="1e-4", l=0.2)
```

<!-- out -->
```text
(C: 9.99176e-11, L: 0.00015708)
```
<!-- /out -->

```python
lb.em.loop_axis_derivation().B
```

<!-- out -->
```text
Matrix([
[                                   0],
[                                   0],
[I*a**2*mu_0/(2*(a**2 + z**2)**(3/2))]])
```
<!-- /out -->

```python
lb.em.faraday("0.5 sin(100 pi t)", N=100)
```

<!-- out -->
```text
emf: -5000.0⋅π⋅cos(100⋅π⋅t)
```
<!-- /out -->

```python
lb.em.magnetic_circuit([("iron", 0.5, "4e-4", 2000), ("gap", "1m", "4e-4", 1)], N=500, I=2)
```

<!-- out -->
```text
reluctances:
    segment  R (A-t/Wb)
    ───────  ──────────
       iron      497359
        gap     1989440
R_total: 2486800
MMF: 1000
flux: 0.000402124
```
<!-- /out -->

## Plane waves and reflection

```python
lb.em.plane_wave("1M", sigma=5.8e7)
```

<!-- out -->
```text
alpha: 15131.9
beta: 15131.9
eta: (0.000260895+0.000260895j)
eta_polar: '0.000369∠45°'
v_p: 415.227
wavelength: 0.000415227
loss_tangent: 1.04256e+12
medium: 'good conductor'
skin_depth: 6.60855e-05
attenuation_dB_per_m: 131436
```
<!-- /out -->

```python
lb.em.reflection(n1=1, n2=1.5, theta_i=30), lb.em.reflection(eta1=377, eta2="377/2")
```

<!-- out -->
```text
(theta_t_deg: 19.4712
Gamma: -0.240408
R: 0.0577961
brewster_deg: 56.3099, Gamma: -0.333333
tau: 0.666667
SWR: 2
R: 0.111111
T: 0.888889)
```
<!-- /out -->

## Transmission lines

```python
lb.em.line_parameters(R=0.1, L="0.25u", G=0, C="100p", f="10M")
```

<!-- out -->
```text
Z0: (50.0003-0.159154j)
Z0_polar: '50∠-0.1824°'
alpha: 0.000999995
beta: 0.314161
v_p: 199999000
wavelength: 19.9999
distortionless: False
```
<!-- /out -->

```python
lb.em.transmission_line(50, "100+50j", length="0.125λ", wavelength=1)
```

<!-- out -->
```text
Gamma_L: (0.4+0.2j)
Gamma_polar: '0.4472∠26.57°'
VSWR: 2.61803
return_loss_dB: 6.9897
mismatch_loss_dB: 0.9691
d_Vmax: 0.0368959
d_Vmin: 0.286896
Z_in: (50-50j)
Z_in_polar: '70.71∠-45°'
```
<!-- /out -->

```python
lb.em.single_stub(50, "100+50j")
```

<!-- out -->
```text
y_L: (0.4-0.2j)
solutions:
        d/λ    y(d)  stub b    ℓ/λ
    ───────  ──────  ──────  ─────
    0.19879  (1+1j)      -1  0.125
      0.375  (1-1j)       1  0.375
stub: 'short-circuited'
```
<!-- /out -->

```python
lb.em.smith("100+50j", 50)
```

<!-- out -->
![plot](images/05-Electromagnetics-1.png)
<!-- /out -->

## Waveguides

```python
lb.em.waveguide(0.02286, 0.01016, f="10G")
```

<!-- out -->
```text
modes:
    mode          f_c           propagates        β        λ_g          v_p          v_g      Z_w
    ────  ───────────  ───────────────────  ───────  ─────────  ───────────  ───────────  ───────
    TE10  6.55714e+09                  yes  158.238  0.0397071  3.97071e+08  2.26346e+08  498.974
    TE20  1.31143e+10  no (α = 177.8 Np/m)                                                       
    TE01  1.47536e+10  no (α = 227.3 Np/m)                                                       
    TE11  1.61451e+10  no (α = 265.7 Np/m)                                                       
    TM11  1.61451e+10  no (α = 265.7 Np/m)                                                       
    TE30  1.96714e+10    no (α = 355 Np/m)                                                       
dominant: 'TE10'
single_mode_band: (6557140000.0, 13114300000.0)
```
<!-- /out -->

```python
lb.em.cavity(0.02286, 0.01016, 0.03), lb.em.circular_waveguide("1c")
```

<!-- out -->
```text
(f: 8243880000, fc_TE11: 8785000000
fc_TM01: 1.14746e+10)
```
<!-- /out -->

## Images, multipoles, Laplace in spherical coordinates

```python
lb.em.image_charge("1n", 0.1, "sphere", R=0.05)
```

<!-- out -->
```text
image_charge: -5e-10
image_position: 0.025
force: -7.98893e-07
induced_charge: -5e-10
```
<!-- /out -->

```python
lb.em.multipole([("q", (0, 0, "d")), ("-q", (0, 0, "-d"))])
```

<!-- out -->
```text
monopole: 0
dipole: [0, 0, 2*d*q]
quadrupole:
    ⎡0  0  0⎤
    ⎢       ⎥
    ⎢0  0  0⎥
    ⎢       ⎥
    ⎣0  0  0⎦
far_potential: 'V ≈ kQ/r + k p·r̂/r² + (k/2) Σ Qᵢⱼ r̂ᵢ r̂ⱼ / r³'
```
<!-- /out -->

```python
lb.em.sphere_potential("x", terms=3)
```

<!-- out -->
```text
coefficients:
    l  c_l
    ─  ───
    1    1
V:
    r⋅cos(θ)
    ────────
       R    
legendre:
    coefficients: [0, 1, 0]
    series: P₁
    polynomial: x
```
<!-- /out -->
