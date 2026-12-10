# 19 · Special and general relativity

**Use it for** Lorentz kinematics and dynamics, curvature from a metric, black holes and simple cosmology.

## Special relativity

```python
import lovebomb as lb

lb.relativity.gamma(beta=0.8), lb.relativity.lorentz("t", "x", "v", units="symbolic")
```

<!-- out -->
```text
(beta: 0.8
gamma: 1.66667
rapidity: 1.09861, t_prime:
       2          
      c ⋅t - v⋅x  
    ──────────────
         _________
        ╱  2    2 
    c⋅╲╱  c  - v  
x_prime:
    c⋅(-t⋅v + x)
    ────────────
       _________
      ╱  2    2 
    ╲╱  c  - v  
interval:
     2  2    2
    c ⋅t  - x )
```
<!-- /out -->

```python
lb.relativity.boost_matrix()
```

<!-- out -->
```text
Lambda:
    ⎡     1           -β           ⎤
    ⎢───────────  ───────────  0  0⎥
    ⎢   ________     ________      ⎥
    ⎢  ╱      2     ╱      2       ⎥
    ⎢╲╱  1 - β    ╲╱  1 - β        ⎥
    ⎢                              ⎥
    ⎢    -β            1           ⎥
    ⎢───────────  ───────────  0  0⎥
    ⎢   ________     ________      ⎥
    ⎢  ╱      2     ╱      2       ⎥
    ⎢╲╱  1 - β    ╲╱  1 - β        ⎥
    ⎢                              ⎥
    ⎢     0            0       1  0⎥
    ⎢                              ⎥
    ⎣     0            0       0  1⎦
preserves_metric: True
```
<!-- /out -->

```python
lb.relativity.velocity_addition(0.5, 0.5), lb.relativity.time_dilation(2.2e-6, beta=0.99), lb.relativity.length_contraction(100, beta=0.6)
```

<!-- out -->
```text
(w: 0.8  (= 4/5), gamma: 7.08881
dilated: 1.55954e-5, L: 80)
```
<!-- /out -->

```python
lb.relativity.energy_momentum(rest_MeV=0.511, KE=1), lb.relativity.invariant_mass([(10, 6, 0, 0), (10, -6, 0, 0)])
```

<!-- out -->
```text
(E_MeV: 1.511
pc_MeV: 1.42197
KE_MeV: 1
gamma: 2.95695
beta: 0.941079, M: 20
M_value: 20)
```
<!-- /out -->

```python
lb.relativity.threshold([938.272] * 4, 938.272, 938.272), lb.relativity.doppler(beta=0.5)
```

<!-- out -->
```text
(threshold_KE: 5629.63, factor: 1.73205
redshift_z: -0.42265)
```
<!-- /out -->

## Curvature from a metric

Christoffel symbols, Ricci tensor and scalar come from lovebomb's `Metric`; the Einstein tensor is added:

```python
lb.relativity.einstein_tensor("1, 0; 0, sin(theta)^2", "theta phi")
```

<!-- out -->
```text
metric:
    ⎡1     0   ⎤
    ⎢          ⎥
    ⎢      2   ⎥
    ⎣0  sin (θ)⎦
christoffel: {'Γ^theta_phiphi': -sin(2*theta)/2, 'Γ^phi_thetaphi': 1/tan(theta)}
ricci:
    ⎡1           0         ⎤
    ⎢                      ⎥
    ⎢   sin(2⋅θ)           ⎥
    ⎢0  ──────── - cos(2⋅θ)⎥
    ⎣   2⋅tan(θ)           ⎦
ricci_scalar: 2
einstein:
    ⎡0  0⎤
    ⎢    ⎥
    ⎣0  0⎦
vacuum: True
```
<!-- /out -->

## Schwarzschild

```python
lb.relativity.schwarzschild("1.989e30", r="6.96e8", check=True)
```

<!-- out -->
```text
ricci:
    ⎡0  0  0  0⎤
    ⎢          ⎥
    ⎢0  0  0  0⎥
    ⎢          ⎥
    ⎢0  0  0  0⎥
    ⎢          ⎥
    ⎣0  0  0  0⎦
einstein_is_zero: True
r_s: 2954.13
photon_sphere: 4431.19
ISCO: 8862.38
time_dilation: 0.999998
redshift_z: 2.12222e-6
escape_speed: 617633
```
<!-- /out -->

```python
lb.relativity.perihelion_precession("5.79e10", 0.2056, "1.989e30", T_orbit=87.97 * 86400), lb.relativity.light_bending("1.989e30", "6.96e8")
```

<!-- out -->
```text
(per_orbit_rad: 5.02087e-7
per_orbit_arcsec: 0.103563
per_century_arcsec: 42.9992, deflection_rad: 8.48887e-6
deflection_arcsec: 1.75096)
```
<!-- /out -->

## Cosmology

```python
lb.relativity.friedmann(plot=True)
```

<!-- out -->
```text
age_Gyr: 13.467
Hubble_time_Gyr: 13.9685
Omega_k: 0
q0: -0.55
matter_only: a(t) = (3H₀t/2)^{2/3}, t₀ = 2/(3H₀)
matter_only_age_Gyr: 9.31231
```

![plot](images/19-Relativity-1.png)
<!-- /out -->

```python
lb.relativity.hubble(z=0.01)
```

<!-- out -->
```text
d_Mpc: 42.8275
```
<!-- /out -->
