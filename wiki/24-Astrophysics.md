# 24 · Astrophysics

**Use it for** orbits and spaceflight, stellar properties, distances and magnitudes, compact objects, star formation, stellar structure, exoplanets and redshift. Every input takes astronomical units: `"1 AU"`, `"2 M_sun"`, `"1 R_jup"`, `"10 pc"`, `"5778 K"`, `"768 mas"`.

## Orbits

Kepler's third law: give the semi-major axis or the period, get the other.

```python
import lovebomb as lb

lb.astro.kepler(a="1 AU")
```

<!-- out -->
```text
a_m: 1.49598e11
a_AU: 1
P_s: 3.15577e7
P_days: 365.251
P_yr: 1
mean_speed_m_s: 29785.1
```
<!-- /out -->

```python
lb.astro.kepler(P="27.32 day", M="1 M_earth")
```

<!-- out -->
```text
a_m: 3.83168e8
a_AU: 0.00256132
P_s: 2.36045e6
P_days: 27.32
P_yr: 0.0747981
mean_speed_m_s: 1019.94
```
<!-- /out -->

A full elliptical orbit by vis-viva (Earth around the Sun):

```python
lb.astro.orbit(M="1 M_sun", a="1 AU", e=0.0167)
```

<!-- out -->
```text
r_peri_m: 1.471e11
r_apo_m: 1.52096e11
v_peri_m_s: 30286.8
v_apo_m_s: 29291.8
P_s: 3.15577e7
P_days: 365.251
energy_J_per_kg: -4.43577e8
h_m2_s: 4.45517e15
```
<!-- /out -->

Escape velocity, a Hohmann transfer from Earth to Mars, and the Hill sphere:

```python
lb.astro.escape_velocity(M="1 M_earth", R="1 R_earth")
```

<!-- out -->
```text
v_escape_m_s: 11179.9
v_circular_m_s: 7905.41
g_surface_m_s2: 9.79845
```
<!-- /out -->

```python
lb.astro.hohmann(r1="1 AU", r2="1.524 AU")
```

<!-- out -->
```text
dv1_m_s: 2946.1
dv2_m_s: 2650.02
dv_total_m_s: 5596.12
transfer_time_s: 2.23699e7
transfer_time_days: 258.911
```
<!-- /out -->

```python
lb.astro.hill_sphere(a="1 AU", m="1 M_earth"), lb.astro.synodic_period(P1="1 yr", P2="1.881 yr")
```

<!-- out -->
```text
(r_Hill_m: 1.49655e9
r_Hill_AU: 0.0100038, S: 6.73778e7
S_in_units_of_P1: 2.13507)
```
<!-- /out -->

## Stars

Stefan–Boltzmann with any two of L, R and T, plus Wien's peak wavelength:

```python
lb.astro.star(R="1 R_sun", T="5772 K")
```

<!-- out -->
```text
L_W: 3.82799e26
L_Lsun: 0.999998
R_m: 6.957e8
R_Rsun: 1
T_K: 5772
peak_wavelength_nm: 502.039
M_bol: 4.74
```
<!-- /out -->

```python
lb.astro.star(L="25 L_sun", T="9600 K")
```

<!-- out -->
```text
L_W: 9.57e27
L_Lsun: 25
R_m: 1.25748e9
R_Rsun: 1.80751
T_K: 9600
peak_wavelength_nm: 301.851
M_bol: 1.24515
```
<!-- /out -->

Magnitudes and distances: the distance modulus, parallax and flux.

```python
lb.astro.magnitude(m=0.03, M=0.58)
```

<!-- out -->
```text
m: 0.03
M: 0.58
distance_modulus: -0.55
d_pc: 7.76247
d_ly: 25.3178
d_m: 2.39525e17
```
<!-- /out -->

```python
lb.astro.parallax("768.07 mas")
```

<!-- out -->
```text
d_pc: 1.30196
d_ly: 4.24644
d_m: 4.01744e16
d_AU: 268549
```
<!-- /out -->

```python
lb.astro.flux(L="1 L_sun", d="1 AU"), lb.astro.flux_ratio(m1=1, m2=6)
```

<!-- out -->
```text
(F_W_m2: 1361.17, F1_over_F2: 100)
```
<!-- /out -->

Main-sequence scalings from mass:

```python
lb.astro.main_sequence("2 M_sun")
```

<!-- out -->
```text
L_Lsun: 11.3137
R_Rsun: 1.7411
T_K: 8022.61
lifetime_yr: 1.76777e9
note: power-law scalings; real stars deviate at low and high mass
```
<!-- /out -->

## Compact objects

```python
lb.astro.compact_object("10 M_sun")
```

<!-- out -->
```text
r_s_m: 29533.4
r_s_km: 29.5334
photon_sphere_m: 44300.1
isco_m: 88600.2
L_Eddington_W: 1.2571e32
L_Eddington_Lsun: 328397
T_Hawking_K: 6.17007e-9
density_inside_r_s: 1.84285e17
```
<!-- /out -->

```python
lb.astro.chandrasekhar_limit(mu_e=2)
```

<!-- out -->
```text
M_kg: 2.85085e30
M_Msun: 1.43369
```
<!-- /out -->

## Star formation and stellar structure

Jeans mass and free-fall time of a cold molecular cloud:

```python
lb.astro.jeans(T="10 K", n="1e10 m^-3")
```

<!-- out -->
```text
M_J_kg: 5.70488e30
M_J_Msun: 2.86898
lambda_J_m: 6.53758e15
lambda_J_pc: 0.211869
t_freefall_s: 1.0638e13
t_freefall_yr: 337097
sound_speed_m_s: 188.167
```
<!-- /out -->

The Lane–Emden equation for a polytrope of index n (n = 3 is the Eddington standard model):

```python
lb.astro.lane_emden(3, plot=True)
```

<!-- out -->
```text
n: 3
xi_1: 6.89685
mass_constant: 2.01824
rho_c_over_rho_mean: 54.1825
```

![plot](images/24-Astrophysics-1.png)
<!-- /out -->

## Exoplanets

Transit depth and duration for a hot Jupiter, and the radial-velocity wobble Jupiter gives the Sun:

```python
lb.astro.transit(R_p="1 R_jup", R_star="1 R_sun", P="3.5 day")
```

<!-- out -->
```text
depth: 0.0105602
depth_ppm: 10560.2
a_m: 6.74905e9
a_AU: 0.0451146
duration_s: 10965.6
duration_h: 3.046
transit_probability: 0.103081
```
<!-- /out -->

```python
lb.astro.radial_velocity(m_p="1 M_jup", P="11.86 yr")
```

<!-- out -->
```text
K_m_s: 12.4596
```
<!-- /out -->

## Redshift and sizes

```python
lb.astro.redshift(z=0.1, H0=70)
```

<!-- out -->
```text
z: 0.1
v_m_s: 2.84871e7
beta: 0.0950226
v_classical_m_s: 2.99792e7
hubble_distance_Mpc: 406.958
hubble_distance_ly: 1.32732e9
```
<!-- /out -->

```python
lb.astro.angular_size(D="3474 km", d="384400 km")
```

<!-- out -->
```text
theta_rad: 0.0090374
theta_deg: 0.517805
theta_arcsec: 1864.1
```
<!-- /out -->

Related pages: [Relativity](19-Relativity.md) (Schwarzschild metric, light bending, Friedmann cosmology) and [Statistical physics](15-Statistical-physics.md) (blackbody spectra).
