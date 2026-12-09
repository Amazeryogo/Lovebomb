# 16 · Solid-state physics and devices

**Use it for** crystallography, X-ray diffraction, lattice dynamics, band models, semiconductors and junctions, magnetism, superconductivity and dielectrics.

## Crystals

```python
import lovebomb as lb

lb.solidstate.crystal("bcc", a="2.87e-10", M="55.85e-3")
```

<!-- out -->
```text
atoms_per_cell: 2
coordination: 8
radius:
    √3⋅a
    ────
     4  
nearest_neighbour:
    √3⋅a
    ────
     2  
APF:
    √3⋅π
    ────
     8  
APF_value: 0.680175
radius_value: 1.24275e-10
density: 7846.15
```
<!-- /out -->

```python
lb.solidstate.crystal("diamond").APF, lb.solidstate.lattice_constant("fcc", 8960, "63.55e-3")
```

<!-- out -->
```text
(sqrt(3)*pi/16, a: 3.61165e-10)
```
<!-- /out -->

## Planes and diffraction

```python
lb.solidstate.miller(1, 1, 0, a="2.87e-10", wavelength="1.54e-10"), lb.solidstate.miller(1, 0, 1, a=3, c=5, gamma=120)
```

<!-- out -->
```text
(d:
       287⋅√2    
    ─────────────
    2000000000000
d_value: 2.0294e-10
theta_deg: 22.298, d:
    15⋅√381
    ───────
      127  
d_value: 2.30542)
```
<!-- /out -->

Selection rules from the structure factor:

```python
lb.solidstate.structure_factor("fcc", wavelength="1.54e-10", a="3.61e-10")
```

<!-- out -->
```text
F:
      ⎛    h + k       h + l       k + l    ⎞
    f⋅⎝(-1)      + (-1)      + (-1)      + 1⎠
reflections:
    plane  h²+k²+l²    F   2θ (°)
    ─────  ────────  ───  ───────
    (111)         3  4*f  43.3622
    (200)         4  4*f   50.503
    (220)         8  4*f  74.2123
    (311)        11  4*f  90.0514
    (222)        12  4*f  95.2723
    (331)        19  4*f  136.788
    (333)        27  4*f        —
```
<!-- /out -->

```python
lb.solidstate.reciprocal_lattice(["a/2", "a/2", 0], [0, "a/2", "a/2"], ["a/2", 0, "a/2"])
```

<!-- out -->
```text
b1: [2*pi/a, 2*pi/a, -2*pi/a]
b2: [-2*pi/a, 2*pi/a, 2*pi/a]
b3: [2*pi/a, -2*pi/a, 2*pi/a]
V_cell:
     3
    a 
    ──
    4 
V_BZ:
        3
    32⋅π 
    ─────
      3  
     a   
```
<!-- /out -->

## Lattice dynamics and bands

```python
lb.solidstate.phonons("diatomic", M="M", plot=True)
```

<!-- out -->
```text
optical:
              ________________________________________
             ╱       ________________________         
            ╱       ╱                 2⎛a⋅k⎞          
           ╱       ╱         2   4⋅sin ⎜───⎟          
          ╱       ╱   ⎛1   1⎞          ⎝ 2 ⎠    1   1 
    √C⋅  ╱       ╱    ⎜─ + ─⎟  - ───────────  + ─ + ─ 
       ╲╱      ╲╱     ⎝m   M⎠        M⋅m        m   M 
acoustic:
              __________________________________________
             ╱         ________________________         
            ╱         ╱                 2⎛a⋅k⎞          
           ╱         ╱         2   4⋅sin ⎜───⎟          
          ╱         ╱   ⎛1   1⎞          ⎝ 2 ⎠    1   1 
    √C⋅  ╱     -   ╱    ⎜─ + ─⎟  - ───────────  + ─ + ─ 
       ╲╱        ╲╱     ⎝m   M⎠        M⋅m        m   M 
at_boundary: [sqrt(2)*sqrt(C)/sqrt(M), sqrt(2)*sqrt(C)/sqrt(m)]
optical_k0:
              _______
             ╱ 1   1 
    √2⋅√C⋅  ╱  ─ + ─ 
          ╲╱   m   M 
```

![plot](images/16-Solid-state-1.png)
<!-- /out -->

```python
lb.solidstate.kronig_penney("3 pi/2", plot=True)
```

<!-- out -->
```text
bands:
    band  αa from   αa to  E from    E to
    ────  ───────  ──────  ──────  ──────
       1   2.2505  3.1415  5.0646  9.8693
       2   4.7124  6.2832  22.206  39.478
       3   7.4154  9.4248  54.988  88.826
note: 'E in units of ħ²/(2ma²); gaps between successive bands'
```

![plot](images/16-Solid-state-2.png)
<!-- /out -->

## Semiconductors

```python
lb.solidstate.semiconductor(1.12, 300, Nd="1e22", mu_n=0.135, mu_p=0.048)
```

<!-- out -->
```text
N_c: 2.81649e+25
N_v: 1.05161e+25
n_i: 6.73279e+15
Ei_above_midgap_eV: -0.0127343
n: 1e+22
p: 4533040000
EF_minus_Ei_eV: 0.367386
type: 'n'
conductivity: 216.294
resistivity: 0.00462334
```
<!-- /out -->

```python
lb.solidstate.hall("10m", 0.5, "1m", "0.5m"), lb.solidstate.pn_junction("1e23", "1e22", V=-5, A="1e-6")
```

<!-- out -->
```text
(R_H: 0.0001
carrier_density: 6.24151e+22
carriers: 'holes', V_bi: 0.752879
W: 9.0462e-07
x_n: 8.22382e-07
x_p: 8.22382e-08
E_max: 12718900
C_per_area: 0.000114517
C_j: 1.14517e-10)
```
<!-- /out -->

## Magnetism, superconductivity, dielectrics

```python
lb.solidstate.langevin("9.27e-24", 1, 300, N="1e28"), lb.solidstate.curie_weiss("1e-3", 50, 300)
```

<!-- out -->
```text
(x: 0.00223808
langevin: 0.000746026
M: 69.1566
curie_constant: 0.0260714, chi: 4e-06)
```
<!-- /out -->

```python
lb.solidstate.superconductor(9.2, Hc0="2e5", Tv=4.2, V="1u")
```

<!-- out -->
```text
gap_2Delta_eV: 0.00279064
H_c: 158318
josephson_f: 483598000
```
<!-- /out -->

```python
lb.solidstate.clausius_mossotti(eps_r=4, N="3e28"), lb.solidstate.moseley(29)
```

<!-- out -->
```text
(alpha: 4.42709e-40, f: 1.93443e+18
wavelength: 1.54977e-10
energy_keV: 8.00015)
```
<!-- /out -->
