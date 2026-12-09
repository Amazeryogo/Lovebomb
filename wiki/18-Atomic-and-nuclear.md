# 18 · Atomic, molecular and nuclear physics

**Use it for** spectra and term symbols, molecular rotation–vibration, radioactivity and nuclear energetics.

## Hydrogen-like atoms

```python
import lovebomb as lb

lb.atomic.bohr(2), lb.atomic.spectral_line(2, 3)
```

<!-- out -->
```text
(r: 2.11671e-10
E_eV: -3.40142
v: 1093850
period: 1.21586e-15
ionisation_eV: 3.40142, series: 'Balmer'
wavenumber: 1524130
wavelength: 6.56112e-07
energy_eV: 1.88968
series_limit: 3.64507e-07)
```
<!-- /out -->

```python
lb.atomic.series_table(1, 4)
```

<!-- out -->
```text
Lyman series
transition   λ (nm)
──────────  ───────
       2→1  121.502
       3→1  102.518
       4→1  97.2018
       5→1  94.9237
```
<!-- /out -->

## Fine structure and the Zeeman effect

```python
lb.atomic.fine_structure(2, 1), lb.atomic.lande_g(1, "1/2", "3/2")
```

<!-- out -->
```text
(splitting_eV: 4.52826e-05, 4/3)
```
<!-- /out -->

```python
lb.atomic.zeeman((1, "1/2", "3/2"), (0, "1/2", "1/2"), B=1)
```

<!-- out -->
```text
g_upper: 4/3
g_lower: 2
components_muB: [-5/3, -1, -1/3, 1/3, 1, 5/3]
count: 6
normal: False
unit_shift_eV: 5.78838e-05
```
<!-- /out -->

## Term symbols

Pauli-allowed microstates → LS terms; the ground term by Hund's rules:

```python
lb.atomic.term_symbols("p2")
```

<!-- out -->
```text
terms:
    term  J values
    ────  ────────
      1D         2
      3P   0, 1, 2
      1S         0
ground: '3P0'
microstates: 15
```
<!-- /out -->

```python
lb.atomic.term_symbols("d3").ground, lb.atomic.term_symbols("p3").ground, lb.atomic.term_symbols("d6").ground
```

<!-- out -->
```text
('4F3/2', '4S3/2', '5D4')
```
<!-- /out -->

## Molecular spectra

```python
lb.atomic.rotational(B="10.59", m1=1, m2=35)
```

<!-- out -->
```text
I: 2.64332e-47
bond_length: 1.27958e-10
B_cm: 10.59
levels:
    J  F(J) cm⁻¹  line J→J+1 cm⁻¹
    ─  ─────────  ───────────────
    0          0            21.18
    1      21.18            42.36
    2      63.54            63.54
    3     127.08            84.72
    4      211.8            105.9
    5      317.7           127.08
```
<!-- /out -->

```python
lb.atomic.vibrational(2990, xe="0.0174", m1=1, m2=35)
```

<!-- out -->
```text
wavenumber_cm: 2990
force_constant: 512.104
levels:
    v  G(v) cm⁻¹
    ─  ─────────
    0    1481.99
    1    4367.94
    2    7149.84
    3    9827.68
    4    12401.5
fundamental: 2885.95
first_overtone: 5667.84
D0_cm: 41464.8
```
<!-- /out -->

## Radioactivity

```python
lb.atomic.decay(half_life=5730, N0=1e6, t_=11460), lb.atomic.carbon_dating(ratio=0.25)
```

<!-- out -->
```text
(lambda_: 0.000120968
half_life: 5730
mean_life: 8266.64
A0: 120.968
N: 250000
A: 30.242
fraction_left: 0.25, age: 11460)
```
<!-- /out -->

Decay chains are solved as ODE systems by symfn (Bateman):

```python
lb.atomic.bateman([1, "1/10"], plot=True)
```

<!-- out -->
```text
equations: ["A' = - 1 A", "B' = - 1/10 B + 1 A", "C' = + 1/10 B"]
solution: {'A': exp(-t), 'B': -10*exp(-t)/9 + 10*exp(-t/10)/9, 'C': 1 + exp(-t)/9 - 10*exp(-t/10)/9}
t_max_daughter:
    10⋅log(10)
    ──────────
        9     
t_max_value: 2.55843
```

![plot](images/18-Atomic-and-nuclear-1.png)
<!-- /out -->

## Nuclear energetics

```python
lb.atomic.semf(56, 26), lb.atomic.binding_energy(26, 56, 55.93493633)
```

<!-- out -->
```text
(terms: {'volume': 882.0, 'surface': -260.543, 'coulomb': -120.796, 'asymmetry': -6.77143, 'pairing': 1.49399}
B_MeV: 495.384
B_per_A: 8.84614
Z_stable: 25.2302
atomic_mass_u: 55.9316, mass_defect_u: 0.528462
B_MeV: 492.259
B_per_A: 8.79034)
```
<!-- /out -->

```python
lb.atomic.q_value(["H2", "H3"], ["He4", "n"]), lb.atomic.q_value(["Ra226"], ["Rn222", "He4"])
```

<!-- out -->
```text
(Q_MeV: 17.5893
kind: 'exothermic', Q_MeV: 4.87064
kind: 'exothermic'
KE_light: 4.78438
KE_heavy: 0.0862544)
```
<!-- /out -->

```python
lb.atomic.q_value(["He4", "N14"], ["O17", "H1"]), lb.atomic.nuclear_radius(208)
```

<!-- out -->
```text
(Q_MeV: -1.19187
kind: 'endothermic'
threshold_MeV: 1.53256, R: 7.10999e-15
density: 2.29412e+17)
```
<!-- /out -->
