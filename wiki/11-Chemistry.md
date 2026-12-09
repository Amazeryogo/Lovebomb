# 11 · Chemistry

**Use it for** electrochemistry and energy materials, kinetics and equilibrium, quantum chemistry, inorganic and spectroscopy problems, water and polymer chemistry.

## Electrochemistry

```python
import lovebomb as lb

lb.chemistry.cell(0.34, -0.76, 2, Q=0.1), lb.chemistry.nernst(0.34, 2, ox=0.01, red=1)
```

<!-- out -->
```text
(E0: 1.1
E: 1.12958
dG0: -212268
K: 1.54063e+37
spontaneous: True, E: 0.280841
slope_V_per_decade: 0.0295797)
```
<!-- /out -->

```python
lb.chemistry.kohlrausch(lambdas={"HCl": 426.2, "CH3COONa": 91.0, "NaCl": 126.5},
                        combine={"+": ["HCl", "CH3COONa"], "-": ["NaCl"]}), lb.chemistry.degree_of_dissociation(16.3, 390.7, c=0.01)
```

<!-- out -->
```text
(Lambda0: 390.7, alpha: 0.04172
Ka: 1.81634e-05)
```
<!-- /out -->

```python
lb.chemistry.ionic_strength([(0.01, 2), (0.02, -1)])
```

<!-- out -->
```text
I: 0.03
log_gamma_limiting: -0.176323
gamma_limiting: 0.666311
gamma_extended: 0.707471
```
<!-- /out -->

```python
lb.chemistry.butler_volmer("1e-3", 0.1, plot=True)
```

<!-- out -->
```text
i: 0.00685841
tafel_slope_V_per_decade: 0.118319
charge_transfer_R: 25.6926
```

![plot](images/11-Chemistry-1.png)
<!-- /out -->

```python
lb.chemistry.faraday(I=2, t=3600, M=63.5, n=2), lb.chemistry.fuel_cell(-285.8e3, -237.1e3, 2, actual_V=0.7)
```

<!-- out -->
```text
(Q: 7200
mass: 2.36927
moles_e: 0.0746227, E_rev: 1.22868
max_efficiency: 0.829601
voltage_efficiency: 0.569715
overall_efficiency: 0.472636)
```
<!-- /out -->

```python
lb.chemistry.battery(capacity_Ah=3, V=3.7, mass_kg=0.045), lb.chemistry.corrosion_rate(icorr="1e-6", M=55.85, n=2, density=7.87)
```

<!-- out -->
```text
(energy_Wh: 11.1
specific_energy_Wh_per_kg: 246.667, mm_per_year: 0.0116063)
```
<!-- /out -->

## Solar cells

```python
lb.chemistry.solar_cell(3, "1e-10", area=0.01, plot=True)
```

<!-- out -->
```text
V_oc: 0.623666
V_mp: 0.543718
I_mp: 2.86383
P_max: 1.55712
fill_factor: 0.832241
efficiency: 0.155712
```

![plot](images/11-Chemistry-2.png)
<!-- /out -->

## Kinetics and equilibrium

```python
lb.chemistry.kinetics_fit([(0, 1), (10, 0.74), (20, 0.55), (30, 0.41), (40, 0.30)])
```

<!-- out -->
```text
fits:
    order        R²          k
    ─────  ────────  ─────────
        0   0.97109     0.0173
        1  0.999904  0.0299844
        2  0.967168  0.0575434
order: 1
k: 0.0299844
half_life: 23.1169
```
<!-- /out -->

```python
lb.chemistry.steady_state("lindemann")
```

<!-- out -->
```text
A_star:
      A⋅M⋅k₁  
    ──────────
    M⋅k₋₁ + k₂
rate:
    A⋅M⋅k₁⋅k₂ 
    ──────────
    M⋅k₋₁ + k₂
high_pressure:
    A⋅k₁⋅k₂
    ───────
      k₋₁  
low_pressure: A⋅M⋅k₁
```
<!-- /out -->

```python
lb.chemistry.eyring(data=[(300, 1e-3), (310, 2.6e-3), (320, 6.4e-3)]), lb.chemistry.equilibrium(dG0=-10000, dH=-50000, T2=350)
```

<!-- out -->
```text
(dH: 71506.3
dS: -64.0607, K: 56.4838
K2: 2.84609)
```
<!-- /out -->

```python
lb.chemistry.ice_table(4, {"A": 1, "B": 1}, {"A": -1, "B": -1, "C": 1, "D": 1})
```

<!-- out -->
```text
x: 0.666667
equilibrium: {'A': 0.333333, 'B': 0.333333, 'C': 0.666667, 'D': 0.666667}
```
<!-- /out -->

```python
lb.chemistry.adsorption("langmuir", data=[(1, 0.5), (2, 0.8), (4, 1.14), (8, 1.45)])
```

<!-- out -->
```text
q_max: 1.98955
K: 0.335831
r2: 0.999999
```
<!-- /out -->

## Hückel MO theory

```python
lb.chemistry.huckel("butadiene")
```

<!-- out -->
```text
secular_determinant:
    ⎛ 2        ⎞ ⎛ 2        ⎞    
    ⎝x  - x - 1⎠⋅⎝x  + x - 1⎠ = 0
levels:
                          E          k  occupancy                        coefficients
    ───────────────────────  ─────────  ─────────  ──────────────────────────────────
     α + (1/2 + sqrt(5)/2)β    1.61803          2    [0.3717, 0.6015, 0.6015, 0.3717]
    α + (-1/2 + sqrt(5)/2)β   0.618034          2  [-0.6015, -0.3717, 0.3717, 0.6015]
     α + (1/2 - sqrt(5)/2)β  -0.618034          0  [0.6015, -0.3717, -0.3717, 0.6015]
    α + (-sqrt(5)/2 - 1/2)β   -1.61803          0  [-0.3717, 0.6015, -0.6015, 0.3717]
E_pi: '4α + (2*sqrt(5))β'
E_pi_beta: 4.47214
delocalisation_beta: 0.472136
HOMO_LUMO_gap_beta: 1.23607
bond_orders: {'1-2': 0.8944, '2-3': 0.4472, '3-4': 0.8944}
charges: {1: 0.0, 2: 0.0, 3: 0.0, 4: 0.0}
```
<!-- /out -->

```python
lb.chemistry.huckel("benzene").E_pi, lb.chemistry.huckel("allyl", electrons=2).E_pi
```

<!-- out -->
```text
('6α + (8)β', '2α + (2*sqrt(2))β')
```
<!-- /out -->

## Coordination chemistry

```python
lb.chemistry.cfse(metal="Fe", oxidation=2, spin="low"), lb.chemistry.cfse(metal="Co", oxidation=2, geometry="tetrahedral")
```

<!-- out -->
```text
(d_electrons: 6
configuration: 't2g^6 eg^0'
unpaired: 0
CFSE_Delta: -2.4
mu_spin_only: 0, d_electrons: 7
configuration: 'e^4 t2^3'
unpaired: 3
CFSE_Delta: -1.2
mu_spin_only: 3.87298)
```
<!-- /out -->

## Group theory

```python
lb.chemistry.character_table("C3v")
```

<!-- out -->
```text
C3v (order 6)
 Γ  E  2C3  3σv                                    basis
──  ─  ───  ───  ───────────────────────────────────────
A1  1    1    1                             z; x²+y², z²
A2  1    1   -1                                       Rz
 E  2   -1    0  (x, y), (Rx, Ry); (x²−y², xy), (xz, yz)
```
<!-- /out -->

Number of unmoved atoms per class builds the 3N representation; translations and rotations are removed:

```python
lb.chemistry.reduce_representation("C2v", None, atoms_unmoved=[3, 1, 3, 1])
```

<!-- out -->
```text
Gamma: [9, -1, 3, 1]
decomposition: '3A1 + A2 + 3B1 + 2B2'
vibrations:
     Γ  count  IR  Raman
    ──  ─────  ──  ─────
    A1      2  IR  Raman
    B1      1  IR  Raman
total_vibrational_modes: 3
```
<!-- /out -->

```python
lb.chemistry.reduce_representation("Td", None, atoms_unmoved=[5, 2, 1, 1, 3])
```

<!-- out -->
```text
Gamma: [15, 0, -1, -1, 3]
decomposition: 'A1 + E + T1 + 3T2'
vibrations:
     Γ  count  IR  Raman
    ──  ─────  ──  ─────
    A1      1      Raman
     E      1      Raman
    T2      2  IR  Raman
total_vibrational_modes: 9
```
<!-- /out -->

## Spectroscopy

```python
lb.chemistry.beer_lambert(epsilon=15000, c="2e-5"), lb.chemistry.ir_frequency(516, 1, 35)
```

<!-- out -->
```text
(A: 0.3
T: 0.501187, wavenumber_cm: 3001.35
mu_u: 0.972222)
```
<!-- /out -->

```python
lb.chemistry.calibration([(1, 0.11), (2, 0.20), (3, 0.31), (4, 0.40)], A_unknown=0.25)
```

<!-- out -->
```text
slope: 0.098
intercept: 0.01
r2: 0.998337
c_unknown: 2.44898
```
<!-- /out -->

```python
lb.chemistry.mass_spec_isotopes(n_Cl=2)
```

<!-- out -->
```text
peak  relative
────  ────────
   M         1
 M+2    0.6396
 M+4    0.1023
```
<!-- /out -->

## Water and polymers

```python
lb.chemistry.hardness({"Ca(HCO3)2": 162, "MgSO4": 120, "CaCl2": 111})
```

<!-- out -->
```text
table:
         salt  mg/L  as CaCO₃       type
    ─────────  ────  ────────  ─────────
    Ca(HCO3)2   162       100  temporary
        MgSO4   120   99.6678  permanent
        CaCl2   111       100  permanent
temporary: 100
permanent: 199.668
total: 299.668
```
<!-- /out -->

```python
lb.chemistry.polymer_mw([(10, 1e4), (20, 2e4), (5, 5e4)]), lb.chemistry.carothers(p=0.99, f_avg=2.2)
```

<!-- out -->
```text
(Mn: 21428.6
Mw: 28666.7
PDI: 1.33778, Xn: 100
p_gel: 0.909091)
```
<!-- /out -->
