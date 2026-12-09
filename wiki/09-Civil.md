# 09 · Civil engineering

**Use it for** geotechnics, open-channel hydraulics, hydrology, transportation, surveying and project scheduling. (Code-based RCC/steel design is out of scope.)

## Soils

```python
import lovebomb as lb

lb.civil.phase_relations(Gs=2.7, e=0.6, w=0.15)
```

<!-- out -->
```text
e: 0.6
n: 0.375
S: 0.675
w: 0.15
gamma_bulk: 19.0375
gamma_dry: 16.5544
gamma_sat: 20.2331
gamma_submerged: 10.4231
air_content: 0.121875
```
<!-- /out -->

```python
lb.civil.permeability("layers", layers=[("1e-5", 2), ("1e-7", 1)]), lb.civil.flow_net("1e-5", 6, 4, 12)
```

<!-- out -->
```text
(k_horizontal: 6.7e-06
k_vertical: 2.94118e-07, q: 2e-05)
```
<!-- /out -->

```python
lb.civil.effective_stress([(3, 17, 19), (5, 18, 20)], water_table=2)
```

<!-- out -->
```text
Stress profile (kPa)
depth    σ      u     σ′
─────  ───  ─────  ─────
    0    0      0      0
    2   34      0     34
    3   53   9.81  43.19
    8  153  58.86  94.14
```
<!-- /out -->

## Consolidation

Terzaghi's equation solved by Fourier series; the degree of consolidation and time for a target U:

```python
lb.civil.consolidation(cv="2e-8", H_dr=2, t=3.15e7, U=0.9, plot=True)
```

<!-- out -->
```text
U_of_Tv: '1 − Σ 2/M² e^{−M²T_v}'
u_over_u0_first_terms:
         2                       2                          2               
       -π ⋅Tᵥ                -9⋅π ⋅Tᵥ                  -25⋅π ⋅Tᵥ            
       ───────               ─────────                 ──────────           
          4       ⎛π⋅Z⎞          4        ⎛3⋅π⋅Z⎞          4         ⎛5⋅π⋅Z⎞
    4⋅ℯ       ⋅sin⎜───⎟   4⋅ℯ         ⋅sin⎜─────⎟   4⋅ℯ          ⋅sin⎜─────⎟
                  ⎝ 2 ⎠                   ⎝  2  ⎠                    ⎝  2  ⎠
    ─────────────────── + ─────────────────────── + ────────────────────────
             π                      3⋅π                       5⋅π           
approx: 'T_v = (π/4)U² (U < 60%), T_v = 1.781 − 0.933 log₁₀(100 − U%) (U > 60%)'
T_v: 0.1575
U: 0.44771
T_v_required: 0.848085
time: 169617000
```

![plot](images/09-Civil-1.png)
<!-- /out -->

```python
lb.civil.settlement(4, 0.9, Cc=0.3, sigma0=80, dsigma=60)
```

<!-- out -->
```text
settlement: 0.153498
```
<!-- /out -->

## Strength, earth pressure, bearing capacity, slopes

```python
lb.civil.mohr_coulomb(10, 30, sigma3=100), lb.civil.shear_tests([(50, 180), (100, 300), (200, 540)])
```

<!-- out -->
```text
(failure_plane_deg: 60
sigma1_failure: 334.641, phi_deg: 24.3157
c: 19.3649
N_phi: 2.4)
```
<!-- /out -->

```python
lb.civil.earth_pressure(6, 18, 30), lb.civil.earth_pressure(6, 18, 20, c=10)
```

<!-- out -->
```text
(K: 0.333333
p_base: 36
thrust: 108
acts_above_base: 2, K: 0.490291
p_base: 38.9472
thrust: 74.8292
tension_crack_depth: 1.58683)
```
<!-- /out -->

```python
lb.civil.bearing_capacity(20, 18, 30, 2, 1.5, shape="square"), lb.civil.infinite_slope(25, 35, c=5, gamma=18, z=3)
```

<!-- out -->
```text
(Nc: 37.1624
Nq: 22.4557
Ngamma: 27.0844
q_ultimate: 1962.54
q_net_safe: 645.181
q_safe: 672.181, FS: 1.74334)
```
<!-- /out -->

## Open channels

```python
lb.civil.manning(0.015, 0.0005, b=3, y=1.2, z=1), lb.civil.manning(0.015, 0.0005, b=3, z=1, Q=4)
```

<!-- out -->
```text
(A: 5.04
P: 6.39411
R: 0.788225
V: 1.27202
Q: 6.41098, normal_depth: 0.918926
V: 1.11074)
```
<!-- /out -->

```python
lb.civil.specific_energy(q=2, y=0.5, plot=True)
```

<!-- out -->
```text
q: 2
y_critical: 0.741533
E_min: 1.1123
E: 1.31549
Froude: 1.80609
flow: 'supercritical'
alternate_depth: 1.16538
```

![plot](images/09-Civil-2.png)
<!-- /out -->

```python
lb.civil.hydraulic_jump(0.3, 6), lb.civil.best_section(10, 0.015, 0.001, z=1)
```

<!-- out -->
```text
(Fr1: 3.49749
y2: 1.34142
energy_loss: 0.701669
length_approx: 6.24852, y: 1.70025
b: 1.40853)
```
<!-- /out -->

## Hydrology

```python
lb.civil.rational_method(0.6, 50, 2), lb.civil.horton(8, 1, 0.5, t=2, T=4)
```

<!-- out -->
```text
(Q_peak: 16.6667, f:
           -t 
           ───
            2 
    1 + 7⋅ℯ   
f_t: 3.57516
F: 16.1053)
```
<!-- /out -->

Direct runoff = rainfall excess convolved with the unit hydrograph:

```python
lb.civil.unit_hydrograph([0, 5, 12, 8, 3, 0], [1.5, 2.0])
```

<!-- out -->
```text
runoff:
    t     Q
    ─  ────
    0     0
    1   7.5
    2    28
    3    36
    4  20.5
    5     6
    6     0
peak: 36
```
<!-- /out -->

## Transportation and surveying

```python
lb.civil.traffic(80, 120, k=40), lb.civil.sight_distance(80), lb.civil.superelevation(80, 250)
```

<!-- out -->
```text
(capacity: 2400
k_at_capacity: 60
v_at_capacity: 40
v: 53.3333
q: 2133.33, SSD: 127.591, e: 0.0515748
e_mixed_traffic: 0.113386)
```
<!-- /out -->

```python
lb.civil.traverse([(100, 0), (100, 90), (100, 180), (100.1, 270)])
```

<!-- out -->
```text
closing_error: 0.1
precision: '1 in 4001'
legs:
    leg  latitude  departure  corr. lat  corr. dep
    ───  ────────  ─────────  ─────────  ─────────
      1       100          0        100  0.0249938
      2         0        100          0    100.025
      3      -100          0       -100  0.0249938
      4         0     -100.1          0   -100.075
```
<!-- /out -->

## CPM and PERT

```python
acts = {"A": (3, []), "B": (5, ["A"]), "C": (2, ["A"]), "D": (4, ["C"]), "E": (3, ["B", "D"])}
lb.civil.cpm(acts, plot=True)
```

<!-- out -->
```text
project_duration: 12
critical_path: 'A → C → D → E'
table:
    act  t  ES  EF  LS  LF  total float  free float  critical
    ───  ─  ──  ──  ──  ──  ───────────  ──────────  ────────
      A  3   0   3   0   3            0           0         ★
      B  5   3   8   4   9            1           1          
      C  2   3   5   3   5            0           0         ★
      D  4   5   9   5   9            0           0         ★
      E  3   9  12   9  12            0           0         ★
```

![plot](images/09-Civil-3.png)
<!-- /out -->

PERT with three time estimates and the probability of finishing by a target:

```python
pert = {"A": ((2, 4, 6), []), "B": ((3, 5, 9), ["A"]), "C": ((1, 2, 3), ["A"]), "D": ((4, 6, 8), ["B", "C"])}
lb.civil.cpm(pert, target=17)
```

<!-- out -->
```text
project_duration: 15.3333
critical_path: 'A → B → D'
table:
    act        t       ES       EF       LS       LF  total float  free float  critical
    ───  ───────  ───────  ───────  ───────  ───────  ───────────  ──────────  ────────
      A        4        0        4        0        4            0           0         ★
      B  5.33333        4  9.33333        4  9.33333            0           0         ★
      C        2        4        6  7.33333  9.33333      3.33333     3.33333          
      D        6  9.33333  15.3333  9.33333  15.3333            0           0         ★
variance: 1.88889
std_dev: 1.37437
z: 1.21268
P_complete_by_target: 0.887374
```
<!-- /out -->

```python
lb.civil.crashing(acts, {"B": (3, 200), "D": (2, 150), "E": (2, 300)}, indirect_per_day=100, target=10)
```

<!-- out -->
```text
steps:
    crashed  new duration  direct cost added  net change
    ───────  ────────────  ─────────────────  ──────────
          D            11                150         150
          D            11                150         200
          B            10                200         300
final_duration: 10
```
<!-- /out -->
