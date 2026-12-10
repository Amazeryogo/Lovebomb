# 10 · Chemical engineering

**Use it for** process calculations, phase equilibria, distillation, reactor design, mass transfer and process control.

## Balances and stoichiometry

Balance equations are solved by Gaussian elimination with the steps (lb.linalg):

```python
import lovebomb as lb

lb.chemical.material_balance(["F = D + W", "0.4 F = 0.95 D + 0.05 W", "F = 100"], "F D W").solution
```

<!-- out -->
```text
{F: 100, D: 350/9, W: 550/9}
```
<!-- /out -->

```python
lb.chemical.reaction_extent({"N2": 10, "H2": 25}, {"N2": -1, "H2": -3, "NH3": 2}, conversion=0.6)
```

<!-- out -->
```text
limiting: H2
extent: 5
outlet: {'N2': 5.0, 'H2': 10.0, 'NH3': 10.0}
excess_percent: {'N2': 20.0}
```
<!-- /out -->

```python
lb.chemical.combustion(C=1, H=4, excess_percent=20)
```

<!-- out -->
```text
O2_theoretical: 2
air_actual: 11.4286
flue_wet: {'CO2': 0.0804598, 'H2O': 0.16092, 'SO2': 0.0, 'O2': 0.0321839, 'N2': 0.726437}
flue_dry: {'CO2': 0.0958904, 'SO2': 0.0, 'O2': 0.0383562, 'N2': 0.865753}
```
<!-- /out -->

## Vapour pressure and VLE

```python
bt = {"benzene": (6.90565, 1211.033, 220.79), "toluene": (6.95464, 1344.8, 219.482)}
lb.chemical.raoult(bt, P=760, x={"benzene": 0.5, "toluene": 0.5}, kind="bubble_T")
```

<!-- out -->
```text
T: 92.1117
y: {'benzene': 0.713635, 'toluene': 0.286365}
```
<!-- /out -->

```python
lb.chemical.raoult(bt, P=760, y={"benzene": 0.5, "toluene": 0.5}, kind="dew_T")
```

<!-- out -->
```text
T: 98.7728
x: {'benzene': 0.290931, 'toluene': 0.709069}
```
<!-- /out -->

```python
lb.chemical.flash({"a": 0.5, "b": 0.3, "c": 0.2}, {"a": 2.0, "b": 0.8, "c": 0.3})
```

<!-- out -->
```text
V_over_F: 0.605837
V: 0.605837
L: 0.394163
x: {'a': 0.311364, 'b': 0.341362, 'c': 0.347274}
y: {'a': 0.622728, 'b': 0.27309, 'c': 0.104182}
```
<!-- /out -->

```python
lb.chemical.clausius_clapeyron(P1=101.325, T1=373.15, T2=393.15, dH=40660)
```

<!-- out -->
```text
P2: 197.358
```
<!-- /out -->

## Distillation (McCabe–Thiele)

```python
lb.chemical.mccabe_thiele(2.5, 0.5, 0.95, 0.05, R_ratio=2, plot=True)
```

<!-- out -->
```text
R_min: 1.1
R: 2
N_min_fenske: 6.42687
stages: 11
feed_stage: 5
construction:
    stage         y         x
    ─────  ────────  ────────
        1      0.95   0.88372
        2   0.90581   0.79368
        3   0.84579    0.6869
        4    0.7746   0.57888
        5   0.70259   0.48584
        6   0.63112   0.40631
        7   0.52507   0.30663
        8   0.39218   0.20514
        9   0.25686   0.12146
       10   0.14528  0.063662
       11  0.068216  0.028451
```

![plot](images/10-Chemical-engineering-1.png)
<!-- /out -->

## Reactors

```python
lb.chemical.rate_law_integrated(2)
```

<!-- out -->
```text
C_A:
        C_A0    
    ────────────
    C_A0⋅k⋅t + 1
half_life:
      1   
    ──────
    C_A0⋅k
```
<!-- /out -->

```python
lb.chemical.reactor("cstr", k=0.5, order=1, X=0.8), lb.chemical.reactor("pfr", k=0.5, order=1, X=0.8)
```

<!-- out -->
```text
(tau: 8
tau_value: 8, tau: 3.21888  (= log(25))
tau_value: 3.21888)
```
<!-- /out -->

```python
lb.chemical.reactor("cstr", k=1, order=2, tau=2, CA0=1), lb.chemical.reactors_in_series(3, 0.5, 4)
```

<!-- out -->
```text
(X: 0.5  (= 1/2)
X_value: 0.5, X_series: 0.784
X_single_cstr: 0.666667
X_pfr: 0.864665)
```
<!-- /out -->

Series reactions solved as an ODE system by lovebomb:

```python
lb.chemical.series_reactions(1, "1/2", plot=True)
```

<!-- out -->
```text
C_A:
     -t
    ℯ  
C_B:
                 -t 
                 ───
         -t       2 
    - 2⋅ℯ   + 2⋅ℯ   
C_C:
                 -t 
                 ───
         -t       2 
    1 + ℯ   - 2⋅ℯ   
t_max: 1.38629  (= log(4))
t_max_value: 1.38629
C_B_max: 0.5
```

![plot](images/10-Chemical-engineering-2.png)
<!-- /out -->

```python
lb.chemical.parallel_reactions(2, 1, n1=2, n2=1, CA0=2, X=0.8)
```

<!-- out -->
```text
selectivity: 2⋅C_A
fractional_yield:
      2⋅C_A  
    ─────────
    2⋅C_A + 1
yield_cstr: 0.444444
yield_pfr: 0.680734
```
<!-- /out -->

```python
lb.chemical.arrhenius(data=[(300, 1e-3), (310, 2.6e-3), (320, 6.4e-3), (330, 1.5e-2)])
```

<!-- out -->
```text
Ea: 74296.4
A: 8.60539e9
r2: 0.999993
```
<!-- /out -->

```python
lb.chemical.levenspiel([(0, 1), (0.2, 0.8), (0.4, 0.6), (0.6, 0.4), (0.8, 0.2)], X_target=0.8)
```

<!-- out -->
```text
V_pfr: 1.68333
V_cstr: 4
```

![plot](images/10-Chemical-engineering-3.png)
<!-- /out -->

## Residence-time distribution

```python
lb.chemical.rtd(data=[(0, 0), (1, 1), (2, 5), (3, 8), (4, 10), (5, 8), (6, 6), (7, 4), (8, 3), (9, 2.2), (10, 1.5), (12, 0.6), (14, 0)], k=0.3)
```

<!-- out -->
```text
area: 50.65
mean: 5.12734
variance: 5.95121
N_tanks: 4.41753
X_segregation: 0.731869
```
<!-- /out -->

```python
lb.chemical.rtd(tau=4, N=2, k="1/4")
```

<!-- out -->
```text
E:
       -t 
       ───
        2 
    t⋅ℯ   
    ──────
      4   
mean: 4
variance: 8
X_first_order: 0.555556
```
<!-- /out -->

## Mass transfer

```python
lb.chemical.diffusion("1e-5", kind="stagnant", L=0.1, pA1=20000, pA2=0, P=101325, T=298)
```

<!-- out -->
```text
N_A: 0.00089919
```
<!-- /out -->

```python
lb.chemical.absorption_ntu(0.05, 0.005, 1.2, 1.8), lb.chemical.drying(0.4, 0.05, 0.2, 2, 20)
```

<!-- out -->
```text
(A: 1.5
N_OG: 4.15888
min_L_over_G: 1.08, t_constant: 2
t_falling: 2.77259
t_total: 4.77259)
```
<!-- /out -->

## Process control

```python
lb.chemical.first_order_process(2, 5), lb.chemical.second_order_process(1, 2, "0.5")
```

<!-- out -->
```text
(G: G(s) = 2/(5*s + 1)
y:
           -t 
           ───
            5 
    2 - 2⋅ℯ   
t_63: 5
t_95: 15, G: G(s) = 1/(4*s^2 + 2*s + 1)
y_step:
            -t                            
            ───                           
             4     ⎛√3⋅t⎞    -t           
        √3⋅ℯ   ⋅sin⎜────⎟    ───          
                   ⎝ 4  ⎠     4     ⎛√3⋅t⎞
    1 - ───────────────── - ℯ   ⋅cos⎜────⎟
                3                   ⎝ 4  ⎠
overshoot: 0.163034
decay_ratio: 0.0265799
period: 14.5104)
```
<!-- /out -->

```python
lb.chemical.cohen_coon(1.5, 10, 2)
```

<!-- out -->
```text
Cohen–Coon settings
controller      K_c      τ_I       τ_D
──────────  ───────  ───────  ────────
P           3.55556
PI          3.05556  4.70769
PID         4.61111  4.54795  0.701754
```
<!-- /out -->
