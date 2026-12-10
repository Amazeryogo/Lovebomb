# 08 · Thermodynamics, heat transfer, fluids, turbomachines

**Use it for** ideal-gas processes and cycles, conduction/convection/radiation, fluid flow and machines. Property-table problems (steam tables) are out of scope; give enthalpies directly where needed.

## Processes and cycles

```python
import lovebomb as lb

lb.thermal.process("polytropic", n=1.3, p1=1e5, V1=1, T1=300, p2=8e5)
```

<!-- out -->
```text
mass: 1.16144
state2: {'p': 800000.0, 'V': 0.201983, 'T': 484.76}
W: -205289
dU: 153967
Q: -51322.2
dS: -133.298
```
<!-- /out -->

```python
lb.thermal.air_cycle("otto", r=8), lb.thermal.air_cycle("diesel", r=16, rc=2), lb.thermal.air_cycle("brayton", rp=10, T1=300, T3=1400)
```

<!-- out -->
```text
(efficiency: 0.564725, efficiency: 0.613805, T2: 579.209
T4: 725.126
net_work: 397643
back_work_ratio: 0.413721
rp_optimum: 14.8171
efficiency: 0.482053)
```
<!-- /out -->

```python
lb.thermal.otto_states(8, 300, 1e5, 1800e3, plot=True)
```

<!-- out -->
```text
states:
    state          p         v        T
    ─────  ─────────  ────────  ───────
        1     100000     0.861      300
        2  1.83792e6  0.107625  689.219
        3  8.52315e6  0.107625  3196.18
        4     463740     0.861  1391.22
net_work: 1.0165e6
efficiency: 0.564725
MEP: 1.34927e6
```

![plot](images/08-Thermal-and-fluids-1.png)
<!-- /out -->

```python
lb.thermal.carnot(600, 300), lb.thermal.vapour_compression(400, 435, 250)
```

<!-- out -->
```text
(efficiency: 0.5
COP_refrigerator: 1
COP_heat_pump: 2, refrigerating_effect: 150
work: 35
COP: 4.28571
heat_rejected: 185
capacity_TR: 0.7109)
```
<!-- /out -->

```python
lb.thermal.entropy_change(300, 600, p1=1e5, p2=5e5), lb.thermal.psychrometry(30, 0.6)
```

<!-- out -->
```text
(dS: 234.704, p_sat_kPa: 4.23665
p_v_kPa: 2.54199
humidity_ratio: 0.016006
dew_point: 21.39
enthalpy: 71.0837
specific_volume: 0.880759)
```
<!-- /out -->

## Conduction

```python
lb.thermal.conduction([(0.8, 0.2), (0.1, 0.05)], 1000, 30, A=1, h_in=50, h_out=10)
```

<!-- out -->
```text
R_total: 0.87
Q: 1114.94
U: 1.14943
profile:
    resistance  R (K/W)  T after
    ──────────  ───────  ───────
    film in        0.02  977.701
    layer 1        0.25  698.966
    layer 2         0.5  141.494
    film out        0.1       30
```
<!-- /out -->

```python
lb.thermal.conduction([(50, 0.025, 0.03), (0.05, 0.03, 0.06)], 200, 25, kind="cylinder", h_out=10), lb.thermal.critical_radius(0.17, 10)
```

<!-- out -->
```text
(R_total: 2.47219
Q: 70.7873
U: None
profile:
    resistance      R (K/W)  T after
    ──────────  ───────────  ───────
    layer 1     0.000580348  199.959
    layer 2         2.20636  43.7769
    film out       0.265258       25, r_critical: 0.017)
```
<!-- /out -->

## Fins

The fin equation θ″ − m²θ = 0 is solved by lovebomb, then the tip condition is applied:

```python
lb.thermal.fin(25, 200, d=0.005, L=0.1, T_base=100, T_inf=25)
```

<!-- out -->
```text
m: 10
theta_x:
        ⎛ 2⋅L⋅m    2⋅m⋅x⎞  -m⋅x
    θ_b⋅⎝ℯ      + ℯ     ⎠⋅ℯ    
    ───────────────────────────
             2⋅L⋅m             
            ℯ      + 1         
Q: 2.24308
efficiency: 0.761594
effectiveness: 60.9275
```
<!-- /out -->

## Transient conduction

```python
lb.thermal.lumped(10, d=0.01, rho=8900, c=385, k=400, T0=300, T_inf=25, T=50)
```

<!-- out -->
```text
time_constant: 571.083
Bi: 4.16667e-5
lumped_valid: True
time: 1369.4
```
<!-- /out -->

Separation of variables for a slab:

```python
lb.thermal.slab_transient(1e-5, 0.1, 100, 0, x=0.05, t=100, plot=True).T
```

<!-- out -->
```text
47.4487
```

![plot](images/08-Thermal-and-fluids-2.png)
<!-- /out -->

## Heat exchangers and radiation

```python
lb.thermal.lmtd(150, 90, 30, 70, U=500, Q="50k"), lb.thermal.effectiveness_ntu(1000, 2000, 4000, 150, 30)
```

<!-- out -->
```text
(dT1: 80
dT2: 60
LMTD: 69.5212
area: 1.43841, NTU: 0.5
Cr: 0.5
effectiveness: 0.362266
Q: 86943.7
Th_out: 106.528
Tc_out: 51.7359)
```
<!-- /out -->

```python
lb.thermal.radiation(800, 300, 0.8, 1, 0.6, kind="plates"), lb.thermal.convection(Re=5e4, Pr=0.7, k=0.026, L=0.05)
```

<!-- out -->
```text
(E: 18580.7
lambda_max: 3.62221e-6
q_net_per_area: 11878.2, Nu: 114.536
h: 59.5589)
```
<!-- /out -->

## Fluids

```python
lb.thermal.hydrostatics(depth=10), lb.thermal.hydrostatics(shape="rect", width=2, height=3, top=1)
```

<!-- out -->
```text
(p: 98066.5, F: 147100
h_centroid: 2.5
h_centre_of_pressure: 2.8)
```
<!-- /out -->

```python
lb.thermal.bernoulli(p1=2e5, v1=2, z1=0, v2=8, z2=0), lb.thermal.venturi("0.2", "0.1", dh=0.2, rho_m=13600)
```

<!-- out -->
```text
(p2: 170000
total_head: 20.5983, head: 2.52
Q: 0.0558864)
```
<!-- /out -->

```python
lb.thermal.reynolds(2, 0.05, nu="1e-6"), lb.thermal.friction_factor(1e5, 0.0002)
```

<!-- out -->
```text
(Re: 100000
regime: turbulent, f: 0.0190054
haaland: 0.0187355
method: Colebrook)
```
<!-- /out -->

```python
lb.thermal.pipe_flow(Q=0.01, D=0.1, L=100, rough="0.045 mm", minor_K=2)
```

<!-- out -->
```text
V: 1.27324
Re: 127324
f: 0.0195019
h_f: 1.61193
h_minor: 0.16531
h_total: 1.77724
```
<!-- /out -->

```python
lb.thermal.boundary_layer(1, 5), lb.thermal.drag(0.47, 1.2, 20, 0.05)
```

<!-- out -->
```text
(Re_x: 333333
delta: 0.00866025
C_f_average: 0.00230016, F: 5.64)
```
<!-- /out -->

Dimensional analysis (null space of the dimension matrix):

```python
lb.thermal.buckingham_pi(["F", "rho", "V", "D", "mu"], [[1, 1, -2], [1, -3, 0], [0, 1, -1], [0, 1, 0], [1, -1, -1]])
```

<!-- out -->
```text
rank: 3
pi_groups: [D**2*V**2*rho/F, mu**2/(F*rho)]
count: 2
```
<!-- /out -->

## Turbomachines

```python
lb.thermal.pump(0.05, 30, efficiency=0.75, N=1450), lb.thermal.affinity(1450, 2900, Q1=0.05, H1=30, P1=20e3)
```

<!-- out -->
```text
(hydraulic_power: 14710
shaft_power: 19613.3
specific_speed: 25.2937, Q2: 0.1
H2: 120
P2: 160000)
```
<!-- /out -->

```python
lb.thermal.pelton(300, Q=0.5, D=1.5), lb.thermal.impulse_stage(600, 20, 250)
```

<!-- out -->
```text
(V_jet: 75.173
u: 34.5796
hydraulic_efficiency: 0.976672
power: 1.43668e6
N_rpm: 440.281, beta1_deg: 33.1817
work_per_kg: 156908
blade_efficiency: 0.87171
optimum_u_over_V1: 0.469846
max_efficiency: 0.883022)
```
<!-- /out -->

```python
lb.thermal.compressor(1e5, 9e5, 300, n=1.3, stages=2)
```

<!-- out -->
```text
work: 215324
T2: 386.568
p_intermediate: 300000
```
<!-- /out -->
