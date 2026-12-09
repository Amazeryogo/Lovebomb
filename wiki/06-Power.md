# 06 · Machines, power electronics and power systems

**Use it for** electrical machines I/II, power electronics, generation/transmission, power-system analysis, drives, switchgear and measurements.

## DC machines

```python
import lovebomb as lb

lb.power.dc_emf(4, "21m", 728, 1800, 2), lb.power.dc_machine(220, 0.5, "shunt_motor", IL=20, Rsh=110, N=1000)
```

<!-- out -->
```text
(E: 917.28, I_a: 18
I_sh: 2
E: 211
P_developed: 3798
torque: 36.2682)
```
<!-- /out -->

## Transformers

```python
lb.power.transformer_tests(oc=(220, 2, 100), sc=(15, 30, 200))
```

<!-- out -->
```text
pf_no_load: 0.227273
I_w: 0.454545
I_mu: 1.94766
R0: 484
X0: 112.956
core_loss: 100
Z_eq: 0.5
R_eq: 0.222222
X_eq: 0.447903
full_load_cu_loss: 200
```
<!-- /out -->

```python
lb.power.transformer_performance("10k", 230, R_pu=0.02, X_pu=0.04, pf=0.8, core_loss=100, cu_loss_fl=200, load=0.5)
```

<!-- out -->
```text
regulation_percent: 2
regulation_exact_percent: 2.00961
zero_regulation_pf: 0.894427
efficiency_percent: 96.3855
max_efficiency_load_fraction: 0.707107
max_efficiency_percent: 96.5852
```
<!-- /out -->

```python
lb.power.all_day_efficiency("100k", 1000, 1500, [(8, 1, 0.8), (6, 0.5, 0.8), (10, 0, 1)])
```

<!-- out -->
```text
output_kWh: 880
losses_kWh: 38.25
all_day_efficiency_percent: 95.8345
```
<!-- /out -->

## Induction motors

```python
lb.power.induction_motor(400, 50, 4, 0.5, 1, 0.4, 1, 40, 0.04, plot=True)
```

<!-- out -->
```text
n_sync: 1500
speed: 1440
I1: '22.29∠-23.72°'
I1_mag: 22.2943
pf: 0.915531
P_airgap: 13395.7
rotor_cu_loss: 535.828
P_mech: 12859.9
torque: 85.2796
shaft_torque: 85.2796
efficiency_percent: 90.9387
s_max_torque: 0.196295
T_max: 192.825
T_start: 82.6208
```

![plot](images/06-Power-1.png)
<!-- /out -->

```python
lb.power.starting("star_delta", 30, 5, 0.04)
```

<!-- out -->
```text
I_start_over_I_fl: 2
T_start_over_T_fl: 0.48
```
<!-- /out -->

## Synchronous machines

```python
lb.power.alternator_regulation(2000, 100, 0.8, 8, 0.8), lb.power.salient_pole(1, 1, 0.8, 1.0, 0.6)
```

<!-- out -->
```text
(E: '2612∠13.1°'
E_mag: 2611.97
load_angle_deg: 13.0998
regulation_percent: 30.5986, delta_deg: 19.44
I_d: 0.83205
I_q: 0.5547
E0: 1.77504
regulation_percent: 77.5041)
```
<!-- /out -->

```python
lb.power.v_curves(1, 0.8, [0.2, 0.5, 0.8], (0.6, 2.2))
```

<!-- out -->
![plot](images/06-Power-2.png)
<!-- /out -->

## Power electronics

Average and RMS outputs are integrals over the conduction interval:

```python
lb.power.controlled_rectifier(325, 30, "1ph_full", "R", R=10)
```

<!-- out -->
```text
V_dc:
    325⋅(√3 + 2)
    ────────────
        2⋅π     
V_dc_value: 193.042
V_rms: 226.472
form_factor: 1.17318
ripple_factor: 0.613471
I_dc: 19.3042
P_load: 5128.97
```
<!-- /out -->

```python
lb.power.controlled_rectifier(325, 30, "3ph_full", "RL")
```

<!-- out -->
```text
V_dc:
    2925
    ────
    2⋅π 
V_dc_value: 465.528
V_rms: 473.234
form_factor: 1.01655
ripple_factor: 0.182707
```
<!-- /out -->

```python
lb.power.chopper("buck", 48, 0.5, L="100u", C="100u", R=5, f="20k")
```

<!-- out -->
```text
V_out: 24
I_out: 4.8
I_in: 2.4
delta_I_L: 6
L_critical: 6.25e-05
mode: 'CCM'
delta_V_out: 0.375
```
<!-- /out -->

Inverter harmonics by Fourier series:

```python
lb.power.inverter_harmonics("quasi", 100, 11, width=120, plot=True)
```

<!-- out -->
```text
b_n:
        ⎛   ⎛π⋅n⎞      ⎛5⋅π⋅n⎞⎞
    200⋅⎜cos⎜───⎟ - cos⎜─────⎟⎟
        ⎝   ⎝ 6 ⎠      ⎝  6  ⎠⎠
    ───────────────────────────
                π⋅n            
harmonics:
     n                  b_n      peak       rms
    ──  ───────────────────  ────────  ────────
     1       200*sqrt(3)/pi   110.266   77.9697
     5       -40*sqrt(3)/pi  -22.0532  -15.5939
     7  -200*sqrt(3)/(7*pi)  -15.7523  -11.1385
    11  200*sqrt(3)/(11*pi)   10.0242   7.08815
V1_rms: 77.9697
THD_percent: 31.0842
```

![plot](images/06-Power-3.png)
<!-- /out -->

```python
lb.power.ac_voltage_controller(230, 60, 10)
```

<!-- out -->
```text
V_rms: 206.296
I_rms: 20.6296
P: 4255.8
pf: 0.896939
```
<!-- /out -->

## Transmission

```python
lb.power.per_unit(100, 132, Z="20+50j")
```

<!-- out -->
```text
Z_base: 174.24
I_base: 437.387
Z_pu: (0.114784+0.286961j)
```
<!-- /out -->

```python
lb.power.line_constants(lb.power.gmd_gmr([(0, 0), (4, 0), (8, 0)], radius=0.01).GMD, r=0.01)
```

<!-- out -->
```text
L_per_km: 0.0012945
C_per_km: 8.94052e-09
X_L_per_km: 0.40668
L_total: 0.0012945
C_total: 8.94052e-09
charging_X_C: 356031
```
<!-- /out -->

```python
line = lb.power.abcd_line("0.1+0.5j", "3e-6j", 200, "nominal_pi")
line, lb.power.line_performance(line, 220, 100, 0.8)
```

<!-- out -->
```text
(A: (0.97+0.006j)
B: (20+100j)
C: (-1.8e-06+0.000591j)
D: (0.97+0.006j)
check_AD_minus_BC: 1, V_S_line_kV: 259.674
V_S_angle_deg: 8.85133
I_S: '279.9∠-24.1°'
pf_S: 0.839165
regulation_percent: 21.682
efficiency_percent: 94.6578
P_S_MW: 105.644)
```
<!-- /out -->

```python
lb.power.sag(0.6, 300, 2000), lb.power.string_efficiency(3, 0.1, V=33), lb.power.corona(1, 200, 0.9, V_kV=110)
```

<!-- out -->
```text
(sag: 3.375
conductor_length: 300.101
resultant_load: 0.6, fractions_top_to_bottom: [0.293255, 0.322581, 0.384164]
string_efficiency_percent: 86.7684
disc_voltages: [9.67742, 10.6452, 12.6774], delta: 0.999732
V_disruptive_kV: 100.588
peek_loss_kW_per_km_per_phase: 1.13814)
```
<!-- /out -->

## Load flow

```python
Y = lb.power.ybus([(1, 2, "0.02+0.04j", 0), (1, 3, "0.01+0.03j", 0), (2, 3, "0.0125+0.025j", 0)]).Y
lb.power.load_flow(Y, [{"type": "slack", "V": 1.05},
                       {"type": "PQ", "P": -2.566, "Q": -1.102},
                       {"type": "PQ", "P": -1.386, "Q": -0.452}])
```

<!-- out -->
```text
iterations:
    iter               V1                V2                V3  max mismatch
    ────  ───────────────  ────────────────  ────────────────  ────────────
       1  1.05000∠0.0000°   1.00000∠0.0000°   1.00000∠0.0000°      2.07e+00
       2  1.05000∠0.0000°  0.98420∠-3.4602°  1.00319∠-2.8446°      5.22e-02
       3  1.05000∠0.0000°  0.98184∠-3.5034°  1.00125∠-2.8624°      1.71e-04
       4  1.05000∠0.0000°  0.98184∠-3.5035°  1.00125∠-2.8624°      1.49e-09
buses:
    bus       |V|  angle (°)   P inj   Q inj
    ───  ────────  ─────────  ──────  ──────
      1      1.05          0   4.095    1.89
      2  0.981835   -3.50353  -2.566  -1.102
      3   1.00125   -2.86241  -1.386  -0.452
losses: 0.143
```
<!-- /out -->

## Faults

```python
lb.power.symmetrical_components("10", "0", "0")
```

<!-- out -->
```text
V0: '3.333∠0°'
V1: '3.333∠0°'
V2: '3.333∠0°'
exact: [10/3, 10/3, 10/3]
```
<!-- /out -->

```python
lb.power.fault("LG", "0.25j", "0.35j", "0.1j"), lb.power.fault("LLG", "0.25j", "0.35j", "0.1j")
```

<!-- out -->
```text
(I0: '1.429∠-90°'
I1: '1.429∠-90°'
I2: '1.429∠-90°'
Ia: '4.286∠-90°'
Ib: 0
Ic: 0
I_fault_mag: 4.28571
ground_current: '4.286∠-90°', I0: '2.373∠90°'
I1: '3.051∠-90°'
I2: '0.678∠90°'
Ia: 0
Ib: '4.806∠132.2°'
Ic: '4.806∠47.78°'
I_fault_mag: 4.80591
ground_current: '7.119∠90°')
```
<!-- /out -->

## Stability and dispatch

```python
lb.power.equal_area(1, 2, 0, 2, H=5, f=50)
```

<!-- out -->
```text
delta0_deg: 30
delta_max_deg: 150
delta_cr_deg: 79.562
t_cr: 0.234668
```
<!-- /out -->

```python
lb.power.swing_equation(5, 50, 0.8, 0.3, 1.8, Pmax_pre=2, t_clear=0.15, t_end=2, plot=True)
```

<!-- out -->
```text
delta0_deg: 23.5782
max_delta_deg: 55.0286
stable: True
```

![plot](images/06-Power-4.png)
<!-- /out -->

```python
lb.power.economic_dispatch(["0.004P^2 + 5.3P + 500", "0.006P^2 + 5.5P + 400", "0.009P^2 + 5.8P + 200"], 800)
```

<!-- out -->
```text
lambda_: 8.5
dispatch:
    unit    P  dC/dP  
    ────  ───  ─────  
       1  400    8.5  
       2  250    8.5  
       3  150    8.5  
total_cost: 6682.5
```
<!-- /out -->

## Drives, switchgear, measurements

```python
lb.power.drive_dynamics(2, "100 - 0.5 omega", "0.5 omega")
```

<!-- out -->
```text
equilibria:
      ω  steady state
    ───  ────────────
    100        stable
omega_t:
                   -0.5⋅t
    100.0 - 100.0⋅ℯ      
```
<!-- /out -->

```python
lb.power.restriking_voltage(9000, "6m", "0.01u"), lb.power.travelling_wave(100, 400, 40)
```

<!-- out -->
```text
(f_n: 20546.8
peak: 18000
t_peak: 2.43347e-05
max_RRRV: 1161900000
average_RRRV: 739685000, transmitted_V: 18.1818
reflected_V: -81.8182
transmitted_I: 0.454545
reflected_I: 0.204545
refraction_coeff: 0.181818
reflection_coeff: -0.818182)
```
<!-- /out -->

```python
lb.power.meter_extension(5, "1m", I=1), lb.power.error_propagation("V^2/R", {"V": 100, "R": 50}, {"V": 1, "R": 0.5})
```

<!-- out -->
```text
(R_shunt: 0.00500501
multiplying_power: 1000, value: 200
terms:
    variable     ∂f/∂x  contribution
    ────────  ────────  ────────────
           V     2*V/R             4
           R  -V^2/R^2             2
limiting_error: 6
relative_percent: 3)
```
<!-- /out -->
