# 03 · Electronics and digital logic

**Use it for** device circuits (diodes, transistors, op-amps), oscillators, amplifiers and digital design.

## Diodes

Operating point with the exponential model, solved by symfn's Newton–Raphson (iterations shown):

```python
import lovebomb as lb

lb.electronics.diode_circuit(5, "1k", plot=True)
```

<!-- out -->
```text
V_D: 0.692544
I: 0.00430746
iterations:
    n          xₙ           f(xₙ)      f'(xₙ)        xₙ₊₁
    ─  ──────────  ──────────────  ──────────  ──────────
    0  0.69639792     -0.69639792  -194.40863  0.69281578
    1  0.69281578    -0.045857107  -169.38316  0.69254505
    2  0.69254505  -0.00023786617    -167.629  0.69254363
    3  0.69254363  -6.4891275e-09  -167.61985  0.69254363
```

![plot](images/03-Electronics-1.png)
<!-- /out -->

## Rectifiers and filters

The figures of merit come from integrating the output over a cycle.

```python
lb.electronics.rectifier(10, "1k", "half")
```

<!-- out -->
```text
I_dc: 0.0031831
V_dc: 3.1831
I_rms: 0.005
ripple_factor: 1.21136
efficiency_percent: 40.5285
form_factor: 1.5708
PIV: 10
ripple_frequency: 50
TUF: 0.287
```
<!-- /out -->

```python
lb.electronics.rectifier(10, "1k", "bridge", C="100u")
```

<!-- out -->
```text
I_dc: 0.0063662
V_dc: 6.3662
I_rms: 0.00707107
ripple_factor: 0.483426
efficiency_percent: 81.0569
form_factor: 1.11072
PIV: 10
ripple_frequency: 100
TUF: 0.812
filter:
    V_ripple_pp: 1
    V_dc: 9.5
    ripple_factor: 0.0288675
```
<!-- /out -->

```python
lb.electronics.zener_regulator((15, 20), 10, Iz_min="5m", Pz_max=1, IL=("10m", "50m"))
```

<!-- out -->
```text
R_max: 90.9091
R_min: 90.9091
```
<!-- /out -->

## Transistor bias

BJT circuits are netlists with `Q` lines; each transistor becomes V_BE plus a β·I_B current source and the whole circuit is solved by MNA:

```python
lb.electronics.bjt_dc("""
VCC vcc 0 12
R1 vcc b 40k
R2 b 0 10k
RC vcc c 2k
RE e 0 1k
Q1 c b e beta=100
""")
```

<!-- out -->
```text
transistors:
     Q          I_B         I_C         I_E    V_CE  region
    ──  ───────────  ──────────  ──────────  ──────  ──────
    Q1  1.55963e-05  0.00155963  0.00157523  7.3055  active
nodes:
    node        V
    ────  ───────
     vcc       12
       b  2.27523
       c  8.88073
       e  1.57523
```
<!-- /out -->

```python
lb.electronics.bjt_bias("divider", 12, RC="2k", RE="1k", R1="40k", R2="10k", beta=100)
```

<!-- out -->
```text
I_B: 1.55963e-05
I_C: 0.00155963
I_E: 0.00157523
V_CE: 7.3055
region: 'active'
stability_S: 8.33945
```
<!-- /out -->

```python
lb.electronics.mosfet_bias(15, "3k", "1k", VG=5, Kn="0.5m", Vt=2)
```

<!-- out -->
```text
V_G: 5
V_GS: 3.64575
I_D: 0.00135425
V_DS: 9.58301
gm: 0.00164575
region: 'saturation'
```
<!-- /out -->

## Small signal

```python
lb.electronics.hybrid_pi("1m", 100, VA=100)
```

<!-- out -->
```text
gm: 0.0386817
r_pi: 2585.2
r_e: 25.852
r_o: 100000
```
<!-- /out -->

```python
lb.electronics.h_amplifier("1.1k", 50, "10k", hre="2.5e-4", hoe="25u", Rs="1k")
```

<!-- out -->
```text
A_I: -40
R_i: 1000
A_V: -400
Y_o: 1.90476e-05
R_o: 52500
A_VS: -200
```
<!-- /out -->

## Op-amp stages

```python
lb.electronics.opamp("integrator", R="10k", C="1u", vin="2 sin(100 t)")
```

<!-- out -->
```text
Vout: '−(1/RC)∫ v_in dt'
vout: 2⋅cos(100⋅t) - 2
```
<!-- /out -->

```python
lb.electronics.opamp("difference", R1="10k", R2="50k")
```

<!-- out -->
```text
Vout: -5⋅V₁ + 5⋅V₂
CMRR: '∞ when R2/R1 = R4/R3'
```
<!-- /out -->

## Oscillators from the Barkhausen criterion

The feedback network is a netlist; its transfer function is found by MNA and Im β(jω) = 0 is solved:

```python
lb.electronics.phase_shift_oscillator()
```

<!-- out -->
```text
beta:
                  3  3  3              
                 C ⋅R ⋅s               
    ───────────────────────────────────
     3  3  3      2  2  2              
    C ⋅R ⋅s  + 6⋅C ⋅R ⋅s  + 5⋅C⋅R⋅s + 1
omega0:
     √6  
    ─────
    6⋅C⋅R
f0:
       √6   
    ────────
    12⋅π⋅C⋅R
beta_at_f0: -1/29
required_gain: 29
```
<!-- /out -->

```python
lb.electronics.wien_oscillator("10k", "10n")
```

<!-- out -->
```text
beta:
            10000⋅s         
    ────────────────────────
     2                      
    s  + 30000⋅s + 100000000
omega0: 10000
f0:
    5000
    ────
     π  
beta_at_f0: 1/3
required_gain: 3
```
<!-- /out -->

```python
lb.electronics.lc_oscillator("colpitts", L="10u", C1="1n", C2="10n")
```

<!-- out -->
```text
f0: 1669230
C_eq: 9.09091e-10
min_gain: 10
```
<!-- /out -->

## Power amplifiers, timers, feedback

```python
lb.electronics.power_amplifier("B", 20, 8)
```

<!-- out -->
```text
P_in: 31.831
P_out: 25
efficiency_percent: 78.5398
P_dissipated: 6.83099
max_dissipation_total: 10.1321
max_efficiency_percent: 78.5398
```
<!-- /out -->

```python
lb.electronics.timer555("astable", "1k", "10k", "10n")
```

<!-- out -->
```text
t_high: 7.62462e-05
t_low: 6.93147e-05
period: 0.000145561
f: 6869.98
duty_percent: 52.381
```
<!-- /out -->

```python
lb.electronics.feedback_amp(1000, 0.05, f_H="20k", topology="voltage-series")
```

<!-- out -->
```text
A_f: 19.6078
desensitivity: 51
loop_gain: 50
D_dB: 34.1514
f_H_feedback: 1020000
R_in: 'R_i × D'
R_out: 'R_o / D'
```
<!-- /out -->

## Digital logic

Quine–McCluskey with every step:

```python
lb.electronics.quine_mccluskey([0, 1, 2, 5, 6, 7, 8, 9, 10, 14], 4)
```

<!-- out -->
```text
rounds:
    round  ones  implicant     covers
    ─────  ────  ─────────  ─────────
        1     0       0000          0
        1     1       0001          1
        1     1       0010          2
        1     1       1000          8
        1     2       0101          5
        1     2       0110          6
        1     2       1001          9
        1     2       1010         10
        1     3       0111          7
        1     3       1110         14
        2     0       -000        0,8
        2     0       00-0        0,2
        2     0       000-        0,1
        2     1       -001        1,9
        2     1       -010       2,10
        2     1       0-01        1,5
        2     1       0-10        2,6
        2     1       10-0       8,10
        2     1       100-        8,9
        2     2       -110       6,14
        2     2       01-1        5,7
        2     2       011-        6,7
        2     2       1-10      10,14
        3     0       -0-0   0,2,8,10
        3     0       -00-    0,1,8,9
        3     1       --10  2,6,10,14
prime_implicants: ["A'C'D", "A'BD", "A'BC", "B'C'", "B'D'", "CD'"]
chart:
      PI   term  0  1  2  5  6  7  8  9  10  14
    ────  ─────  ─  ─  ─  ─  ─  ─  ─  ─  ──  ──
    0-01  A'C'D     ×     ×                    
    01-1   A'BD           ×     ×              
    011-   A'BC              ×  ×              
    -00-   B'C'  ×  ×              ×  ×        
    -0-0   B'D'  ×     ×           ×      ×    
    --10    CD'        ×     ×            ×   ×
essential: ["B'C'", "CD'"]
minimal_SOP: "B'C' + CD' + A'BD"
```
<!-- /out -->

```python
lb.electronics.kmap([1, 3, 7, 11, 15], 4, dont_cares=[0, 2, 5], pos=True, plot=True)
```

<!-- out -->
```text
minimal_POS: "(D)(A' + C)"
```

![plot](images/03-Electronics-2.png)
<!-- /out -->

Counter design (excitation table and minimised inputs, unused states as don't-cares):

```python
lb.electronics.counter_design([0, 1, 3, 7, 6, 4], "JK")
```

<!-- out -->
```text
excitation:
    present  next  J2  K2  J1  K1  J0  K0
    ───────  ────  ──  ──  ──  ──  ──  ──
        000   001   0   X   0   X   1   X
        001   011   0   X   1   X   X   0
        011   111   1   X   X   0   X   0
        100   000   X   1   0   X   0   X
        110   100   X   0   X   1   0   X
        111   110   X   0   X   0   X   1
inputs:
    J2: 'Q1'
    K2: "Q1'"
    J1: 'Q0'
    K1: "Q0'"
    J0: "Q2'"
    K0: 'Q2'
unused_states: [2, 5]
```
<!-- /out -->

Codes and number systems:

```python
lb.electronics.convert("10110.101", 2, 10), lb.electronics.twos_complement(-5), lb.electronics.gray(5, 3), lb.electronics.bcd(259)
```

<!-- out -->
```text
('22.625', '11111011', '111', '0010 0101 1001')
```
<!-- /out -->

```python
lb.electronics.hamming("1011"), lb.electronics.hamming(received="0111011")
```

<!-- out -->
```text
(codeword: '0110011'
parity_bits: 3
positions: 'parity at 1, 2, 4', syndrome: 4
error_position: 4
corrected: '0110011')
```
<!-- /out -->

## Data converters

```python
lb.electronics.adc_dac(8, 5, code="10000000", Vin=3.3)
```

<!-- out -->
```text
levels: 256
LSB: 0.0195312
resolution_percent: 0.392157
max_quantisation_error: 0.00976562
SNR_dB: 49.92
V_out: 2.5
code: '10101000'
```
<!-- /out -->
