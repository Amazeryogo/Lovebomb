# 01 · Circuits

**Use it for** network analysis, theorems, transients and two-port / synthesis problems — written as SPICE-style netlists and solved by modified nodal analysis.

## Netlists

One element per line; ground is `0` or `gnd`; `*`/`#` start comments.

| Line | Meaning |
|------|---------|
| `R1 a b 10k` | resistor |
| `C1 a b 1u ic=5` | capacitor with initial voltage V(a) − V(b) |
| `L1 a b 10m ic=0.2` | inductor with initial current a → b |
| `K1 L1 L2 0.9` | coupling coefficient between two inductors |
| `V1 a b 12` | voltage source, + at `a` (value may be `10 e^(-2t)`, `230∠30`) |
| `I1 a b 2m` | current source pushing current from `a` through itself to `b` |
| `E1 a b c d 10` | VCVS: V(a,b) = 10·V(c,d) |
| `G1 a b c d gm` | VCCS: gm·V(c,d) from `a` to `b` |
| `F1 a b V1 50` | CCCS: 50·I(V1) |
| `H1 a b V1 1k` | CCVS: V(a,b) = 1k·I(V1) |
| `OA1 p n out` | ideal op-amp |

## DC operating point

```python
import lovebomb as lb

c = lb.circuits.Circuit("""
V1 1 0 10
R1 1 2 2
R2 2 0 3
""")
c.dc()
```

<!-- out -->
```text
nodes:
    node  V [V]
    ────  ─────
       1     10
       2      6
elements:
    element  V [V]  I [A]  P [W]
    ───────  ─────  ─────  ─────
    V1          10     -2    -20
    R1           4      2      8
    R2           6      2     12
power_balance: supplied 20.0 W = absorbed 20.0 W
```
<!-- /out -->

Element currents follow the passive sign convention (a source delivering power shows a negative `P`). Individual quantities:

```python
r = c.dc()
r.v("2"), r.i("R1"), r.p("V1")
```

<!-- out -->
```text
(6, 2, -20)
```
<!-- /out -->

## Dependent sources and Thevenin

```python
d = lb.circuits.Circuit("""
V1 1 0 12
R1 1 2 4
R2 2 0 6
G1 2 0 2 0 0.1
""")
d.thevenin("2")
```

<!-- out -->
```text
V_th: 5.80645
R_th: 1.93548
I_N: 3
exact: {'V_th': 180/31, 'R_th': 60/31, 'I_N': 3}
```
<!-- /out -->

`max_power` gives the matched load:

```python
d.max_power("2")
```

<!-- out -->
```text
R_L: 1.93548
P_max: 4.35484
rule: R_L = R_th, P = V_th²/(4R_th)
```
<!-- /out -->

## Op-amps

```python
amp = lb.circuits.Circuit("""
Vin in 0 1
R1 in n 1k
Rf n out 10k
OA1 0 n out
""")
amp.solve_for("out"), amp.transfer("V(out)", "Vin")
```

<!-- out -->
```text
(-10, G(s) = -10)
```
<!-- /out -->

## Superposition

```python
two = lb.circuits.Circuit("""
V1 1 0 10
R1 1 2 2
R2 2 0 4
I1 0 2 3
""")
two.superposition("V(2)")
```

<!-- out -->
```text
Superposition for V(2)
source     V(2)
──────  ───────
V1      6.66667
I1            4
total   10.6667
```
<!-- /out -->

## AC phasors

Source phasors are RMS, so `S = V I*`.

```python
ac = lb.circuits.Circuit("""
V1 1 0 100
R1 1 2 3
L1 2 0 4
""")
ac.ac(omega=1)
```

<!-- out -->
```text
nodes:
    node  V [V]
    ────  ─────────
       1  100
       2  80∠36.87°
elements:
    element  V [V]       I [A]       S = V I* [VA]
    ───────  ──────────  ──────────  ─────────────
    V1       100         20∠126.9°   (-1200-1600j)
    R1       60∠-53.13°  20∠-53.13°  1200
    L1       80∠36.87°   20∠-53.13°  1600j
```
<!-- /out -->

## Transients by Laplace

Constant sources are steps at t = 0; `ic=` sets initial states. `transient` inverts lovebomb's Laplace solution.

```python
rlc = lb.circuits.Circuit("""
V1 1 0 10
R1 1 2 2
L1 2 3 1
C1 3 0 0.25
""")
rlc.transient("V(3)", "I(L1)")
```

<!-- out -->
```text
V(3):
                -t    ⎛       π⎞
         20⋅√3⋅ℯ  ⋅sin⎜√3⋅t + ─⎟
                      ⎝       3⎠
    10 - ───────────────────────
                    3           
I(L1):
           -t          
    10⋅√3⋅ℯ  ⋅sin(√3⋅t)
    ───────────────────
             3         
```
<!-- /out -->

```python
rlc.plot("V(3)", "I(L1)", t=[0, 8])
```

<!-- out -->
![plot](images/01-Circuits-1.png)
<!-- /out -->

### Switching problems

Steady state before the switch → initial conditions after it:

```python
before = lb.circuits.Circuit("V1 1 0 10\nR1 1 2 2\nL1 2 0 1")
after = lb.circuits.Circuit("R1 2 0 4\nL1 2 0 1").with_ics(before.initial_conditions())
after.transient("I(L1)")
```

<!-- out -->
```text
I(L1):
       -4⋅t
    5⋅ℯ    
```
<!-- /out -->

## Network functions

```python
rc = lb.circuits.Circuit("Vin 1 0 1\nR1 1 2 1k\nC1 2 0 1u")
H = rc.transfer("V(2)", "Vin")
H, H.poles
```

<!-- out -->
```text
(G(s) = 1000/(s + 1000), [-1000])
```
<!-- /out -->

## Graph theory: incidence, tie-sets, cut-sets, loop analysis

```python
g = lb.circuits.Circuit("""
V1 1 0 10
R1 1 2 2
R2 2 0 4
R3 2 3 1
V2 3 0 5
""")
g.loop_analysis()
```

<!-- out -->
```text
tree: ['V1', 'V2', 'R1']
chords: ['R2', 'R3']
B:
    ⎡-1  1  1  0  0⎤
    ⎢              ⎥
    ⎣-1  1  0  1  1⎦
equations: [Eq(6*I1 + 2*I2 - 10, 0), Eq(2*I1 + 3*I2 - 5, 0)]
loop_currents:
    loop  chord   current
    ────  ─────  ────────
    I1    R2      1.42857
    I2    R3     0.714286
branch_currents:
    branch   current
    ──────  ────────
    V1      -2.14286
    R1       2.14286
    R2       1.42857
    R3      0.714286
    V2      0.714286
```
<!-- /out -->

```python
g.cutset()
```

<!-- out -->
```text
tree: ['V1', 'V2', 'R1']
chords: ['R2', 'R3']
branches: ['V1', 'R1', 'R2', 'R3', 'V2']
Q:
    ⎡1  0  1   1   0⎤
    ⎢               ⎥
    ⎢0  0  0   -1  1⎥
    ⎢               ⎥
    ⎣0  1  -1  -1  0⎦
check: Q·Bᵀ = 0: True
```
<!-- /out -->

## Two-ports

From a circuit, or from any parameter set; conversions are automatic, interconnections use `+` (series), `|` (parallel), `*` (cascade).

```python
tp = lb.circuits.Circuit("R1 1 3 2\nR2 3 2 3\nR3 3 0 5").two_port(("1", "0"), ("2", "0"), mode="dc")
tp
```

<!-- out -->
```text
Z:
    ⎡7  5⎤
    ⎢    ⎥
    ⎣5  8⎦
Y:
    ⎡8/31   -5/31⎤
    ⎢            ⎥
    ⎣-5/31  7/31 ⎦
h:
    ⎡31/8  5/8⎤
    ⎢         ⎥
    ⎣-5/8  1/8⎦
g:
    ⎡1/7  -5/7⎤
    ⎢         ⎥
    ⎣5/7  31/7⎦
ABCD:
    ⎡7/5  31/5⎤
    ⎢         ⎥
    ⎣1/5  8/5 ⎦
reciprocal: True
symmetric: False
```
<!-- /out -->

```python
(tp * tp).T, tp.input_impedance(10)
```

<!-- out -->
```text
(Matrix([
[16/5, 93/5],
[ 3/5, 19/5]]), 101/18)
```
<!-- /out -->

## Synthesis (Foster and Cauer)

```python
lb.circuits.foster1("2(s^2+1)(s^2+9)/(s(s^2+4))")
```

<!-- out -->
```text
expansion:
             15⋅s       9 
    2⋅s + ────────── + ───
            ⎛ 2    ⎞   2⋅s
          2⋅⎝s  + 4⎠      
elements:
    term                element     value         ≈  connection
    ──────────────────  ───────  ────────  ────────  ──────────
    2*s                 L               2         2  series
    9/(2*s)             C        0.222222  0.222222  series
    15*s/(2*(s^2 + 4))  C        0.133333  0.133333  tank
    15*s/(2*(s^2 + 4))  L           1.875     1.875  tank
form: Z(s) = k∞ s + k₀/s + Σ 2kᵢ s/(s² + ωᵢ²)  (series connection)
```
<!-- /out -->

```python
lb.circuits.cauer1("(s^4+4s^2+3)/(s^3+2s)")
```

<!-- out -->
```text
continued_fraction: s + 1/(s/2 + 1/(4*s + 1/(s/6)))
elements:
    step  removed from  term  element     value         ≈  position
    ────  ────────────  ────  ───────  ────────  ────────  ──────────
       1  Z             s     L               1         1  series arm
       2  Y             s/2   C             0.5       0.5  shunt arm
       3  Z             4*s   L               4         4  series arm
       4  Y             s/6   C        0.166667  0.166667  shunt arm
form: repeatedly remove the pole at infinity, invert
```
<!-- /out -->

```python
lb.circuits.is_positive_real("(s+1)/(s+2)")
```

<!-- out -->
```text
coefficients_real_positive: True
degree_difference_le_1: True
poles_zeros_in_closed_LHP: True
jw_poles_simple_positive_residue: True
Re F(jw) >= 0: True
positive_real: True
```
<!-- /out -->

## Resonance, waveforms, power

```python
lb.circuits.resonance(10, "0.1", "10u")
```

<!-- out -->
```text
omega0: 1000
f0: 159.155
Q: 10
bandwidth_rad: 100
bandwidth_Hz: 15.9155
omega1: 951.249
omega2: 1051.25
Z_at_resonance: 10
```
<!-- /out -->

```python
lb.circuits.waveform([("10 sin t", 0, "pi"), ("0", "pi", "2 pi")])
```

<!-- out -->
```text
average: 3.1831  (= 10/pi)
average_rectified: 3.1831  (= 10/pi)
rms: 5
peak: 10
form_factor: 1.5708  (= pi/2)
form_factor_value: 1.5708
peak_factor: 2
peak_factor_value: 2
```
<!-- /out -->

```python
lb.circuits.power_factor_correction("10k", 0.7, 0.95, 230, 50)
```

<!-- out -->
```text
Q_before: 10202
Q_after: 3286.84
Q_C: 6915.2
C: 0.000416101
C_uF: 416.101
```
<!-- /out -->

## Three-phase

```python
lb.circuits.three_phase(400, "8+6j", "delta")
```

<!-- out -->
```text
V_phase: 400
I_phase: 40
I_line: 69.282
pf: 0.8
P: 38400
Q: 28800
S: 48000
wattmeters:
    W1: 27513.8
    W2: 10886.2
```
<!-- /out -->

```python
lb.circuits.two_wattmeter(5000, 2000)
```

<!-- out -->
```text
P: 7000
Q: 5196.15
phi_deg: 36.5868
pf: 0.802955
```
<!-- /out -->

## Bridges and Δ–Y

```python
lb.circuits.hay(1000, 500, 800, "0.5u", 1000)
```

<!-- out -->
```text
L_x: 0.0183999
R_x: 363.2
Q: 0.31831
```
<!-- /out -->

```python
lb.circuits.star_to_delta(1, 2, 3)
```

<!-- out -->
```text
Rab: 3.66667  (= 11/3)
Rbc: 11
Rca: 5.5  (= 11/2)
```
<!-- /out -->
