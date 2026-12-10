# 02 · Control systems

**Use it for** time and frequency response, stability tests, compensator design and state-space methods.

## Transfer functions

```python
import lovebomb as lb

G = lb.control.TF("10/(s(s+2)(s+5))")
G, G.poles, G.type
```

<!-- out -->
```text
(G(s) = 10/(s*(s + 2)*(s + 5)), [-5, -2, 0], 1)
```
<!-- /out -->

Closed loop and responses (exact inverse Laplace when the denominator splits, numeric partial fractions otherwise):

```python
T = G.feedback()
T, T.step()
```

<!-- out -->
```text
(G(s) = 10/(s^3 + 7*s^2 + 10*s + 10), (-0.98089937*sin(1.1234839*t) - 0.92461143*cos(1.1234839*t))*exp(-0.74215459*t) + 1.0 - 0.075388571*exp(-5.5156908*t))
```
<!-- /out -->

```python
lb.control.TF("25/(s^2+6s+25)").specs()
```

<!-- out -->
```text
omega_n: 5
zeta: 0.6  (= 3/5)
damping: underdamped
omega_d: 4
t_r: 0.553574
t_p: 0.785398
Mp_percent: 9.47802
t_s_2pct: 1.33333
t_s_5pct: 1
final_value: 1
rise_time_10_90: 0.3708
peak_time: 0.7854
overshoot_percent: 9.47802
settling_time: 1.1886
```
<!-- /out -->

```python
G.steady_state_errors()
```

<!-- out -->
```text
type: 1
Kp: inf  (= ∞)
Kv: 1
Ka: 0
e_step: 0
e_ramp: 1
e_parabola: inf  (= ∞)
```
<!-- /out -->

```python
T.plot_step()
```

<!-- out -->
![plot](images/02-Control-1.png)
<!-- /out -->

## Routh–Hurwitz

Both special cases are handled: a zero first element (ε) and a row of zeros (auxiliary polynomial).

```python
lb.control.routh("s^5+2s^4+24s^3+48s^2-25s-50")
```

<!-- out -->
```text
array:
    Routh array
    power       c1   c2   c3
    ─────  ───────  ───  ───
    s^5          1   24  -25
    s^4          2   48  -50
    s^3          8   96    0
    s^2         24  -50    0
    s^1    112.667    0    0
    s^0        -50    0    0
first_column: [1, 2, 8, 24, 112.667, -50]
notes: ['row s^3 was all zeros → replaced by d/ds of A(s) = 2*s^4 + 48*s^2 - 50']
sign_changes: 1
rhp_roots: 1
jw_axis_roots: [0 - 5j, 0 + 5j]
verdict: unstable
```
<!-- /out -->

With a gain symbol you get the stable range and the oscillation frequency at the margin:

```python
lb.control.TF("K/(s(s+1)(s+3))").routh()
```

<!-- out -->
```text
array:
    Routh array
    power  c1       c2
    ─────  ───────  ──
    s^3    1        3
    s^2    4        K
    s^1    3 - K/4  0
    s^0    K        0
first_column: [1, 4, 3 - K/4, K]
stable_for: 0 < K ∧ K < 12
K_marginal: 12
omega_oscillation: 1.73205  (= √3)
marginal:
    K: 12
    omega: 1.73205  (= √3)
```
<!-- /out -->

## Root locus

```python
G.root_locus()
```

<!-- out -->
```text
poles: [-5, -2, 0]
zeros: []
branches: 3
centroid: -2.33333  (= -7/3)
asymptote_angles_deg: [60, 180, 300]
breakaway: [(-0.88037, 0.40607)]
jw_crossing:
    K: 7
    omega: 3.16228  (= √10)
```

![plot](images/02-Control-2.png)
<!-- /out -->

## Bode, margins, Nyquist

```python
G.margins()
```

<!-- out -->
```text
omega_gc: 0.89791
PM_deg: 55.641
omega_pc: 3.1623
GM_dB: 16.902
GM: 7
closed_loop: stable
```
<!-- /out -->

```python
G.bode()
```

<!-- out -->
![plot](images/02-Control-3.png)
<!-- /out -->

```python
lb.control.TF("(s+1)/(s (s-1) (s^2+4s+16))").nyquist()
```

<!-- out -->
```text
P_open_loop_RHP: 1
N_clockwise: 1
Z_closed_loop_RHP: 2
closed_loop: unstable (2 RHP poles)
```

![plot](images/02-Control-4.png)
<!-- /out -->

## Signal-flow graphs (Mason)

```python
lb.control.mason([("R", "1", 1), ("1", "2", "G1"), ("2", "3", "G2"), ("3", "C", 1),
                  ("3", "2", "-H1"), ("3", "1", "-H2")], "R", "C")
```

<!-- out -->
```text
forward_paths:
    path       P_k    Δ_k
    ─────────  ─────  ───
    R→1→2→3→C  G1*G2    1
loops:
    loop     gain
    ───────  ─────────
    2→3→2    -G2*H1
    1→2→3→1  -G1*G2*H2
non_touching_pairs: None
Delta: G₁⋅G₂⋅H₂ + G₂⋅H₁ + 1
transfer:
           G₁⋅G₂        
    ────────────────────
    G₁⋅G₂⋅H₂ + G₂⋅H₁ + 1
```
<!-- /out -->

## Controllers

```python
ku = lb.control.ultimate_gain("1/(s (s+1) (s+5))")
ku, lb.control.ziegler_nichols(Ku=ku.K_u, Pu=ku.P_u)
```

<!-- out -->
```text
(K_u: 30
omega_u: 2.23607  (= √5)
P_u: 2.80993  (= 2·√(5)·pi/5), Ziegler–Nichols settings
controller   K_p      T_i       T_d
──────────  ────  ───────  ────────
P             15
PI          13.5   2.3416
PID           18  1.40496  0.351241)
```
<!-- /out -->

```python
lb.control.lead_design("4/(s (s+2))", pm=50, Kv=20)
```

<!-- out -->
```text
K: 10
phi_m_deg: 37.036
alpha: 0.248193
T: 0.226722
omega_m: 8.85345
compensator: G(s) = 10.0*(0.226721759881028*s + 1.0)/(0.0562706842769893*s + 1.0)
new_margins:
    omega_gc: 8.8479
    PM_deg: 49.773
    omega_pc: None
    GM_dB: inf
    closed_loop: stable
```
<!-- /out -->

## State space

```python
sys = lb.control.StateSpace("0 1; -2 -3", "0; 1", "1 0")
sys.tf(), sys.stm()
```

<!-- out -->
```text
(G(s) = 1/((s + 1)*(s + 2)), Matrix([
[   2*exp(-t) - exp(-2*t),    exp(-t) - exp(-2*t)],
[-2*exp(-t) + 2*exp(-2*t), -exp(-t) + 2*exp(-2*t)]]))
```
<!-- /out -->

```python
sys.controllability().controllable, sys.place([-4, -5]), sys.observer([-10, -10]).L
```

<!-- out -->
```text
(True, K: [18  6]
desired: (s + 4)⋅(s + 5)
closed_loop_A:
    ⎡ 0   1 ⎤
    ⎢       ⎥
    ⎣-20  -9⎦, Matrix([
[17],
[47]]))
```
<!-- /out -->

```python
sys.response("1", x0="[1, 0]")
```

<!-- out -->
```text
x:
    ⎡           -2⋅t⎤
    ⎢1    -t   ℯ    ⎥
    ⎢─ + ℯ   - ─────⎥
    ⎢2           2  ⎥
    ⎢               ⎥
    ⎢    -t    -2⋅t ⎥
    ⎣ - ℯ   + ℯ     ⎦
y:
    ⎡           -2⋅t⎤
    ⎢1    -t   ℯ    ⎥
    ⎢─ + ℯ   - ─────⎥
    ⎣2           2  ⎦
```
<!-- /out -->

```python
lb.control.TF("(s+3)/(s^2+3s+2)").ss()
```

<!-- out -->
```text
A:
    ⎡0   1 ⎤
    ⎢      ⎥
    ⎣-2  -3⎦
B:
    ⎡0⎤
    ⎢ ⎥
    ⎣1⎦
C: [3  1]
D: [0]
```
<!-- /out -->

## Lyapunov and describing functions

```python
lb.control.lyapunov("0 1; -2 -3")
```

<!-- out -->
```text
P:
    ⎡5/4  1/4⎤
    ⎢        ⎥
    ⎣1/4  1/4⎦
leading_minors: [1.25, 0.25]
positive_definite: True
verdict: asymptotically stable
```
<!-- /out -->

```python
lb.control.limit_cycle("10/(s (s+1) (s+2))", "relay", M=1)
```

<!-- out -->
```text
omega: 1.41421  (= √2)
G_at_crossing: -1.66667  (= -5/3)
amplitude: 2.12207  (= 20/(3·pi))
```
<!-- /out -->
