# 04 · Signals, DSP and communication

**Use it for** signals & systems, digital signal processing, analog/digital communication, information theory and antennas.

## Signals and systems

```python
import lovebomb as lb

lb.signals.energy_power("e^(-2t) u(t)"), lb.signals.energy_power("5 cos(3 t)")
```

<!-- out -->
```text
(energy: 0.25  (= 1/4)
power: 0
kind: energy signal, energy: inf  (= ∞)
power: 12.5  (= 25/2)
kind: power signal)
```
<!-- /out -->

System properties are checked symbolically (linearity by superposition, time invariance by shifting):

```python
lb.signals.system_properties("y(t) = t x(t)")
```

<!-- out -->
```text
system: y(t) = t x(t)
linear: True
time_invariant: False
causal: True
memoryless: True
note: stability needs the impulse response: use stability(h)
```
<!-- /out -->

```python
lb.signals.system_properties("y[n] = x[n] + x[n-1]")
```

<!-- out -->
```text
system: y[n] = x[n] + x[n-1]
linear: True
time_invariant: True
causal: True
memoryless: False
note: stability needs the impulse response: use stability(h)
```
<!-- /out -->

```python
lb.signals.stability("e^(-2t) u(t)")
```

<!-- out -->
```text
absolute_sum: 0.5  (= 1/2)
BIBO_stable: True
```
<!-- /out -->

## Convolution

Continuous signals written with steps (any start time) go through lovebomb's Laplace pair:

```python
lb.signals.convolve("u(t+1) - u(t-1)", "u(t+1) - u(t-1)")
```

<!-- out -->
```text
y: (-2⋅t⋅θ(t) + t + (t - 2)⋅θ(t - 2) + 2)⋅θ(t + 2)
starts_at: -2
method: Laplace: Y(s) = X(s)H(s) (signals shifted to start at 0)
```
<!-- /out -->

```python
lb.signals.convolve_discrete([1, 2, 3], [1, 1])
```

<!-- out -->
```text
y: [1, 3, 5, 3]
starts_at: 0
table:
    n  y[n]  terms
    ─  ────  ───────────────────
    0     1  x[0]h[0]
    1     3  x[0]h[1] + x[1]h[0]
    2     5  x[1]h[1] + x[2]h[0]
    3     3  x[2]h[1]
```
<!-- /out -->

```python
lb.signals.convolve_discrete([1, 2, 3, 4], [1, 1, 1], circular=4)
```

<!-- out -->
```text
matrix_method:
    ⎡1  0  1  1⎤
    ⎢          ⎥
    ⎢1  1  0  1⎥
    ⎢          ⎥
    ⎢1  1  1  0⎥
    ⎢          ⎥
    ⎣0  1  1  1⎦
y: [8, 7, 6, 9]
```
<!-- /out -->

## Sampling

```python
lb.signals.sampling([100, 300], 400)
```

<!-- out -->
```text
f_max: 300
nyquist_rate: 600
nyquist_interval: 0.00166667
at_fs:
      f  appears at
    ───  ──────────  ───────
    100         100  ok
    300         100  aliased
adequate: False
```
<!-- /out -->

## z-domain

```python
lb.signals.difference_equation("y[n] - 3/4 y[n-1] + 1/8 y[n-2] = x[n]")
```

<!-- out -->
```text
H:
              2        
           8⋅z         
    ───────────────────
    (2⋅z - 1)⋅(4⋅z - 1)
zeros: [0, 0]
poles: [0.5, 0.25]
stable: True
ROC: |z| > 0.5 (causal)
impulse_response:
     -n ⎛ n + 1    ⎞
    4  ⋅⎝2      - 1⎠
```
<!-- /out -->

```python
lb.signals.freq_response_z("(1 + z^-1)/2")
```

<!-- out -->
```text
dc_gain: 1
nyquist_gain: 6.12323e-17
```

![plot](images/04-Signals-1.png)
<!-- /out -->

## DFT and FFT

```python
lb.signals.dft([1, 2, 3, 4]).table
```

<!-- out -->
```text
k     X[k]      |·|  angle (°)
─  ───────  ───────  ─────────
0       10       10          0
1  -2 + 2j  2.82843        135
2       -2        2        180
3  -2 - 2j  2.82843       -135
```
<!-- /out -->

```python
lb.signals.fft([1, 2, 3, 4, 4, 3, 2, 1])
```

<!-- out -->
```text
X: [20.0, (-5.82843-2.41421j), 0.0, (-0.171573-0.414214j), 0.0, (-0.171573+0.414214j), 0.0, (-5.82843+2.41421j)]
bit_reversed_order: [0, 4, 2, 6, 1, 5, 3, 7]
stages:
    stage                 values
    ────────────────────  ─────────────────────────────────────────────────────────────────────────────────────────────────────
    input (bit-reversed)  [1.0, 4.0, 3.0, 2.0, 2.0, 3.0, 4.0, 1.0]
    stage 1 (N=2)         [5.0, -3.0, 5.0, 1.0, 5.0, -1.0, 5.0, 3.0]
    stage 2 (N=4)         [10.0, (-3-1j), 0.0, (-3+1j), 10.0, (-1-3j), 0.0, (-1+3j)]
    stage 3 (N=8)         [20.0, (-5.8284-2.4142j), 0.0, (-0.17157-0.41421j), 0.0, (-0.17157+0.41421j), 0.0, (-5.8284+2.4142j)]
multiplications: 12 complex (vs 64 for the direct DFT)
```
<!-- /out -->

## Filter design

```python
lb.signals.fir_window(7, "pi/2", window="hamming")
```

<!-- out -->
```text
h: [-0.00848826, 0.0, 0.245099, 0.5, 0.245099, 0.0, -0.00848826]
table:
    n     h_d[n]  w[n]         h[n]
    ─  ─────────  ────  ───────────
    0  -0.106103  0.08  -0.00848826
    1          0  0.31            0
    2    0.31831  0.77     0.245099
    3        0.5     1          0.5
    4    0.31831  0.77     0.245099
    5          0  0.31            0
    6  -0.106103  0.08  -0.00848826
H:
       2        77       1        77         2   
    - ──── + ──────── + ──── + ──────── - ───────
      75⋅π          2      3          4         6
             100⋅π⋅z    2⋅z    100⋅π⋅z    75⋅π⋅z 
symmetric: True
```
<!-- /out -->

```python
lb.signals.butterworth(Ap=3, As=40, wp=1000, ws=5000)
```

<!-- out -->
```text
N: 3
omega_c: 1000.79
N_exact: 2.8628
poles: [(-500.396+866.711j), -1000.79, (-500.396-866.711j)]
H: G(s) = 1.2656182327132e+36/(1.26261662304396e+27*re(s)^3 + 3.78784986913188e+27*I*re(s)^2*im(s) + 2.52723273557934e+30*re(s)^2 - 3.78784986913188e+27*re(s)*im(s)^2 + 5.05446547115868e+30*I*re(s)*im(s) + 2.52923380827431e+33*re(s) - 1.26261662304396e+27*I*im(s)^3 - 2.52723273557934e+30*im(s)^2 + 2.52923380827431e+33*I*im(s) + 1.2656182327132e+36)
```
<!-- /out -->

```python
lb.signals.bilinear("2/((s+1)(s+2))", 1), lb.signals.impulse_invariance("2/((s+1)(s+2))", 1)
```

<!-- out -->
```text
(H_z:
             2   
      (z + 1)    
    ─────────────
    2⋅z⋅(3⋅z - 1)
mapping: s = 2(z − 1)/(z + 1), H_z:
      2⋅z       2⋅z  
    ─────── - ───────
         -1        -2
    z - ℯ     z - ℯ  
combined:
       2⋅ℯ⋅z⋅(-1 + ℯ)   
    ────────────────────
              ⎛   2    ⎞
    (ℯ⋅z - 1)⋅⎝z⋅ℯ  - 1⎠)
```
<!-- /out -->

## Modulation

```python
lb.signals.am(0.5, fc="1 MHz", fm="5k", Pc=100)
```

<!-- out -->
```text
mu_total: 0.5
P_carrier: 100
P_sidebands: 12.5
P_total: 112.5
efficiency_percent: 11.1111
I_ratio: 1.06066
bandwidth: 10000
sidebands: [995000.0, 1005000.0]
DSB_SC_saving_percent: 88.8889
SSB_saving_percent: 94.4444
```
<!-- /out -->

```python
lb.signals.fm(delta_f="75k", fm_="15k")
```

<!-- out -->
```text
beta: 5
carson_bandwidth: 180000
sidebands:
    n    J_n(β)  amplitude
    ─  ────────  ─────────
    0   -0.1776    -0.1776
    1  -0.32758   -0.32758
    2  0.046565   0.046565
    3   0.36483    0.36483
    4   0.39123    0.39123
    5   0.26114    0.26114
    6   0.13105    0.13105
    7  0.053376   0.053376
    8  0.018405   0.018405
significant_sidebands: 8
power_check: 1
```
<!-- /out -->

```python
lb.signals.pcm(8, fs="8k"), lb.signals.delta_modulation("0.1", "64k", Am=1, fm_="3k")
```

<!-- out -->
```text
(bits: 8
levels: 256
sampling_rate: 8000
bit_rate: 64000
min_bandwidth: 32000
SQNR_dB: 49.92, max_slope: 6400
signal_slope: 18849.6
slope_overload: True
max_amplitude: 0.339531)
```
<!-- /out -->

```python
lb.signals.ber("bpsk", 9.6), lb.signals.ber("qam", 12, M=16)
```

<!-- out -->
```text
(scheme: bpsk
EbN0: 9.12011
BER: 9.736e-6
formula: Q(√(2E_b/N₀)), scheme: qam
EbN0: 15.8489
BER: 0.0001387
formula: (4/k)(1 − 1/√M) Q(√(3kE_b/((M−1)N₀))))
```
<!-- /out -->

```python
lb.signals.ber_plot()
```

<!-- out -->
![plot](images/04-Signals-2.png)
<!-- /out -->

## Information theory and coding

```python
lb.signals.entropy(["1/2", "1/4", "1/8", "1/8"])
```

<!-- out -->
```text
H: 1.75  (= 7/4)
H_value: 1.75
H_max: 2
efficiency: 0.875
redundancy: 0.125
```
<!-- /out -->

```python
lb.signals.huffman([0.4, 0.2, 0.2, 0.1, 0.1])
```

<!-- out -->
```text
codes:
    symbol    p  code  length
    ──────  ───  ────  ──────
    s1      0.4    00       2
    s2      0.2    11       2
    s3      0.2    10       2
    s4      0.1   011       3
    s5      0.1   010       3
L_avg: 2.2
H: 2.12193
efficiency_percent: 96.4513
variance: 0.16
```
<!-- /out -->

```python
lb.signals.channel("0.9 0.1; 0.1 0.9", px=[0.5, 0.5]), lb.signals.shannon_capacity("3k", SNR_dB=30)
```

<!-- out -->
```text
(H_X: 1
H_Y: 1
I_XY: 0.531004
H_X_given_Y: 0.468996
H_Y_given_X: 0.468996
p_y: [0.5, 0.5]
capacity: 0.531004
optimal_input: [0.5, 0.5], C: 29901.7
SNR: 1000)
```
<!-- /out -->

```python
lb.signals.linear_block_code("1 0 0 1 1 0; 0 1 0 0 1 1; 0 0 1 1 0 1", received="110110")
```

<!-- out -->
```text
H:
    ⎡1  0  1  1  0  0⎤
    ⎢                ⎥
    ⎢1  1  0  0  1  0⎥
    ⎢                ⎥
    ⎣0  1  1  0  0  1⎦
codewords:
    message  codeword  weight
    ───────  ────────  ──────
        000    000000       0
        001    001101       3
        010    010011       3
        011    011110       4
        100    100110       3
        101    101011       4
        110    110101       4
        111    111000       3
d_min: 3
detects: 2
corrects: 1
syndrome: 011
error_bit: 2
corrected: 100110
```
<!-- /out -->

```python
lb.signals.crc("1101011011", "10011")
```

<!-- out -->
```text
remainder: 1110
frame: 11010110111110
```
<!-- /out -->

## Noise and links

```python
lb.signals.friis_noise(["2dB", "6dB"], ["10dB"]), lb.signals.friis(1, 10, 10, f="2.4G", d=1000)
```

<!-- out -->
```text
(F: 1.883
NF_dB: 2.7485
T_e: 256.07, wavelength: 0.124914
FSPL_dB: 100.052
P_r: 9.88096e-9
P_r_dBm: -50.052)
```
<!-- /out -->

```python
lb.signals.cellular(SIR_dB=18), lb.signals.hata(900, 50, 1.5, 5)
```

<!-- out -->
```text
(N: 7
Q: 4.58258
SIR: 73.5
SIR_dB: 18.6629, L_dB: 146.94)
```
<!-- /out -->

## Antennas

```python
lb.signals.directivity("sin(theta)^2"), lb.signals.dipole(kind="half")
```

<!-- out -->
```text
(P_rad: 8.37758  (= 8·pi/3)
U_max: 1
D: 1.5  (= 3/2)
D_dBi: 1.76091, R_rad: 73.1296
D: 1.64
D_dBi: 2.15
pattern: cos(π/2 cos θ)/sin θ
HPBW_deg: 78)
```
<!-- /out -->

```python
lb.signals.array_factor(4, 0.5, 0, plot=True)
```

<!-- out -->
```text
AF:
    sin(2⋅π⋅cos(θ))
    ───────────────
         ⎛π⋅cos(θ)⎞
    4⋅sin⎜────────⎟
         ⎝   2    ⎠
main_beam_deg: [90.0]
nulls_deg: [0.0, 60.0, 120.0, 180.0]
broadside_beta: 0
endfire_beta: -3.14159
```

![plot](images/04-Signals-3.png)
<!-- /out -->
