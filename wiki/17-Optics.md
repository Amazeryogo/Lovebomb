# 17 · Optics, lasers and fibres

**Use it for** wave optics, polarisation, geometrical optics, laser physics and optical-fibre communication.

## Interference

```python
import lovebomb as lb

lb.optics.young("0.5 mm", 1, "600n", n=3, plot=True)
```

<!-- out -->
```text
fringe_width: 0.0012
angular_width: 0.0012
bright_y: 0.0036
dark_y: 0.003
```

![plot](images/17-Optics-1.png)
<!-- /out -->

```python
lb.optics.thin_film(1.38, "550n", n_below=1.5), lb.optics.antireflection(1.5, "550n")
```

<!-- out -->
```text
(phase_flips: 2
relative_half_wave: False
t_constructive: [1.99275e-07, 3.98551e-07]
t_destructive: [9.96377e-08, 2.98913e-07], n_coating: 1.22474
thickness: 1.12268e-7)
```
<!-- /out -->

```python
lb.optics.newton_rings(R=1, D_n="4.2 mm", D_np="6.0 mm", p=10), lb.optics.michelson(N=1000, d="0.2945 mm")
```

<!-- out -->
```text
(wavelength: 4.59e-7, wavelength: 5.89e-7)
```
<!-- /out -->

## Diffraction

Secondary maxima from tan β = β (solved with lovebomb's Newton–Raphson):

```python
lb.optics.single_slit("0.1 mm", "600n", D=1)
```

<!-- out -->
```text
first_min_deg: 0.343777
secondary_maxima_beta: [4.4934, 7.7253, 10.904]
relative_intensities: [0.04719, 0.01648, 0.00834]
central_width: 0.012
```
<!-- /out -->

```python
lb.optics.double_slit("0.1 mm", "0.4 mm", "600n", plot=True)
```

<!-- out -->
```text
d_over_a: 4
missing_orders: [4, 8, 12]
fringes_in_central_max: 7
```

![plot](images/17-Optics-2.png)
<!-- /out -->

```python
lb.optics.grating(lines_per_m="6e5", wavelength="589n", order=1, N=12000), lb.optics.resolving_power(D=0.1, wavelength="550n")
```

<!-- out -->
```text
(d: 1.66667e-6
theta_deg: 20.6954
max_order: 2
dispersion_rad_per_m: 641387
resolving_power: 12000
min_dlambda: 4.90833e-11, theta_min_rad: 6.71e-6)
```
<!-- /out -->

## Polarisation

```python
lb.optics.malus(100, None, polarizers=[0, 45, 90]), lb.optics.brewster(1, 1.5), lb.optics.wave_plate("589n", 1.544, 1.553)
```

<!-- out -->
```text
(I: 12.5, theta_B_deg: 56.3099
refraction_deg: 33.6901, thickness: 1.63611e-5)
```
<!-- /out -->

## Lenses, mirrors and ray matrices

```python
lb.optics.thin_lens(f=20, u=-30, h=2), lb.optics.mirror(f=-15, u=-25), lb.optics.lensmaker(1.5, 20, -20)
```

<!-- out -->
```text
(v: 60
magnification: -2
image: real
orientation: inverted
image_height: -4, v: -37.5
magnification: -1.5, f: 20
power_dioptre: 0.05)
```
<!-- /out -->

```python
lb.optics.ray_matrix([("T", 10), ("L", 20), ("T", 5)])
```

<!-- out -->
```text
M:
    ⎡ 3/4   25/2⎤
    ⎢           ⎥
    ⎣-1/20  1/2 ⎦
det: 1
effective_focal_length: 20
```
<!-- /out -->

## Lasers

```python
lb.optics.einstein_coefficients("694.3n", A21="3.3e2"), lb.optics.population(wavelength="632.8n", T=300)
```

<!-- out -->
```text
(A_over_B: 4.9757e-14
B21: 6.63223e15
lifetime: 0.0030303, ratio: 1.217e-33)
```
<!-- /out -->

```python
lb.optics.laser_threshold(0.3, 0.99, 0.95, alpha=0.01), lb.optics.cavity_modes(0.3, "632.8n", linewidth="1.5G")
```

<!-- out -->
```text
(gain_threshold: 0.112239, mode_spacing: 4.99654e8
mode_number: 948167
modes_in_linewidth: 4)
```
<!-- /out -->

```python
lb.optics.coherence("632.8n", dlambda="0.01p"), lb.optics.gaussian_beam("0.5 mm", "632.8n", z=10)
```

<!-- out -->
```text
(coherence_length: 40.0436
coherence_time: 1.33571e-7, z_R: 1.24115
divergence_rad: 0.000402853
w_z: 0.00405944
R_z: 10.154)
```
<!-- /out -->

## Optical fibres

```python
lb.optics.fiber(1.48, 1.46, a="25u", wavelength="1.3u", L=1000)
```

<!-- out -->
```text
NA: 0.242487
acceptance_deg: 14.0334
Delta: 0.0134222
critical_deg: 80.57
V: 29.2998
modes: 429
single_mode: False
cutoff_wavelength: 1.58377e-5
intermodal_delay: 6.62621e-8
```
<!-- /out -->

```python
lb.optics.attenuation(P_in="1 mW", P_out="0.5 mW", L_km=10), lb.optics.link_budget(0, -30, 40, 0.35, connectors=2, splices=8)
```

<!-- out -->
```text
(loss_dB: 3.0103
alpha_dB_per_km: 0.30103, total_loss_dB: 15.8
available_dB: 30
spare_dB: 11.2
ok: True)
```
<!-- /out -->
