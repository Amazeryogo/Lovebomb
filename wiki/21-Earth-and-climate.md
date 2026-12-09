# 21 · Earth and climate science

**Use it for** seismology, geochronology, gravity and isostasy, atmospheric dynamics and climate energy balance.

## Seismology

```python
import lovebomb as lb

lb.earth.seismic_velocities(K="50G", mu="30G", rho=2700), lb.earth.sp_distance(10, 6, 3.5)
```

<!-- out -->
```text
(V_P: 5773.5
V_S: 3333.33
Vp_over_Vs: 1.73205
poisson: 0.25, distance: 84
origin_time_before_P: 14)
```
<!-- /out -->

```python
lb.earth.locate_epicentre([(0, 0), (100, 0), (0, 100)], [70.7, 70.7, 70.7])
```

<!-- out -->
```text
x: 49.9925
y: 49.9925
rms_misfit: 0.00871931
```
<!-- /out -->

```python
lb.earth.snell_layers([2, 4, 6], [1, 2, 3], angle0=20), lb.earth.refraction_survey(1.5, 4, t_intercept=0.05)
```

<!-- out -->
```text
(p: 0.17101
layers:
    layer                      angle (°)       Δx        Δt
    ─────  ─────────────────────────────  ───────  ────────
        1                             20  0.36397  0.532089
        2                        43.1602  1.87551  0.685453
        3  turned / critically refracted                   
offset_one_way: 2.23948
time_one_way: 1.21754
critical_angles_deg: [30.0, 41.8103], depth: 0.040452
critical_angle_deg: 22.0243)
```
<!-- /out -->

```python
lb.earth.magnitude(M0="1e20"), lb.earth.gutenberg_richter(data=[(3, 1000), (4, 110), (5, 9), (6, 1.2)])
```

<!-- out -->
```text
(Mw: 7.26333
energy_J: 4.95444e+15
energy_ratio_per_unit: 31.6228, a: 5.95103
b: 0.984961)
```
<!-- /out -->

## Geochronology

```python
lb.earth.radiometric_age(ratio=0.1, half_life="1.25e9")
```

<!-- out -->
```text
age: 171879000
lambda_: 5.54518e-10
```
<!-- /out -->

```python
lb.earth.isochron([(0.5, 0.7105), (1.0, 0.7176), (2.0, 0.7318), (3.0, 0.7460)], half_life="48.8e9")
```

<!-- out -->
```text
slope: 0.0142
initial_ratio: 0.7034
age: 992698000
r2: 1
```
<!-- /out -->

## Gravity and isostasy

```python
lb.earth.gravity_anomaly("sphere", drho=500, R=100, z=300, plot=True)
```

<!-- out -->
```text
delta_g:
       13.3486⋅π   
    ───────────────
                3/2
    ⎛ 2        ⎞   
    ⎝x  + 90000⎠   
peak_mGal: 0.155318
half_width: 229.885
```

![plot](images/21-Earth-and-climate-1.png)
<!-- /out -->

```python
lb.earth.bouguer(979_800, 979_750, 200), lb.earth.isostasy(3000)
```

<!-- out -->
```text
(free_air_correction: 61.72
bouguer_correction: 22.3938
free_air_anomaly: 111.72
bouguer_anomaly: 89.3262, root: 16800
total_thickness_extra: 19800)
```
<!-- /out -->

## Atmosphere

```python
lb.earth.barometric(5000), lb.earth.lapse_rate(), lb.earth.lapse_rate("moist", T=293)
```

<!-- out -->
```text
(scale_height: 8434.66
p: 56010.6, gamma_K_per_km: 9.76077, gamma_K_per_km: 4.23466
dry_K_per_km: 9.76077)
```
<!-- /out -->

```python
lb.earth.potential_temperature(263, 70000), lb.earth.saturation_vapour_pressure(25)
```

<!-- out -->
```text
(theta: 291.213, e_s_Pa: 3226.05
magnus_Pa: 3167.43
per_kelvin_increase: 0.0609638)
```
<!-- /out -->

```python
lb.earth.coriolis(45, 10), lb.earth.geostrophic_wind(400, "200e3", 45), lb.earth.rossby_number(10, "1e6", 45)
```

<!-- out -->
```text
(f: 0.000103126
beta: 1.61868e-11
inertial_period_h: 16.9242
acceleration: 0.00103126, V: 15.8316, Ro: 0.0969687)
```
<!-- /out -->

## Climate

```python
lb.earth.radiative_balance(), lb.earth.leaky_greenhouse(0.78), lb.earth.co2_forcing(560)
```

<!-- out -->
```text
(T_effective: 254.578
T_surface: 254.578
single_leaky_layer: 'T_s = T_e (2/(2 − ε))^{1/4}', T_surface: 288.064
T_atmosphere: 242.232
T_effective: 254.578, forcing: 3.70834
warming: 2.96667
ECS_2xCO2: 2.96667)
```
<!-- /out -->

The zero-dimensional energy balance model is solved by symfn:

```python
lb.earth.energy_balance_model(plot=True, t_end_years=150)
```

<!-- out -->
```text
T_t_years:
             -130000⋅t 
             ──────────
              2535047  
    37   37⋅ℯ          
    ── - ──────────────
    13         13      
equilibrium: 2.84615
e_folding_years: 19.5004
```

![plot](images/21-Earth-and-climate-2.png)
<!-- /out -->

## Heat flow and waves

```python
lb.earth.heat_flow(2.5, 30, 1000), lb.earth.ocean_wave(T=10, depth=20)
```

<!-- out -->
```text
(q: 0.075, k: 0.0518373
wavelength: 121.21
period: 10
c_phase: 12.121
c_group: 9.27161
regime: 'intermediate')
```
<!-- /out -->
