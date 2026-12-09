# 15 · Thermal and statistical physics

**Use it for** partition functions and thermodynamic potentials, real gases, quantum statistics, radiation, solids and the Ising model.

## Partition functions

From levels (and degeneracies) or a closed form in β, then U, F, S, C_v:

```python
import lovebomb as lb

lb.statmech.partition_function(["0", "epsilon"], [1, 2])
```

<!-- out -->
```text
Z:
           -β⋅ε
    1 + 2⋅ℯ    
U:
       2⋅ε    
    ──────────
       ε      
     ─────    
     T⋅k_B    
    ℯ      + 2
F:
               ⎛   ε      ⎞    
               ⎜ ─────    ⎟    
               ⎜ T⋅k_B    ⎟    
    - T⋅k_B⋅log⎝ℯ      + 2⎠ + ε
S:
          ⎛         ⎛   ε      ⎞    ⎞ ⎛   ε      ⎞
          ⎜         ⎜ ─────    ⎟    ⎟ ⎜ ─────    ⎟
          ⎜         ⎜ T⋅k_B    ⎟    ⎟ ⎜ T⋅k_B    ⎟
    2⋅ε + ⎝T⋅k_B⋅log⎝ℯ      + 2⎠ - ε⎠⋅⎝ℯ      + 2⎠
    ──────────────────────────────────────────────
                      ⎛   ε      ⎞                
                      ⎜ ─────    ⎟                
                      ⎜ T⋅k_B    ⎟                
                    T⋅⎝ℯ      + 2⎠                
C_v:
                ε       
              ─────     
           2  T⋅k_B     
        2⋅ε ⋅ℯ          
    ────────────────────
                       2
           ⎛   ε      ⎞ 
           ⎜ ─────    ⎟ 
     2     ⎜ T⋅k_B    ⎟ 
    T ⋅k_B⋅⎝ℯ      + 2⎠ 
high_T_C_v: 0
low_T_C_v: 0
```
<!-- /out -->

```python
lb.statmech.two_level().schottky_peak_kT_over_eps, lb.statmech.quantum_oscillator().U
```

<!-- out -->
```text
(0.416778, hbar_omega/(2*tanh(hbar_omega/(2*T*k_B))))
```
<!-- /out -->

## Gases

```python
lb.statmech.van_der_waals()
```

<!-- out -->
```text
P:
     R⋅T    a 
    ───── - ──
    V - b    2
            V 
T_c:
     8⋅a  
    ──────
    27⋅R⋅b
V_c: 3⋅b
P_c:
      a  
    ─────
        2
    27⋅b 
Z_c: 3/8
reduced:
                2           
         8⋅Tᵣ⋅Vᵣ  - 9⋅Vᵣ + 3
    Pᵣ = ───────────────────
             2              
           Vᵣ ⋅(3⋅Vᵣ - 1)   
second_virial:
         a 
    b - ───
        R⋅T
T_Boyle:
     a 
    ───
    R⋅b
T_inversion:
    2⋅a
    ───
    R⋅b
```
<!-- /out -->

```python
lb.statmech.maxwell_relations("-N k T log(V - N b) - a N^2/V", ("T", "V"))
```

<!-- out -->
```text
S: N⋅k⋅log(-N⋅b + V)
P:
      ⎛                    2  ⎞
    N⋅⎝-N⋅a⋅(N⋅b - V) - T⋅V ⋅k⎠
    ───────────────────────────
            2                  
           V ⋅(N⋅b - V)        
U:
      2   
    -N ⋅a 
    ──────
      V   
dS_dV:
     -N⋅k  
    ───────
    N⋅b - V
dP_dT:
     -N⋅k  
    ───────
    N⋅b - V
relation_holds: True
C_v: 0
C_p_minus_C_v:
                         3  2                 
                   -N⋅T⋅V ⋅k                  
    ──────────────────────────────────────────
       3    2      2              2        3  
    2⋅N ⋅a⋅b  - 4⋅N ⋅V⋅a⋅b + 2⋅N⋅V ⋅a - T⋅V ⋅k
```
<!-- /out -->

```python
lb.statmech.maxwell_boltzmann("4.65e-26", 300, plot=True)
```

<!-- out -->
```text
f:
                    2  
                -m⋅v   
                ───────
        3/2  2  2⋅T⋅k_B
    √2⋅m   ⋅v ⋅ℯ       
    ───────────────────
          3/2    3/2   
      √π⋅T   ⋅k_B      
normalisation: 1
v_p:
            _____
    √2⋅√T⋅╲╱ k_B 
    ─────────────
         √m      
v_mean:
              _____
    2⋅√2⋅√T⋅╲╱ k_B 
    ───────────────
         √π⋅√m     
v_rms:
            _____
    √3⋅√T⋅╲╱ k_B 
    ─────────────
         √m      
v_p_value: 422.076
v_mean_value: 476.262
v_rms_value: 516.936
```

![plot](images/15-Statistical-physics-1.png)
<!-- /out -->

```python
lb.statmech.sackur_tetrode(N="6.022e23", V="0.0224", Tv=273, mass="6.64e-27")
```

<!-- out -->
```text
S: 124.196
S_per_mol_R: 14.9377
thermal_wavelength: 5.28395e-11
```
<!-- /out -->

## Quantum gases

```python
lb.statmech.fermi_gas(n="8.47e28", Tv=300), lb.statmech.bose_condensation("1e20", "1.44e-25")
```

<!-- out -->
```text
(k_F: 1.35863e+10
E_F_eV: 7.03276
T_F: 81611.8
v_F: 1572850
mean_energy_eV: 4.21966
pressure: 3.81751e+10
C_v_per_electron_over_k: 0.01814, T_c: 3.99205e-07
condensate_fraction: '1 − (T/T_c)^{3/2}')
```
<!-- /out -->

```python
lb.statmech.occupancy(0.1, 0, 300, "FD"), lb.statmech.occupancy(0.1, 0, 300, "BE")
```

<!-- out -->
```text
(n: 0.0204688
x: 3.86817, n: 0.0213425
x: 3.86817)
```
<!-- /out -->

## Radiation and solids

```python
lb.statmech.blackbody(5800, plot=True)
```

<!-- out -->
```text
integral:
     4
    π 
    ──
    15
wien_x: 4.96511
wien_b: 0.00289777
sigma: 5.67037e-08
lambda_max: 4.99616e-07
exitance: 64168800
```

![plot](images/15-Statistical-physics-2.png)
<!-- /out -->

```python
lb.statmech.einstein_solid(), lb.statmech.debye(428, 20)
```

<!-- out -->
```text
(C_v_over_Nk:
             θ_E  
             ───  
          2   T   
     3⋅θ_E ⋅ℯ     
    ──────────────
                 2
       ⎛ θ_E    ⎞ 
       ⎜ ───    ⎟ 
     2 ⎜  T     ⎟ 
    T ⋅⎝ℯ    - 1⎠ 
high_T: 3
low_T_form: '3(θ/T)² e^{−θ/T}', C_v_over_Nk: 0.0238543
C_v_molar: 0.198336
T3_law: 0.0238545
dulong_petit: 3)
```
<!-- /out -->

## Ising model

```python
lb.statmech.ising_1d()
```

<!-- out -->
```text
transfer_matrix:
    ⎡ β⋅(J + h)     -J⋅β   ⎤
    ⎢ℯ             ℯ       ⎥
    ⎢                      ⎥
    ⎢   -J⋅β      β⋅(J - h)⎥
    ⎣  ℯ         ℯ         ⎦
lambda_plus:
       _____________________________                 
      ╱  2⋅J⋅β     2         -2⋅J⋅β     J⋅β          
    ╲╱  ℯ     ⋅sinh (β⋅h) + ℯ        + ℯ   ⋅cosh(β⋅h)
free_energy_per_spin:
        ⎛   _____________________________                 ⎞ 
        ⎜  ╱  2⋅J⋅β     2         -2⋅J⋅β     J⋅β          ⎟ 
    -log⎝╲╱  ℯ     ⋅sinh (β⋅h) + ℯ        + ℯ   ⋅cosh(β⋅h)⎠ 
    ────────────────────────────────────────────────────────
                               β                            
magnetisation:
          2⋅J⋅β               
         ℯ     ⋅sinh(β⋅h)     
    ──────────────────────────
       _______________________
      ╱  4⋅J⋅β     2          
    ╲╱  ℯ     ⋅sinh (β⋅h) + 1 
zero_field_correlation_length:
         -1       
    ──────────────
    log(tanh(J⋅β))
```
<!-- /out -->

```python
lb.statmech.mean_field_ising(4, 1, 0, 3), lb.statmech.random_walk(100)
```

<!-- out -->
```text
(T_c: 4
equation: 'm = tanh((zJm + h)/kT)'
m: 0.775516, mean: 0
variance: 100
rms: 10
diffusion: '⟨x²⟩ = 2Dt')
```
<!-- /out -->
