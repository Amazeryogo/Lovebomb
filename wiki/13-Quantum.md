# 13 · Quantum mechanics

**Use it for** QM I & II and quantum information: wavefunctions, operators, exactly solvable systems, approximation methods and qubits. ħ and m stay symbolic unless numbers are given.

## Old quantum theory

```python
import lovebomb as lb

lb.quantum.de_broglie(V=100), lb.quantum.compton(90), lb.quantum.photoelectric(wavelength="400n", work_function_eV=2.3)
```

<!-- out -->
```text
(p: 5.40275e-24
wavelength: 1.22643e-10, delta_lambda: 2.42631e-12, photon_eV: 3.0996
KE_max_eV: 0.799605
stopping_V: 0.799605
threshold_f: 5.56138e+14
threshold_wavelength: 5.39062e-07)
```
<!-- /out -->

## Wavefunctions and expectation values

```python
lb.quantum.expectation("e^(-x^2/2)")
```

<!-- out -->
```text
x: 0
x2: 1/2
p: 0
p2:
     2
    h̅ 
    ──
    2 
dx:
    √2
    ──
    2 
dp:
    √2⋅h̅
    ────
     2  
dxdp:
    h̅
    ─
    2
```
<!-- /out -->

```python
lb.quantum.check_schrodinger("e^(-a x^2)", "2 a^2 hbar^2 x^2/m")
```

<!-- out -->
```text
E:
      ⎛   2      2  2    2 ⎛     2    ⎞⎞
    a⋅⎝2⋅a ⋅b⋅h⋅r ⋅x  - h̅ ⋅⎝2⋅a⋅x  - 1⎠⎠
    ────────────────────────────────────
                     m                  
eigenstate: False
```
<!-- /out -->

## Exactly solvable systems

```python
lb.quantum.particle_in_box(1, L="1e-10")
```

<!-- out -->
```text
psi:
          ⎛π⋅x⎞
    √2⋅sin⎜───⎟
          ⎝ L ⎠
    ───────────
        √L     
E:
     2  2 
    π ⋅h̅  
    ──────
       2  
    2⋅L ⋅m
x:
    L
    ─
    2
dx:
         ____________
        ╱          2 
    L⋅╲╱  -18 + 3⋅π  
    ─────────────────
           6⋅π       
dp:
    π⋅h̅
    ───
     L 
dxdp:
         ____________
        ╱          2 
    h̅⋅╲╱  -18 + 3⋅π  
    ─────────────────
            6        
check: True
E_J: 6.02467e-18
E_eV: 37.603
```
<!-- /out -->

```python
lb.quantum.particle_in_box(dims=3)
```

<!-- out -->
```text
E0:
     2  2 
    π ⋅h̅  
    ──────
       2  
    2⋅L ⋅m
levels:
    n²      E  degeneracy                                                      (nx, ny, nz)
    ──  ─────  ──────────  ────────────────────────────────────────────────────────────────
     3   3·E₀           1                                                         (1, 1, 1)
     6   6·E₀           3                                   (1, 1, 2), (1, 2, 1), (2, 1, 1)
     9   9·E₀           3                                   (1, 2, 2), (2, 1, 2), (2, 2, 1)
    11  11·E₀           3                                   (1, 1, 3), (1, 3, 1), (3, 1, 1)
    12  12·E₀           1                                                         (2, 2, 2)
    14  14·E₀           6  (1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1)
```
<!-- /out -->

```python
lb.quantum.harmonic_oscillator(1, plot=True)
```

<!-- out -->
```text
psi:
                          2 
                    -m⋅ω⋅x  
                    ────────
        3/4  3/4      2⋅h̅   
    √2⋅m   ⋅ω   ⋅x⋅ℯ        
    ────────────────────────
           4 ___  3/4       
           ╲╱ π ⋅h̅          
hermite: 2⋅ξ
E:
    3⋅h̅⋅ω
    ─────
      2  
x2:
     3⋅h̅ 
    ─────
    2⋅m⋅ω
p2:
    3⋅h̅⋅m⋅ω
    ───────
       2   
dxdp:
    3⋅h̅
    ───
     2 
classical_turning_point:
    √3⋅√h̅
    ─────
    √m⋅√ω
```

![plot](images/13-Quantum-1.png)
<!-- /out -->

```python
lb.quantum.hydrogen(2, 1, 0, plot=True)
```

<!-- out -->
```text
E_eV: -3.40142
R_nl:
          -r  
          ────
          2⋅a₀
    √6⋅r⋅ℯ    
    ──────────
          5/2 
     12⋅a₀    
r_mean: 5⋅a₀
r_most_probable: 4⋅a₀
Y_lm:
    √3⋅cos(θ)
    ─────────
      2⋅√π   
degeneracy: 4
nodes_radial: 0
nodes_angular: 1
```

![plot](images/13-Quantum-2.png)
<!-- /out -->

```python
lb.quantum.finite_well(10, 1), lb.quantum.tunneling(1, 2, "0.5n", units="eV")
```

<!-- out -->
```text
(z0: 4.47214
bound_states: 3
states:
    n  parity        z  E (from −V₀ top = 0)
    ─  ──────  ───────  ────────────────────
    1    even  1.28042              -9.18026
    2     odd  2.53809              -6.77906
    3    even  3.72713              -3.05423, kappa: 5123170000
T: 0.0235471
T_wkb: 0.00595713
R: 0.976453)
```
<!-- /out -->

## Operators and commutators

`p` means −iħ d/dx; factors are separated by spaces.

```python
lb.quantum.commutator("x", "p").operator, lb.quantum.commutator("x^2", "p").operator, lb.quantum.commutator("x", "p^2").on_f
```

<!-- out -->
```text
(I*hbar, 2*I*hbar*x, 2*hbar**2*Derivative(f(x), x))
```
<!-- /out -->

## Angular momentum and spin

```python
lb.quantum.angular_momentum(1)
```

<!-- out -->
```text
m_values: [1, 0, -1]
Jx:
    ⎡    √2    ⎤
    ⎢0   ──  0 ⎥
    ⎢    2     ⎥
    ⎢          ⎥
    ⎢√2      √2⎥
    ⎢──  0   ──⎥
    ⎢2       2 ⎥
    ⎢          ⎥
    ⎢    √2    ⎥
    ⎢0   ──  0 ⎥
    ⎣    2     ⎦
Jy:
    ⎡      -√2⋅ⅈ         ⎤
    ⎢ 0    ──────    0   ⎥
    ⎢        2           ⎥
    ⎢                    ⎥
    ⎢√2⋅ⅈ          -√2⋅ⅈ ⎥
    ⎢────    0     ──────⎥
    ⎢ 2              2   ⎥
    ⎢                    ⎥
    ⎢       √2⋅ⅈ         ⎥
    ⎢ 0     ────     0   ⎥
    ⎣        2           ⎦
Jz:
    ⎡1  0  0 ⎤
    ⎢        ⎥
    ⎢0  0  0 ⎥
    ⎢        ⎥
    ⎣0  0  -1⎦
J2:
    ⎡2  0  0⎤
    ⎢       ⎥
    ⎢0  2  0⎥
    ⎢       ⎥
    ⎣0  0  2⎦
J2_eigenvalue: 2
commutator_check: True
```
<!-- /out -->

```python
lb.quantum.spin_measurement([1, 0], "x")
```

<!-- out -->
```text
outcomes:
    outcome    P    ≈
    ───────  ───  ───
     -1·ħ/2  1/2  0.5
      1·ħ/2  1/2  0.5
expectation: 0
```
<!-- /out -->

```python
lb.quantum.clebsch_gordan("1/2", "1/2"), lb.quantum.add_angular_momenta(1, "1/2")
```

<!-- out -->
```text
(allowed_J: [0, 1]
coefficients:
    J   M    m₁    m₂  ⟨j₁m₁j₂m₂|JM⟩
    ─  ──  ────  ────  ─────────────
    0   0   1/2  -1/2      sqrt(2)/2
    0   0  -1/2   1/2     -sqrt(2)/2
    1   1   1/2   1/2              1
    1   0   1/2  -1/2      sqrt(2)/2
    1   0  -1/2   1/2      sqrt(2)/2
    1  -1  -1/2  -1/2              1, J: [1/2, 3/2]
dimension: 6
sum_check: 6)
```
<!-- /out -->

## Approximation methods

```python
lb.quantum.perturbation("1 0 0; 0 2 0; 0 0 2", "0 1/10 0; 1/10 0 1/5; 0 1/5 0")
```

<!-- out -->
```text
levels:
                  state  E⁽⁰⁾  E⁽¹⁾    E⁽²⁾     E ≈
    ───────────────────  ────  ────  ──────  ──────
                      0     1     0  -1/100  99/100
    [1, 2] (degenerate)     2  -1/5       —     9/5
    [1, 2] (degenerate)     2   1/5       —    11/5
exact: [0.989698, 1.80611, 2.2042]
```
<!-- /out -->

```python
lb.quantum.variational("e^(-a x^2)", "m w^2 x^2/2")
```

<!-- out -->
```text
E_of_param:
       2      2
    a⋅h̅    m⋅w 
    ──── + ────
    2⋅m    8⋅a 
best_param:
    m⋅w
    ───
    2⋅h̅
E_min:
    h̅⋅w
    ───
     2 
```
<!-- /out -->

```python
lb.quantum.variational("e^(-a r)", "-k/r", var="r")
```

<!-- out -->
```text
E_of_param:
     2  2      
    a ⋅h̅       
    ───── - a⋅k
     2⋅m       
best_param:
    k⋅m
    ───
     2 
    h̅  
E_min:
      2   
    -k ⋅m 
    ──────
        2 
     2⋅h̅  
```
<!-- /out -->

```python
lb.quantum.wkb("m w^2 x^2/2")
```

<!-- out -->
```text
turning_points: [-sqrt(2)*sqrt(E)/(sqrt(m)*w), sqrt(2)*sqrt(E)/(sqrt(m)*w)]
action:
    π⋅E
    ───
     w 
E_n:
    h̅⋅w⋅(2⋅n + 1)
    ─────────────
          2      
```
<!-- /out -->

```python
lb.quantum.born("V0 e^(-mu r)/r")
```

<!-- out -->
```text
f:
      -2⋅V₀⋅m   
    ────────────
     2 ⎛ 2    2⎞
    h̅ ⋅⎝μ  + q ⎠
dsigma_dOmega:
          2  2   
      4⋅V₀ ⋅m    
    ─────────────
                2
     4 ⎛ 2    2⎞ 
    h̅ ⋅⎝μ  + q ⎠ 
```
<!-- /out -->

## Time dependence

```python
lb.quantum.two_level(Delta=1, Omega=2)
```

<!-- out -->
```text
Omega_R: √5
P_excited:
         2⎛√5⋅t⎞
    4⋅sin ⎜────⎟
          ⎝ 2  ⎠
    ────────────
         5      
max_probability: 4/5
```
<!-- /out -->

## Quantum information

```python
lb.quantum.circuit("|00>", [("H", 0), ("CNOT", 0, 1)])
```

<!-- out -->
```text
state:
    ⎡√2⎤
    ⎢──⎥
    ⎢2 ⎥
    ⎢  ⎥
    ⎢0 ⎥
    ⎢  ⎥
    ⎢0 ⎥
    ⎢  ⎥
    ⎢√2⎥
    ⎢──⎥
    ⎣2 ⎦
steps:
        gate                              state
    ────────  ─────────────────────────────────
         H 0  (sqrt(2)/2)|00> + (sqrt(2)/2)|10>
    CNOT 0 1  (sqrt(2)/2)|00> + (sqrt(2)/2)|11>
probabilities:
    outcome    P
    ───────  ───
         00  1/2
         11  1/2
```
<!-- /out -->

```python
lb.quantum.bell_states()
```

<!-- out -->
```text
input                          Bell state
─────  ──────────────────────────────────
 |00>   (sqrt(2)/2)|00> + (sqrt(2)/2)|11>
 |01>   (sqrt(2)/2)|01> + (sqrt(2)/2)|10>
 |10>  (sqrt(2)/2)|00> + (-sqrt(2)/2)|11>
 |11>  (sqrt(2)/2)|01> + (-sqrt(2)/2)|10>
```
<!-- /out -->

```python
lb.quantum.density_matrix([1 / 2 ** 0.5, 0, 0, 1 / 2 ** 0.5])
```

<!-- out -->
```text
rho:
    ⎡1/2  0  0  1/2⎤
    ⎢              ⎥
    ⎢ 0   0  0   0 ⎥
    ⎢              ⎥
    ⎢ 0   0  0   0 ⎥
    ⎢              ⎥
    ⎣1/2  0  0  1/2⎦
purity: 1
pure: True
entropy: 0
rho_A:
    ⎡1/2   0 ⎤
    ⎢        ⎥
    ⎣ 0   1/2⎦
entanglement_entropy: 1
entangled: True
```
<!-- /out -->

```python
lb.quantum.density_matrix(mixture=[("1/2", "|0>"), ("1/2", "|1>")])
```

<!-- out -->
```text
rho:
    ⎡1/2   0 ⎤
    ⎢        ⎥
    ⎣ 0   1/2⎦
purity: 1/2
pure: False
entropy: 1
```
<!-- /out -->
