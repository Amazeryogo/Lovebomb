# 07 · Engineering mechanics, strength of materials, machines

**Use it for** statics, strength of materials, kinematics and dynamics of machines, design and simple FEM.

## Statics

```python
import lovebomb as lb

lb.mechanics.resultant([(10, 0, (0, 0)), (20, 90, (2, 0)), (15, 225, (0, 1))])
```

<!-- out -->
```text
Rx: -0.606602
Ry: 9.3934
R: 9.41296
angle_deg: 93.6949
moment: 50.6066
x_intercept: 5.38746
```
<!-- /out -->

```python
lb.mechanics.equilibrium([("RA", 90, (0, 0)), ("RB", 90, (6, 0)), (10, -90, (2, 0)), (20, -90, (4, 0))], ["RA", "RB"])
```

<!-- out -->
```text
equations: [True, Eq(RA + RB - 30, 0), Eq(6*RB - 100, 0)]
solution: {RA: 13.3333, RB: 16.6667}
```
<!-- /out -->

## Trusses

Method of joints (all joint equations at once):

```python
lb.mechanics.truss({"A": (0, 0), "B": (4, 0), "C": (2, 3)}, [("A", "B"), ("A", "C"), ("B", "C")],
                   {"A": "pin", "B": "roller_y"}, {"C": (0, -10)}, plot=True)
```

<!-- out -->
```text
check: 'm + r = 6, 2j = 6: determinate'
members:
    member     force       nature
    ──────  ────────  ───────────
        AB   3.33333      tension
        AC  -6.00925  compression
        BC  -6.00925  compression
reactions: {'R_Ax': 0.0, 'R_Ay': 5.0, 'R_By': 5.0}
```

![plot](images/07-Mechanics-1.png)
<!-- /out -->

Direct stiffness method:

```python
lb.mechanics.truss_stiffness({"1": (0, 0), "2": (4, 0), "3": (0, 3)}, [("1", "2"), ("2", "3"), ("1", "3")],
                             {"1": (1, 1), "3": (1, 1)}, {"2": (0, -10)}, E=200e9, A=1e-4)
```

<!-- out -->
```text
K:
    ⎡5000000        0       -5000000     0         0           0     ⎤
    ⎢                                                                ⎥
    ⎢   0      20000000/3      0         0         0      -20000000/3⎥
    ⎢                                                                ⎥
    ⎢-5000000       0       7560000   -1920000  -2560000    1920000  ⎥
    ⎢                                                                ⎥
    ⎢   0           0       -1920000  1440000   1920000    -1440000  ⎥
    ⎢                                                                ⎥
    ⎢   0           0       -2560000  1920000   2560000    -1920000  ⎥
    ⎢                                                                ⎥
    ⎣   0      -20000000/3  1920000   -1440000  -1920000  24320000/3 ⎦
displacements:
    node             u          v
    ────  ────────────  ─────────
       1             0          0
       2  -2.66667e-06  -1.05e-05
       3             0          0
member_forces:
    member  axial force
    ──────  ───────────
        12     -13.3333
        23      16.6667
        13            0
reactions: {'1x': 13.3333, '1y': 0.0, '3x': -13.3333, '3y': 10.0}
```
<!-- /out -->

## Friction and belts

```python
lb.mechanics.incline(100, 30, 0.3), lb.mechanics.belt(T_tight=2000, mu=0.3, wrap_deg=165, v=10)
```

<!-- out -->
```text
(normal: 86.6025
friction_max: 25.9808
push_up: 75.9808
hold_from_sliding: 24.0192
angle_of_repose_deg: 16.6992
slides_by_itself: True, ratio: 2.37249
T_slack: 842.998
power: 11570)
```
<!-- /out -->

```python
lb.mechanics.screw_jack("50m", "10m", 0.1, "20k")
```

<!-- out -->
```text
helix_deg: 3.64265
effort_raise: 3294.21
effort_lower: 722.163
torque_raise: 82.3553
efficiency_percent: 38.6508
self_locking: True
```
<!-- /out -->

## Sections

```python
lb.mechanics.section([("rect", (100, 20), (50, 110)), ("rect", (20, 100), (50, 50))])
```

<!-- out -->
```text
parts:
    part  area   x    y
    ────  ────  ──  ───
    rect  2000  50  110
    rect  2000  50   50
A: 4000
x_bar: 50
y_bar: 80
Ixx: 5333330
Iyy: 1733330
exact: {'A': 4000, 'x_bar': 50, 'y_bar': 80, 'Ixx': 16000000/3}
r_xx: 36.5148
```
<!-- /out -->

## Kinematics

```python
lb.mechanics.motion(a="6t - 4", v0=2), lb.mechanics.projectile(20, 30)
```

<!-- out -->
```text
(s:
      ⎛ 2          ⎞
    t⋅⎝t  - 2⋅t + 2⎠
v:
       2          
    3⋅t  - 4⋅t + 2
a: 6⋅t - 4
v_zero_at: None, time_of_flight: 2.03943
range: 35.324
max_height: 5.09858
impact_speed: 20)
```
<!-- /out -->

## Stress and strain

Principal stresses are the eigenvalues of the stress tensor:

```python
lb.mechanics.mohr(80, -40, 30, plot=True)
```

<!-- out -->
```text
principal: [20 + 30*sqrt(5), 20 - 30*sqrt(5)]
principal_values: [87.082, -47.082]
tau_max: 67.082
theta_p_deg: 13.2825
eigen:
    characteristic_equation:
         2                  
        λ  - 40⋅λ - 4100 = 0
    eigenvalues: [20 - 30*sqrt(5), 20 + 30*sqrt(5)]
    table:
             eigenvalue  algebraic mult.  geometric mult.    eigenvector(s)
        ───────────────  ───────────────  ───────────────  ────────────────
        20 - 30*sqrt(5)                1                1  [2 - sqrt(5), 1]
        20 + 30*sqrt(5)                1                1  [2 + sqrt(5), 1]
    eigenvectors: {20 - 30*sqrt(5): [[2 - sqrt(5), 1]], 20 + 30*sqrt(5): [[2 + sqrt(5), 1]]}
    trace: 40
    determinant: -4100
```

![plot](images/07-Mechanics-2.png)
<!-- /out -->

```python
lb.mechanics.strain_rosette("300e-6", "200e-6", "-100e-6", E="200e9", nu=0.3)
```

<!-- out -->
```text
ex: 0.0003
ey: -0.0001
gxy: 0.0002
e1: 0.000323607
e2: -0.000123607
s1: 62972500
s2: -5829620
```
<!-- /out -->

## Beams

Loads are written with Macaulay brackets internally; reactions, V, M, slope and deflection come out symbolic (EI symbolic unless given).

```python
b = lb.mechanics.Beam(6, supports=("pin", 0, "roller", 6))
b.point(10, 2).udl(4, 0, 6)
b.solve()
```

<!-- out -->
```text
R_a: 56/3
R_b: 46/3
V:
         2        56⋅x⋅δ(x)                          2            46⋅(x - 6)⋅δ(x - ↪
    - 2⋅x ⋅δ(x) + ───────── - 4⋅x⋅θ(x, 1) + 2⋅(x - 6) ⋅δ(x - 6) + ──────────────── ↪
                      3                                                    3       ↪
    
    ↪  6)                                                    56⋅θ(x, 1)   46⋅θ(x - ↪
    ↪ ─── - 10⋅(x - 2)⋅δ(x - 2) + 2⋅(2⋅x - 12)⋅θ(x - 6, 1) + ────────── + ──────── ↪
    ↪                                                            3              3  ↪
    
    ↪  6, 1)                 
    ↪ ────── - 10⋅θ(x - 2, 1)
    ↪                        
M:
         2           56⋅x⋅θ(x, 1)            2               46⋅(x - 6)⋅θ(x - 6, 1 ↪
    - 2⋅x ⋅θ(x, 1) + ──────────── + 2⋅(x - 6) ⋅θ(x - 6, 1) + ───────────────────── ↪
                          3                                            3           ↪
    
    ↪ )                         
    ↪ ─ - 10⋅(x - 2)⋅θ(x - 2, 1)
    ↪                           
M_max: 29.3889
at: 2.166
slope:
         3               2                    3                         2          ↪
      2⋅x ⋅θ(x, 1)   28⋅x ⋅θ(x, 1)   2⋅(x - 6) ⋅θ(x - 6, 1)   23⋅(x - 6) ⋅θ(x - 6, ↪
    - ──────────── + ───────────── + ────────────────────── + ──────────────────── ↪
           3               3                   3                         3         ↪
    ────────────────────────────────────────────────────────────────────────────── ↪
                                                           EI                      ↪
    
    ↪                                   
    ↪  1)            2               524
    ↪ ─── - 5⋅(x - 2) ⋅θ(x - 2, 1) - ───
    ↪                                 9 
    ↪ ──────────────────────────────────
    ↪                                   
deflection:
       4               3                          4                         3      ↪
      x ⋅θ(x, 1)   28⋅x ⋅θ(x, 1)   524⋅x   (x - 6) ⋅θ(x - 6, 1)   23⋅(x - 6) ⋅θ(x  ↪
    - ────────── + ───────────── - ───── + ──────────────────── + ──────────────── ↪
          6              9           9              6                        9     ↪
    ────────────────────────────────────────────────────────────────────────────── ↪
                                                          EI                       ↪
… (10 more lines)
```
<!-- /out -->

```python
b.plot()
```

<!-- out -->
![plot](images/07-Mechanics-3.png)
<!-- /out -->

```python
cant = lb.mechanics.Beam(3, supports=("fixed",)).uvl(0, 6, 0, 3)
cant.solve()
```

<!-- out -->
```text
R: 9
M_fixed: -18
V:
       3                                       3                                   ↪
      x ⋅δ(x)    2                      (x - 3) ⋅δ(x - 3)            2             ↪
    - ─────── - x ⋅θ(x, 1) + 9⋅x⋅δ(x) + ───────────────── + 3⋅(x - 3) ⋅δ(x - 3) +  ↪
         3                                      3                                  ↪
    
    ↪                                                                     
    ↪        2                                                            
    ↪ (x - 3) ⋅θ(x - 3, 1) + 3⋅(2⋅x - 6)⋅θ(x - 3, 1) - 18⋅δ(x) + 9⋅θ(x, 1)
    ↪                                                                     
M:
       3                                3                                          ↪
      x ⋅θ(x, 1)                 (x - 3) ⋅θ(x - 3, 1)            2                 ↪
    - ────────── + 9⋅x⋅θ(x, 1) + ──────────────────── + 3⋅(x - 3) ⋅θ(x - 3, 1) - 1 ↪
          3                               3                                        ↪
    
    ↪          
    ↪          
    ↪ 8⋅θ(x, 1)
    ↪          
M_max: -18
at: 0
slope:
       4              2                                 4                          ↪
      x ⋅θ(x, 1)   9⋅x ⋅θ(x, 1)                  (x - 3) ⋅θ(x - 3, 1)          3   ↪
    - ────────── + ──────────── - 18⋅x⋅θ(x, 1) + ──────────────────── + (x - 3) ⋅θ ↪
          12            2                                 12                       ↪
    ────────────────────────────────────────────────────────────────────────────── ↪
                                               EI                                  ↪
    
    ↪           
    ↪           
    ↪ (x - 3, 1)
    ↪           
    ↪ ──────────
    ↪           
deflection:
       5              3                                 5                      4   ↪
      x ⋅θ(x, 1)   3⋅x ⋅θ(x, 1)      2           (x - 3) ⋅θ(x - 3, 1)   (x - 3) ⋅θ ↪
    - ────────── + ──────────── - 9⋅x ⋅θ(x, 1) + ──────────────────── + ────────── ↪
          60            2                                 60                     4 ↪
    ────────────────────────────────────────────────────────────────────────────── ↪
                                               EI                                  ↪
… (10 more lines)
```
<!-- /out -->

## Torsion, columns, cylinders, springs

```python
lb.mechanics.torsion(P="20k", N=300, tau_allow="60M"), lb.mechanics.euler_buckling(200e9, 8e-6, 3, "fixed", A=4e-3)
```

<!-- out -->
```text
(T: 636.62
d_required: 0.0378065, effective_length: 1.5
P_cr: 7018390
slenderness: 33.541
sigma_cr: 1754600000)
```
<!-- /out -->

```python
lb.mechanics.cylinder(2, 1, t="10m", E=200e3, nu=0.3), lb.mechanics.spring("10m", "80m", 10, "80G", F=500)
```

<!-- out -->
```text
(hoop: 100
longitudinal: 50
volumetric_strain: 0.00095, stiffness: 19531.2
index: 8
wahl: 1.18402
deflection: 0.0256
tau: 120603000)
```
<!-- /out -->

## Vibrations

`sdof` solves m x″ + c x′ + k x = F₀ cos ωt with symfn's ODE solver:

```python
lb.mechanics.sdof(1, 100, 4, x0=0.1)
```

<!-- out -->
```text
omega_n: 10
f_n: 1.59155
zeta: 1/5
damping: 'underdamped'
omega_d: 4⋅√6
log_decrement: 1.28255
x_t:
    ⎛√6⋅sin(4⋅√6⋅t)   cos(4⋅√6⋅t)⎞  -2⋅t
    ⎜────────────── + ───────────⎟⋅ℯ    
    ⎝     120             10     ⎠      
```
<!-- /out -->

```python
lb.mechanics.forced_response(10, 4000, 40, 100, 25)
```

<!-- out -->
```text
r: 1.25
magnification: 1.62455
amplitude: 0.0406138
phase_deg: 156.038
transmissibility: 1.67455
force_transmitted: 167.455
isolation: 'no (r < √2)'
```
<!-- /out -->

```python
lb.mechanics.two_dof(1, 1, 1, 1, 1), lb.mechanics.log_decrement(10, 2, 5)
```

<!-- out -->
```text
(T:
    ⎡1  0⎤
    ⎢    ⎥
    ⎣0  1⎦
V:
    ⎡2   -1⎤
    ⎢      ⎥
    ⎣-1  2 ⎦
characteristic: (ω² - 3)⋅(ω² - 1) = 0
modes:
          ω    shape
    ───────  ───────
          1   [1, 1]
    sqrt(3)  [1, -1], delta: 0.321888
zeta: 0.0511629)
```
<!-- /out -->

## Mechanisms

```python
lb.mechanics.four_bar(2, 7, 9, 6, 60), lb.mechanics.slider_crank(0.1, 0.4, 30, omega=100)
```

<!-- out -->
```text
(type: 'Grashof: crank–rocker'
theta3_deg: 73.9886
theta4_deg: 109.939
freudenstein: 'K₁cosθ₄ − K₂cosθ₂ + K₃ = cos(θ₂ − θ₄)', x: 0.0165348
x_expr:
         ______________             
        ╱    2                      
      ╲╱  cos (θ) + 15    cos(θ)   1
    - ───────────────── - ────── + ─
             10             10     2
v: 6.09109
a: 995.013
v_approx: 6.08253
a_approx: 991.025)
```
<!-- /out -->

```python
lb.mechanics.gears(20, 40, module=5, N1=1000)
```

<!-- out -->
```text
ratio: 2
N2: 500
d1: 100
d2: 200
centre_distance: 150
path_of_contact: 24.1364
contact_ratio: 1.63519
min_teeth_no_interference: 17.0973
```
<!-- /out -->

```python
lb.mechanics.cam(20, 120, "cycloidal", N=300, plot=True)
```

<!-- out -->
```text
s:
    30⋅θ   10⋅sin(3⋅θ)
    ──── - ───────────
     π          π     
v: 300 - 300⋅cos(3⋅θ)
a: 9000⋅π⋅sin(3⋅θ)
v_max: 600
a_max: 28274.3
```

![plot](images/07-Mechanics-4.png)
<!-- /out -->

```python
lb.mechanics.flywheel(N=600, Cs=0.02, torque="5000 + 1500 sin(2 theta)")
```

<!-- out -->
```text
T_mean: 5000
dE: 1500
I: 18.9977
```
<!-- /out -->

```python
lb.mechanics.balance([(10, 0.1, 0), (5, 0.2, 90), (8, 0.15, 210)], radius_b=0.2)
```

<!-- out -->
```text
unbalance_mr: 0.401919
balancing_mass: 2.0096
balancing_angle_deg: 275.601
```
<!-- /out -->

## Design

```python
lb.mechanics.shaft_design(T=1500, M=1000, tau_allow="50M", Km=1.5, Kt=1)
```

<!-- out -->
```text
T_equivalent: 2121.32
d_shear: 0.060007
```
<!-- /out -->

```python
lb.mechanics.bearing_life(25000, 5000, N=1000), lb.mechanics.fatigue(100, 200, 250, 600, 400)
```

<!-- out -->
```text
(L10_million_rev: 125
L10_hours: 2083.33, goodman_n: 1.36364
soderberg_n: 1.11111
gerber_n: 1.69857)
```
<!-- /out -->

## Influence lines and FEM

```python
lb.mechanics.influence_line(10, "M_at", at=4, loads=[(10, 2), (20, 6)], plot=True)
```

<!-- out -->
```text
ordinate:
    ⎧  3⋅ξ             
    ⎪  ───    for ξ ≤ 4
    ⎪   5              
    ⎨                  
    ⎪    2⋅ξ           
    ⎪4 - ───  otherwise
    ⎩     5            
value: 44
```

![plot](images/07-Mechanics-5.png)
<!-- /out -->

```python
lb.mechanics.fem_bar("1", "0", "1", (0, 1), (0, 0), 4)
```

<!-- out -->
```text
stiffness:
    ⎡4   -4  0   0   0 ⎤
    ⎢                  ⎥
    ⎢-4  8   -4  0   0 ⎥
    ⎢                  ⎥
    ⎢0   -4  8   -4  0 ⎥
    ⎢                  ⎥
    ⎢0   0   -4  8   -4⎥
    ⎢                  ⎥
    ⎣0   0   0   -4  4 ⎦
load: [1/8, 1/4, 1/4, 1/4, 1/8]
table:
    node    x  u (FEM)  u (exact)
    ────  ───  ───────  ─────────
       0    0        0          0
       1  1/4     3/32       3/32
       2  1/2      1/8        1/8
       3  3/4     3/32       3/32
       4    1        0          0
nodal_values: [0, 3/32, 1/8, 3/32, 0]
exact:
    x⋅(1 - x)
    ─────────
        2    
```
<!-- /out -->
