# 12 · Biology

**Use it for** quantitative biology: enzymes, growth, ecology, epidemiology, genetics, physiology, pharmacokinetics, sequence and statistics work. (Descriptive cell biology is out of scope.)

## Enzymes

```python
import lovebomb as lb

lb.biology.michaelis_menten(10, 2, S=2, inhibitor="competitive", I=1, Ki=1)
```

<!-- out -->
```text
v:
    10⋅S 
    ─────
    S + 4
V_app: 10
K_app: 4
v_at_S: 3.33333
```
<!-- /out -->

```python
data = [(1, 3.33), (2, 5), (4, 6.67), (8, 8)]
lb.biology.enzyme_fit(data), lb.biology.enzyme_fit(data, "nonlinear")
```

<!-- out -->
```text
(V_max: 10.0127
K_m: 2.00647
method: 'lineweaver', V_max: 10.0047
K_m: 2.00238
method: 'nonlinear')
```
<!-- /out -->

## Growth

```python
lb.biology.growth("logistic", r="1/2", K=1000, N0=10, t_val=10)
```

<!-- out -->
```text
N:
       1000    
    ───────────
            -t 
            ───
             2 
    1 + 99⋅ℯ   
matches_symfn_solution: True
inflection: 'N = K/2, maximum growth rate rK/4'
N_at_t: 599.86
```
<!-- /out -->

```python
lb.biology.growth("monod", mu_max=0.5, Ks=0.2, S=1), lb.biology.chemostat(0.3, 0.5, 0.2, 10, 0.5)
```

<!-- out -->
```text
(mu: 0.416667
doubling_time: 1.66355, S: 0.3
X: 4.85
productivity: 1.455
D_critical: 0.490196
D_optimal: 0.429986
washout: False)
```
<!-- /out -->

## Populations

```python
lb.biology.lotka_volterra(1, "0.1", "0.075", "1.5", plot=True, x0=(10, 5))
```

<!-- out -->
```text
equations: [Eq(x', -x*y/10 + x), Eq(y', 3*x*y/40 - 3*y/2)]
equilibria:
       point                  eigenvalues                               type
    ────────  ───────────────────────────  ─────────────────────────────────
      (0, 0)                    [1, -3/2]                  saddle (unstable)
    (20, 10)  [-sqrt(6)*I/2, sqrt(6)*I/2]  centre (linear: neutrally stable)
conserved:
    3⋅x   y    3⋅log(x)         
    ─── + ── - ──────── - log(y)
    40    10      2             
period_small_oscillation:
    2⋅√6⋅π
    ──────
      3   
```

![plot](images/12-Biology-1.png)
<!-- /out -->

```python
lb.biology.competition(1, 1, 100, 80, 0.5, 0.6)
```

<!-- out -->
```text
equilibria:
             point  eigenvalues                      type
    ──────────────  ───────────  ────────────────────────
            (0, 0)          [1]  unstable degenerate node
           (0, 80)    [3/5, -1]         saddle (unstable)
    (600/7, 200/7)  [-1, -3/14]               stable node
          (100, 0)    [1/4, -1]         saddle (unstable)
outcome: 'stable coexistence'
```
<!-- /out -->

```python
lb.biology.leslie([0, 1.5, 1.2], [0.5, 0.8], n0=[100, 50, 20], steps=3)
```

<!-- out -->
```text
L:
    ⎡ 0   3/2  6/5⎤
    ⎢             ⎥
    ⎢1/2   0    0 ⎥
    ⎢             ⎥
    ⎣ 0   4/5   0 ⎦
lambda_: 1.09088
r: 0.0869821
stable_age_distribution: [0.55727, 0.25542, 0.18731]
characteristic:
         3            
    100⋅λ  - 75⋅λ - 48
    ──────────────────
           100        
projection:
    t   age 0  age 1  age 2
    ─  ──────  ─────  ─────
    0     100     50     20
    1      99     50     40
    2     123   49.5     40
    3  122.25   61.5   39.6
```
<!-- /out -->

## Epidemics

```python
lb.biology.sir(0.3, 0.1, N=1000, I0=1, plot=True)
```

<!-- out -->
```text
R0: 3
herd_immunity: 0.666667
final_size: 0.940552
peak_infected: 300.791
peak_time: 38.4151
```

![plot](images/12-Biology-2.png)
<!-- /out -->

## Genetics

```python
lb.biology.punnett("AaBb", "AaBb")
```

<!-- out -->
```text
gametes: (['AB', 'Ab', 'aB', 'ab'], ['AB', 'Ab', 'aB', 'ab'])
genotypes:
    genotype  count  fraction
    ────────  ─────  ────────
        AABB      1      1/16
        AABb      2       1/8
        AAbb      1      1/16
        AaBB      2       1/8
        AaBb      4       1/4
        Aabb      2       1/8
        aaBB      1      1/16
        aaBb      2       1/8
        aabb      1      1/16
phenotypes:
    phenotype  count  fraction
    ─────────  ─────  ────────
           AB      9      9/16
           Ab      3      3/16
           aB      3      3/16
           ab      1      1/16
phenotype_ratio: '9:3:3:1'
```
<!-- /out -->

χ² goodness of fit (symfn.stats):

```python
lb.biology.chi_square([315, 108, 101, 32], "9:3:3:1")
```

<!-- out -->
```text
statistic: 0.4700239808
critical: '7.8147'
p_value: 0.9254258951
decision: 'fail to reject H₀ at α = 0.05'
df: 3
table:
      O       E  (O−E)²/E
    ───  ──────  ────────
    315  312.75    0.0162
    108  104.25    0.1349
    101  104.25    0.1013
     32   34.75    0.2176
```
<!-- /out -->

```python
lb.biology.hardy_weinberg(AA=360, Aa=480, aa=160), lb.biology.hardy_weinberg(q2=0.0001)
```

<!-- out -->
```text
(p: 0.6
q: 0.4
expected: [360.0, 480.0, 160.0]
chi2: 5.04871e-30
df: 1
p_value: 1
in_equilibrium: True, p: 0.99
q: 0.01
AA: 0.9801
Aa: 0.0198
aa: 0.0001
carriers: 0.0198)
```
<!-- /out -->

```python
lb.biology.linkage(None, three_point={"ABC": 390, "abc": 380, "ABc": 60, "abC": 55, "Abc": 40, "aBC": 45, "AbC": 15, "aBc": 15})
```

<!-- out -->
```text
middle_gene_index: 1
distance_1: 11.5
distance_2: 14.5
coefficient_of_coincidence: 1.7991
interference: -0.7991
```
<!-- /out -->

```python
lb.biology.selection(0.1, 1, 1, 0.8, 30, plot=True)
```

<!-- out -->
```text
p_final: 0.763484
trajectory: [0.1, 0.11933, 0.14124, 0.16568, 0.19247, 0.22134, 0.25188, 0.28363, 0.31607, 0.34869, 0.38102, 0.41264]
```

![plot](images/12-Biology-3.png)
<!-- /out -->

```python
lb.biology.genetic_drift(50, generations=100, H0=0.5, plot=True)
```

<!-- out -->
```text
fixation_probability: 0.5
mean_time_to_fixation_approx: 138.629
H_t: 0.183016
```

![plot](images/12-Biology-4.png)
<!-- /out -->

## Physiology

```python
lb.biology.nernst_potential(5, 140, 1), lb.biology.ghk({"K": 1, "Na": 0.04, "Cl": 0.45}, {"K": 5, "Na": 145, "Cl": 110}, {"K": 140, "Na": 15, "Cl": 10})
```

<!-- out -->
```text
(E_mV: -89.0156, V_m_mV: -67.3105)
```
<!-- /out -->

```python
lb.biology.fitzhugh_nagumo(plot=True)
```

<!-- out -->
```text
fixed_points:
           v*        w*                           eigenvalues               behaviour
    ─────────  ────────  ────────────────────────────────────  ──────────────────────
    -0.804848  -0.13106  [(0.1441-0.1915j), (0.1441+0.1915j)]  unstable → oscillation
```

![plot](images/12-Biology-5.png)
<!-- /out -->

## Pharmacokinetics

```python
lb.biology.pharmacokinetics(500, 50, half_life=4, ka=1, F=0.8, tau=8)
```

<!-- out -->
```text
C:
                        -1.0⋅t                     -0.173286795139986⋅t
    - 9.67687458355601⋅ℯ       + 9.67687458355601⋅ℯ                    
AUC: 46.1662
clearance: 8.66434
half_life: 4
t_max: 2.12021
C_max: 5.54023
accumulation_ratio: 1.33333
C_ss_max_iv: 13.3333
C_ss_avg: 5.77078
```
<!-- /out -->

## Sequences and statistics

```python
lb.biology.sequence_stats("ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG"), lb.biology.translate("ATGGCCATTGTAATGGGCCGCTGA")
```

<!-- out -->
```text
(length: 39
counts: {'A': 9, 'C': 8, 'G': 14, 'T': 8}
GC: 0.564103
Tm_wallace: 122
reverse_complement: 'CTATCGGGCACCCTTTCAGCGGCCCATTACAATGGCCAT'
MW_dsDNA: 24136.5
ORFs: [(0, 0, 24)], 'MAIVMGR*')
```
<!-- /out -->

```python
lb.biology.jukes_cantor(0.2), lb.biology.anova([1, 2, 3], [2, 3, 4], [5, 6, 7])
```

<!-- out -->
```text
(d: 0.232616, table:
     source  SS  df  MS   F
    ───────  ──  ──  ──  ──
    between  26   2  13  13
     within   6   6   1    
      total  32   8        
F: 13
p_value: 0.0065918)
```
<!-- /out -->
