# 22 · Computing and data science

**Use it for** the mathematical side of CS and data science: complexity, number formats, regression, dimensionality reduction, clustering, ranking and queues.

## Algorithm analysis

```python
import lovebomb as lb

lb.computing.master_theorem(2, 2, "n"), lb.computing.master_theorem(8, 2, "n^2").T, lb.computing.master_theorem(3, 4, "n log n").T
```

<!-- out -->
```text
(critical_exponent: 1
case: 2
T: 'Θ(n*log(n))', 'Θ(n**3)', 'Θ(n*log(n))')
```
<!-- /out -->

```python
lb.computing.recurrence("a(n) = a(n-1) + a(n-2)", {"a(0)": 0, "a(1)": 1})
```

<!-- out -->
```text
solution:
            -n    ⎛          n           n⎞
           2  ⋅√5⋅⎝- (1 - √5)  + (1 + √5) ⎠
    a(n) = ────────────────────────────────
                          5                
characteristic_equation:
     2            
    r  - r - 1 = 0
roots: {1/2 - sqrt(5)/2: 1, 1/2 + sqrt(5)/2: 1}
```
<!-- /out -->

```python
lb.computing.compare_growth("n^2", "n log n", "2^n", "n^(3/2)", "log n")
```

<!-- out -->
```text
slowest_to_fastest: ['log n', 'n log n', 'n^(3/2)', 'n^2', '2^n']
comparisons:
          f        g               f vs g
    ───────  ───────  ───────────────────
      log n  n log n  o (strictly slower)
    n log n  n^(3/2)  o (strictly slower)
    n^(3/2)      n^2  o (strictly slower)
        n^2      2^n  o (strictly slower)
```
<!-- /out -->

```python
lb.computing.loop_count("1", [("i", 1, "n"), ("j", "i", "n"), ("k", 1, "j")])
```

<!-- out -->
```text
count:
    n⋅(n + 1)⋅(2⋅n + 1)
    ───────────────────
             6         
expanded:
     3    2    
    n    n    n
    ── + ── + ─
    3    2    6
big_theta: 'Θ(n**3)'
```
<!-- /out -->

## Floating point

```python
lb.computing.ieee754(0.1)
```

<!-- out -->
```text
bits: '00111101110011001100110011001101'
sign: '0'
exponent: '01111011'
exponent_unbiased: -4
mantissa: '10011001100110011001101'
value: 0.1000000015
kind: 'normal'
epsilon: 1.192092896e-07
```
<!-- /out -->

```python
lb.computing.float_error("(1 + x) - 1", {"x": "1e-8"})
```

<!-- out -->
```text
exact: 1.0000000000000000000e-8
computed: 9.999999939e-09
abs_error: 6.077470992e-17
rel_error: 6.077470992e-09
```
<!-- /out -->

## Regression

Normal equations solved exactly:

```python
lb.computing.least_squares([1, 2, 3, 4, 5], [2.2, 4.1, 6.2, 7.9, 10.1], plot=True)
```

<!-- out -->
```text
normal_equations:
                      ⎡61/2⎤
    ⎡5⋅b₀ + 15⋅b₁ ⎤   ⎢    ⎥
    ⎢             ⎥ = ⎢1111⎥
    ⎣15⋅b₀ + 55⋅b₁⎦   ⎢────⎥
                      ⎣ 10 ⎦
coefficients: [0.22, 1.96]
model:
    49⋅x   11
    ──── + ──
     25    50
R2: 0.998856
residuals: [0.02, -0.04, 0.1, -0.16, 0.08]
```

![plot](images/22-Computing-1.png)
<!-- /out -->

```python
lb.computing.multiple_regression([[1, 2], [2, 1], [3, 4], [4, 3], [5, 5]], [5, 4, 11, 10, 15])
```

<!-- out -->
```text
coefficients: [-1.65757e-15, 1.0, 2.0]
R2: 1
adj_R2: 1
```
<!-- /out -->

```python
lb.computing.logistic_regression([[0.5], [1.0], [1.5], [2.0], [2.5], [3.0], [3.5], [4.0]], [0, 0, 0, 1, 0, 1, 1, 1])
```

<!-- out -->
```text
log_likelihood_term:
                           ⎛ b₀⋅x₀ + b₁⋅x₁    ⎞
    y⋅(b₀⋅x₀ + b₁⋅x₁) - log⎝ℯ              + 1⎠
gradient_term: [x0*(y*(exp(b0*x0 + b1*x1) + 1) - exp(b0*x0 + b1*x1))/(exp(b0*x0 + b1*x1) + 1), x1*(y*(exp(b0*x0 + b1*x1) + 1) - exp(b0*x0 + b1*x1))/(exp(b0*x0 + b1*x1) + 1)]
coefficients: [-5.77032, 2.56459]
iterations:
    iter                  β      log L
    ────  ─────────────────  ─────────
       1     [-3.0, 1.3333]  -2.904924
       2  [-4.5842, 2.0374]  -2.559138
       3  [-5.5063, 2.4472]  -2.505465
       4  [-5.7559, 2.5582]  -2.503057
       5  [-5.7703, 2.5646]   -2.50305
       6  [-5.7703, 2.5646]   -2.50305
       7  [-5.7703, 2.5646]   -2.50305
       8  [-5.7703, 2.5646]   -2.50305
accuracy: 0.75
```
<!-- /out -->

```python
lb.computing.gradient_descent("(x-1)^2 + 2(y+2)^2", [0, 0], lr=0.1, steps=60)
```

<!-- out -->
```text
gradient: [2*x - 2, 4*y + 8]
minimum: [0.999999, -2.0]
f_min: 1.50307e-12
trace:
    step                     x             f
    ────  ────────────────────  ────────────
       0            [0.0, 0.0]             9
       6  [0.737856, -1.90669]    0.08613374
      12  [0.931281, -1.99565]   0.004760274
      18   [0.981986, -1.9998]  0.0003246011
      24  [0.995278, -1.99999]  2.230092e-05
      30      [0.998762, -2.0]  1.532496e-06
      36      [0.999675, -2.0]  1.053123e-07
      42      [0.999915, -2.0]  7.237006e-09
      48      [0.999978, -2.0]  4.973232e-10
      54      [0.999994, -2.0]  3.417579e-11
      60      [0.999998, -2.0]  2.348543e-12
```
<!-- /out -->

## PCA and clustering

```python
lb.computing.pca([[2.5, 2.4], [0.5, 0.7], [2.2, 2.9], [1.9, 2.2], [3.1, 3.0], [2.3, 2.7], [2, 1.6], [1, 1.1], [1.5, 1.6], [1.1, 0.9]])
```

<!-- out -->
```text
covariance:
    ⎡1541388889  1538611111⎤
    ⎢──────────  ──────────⎥
    ⎢2500000000  2500000000⎥
    ⎢                      ⎥
    ⎢1538611111  1791388889⎥
    ⎢──────────  ──────────⎥
    ⎣2500000000  2500000000⎦
eigenvalues: [1.28403, 0.0490834]
explained_ratio: [0.963181, 0.0368187]
loadings:
    ⎡0.677873  -0.735179⎤
    ⎢                   ⎥
    ⎣0.735179  0.677873 ⎦
scores:
    ⎡ 0.82797   -0.175115⎤
    ⎢                    ⎥
    ⎢-1.77758   0.142857 ⎥
    ⎢                    ⎥
    ⎢0.992197   0.384375 ⎥
    ⎢                    ⎥
    ⎢ 0.27421   0.130417 ⎥
    ⎢                    ⎥
    ⎢1.675801   -0.209498⎥
    ⎢                    ⎥
    ⎢0.912949   0.175282 ⎥
    ⎢                    ⎥
    ⎢-0.099109  -0.349825⎥
    ⎢                    ⎥
    ⎢-1.144572  0.046417 ⎥
    ⎢                    ⎥
    ⎢-0.438046  0.017765 ⎥
    ⎢                    ⎥
    ⎣-1.223821  -0.162675⎦
exact:
    characteristic_equation:
                      2                                   
        625000000000⋅λ  - 833194444500⋅λ + 39390277849    
        ────────────────────────────────────────────── = 0
                         625000000000                     
    eigenvalues: [1666388889/2500000000 - sqrt(2382949150892654321)/2500000000, sqrt(2382949150892654321)/2500000000 + 1666388889/2500000000]
    table:
                                                          eigenvalue  algebraic mult.  geometric mult.                                                     eigenvector(s)
        ────────────────────────────────────────────────────────────  ───────────────  ───────────────  ─────────────────────────────────────────────────────────────────
        1666388889/2500000000 - sqrt(2382949150892654321)/2500000000                1                1  [-sqrt(2382949150892654321)/1538611111 - 125000000/1538611111, 1]
… (10 more lines)
```
<!-- /out -->

```python
lb.computing.kmeans([[1, 1], [1.5, 2], [3, 4], [5, 7], [3.5, 5], [4.5, 5], [3.5, 4.5]], 2)
```

<!-- out -->
```text
centroids: [[3.9, 5.1], [1.25, 1.5]]
labels: [1, 1, 0, 0, 0, 0, 0]
inertia: 8.525
iterations: 5
```
<!-- /out -->

```python
lb.computing.confusion_metrics(40, 10, 5, 45), lb.computing.cross_entropy([0.5, 0.5], [0.9, 0.1])
```

<!-- out -->
```text
(accuracy: 0.85
precision: 0.8
recall: 0.888889
specificity: 0.818182
F1: 0.842105
MCC: 0.703526, cross_entropy: 1.73697
KL: 0.736966)
```
<!-- /out -->

## Graphs, chains and queues

```python
lb.computing.pagerank([[0, 1, 1], [0, 0, 1], [1, 0, 0]])
```

<!-- out -->
```text
rank: [0.38779, 0.214811, 0.3974]
exact: [686/1769, 380/1769, 703/1769]
order: [3, 1, 2]
```
<!-- /out -->

```python
lb.computing.queue(2, 3), lb.computing.queue(4, 3, c=2)
```

<!-- out -->
```text
(rho: 2/3
P0: 1/3
Ls: 2
Lq: 4/3
Ws: 1
Wq: 2/3
Pn:
       n
    2/3 
    ────
     3  
P_at_least_k:
       k
    2/3 
P_wait_in_system_gt_t:
     -t
    ℯ  
P_wait_in_queue_gt_t:
       -t
    2⋅ℯ  
    ─────
      3  
units: 'L in customers, W in the time unit of the rates', rho: 0.666667
P0: 0.2
P_wait: 0.533333
L_q: 1.06667
W_q: 0.266667
W: 0.6
L: 2.4)
```
<!-- /out -->

## Systems

```python
lb.computing.amdahl(0.9, 16), lb.computing.cache_performance(0.95, 1, 100)
```

<!-- out -->
```text
(amdahl: 6.4
limit: 10
gustafson: 14.5, AMAT: 6)
```
<!-- /out -->
