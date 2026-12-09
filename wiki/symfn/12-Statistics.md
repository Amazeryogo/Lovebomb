# 12 · Statistics

Everything is in `sf.stats`. Every test returns the statistic, the critical value, the p-value and the decision in words. `alternative` is `"two-sided"` (≠), `"greater"` (>) or `"less"` (<).

**Use this for** sampling distributions and the central limit theorem, confidence intervals, and large- and small-sample tests: z, Student's t, χ² (goodness of fit and independence) and F.

## Describing data

```python
import symfn as sf
S = sf.stats

S.describe([12, 15, 11, 14, 13, 16])
```

<!-- out -->
```text
n: 6
mean: 13.5
median: 13.5
sd_sample: 1.870828693
sd_population: 1.707825128
variance_sample: 3.5
min: 11
max: 16
```
<!-- /out -->

## Sampling distribution of the mean (CLT)

Weights have μ = 68 and σ = 3. In samples of 25, what is P(66.8 < x̄ < 68.3)?

```python
S.sampling_mean(68, 3, 25, a=66.8, b=68.3)
```

<!-- out -->
```text
mean: 68
standard_error: 0.6
probability: 0.6687123293
```
<!-- /out -->

## Confidence intervals

```python
S.ci_mean([12, 15, 11, 14, 13, 16], conf=0.95)            # small sample → t
```

<!-- out -->
```text
interval: (11.536685693019676, 15.463314306980324)
margin: 1.963314307
using: 't (df = 5)'
critical: 2.570581836
```
<!-- /out -->

```python
S.ci_mean(mean=72, sd=8, n=64, conf=0.99)                 # large sample → z
```

<!-- out -->
```text
interval: (69.4241706964511, 74.5758293035489)
margin: 2.575829304
using: 'z'
critical: 2.575829304
```
<!-- /out -->

```python
S.ci_proportion(130, 400, conf=0.95)
```

<!-- out -->
```text
p_hat: 0.325
interval: (0.27910010814855407, 0.37089989185144595)
margin: 0.04589989185
```
<!-- /out -->

## z tests (large samples)

One mean:

```python
S.z_test(mean=48, mu0=50, sigma=5, n=36)
```

<!-- out -->
```text
statistic: -2.4
critical: '±1.9600'
p_value: 0.01639507185
decision: 'reject H₀ at α = 0.05'
```
<!-- /out -->

Two means:

```python
S.z_test_two(67.5, 2.5, 1000, 68.0, 2.5, 2000)
```

<!-- out -->
```text
statistic: -5.163977795
critical: '±1.9600'
p_value: 2.41756388e-07
decision: 'reject H₀ at α = 0.05'
```
<!-- /out -->

Proportions:

```python
S.z_test_proportion(560, 1000, 0.5, alternative="greater")
```

<!-- out -->
```text
statistic: 3.794733192
critical: '1.6449'
p_value: 7.390115517e-05
decision: 'reject H₀ at α = 0.05'
```
<!-- /out -->

```python
S.z_test_two_proportions(400, 600, 450, 900)
```

<!-- out -->
```text
statistic: 6.381534447
critical: '±1.9600'
p_value: 1.753222012e-10
decision: 'reject H₀ at α = 0.05'
```
<!-- /out -->

## t tests (small samples)

```python
S.t_test([63, 63, 66, 67, 68, 69, 70, 70, 71, 71], mu0=66)
```

<!-- out -->
```text
statistic: 1.890378113
critical: '±2.2622'
p_value: 0.09128107835
decision: 'fail to reject H₀ at α = 0.05'
df: 9
```
<!-- /out -->

```python
S.t_test_two([18, 20, 36, 50, 49, 36, 34, 49, 41], [29, 28, 26, 35, 30, 44, 46])
```

<!-- out -->
```text
statistic: 0.571312547
critical: '±2.1448'
p_value: 0.5768450808
decision: 'fail to reject H₀ at α = 0.05'
df: 14
pooled_sd: 10.41976145
```
<!-- /out -->

Paired (before/after):

```python
S.t_test_paired([71, 72, 75, 68, 70, 72, 74], [75, 73, 77, 70, 71, 75, 78], alternative="greater")
```

<!-- out -->
```text
statistic: 5.049752469
critical: '1.9432'
p_value: 0.001167102152
decision: 'reject H₀ at α = 0.05'
df: 6
```
<!-- /out -->

## χ² tests

Goodness of fit (is a die fair?):

```python
S.chi2_goodness([1026, 1107, 997, 966, 1075, 933, 1107, 972, 964, 853])
```

<!-- out -->
```text
statistic: 58.542
critical: '16.9190'
p_value: 2.557723922e-09
decision: 'reject H₀ at α = 0.05'
df: 9
table:
       O     E  (O−E)²/E
    ────  ────  ────────
    1026  1000     0.676
    1107  1000    11.449
     997  1000     0.009
     966  1000     1.156
    1075  1000     5.625
     933  1000     4.489
    1107  1000    11.449
     972  1000     0.784
     964  1000     1.296
     853  1000    21.609
```
<!-- /out -->

```python
S.chi2_goodness([22, 38, 40], probs=[0.25, 0.5, 0.25]).table
```

<!-- out -->
```text
 O   E  (O−E)²/E
──  ──  ────────
22  25      0.36
38  50      2.88
40  25         9
```
<!-- /out -->

Independence (a contingency table):

```python
S.chi2_independence([[30, 10], [20, 40]])
```

<!-- out -->
```text
statistic: 16.66666667
critical: '3.8415'
p_value: 4.45570906e-05
decision: 'reject H₀ at α = 0.05'
df: 1
expected: [[20.0, 20.0], [30.0, 30.0]]
```
<!-- /out -->

## F test (equality of variances)

```python
S.f_test(s1=8.4, n1=10, s2=6.2, n2=12)
```

<!-- out -->
```text
statistic: 1.835587929
critical: '2.8962'
p_value: 0.1696078039
decision: 'fail to reject H₀ at α = 0.05'
df: (9, 11)
```
<!-- /out -->

```python
S.f_test([25, 28, 26, 30, 27, 29], [21, 30, 26, 35, 22, 32, 28])
```

<!-- out -->
```text
statistic: 7.496598639
critical: '4.9503'
p_value: 0.02150432067
decision: 'reject H₀ at α = 0.05'
df: (6, 5)
```
<!-- /out -->
