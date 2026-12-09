# 17 · Number theory

Everything is in `sf.numbertheory` (also `sf.nt`).

**Use this for** Euclid's algorithm and Bézout coefficients, modular inverses and powers, linear congruences, the Chinese remainder theorem, Euler's φ, Fermat's and Euler's theorems, orders and primitive roots, and RSA end to end.

## Euclid

```python
import symfn as sf
NT = sf.numbertheory

NT.gcd(252, 198).table
```

<!-- out -->
```text
  a    b  q   r
───  ───  ─  ──
252  198  1  54
198   54  3  36
 54   36  1  18
 36   18  2   0
```
<!-- /out -->

```python
NT.extended_gcd(240, 46)
```

<!-- out -->
```text
gcd: 2
s: -9
t: 47
identity: '2 = (-9)·240 + (47)·46'
table:
    q    r   s     t
    ─  ───  ──  ────
       240   1     0
        46   0     1
    5   10   1    -5
    4    6  -4    21
    1    4   5   -26
    1    2  -9    47
    2    0  23  -120
```
<!-- /out -->

## Modular arithmetic

```python
NT.mod_inverse(17, 3120)
```

<!-- out -->
```text
inverse: 2753
check: '17·2753 ≡ 1 (mod 3120)'
via: '1 = (-367)·17 + (2)·3120'
```
<!-- /out -->

```python
NT.mod_pow(7, 128, 13)
```

<!-- out -->
```text
value: 3
binary_exponent: '10000000'
table:
    bit  square  result
    ───  ──────  ──────
      1       1       7
      0      10      10
      0       9       9
      0       3       3
      0       9       9
      0       3       3
      0       9       9
      0       3       3
```
<!-- /out -->

```python
NT.solve_congruence(14, 30, 100)               # 14x ≡ 30 (mod 100)
```

<!-- out -->
```text
solvable: True
gcd: 2
solutions: [45, 95]
modulus: 100
```
<!-- /out -->

```python
NT.solve_congruence(4, 3, 6)
```

<!-- out -->
```text
solvable: False
reason: "gcd(4, 6) = 2 doesn't divide 3"
```
<!-- /out -->

## Chinese remainder theorem

x ≡ 2 (mod 3), x ≡ 3 (mod 5), x ≡ 2 (mod 7):

```python
NT.crt([2, 3, 2], [3, 5, 7])
```

<!-- out -->
```text
x: 23
modulus: 105
table:
    aᵢ  mᵢ  Mᵢ = M/mᵢ  yᵢ = Mᵢ⁻¹ mod mᵢ  aᵢMᵢyᵢ
    ──  ──  ─────────  ────────────────  ──────
     2   3         35                 2     140
     3   5         21                 1      63
     2   7         15                 1      30
general: 'x ≡ 23 (mod 105)'
```
<!-- /out -->

## Euler's φ, Fermat and Euler

```python
NT.phi(36)
```

<!-- out -->
```text
value: 12
factorisation: {2: 2, 3: 2}
formula: '36·(1 − 1/2)·(1 − 1/3)'
```
<!-- /out -->

```python
NT.fermat(3, 7), NT.euler_theorem(7, 10).holds
```

<!-- out -->
```text
(prime: True
value: 1
holds: True, True)
```
<!-- /out -->

```python
NT.order(2, 7), NT.primitive_roots(7), NT.factorize(360), NT.is_prime(97)
```

<!-- out -->
```text
(3, [3, 5], {2: 3, 3: 2, 5: 1}, True)
```
<!-- /out -->

## RSA, end to end

```python
key = NT.rsa_keygen(61, 53, e=17)
key
```

<!-- out -->
```text
n: 3233
phi: 3120
e: 17
d: 2753
public_key: (17, 3233)
private_key: (2753, 3233)
```
<!-- /out -->

```python
c = NT.rsa_encrypt(65, 17, 3233)
c, NT.rsa_decrypt(c, key.d, 3233)
```

<!-- out -->
```text
(2790, 65)
```
<!-- /out -->

Text is encrypted character by character:

```python
secret = NT.rsa_encrypt("Hi!", key.e, key.n)
secret, NT.rsa_decrypt(secret, key.d, key.n)
```

<!-- out -->
```text
([3000, 3179, 1853], 'Hi!')
```
<!-- /out -->
