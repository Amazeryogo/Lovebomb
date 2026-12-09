# 05 · Linear algebra

Everything is in `sf.linalg`. Matrices can be written `"1 2; 3 4"`, `"[[1,2],[3,4]]"`, nested lists or SymPy matrices, and may contain symbols.

**Use this for** rank and echelon forms with the row operations written out, consistency of AX = B, inverses, eigenvalues and eigenvectors, Cayley–Hamilton, diagonalisation, quadratic forms, and vector and inner-product spaces.

## Rank, echelon form and row operations

```python
import symfn as sf
la = sf.linalg

r = la.echelon("1 2 3; 2 4 7; 3 6 10")
r.rank, r.pivot_columns
```

<!-- out -->
```text
(2, [1, 3])
```
<!-- /out -->

```python
r.steps
```

<!-- out -->
```text
R2 → R2 − 2·R1
    ⎡1  2  3 ⎤
    ⎢        ⎥
    ⎢0  0  1 ⎥
    ⎢        ⎥
    ⎣3  6  10⎦
R3 → R3 − 3·R1
    ⎡1  2  3⎤
    ⎢       ⎥
    ⎢0  0  1⎥
    ⎢       ⎥
    ⎣0  0  1⎦
R3 → R3 − R2
    ⎡1  2  3⎤
    ⎢       ⎥
    ⎢0  0  1⎥
    ⎢       ⎥
    ⎣0  0  0⎦
```
<!-- /out -->

```python
la.rref("1 2 1; 2 4 3; 3 6 4").rref
```

<!-- out -->
```text
Matrix([
[1, 2, 0],
[0, 0, 1],
[0, 0, 0]])
```
<!-- /out -->

## Normal form PAQ = [I_r 0; 0 0]

```python
la.normal_form("1 2 3 4; 2 1 4 3; 3 0 5 -10")
```

<!-- out -->
```text
normal_form:
    ⎡1  0  0  0⎤
    ⎢          ⎥
    ⎢0  1  0  0⎥
    ⎢          ⎥
    ⎣0  0  1  0⎦
rank: 3
P:
    ⎡-5/18  5/9   1/18 ⎤
    ⎢                  ⎥
    ⎢ 29    -11        ⎥
    ⎢ ──    ────  5/36 ⎥
    ⎢ 36     18        ⎥
    ⎢                  ⎥
    ⎣-1/12  1/6   -1/12⎦
Q:
    ⎡1  0  0  -5/3⎤
    ⎢             ⎥
    ⎢0  1  0  -2/3⎥
    ⎢             ⎥
    ⎢0  0  0   1  ⎥
    ⎢             ⎥
    ⎣0  0  1   0  ⎦
check: 'P·A·Q = N'
```
<!-- /out -->

## Systems AX = B

Pass equations directly:

```python
la.solve_system(["x + y + z = 6", "x - y + 2z = 5", "3x + y + z = 8"])
```

<!-- out -->
```text
augmented:
    ⎡1  1   1  6⎤
    ⎢           ⎥
    ⎢1  -1  2  5⎥
    ⎢           ⎥
    ⎣3  1   1  8⎦
reduced:
    ⎡1  1   1   6 ⎤
    ⎢             ⎥
    ⎢0  -2  1   -1⎥
    ⎢             ⎥
    ⎣0  0   -3  -9⎦
rank_A: 3
rank_augmented: 3
unknowns: 3
status: 'consistent, unique solution (rank = 3 = number of unknowns)'
solution: {x: 1, y: 2, z: 3}
steps:
    R2 → R2 − R1
        ⎡1  1   1  6 ⎤
        ⎢            ⎥
        ⎢0  -2  1  -1⎥
        ⎢            ⎥
        ⎣3  1   1  8 ⎦
    R3 → R3 − 3·R1
        ⎡1  1   1    6 ⎤
        ⎢              ⎥
        ⎢0  -2  1   -1 ⎥
        ⎢              ⎥
        ⎣0  -2  -2  -10⎦
    R3 → R3 − R2
        ⎡1  1   1   6 ⎤
        ⎢             ⎥
        ⎢0  -2  1   -1⎥
        ⎢             ⎥
        ⎣0  0   -3  -9⎦
```
<!-- /out -->

Or a coefficient matrix and right-hand side. The status tells you which case you're in:

```python
for b in ["6; 14; 30", "6; 14; 31"]:
    r = la.solve_system("1 1 1; 1 2 3; 1 4 7", b)
    print(r.status, r.solution)
```

<!-- out -->
```text
consistent, infinitely many solutions (rank 2 < 3 unknowns: 1 free parameter) {x1: x3 - 2, x2: 8 - 2*x3, x3: x3}
inconsistent: rank(A) = 2 ≠ rank([A|B]) = 3 — no solution None
```
<!-- /out -->

Gauss–Jordan instead of Gauss elimination:

```python
la.solve_system(["2x + y = 5", "x - y = 1"], method="gauss-jordan").steps
```

<!-- out -->
```text
R1 → R1 / 2
    ⎡1  1/2  5/2⎤
    ⎢           ⎥
    ⎣1  -1    1 ⎦
R2 → R2 − R1
    ⎡1  1/2   5/2 ⎤
    ⎢             ⎥
    ⎣0  -3/2  -3/2⎦
R2 → R2 / -3/2
    ⎡1  1/2  5/2⎤
    ⎢           ⎥
    ⎣0   1    1 ⎦
R1 → R1 − 1/2·R2
    ⎡1  0  2⎤
    ⎢       ⎥
    ⎣0  1  1⎦
```
<!-- /out -->

With parameters, it works out every case (for which λ, μ is there a unique solution, none, or infinitely many?):

```python
r = la.solve_system(["x + y + z = 6", "x + 2y + 3z = 10", "x + 2y + lamda z = mu"])
r.determinant, r.cases
```

<!-- out -->
```text
(lamda - 3,                  case                     result
─────────────────────  ─────────────────────────
det A ≠ 0 (lamda ≠ 3)            unique solution
   lamda = 3, mu = 10  infinitely many solutions
   lamda = 3, mu ≠ 10                no solution)
```
<!-- /out -->

## Inverse

```python
la.inverse("1 2; 3 4")
```

<!-- out -->
```text
inverse:
    ⎡-2    1  ⎤
    ⎢         ⎥
    ⎣3/2  -1/2⎦
determinant: -2
steps:
    R2 → R2 − 3·R1
        ⎡1  2   1   0⎤
        ⎢            ⎥
        ⎣0  -2  -3  1⎦
    R2 → R2 / -2
        ⎡1  2   1    0  ⎤
        ⎢               ⎥
        ⎣0  1  3/2  -1/2⎦
    R1 → R1 − 2·R2
        ⎡1  0  -2    1  ⎤
        ⎢               ⎥
        ⎣0  1  3/2  -1/2⎦
```
<!-- /out -->

```python
la.inverse("2 0 1; 1 1 0; 0 3 1", method="adjoint").inverse
```

<!-- out -->
```text
Matrix([
[ 1/5,  3/5, -1/5],
[-1/5,  2/5,  1/5],
[ 3/5, -6/5,  2/5]])
```
<!-- /out -->

## Eigenvalues and eigenvectors

```python
e = la.eigen("8 -6 2; -6 7 -4; 2 -4 3")
e.characteristic_equation
```

<!-- out -->
```text
Eq(lamda*(lamda - 15)*(lamda - 3), 0)
```
<!-- /out -->

```python
e.table
```

<!-- out -->
```text
eigenvalue  algebraic mult.  geometric mult.  eigenvector(s)
──────────  ───────────────  ───────────────  ──────────────
         0                1                1       [1, 2, 2]
         3                1                1      [2, 1, -2]
        15                1                1      [2, -2, 1]
```
<!-- /out -->

Repeated eigenvalues show both multiplicities:

```python
la.eigen("2 1 1; 1 2 1; 0 0 1").table
```

<!-- out -->
```text
eigenvalue  algebraic mult.  geometric mult.          eigenvector(s)
──────────  ───────────────  ───────────────  ──────────────────────
         1                2                2  [1, -1, 0], [1, 0, -1]
         3                1                1               [1, 1, 0]
```
<!-- /out -->

## Cayley–Hamilton

```python
la.cayley_hamilton("2 -1 1; -1 2 -1; 1 -1 2", power=4)
```

<!-- out -->
```text
characteristic_polynomial:
     3      2          
    λ  - 6⋅λ  + 9⋅λ - 4
verified: True
inverse:
    ⎡3/4   1/4  -1/4⎤
    ⎢               ⎥
    ⎢1/4   3/4  1/4 ⎥
    ⎢               ⎥
    ⎣-1/4  1/4  3/4 ⎦
inverse_formula: 'A⁻¹ = −(Aⁿ⁻¹ + c₁Aⁿ⁻² + … + cₙ₋₁I)/cₙ'
A^4 as polynomial:
        2            
    27⋅λ  - 50⋅λ + 24
A^4:
    ⎡86   -85  85 ⎤
    ⎢             ⎥
    ⎢-85  86   -85⎥
    ⎢             ⎥
    ⎣85   -85  86 ⎦
```
<!-- /out -->

## Diagonalisation

A symmetric matrix gets an orthogonal P (Pᵀ A P = D):

```python
la.diagonalize("8 -6 2; -6 7 -4; 2 -4 3")
```

<!-- out -->
```text
P:
    ⎡1/3  -2/3  2/3 ⎤
    ⎢               ⎥
    ⎢2/3  -1/3  -2/3⎥
    ⎢               ⎥
    ⎣2/3  2/3   1/3 ⎦
D:
    ⎡0  0  0 ⎤
    ⎢        ⎥
    ⎢0  3  0 ⎥
    ⎢        ⎥
    ⎣0  0  15⎦
orthogonal: True
check: 'Pᵀ·A·P = D'
verified: True
```
<!-- /out -->

```python
la.diagonalize("1 1; 0 2")
```

<!-- out -->
```text
P:
    ⎡1  1⎤
    ⎢    ⎥
    ⎣0  1⎦
D:
    ⎡1  0⎤
    ⎢    ⎥
    ⎣0  2⎦
orthogonal: False
check: 'P⁻¹·A·P = D'
verified: True
```
<!-- /out -->

```python raises
la.diagonalize("1 1; 0 1")
```

<!-- out -->
```text
ValueError: not diagonalisable — λ = 1: algebraic 2, geometric 1
```
<!-- /out -->

## Quadratic forms

```python
la.quadratic_form("3x^2 + 5y^2 + 3z^2 - 2yz + 2zx - 2xy")
```

<!-- out -->
```text
matrix:
    ⎡3   -1  1 ⎤
    ⎢          ⎥
    ⎢-1  5   -1⎥
    ⎢          ⎥
    ⎣1   -1  3 ⎦
eigenvalues: [2, 3, 6]
canonical_form:
        2       2       2
    2⋅y₁  + 3⋅y₂  + 6⋅y₃ 
transformation: 'X = P·Y (orthogonal)'
P:
    ⎡-√2   √3   √6 ⎤
    ⎢────  ──   ── ⎥
    ⎢ 2    3    6  ⎥
    ⎢              ⎥
    ⎢      √3  -√6 ⎥
    ⎢ 0    ──  ────⎥
    ⎢      3    3  ⎥
    ⎢              ⎥
    ⎢ √2   √3   √6 ⎥
    ⎢ ──   ──   ── ⎥
    ⎣ 2    3    6  ⎦
rank: 3
index: 3
signature: 3
nature: 'positive definite'
```
<!-- /out -->

```python
la.quadratic_form("x^2 + 2xy - y^2").nature
```

<!-- out -->
```text
'indefinite'
```
<!-- /out -->

## Vector spaces

```python
la.is_independent(["[1, 2, 3]", "[4, 5, 6]", "[7, 8, 9]"])
```

<!-- out -->
```text
independent: False
rank: 2
relation: '(1)·v1 + (-2)·v2 + (1)·v3 = 0'
```
<!-- /out -->

```python
la.basis(["[1, 0, 1]", "[0, 1, 1]", "[1, 1, 2]", "[1, 0, 0]"])
```

<!-- out -->
```text
basis: [[1, 0, 1], [0, 1, 1], [1, 0, 0]]
dimension: 3
chosen: ['v1', 'v2', 'v4']
```
<!-- /out -->

```python
la.coordinates("[3, 5, 4]", ["[1, 0, 1]", "[0, 1, 1]", "[1, 0, 0]"])
```

<!-- out -->
```text
[-1, 5, 4]
```
<!-- /out -->

```python
la.null_space("1 2 3; 2 4 6")
```

<!-- out -->
```text
basis: [[-2, 1, 0], [-3, 0, 1]]
nullity: 2
rank: 1
rank_nullity: '1 + 2 = 3 columns'
```
<!-- /out -->

## Inner-product spaces and Gram–Schmidt

Vectors:

```python
la.gram_schmidt(["[1, 1, 0]", "[1, 0, 1]", "[0, 1, 1]"]).table
```

<!-- out -->
```text
k         vₖ   uₖ (orthogonal)                     eₖ (normalised)
─  ─────────  ────────────────  ──────────────────────────────────
1  [1, 1, 0]         [1, 1, 0]           [sqrt(2)/2, sqrt(2)/2, 0]
2  [1, 0, 1]    [1/2, -1/2, 1]  [sqrt(6)/6, -sqrt(6)/6, sqrt(6)/3]
3  [0, 1, 1]  [-2/3, 2/3, 2/3]  [-sqrt(3)/3, sqrt(3)/3, sqrt(3)/3]
```
<!-- /out -->

Functions, with ⟨f, g⟩ = ∫ f g dx (this reproduces the Legendre polynomials):

```python
la.gram_schmidt(["1", "x", "x^2", "x^3"], interval=(-1, 1)).orthogonal
```

<!-- out -->
```text
[1, x, x**2 - 1/3, x*(x**2 - 3/5)]
```
<!-- /out -->

```python
la.inner("x", "x^2 + 1", interval=(0, 1)), la.norm("[3, 4]"), la.projection("[2, 3]", "[1, 0]")
```

<!-- out -->
```text
(3/4, 5, [2, 0])
```
<!-- /out -->
