# 16 · Algebraic structures

Everything is in `sf.algebra`. An operation can be a Python function, a string in `a` and `b` such as `"(a + b) % 6"`, or a Cayley table.

**Use this for** checking closure, associativity, identity and inverses (groupoid → semigroup → monoid → group); element orders, cyclic groups and generators; subgroups, cosets, Lagrange's theorem and normal subgroups; and rings, zero divisors, integral domains and fields.

## Groups

```python
import symfn as sf
A = sf.algebra

Z6 = A.Zn(6)
Z6.check()
```

<!-- out -->
```text
closure: True
associative: True
identity: 0
inverses: {0: 0, 1: 5, 2: 4, 3: 3, 4: 2, 5: 1}
commutative: True
kind: 'abelian group'
```
<!-- /out -->

```python
Z6.cayley_table()
```

<!-- out -->
```text
+  0  1  2  3  4  5
─  ─  ─  ─  ─  ─  ─
0  0  1  2  3  4  5
1  1  2  3  4  5  0
2  2  3  4  5  0  1
3  3  4  5  0  1  2
4  4  5  0  1  2  3
5  5  0  1  2  3  4
```
<!-- /out -->

```python
Z6.element_orders(), Z6.generators(), Z6.is_cyclic()
```

<!-- out -->
```text
({0: 1, 1: 6, 2: 3, 3: 2, 4: 3, 5: 6}, [1, 5], True)
```
<!-- /out -->

```python
Z6.subgroups()
```

<!-- out -->
```text
[[0], [0, 3], [0, 2, 4], [0, 1, 2, 3, 4, 5]]
```
<!-- /out -->

Cosets (Lagrange: they partition the group into equal pieces):

```python
Z6.cosets([0, 3]), Z6.cosets([0, 2, 4])
```

<!-- out -->
```text
([[0, 3], [1, 4], [2, 5]], [[0, 2, 4], [1, 3, 5]])
```
<!-- /out -->

The units mod n:

```python
U = A.Un(10)
U.kind(), U.element_orders(), A.Un(8).is_cyclic()
```

<!-- out -->
```text
('abelian group', {1: 1, 3: 4, 7: 4, 9: 2}, False)
```
<!-- /out -->

## Non-abelian: S₃

```python
S3 = A.symmetric_group(3)
S3.kind(), S3.order(), len(S3.subgroups())
```

<!-- out -->
```text
('group', 6, 6)
```
<!-- /out -->

```python
A3 = S3.generated([(2, 3, 1)])
H = S3.generated([(2, 1, 3)])
S3.is_normal(A3), S3.is_normal(H)
```

<!-- out -->
```text
(True, False)
```
<!-- /out -->

```python
S3.cosets(H, "left"), S3.cosets(H, "right")
```

<!-- out -->
```text
([[(1, 2, 3), (2, 1, 3)], [(1, 3, 2), (3, 1, 2)], [(2, 3, 1), (3, 2, 1)]], [[(1, 2, 3), (2, 1, 3)], [(1, 3, 2), (2, 3, 1)], [(3, 1, 2), (3, 2, 1)]])
```
<!-- /out -->

## Your own operations

```python
A.Structure([0, 1, 2, 3], "(a * b) % 4").kind()                 # no inverse for 0 or 2
```

<!-- out -->
```text
'monoid'
```
<!-- /out -->

```python
A.Structure(range(1, 5), "max(a, b)").check()
```

<!-- out -->
```text
closure: True
associative: True
identity: 1
inverses: {1: 1, 2: None, 3: None, 4: None}
commutative: True
kind: 'monoid'
```
<!-- /out -->

```python
A.Structure([1, 2, 3], "a - b").kind()                          # not even closed
```

<!-- out -->
```text
'not closed (not even a groupoid)'
```
<!-- /out -->

From a Cayley table:

```python
T = A.Structure(["e", "a", "b"], [["e", "a", "b"], ["a", "b", "e"], ["b", "e", "a"]])
T.kind(), T.inverse("a")
```

<!-- out -->
```text
('abelian group', 'b')
```
<!-- /out -->

## Rings and fields

```python
A.Zn_ring(6).check()
```

<!-- out -->
```text
additive_abelian_group: True
multiplicative_semigroup: True
distributive: True
zero: 0
unity: 1
commutative: True
zero_divisors: [2, 3, 4]
units: [1, 5]
kind: 'commutative ring with unity'
```
<!-- /out -->

```python
A.Zn_ring(7).check().kind
```

<!-- out -->
```text
'field'
```
<!-- /out -->

A custom ring:

```python
A.Ring([0, 2, 4, 6, 8], "(a + b) % 10", "(a * b) % 10").check()
```

<!-- out -->
```text
additive_abelian_group: True
multiplicative_semigroup: True
distributive: True
zero: 0
unity: 6
commutative: True
zero_divisors: []
units: [2, 4, 6, 8]
kind: 'field'
```
<!-- /out -->
