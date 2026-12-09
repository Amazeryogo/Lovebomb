# 14 · Discrete mathematics

Everything is in `sf.discrete`. Logic understands `~ ! ¬ not`, `& ∧ and`, `| ∨ or`, `^ ⊕ xor`, `-> → implies` and `<-> ↔ iff`.

**Use this for** truth tables, tautologies and equivalences, normal forms, validity of arguments, quantifiers over a finite domain, sets and inclusion–exclusion, properties and closures of relations, posets, Hasse diagrams and lattices, counting, and recurrence relations.

## Propositional logic

```python
import symfn as sf
D = sf.discrete

D.truth_table("(p -> q) <-> (~q -> ~p)")
```

<!-- out -->
```text
p  q  p → q  ¬q  ¬p  ¬q → ¬p  (p → q) ↔ (¬q → ¬p)
─  ─  ─────  ──  ──  ───────  ───────────────────
T  T      T   F   F        T                    T
T  F      F   T   F        F                    T
F  T      T   F   T        T                    T
F  F      T   T   T        T                    T
```
<!-- /out -->

```python
D.classify("p | ~p"), D.classify("p & ~p"), D.classify("p -> q")
```

<!-- out -->
```text
('tautology', 'contradiction', 'contingency')
```
<!-- /out -->

```python
D.equivalent("p -> q", "~p | q"), D.equivalent("~(p & q)", "~p | ~q"), D.equivalent("p -> q", "q -> p")
```

<!-- out -->
```text
(True, True, False)
```
<!-- /out -->

```python
D.cnf("(p & q) | (~p & r)"), D.dnf("p -> (q & r)"), D.simplify_logic("(p & q) | (p & ~q)")
```

<!-- out -->
```text
('(p ∨ r) ∧ (q ∨ ¬p)', '¬p ∨ (q ∧ r)', 'p')
```
<!-- /out -->

Is an argument valid? If not, you get a counterexample:

```python
D.valid_argument(["p -> q", "q -> r", "p"], "r")
```

<!-- out -->
```text
valid: True
counterexample: None
```
<!-- /out -->

```python
D.valid_argument(["p -> q", "q"], "p")              # affirming the consequent
```

<!-- out -->
```text
valid: False
counterexample: {'q': True, 'p': False}
```
<!-- /out -->

## Predicate logic over a finite domain

```python
D.quantified("forall x exists y: x + y == 0", range(-3, 4))
```

<!-- out -->
```text
True
```
<!-- /out -->

```python
D.quantified("exists x forall y: x <= y", range(1, 5)), D.quantified("forall x: x % 2 == 0", [2, 4, 7])
```

<!-- out -->
```text
(True, False)
```
<!-- /out -->

## Sets

```python
D.power_set({1, 2, 3}), D.cartesian({1, 2}, {"a", "b"})
```

<!-- out -->
```text
([set(), {1}, {2}, {3}, {1, 2}, {1, 3}, {2, 3}, {1, 2, 3}], [(1, 'a'), (1, 'b'), (2, 'a'), (2, 'b')])
```
<!-- /out -->

```python
D.inclusion_exclusion({"A": {1, 2, 3, 4}, "B": {3, 4, 5}, "C": {4, 5, 6}})
```

<!-- out -->
```text
union: 6
table:
    intersection  size  sign
    ────────────  ────  ────
               A     4     +
               B     3     +
               C     3     +
           A ∩ B     2     −
           A ∩ C     1     −
           B ∩ C     2     −
       A ∩ B ∩ C     1     +
```
<!-- /out -->

## Relations

```python
R = D.BinaryRelation("{(1,1),(1,2),(2,1),(2,2),(3,3)}", [1, 2, 3])
R.properties()
```

<!-- out -->
```text
     property  holds
─────────────  ─────
    reflexive   True
  irreflexive  False
    symmetric   True
antisymmetric  False
   asymmetric  False
   transitive   True
  equivalence   True
partial order  False
```
<!-- /out -->

```python
R.equivalence_classes(), R.matrix()
```

<!-- out -->
```text
([[1, 2], [3]], Matrix([
[1, 1, 0],
[1, 1, 0],
[0, 0, 1]]))
```
<!-- /out -->

Transitive closure by Warshall's algorithm, with each pass:

```python
D.BinaryRelation("{(1,2),(2,3),(3,4)}", [1, 2, 3, 4]).transitive_closure()
```

<!-- out -->
```text
closure: R = {(1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)}
matrix:
    ⎡0  1  1  1⎤
    ⎢          ⎥
    ⎢0  0  1  1⎥
    ⎢          ⎥
    ⎢0  0  0  1⎥
    ⎢          ⎥
    ⎣0  0  0  0⎦
steps:
    W1 (through 1)
        ⎡0  1  0  0⎤
        ⎢          ⎥
        ⎢0  0  1  0⎥
        ⎢          ⎥
        ⎢0  0  0  1⎥
        ⎢          ⎥
        ⎣0  0  0  0⎦
    W2 (through 2)
        ⎡0  1  1  0⎤
        ⎢          ⎥
        ⎢0  0  1  0⎥
        ⎢          ⎥
        ⎢0  0  0  1⎥
        ⎢          ⎥
        ⎣0  0  0  0⎦
    W3 (through 3)
        ⎡0  1  1  1⎤
        ⎢          ⎥
        ⎢0  0  1  1⎥
        ⎢          ⎥
        ⎢0  0  0  1⎥
        ⎢          ⎥
        ⎣0  0  0  0⎦
    W4 (through 4)
        ⎡0  1  1  1⎤
        ⎢          ⎥
        ⎢0  0  1  1⎥
        ⎢          ⎥
        ⎢0  0  0  1⎥
        ⎢          ⎥
        ⎣0  0  0  0⎦
```
<!-- /out -->

```python
S = D.BinaryRelation("{(1,2),(2,3)}", [1, 2, 3])
S.compose(S), S.inverse(), S.symmetric_closure()
```

<!-- out -->
```text
(R = {(1, 3)}, R = {(2, 1), (3, 2)}, R = {(1, 2), (2, 1), (2, 3), (3, 2)})
```
<!-- /out -->

## Posets and lattices

```python
P = D.Poset([1, 2, 3, 4, 6, 12], "divides")
P.summary()
```

<!-- out -->
```text
hasse_edges: [(1, 2), (1, 3), (2, 4), (2, 6), (3, 6), (4, 12), (6, 12)]
minimal: [1]
maximal: [12]
least: 1
greatest: 12
lattice: True
distributive: True
complemented: False
```
<!-- /out -->

```python
P.lub(4, 6), P.glb(4, 6), P.upper_bounds([2, 3])
```

<!-- out -->
```text
(12, 2, [6, 12])
```
<!-- /out -->

```python
D.Poset([1, 2, 3, 5, 30], "divides").complements()
```

<!-- out -->
```text
{1: [30], 2: [3, 5], 3: [2, 5], 5: [2, 3], 30: [1]}
```
<!-- /out -->

```python
P.plot()
```

<!-- out -->
![plot](images/14-Discrete-maths-1.png)
<!-- /out -->

Subsets ordered by ⊆:

```python
import itertools
subsets = [frozenset(c) for r in range(3) for c in itertools.combinations("ab", r)]
D.Poset(subsets, "subset").is_lattice()
```

<!-- out -->
```text
True
```
<!-- /out -->

## Counting

```python
D.permutations(5, 3), D.combinations(10, 3), D.combinations(5, 3, repetition=True)
```

<!-- out -->
```text
(60, 120, 35)
```
<!-- /out -->

```python
D.arrangements("MISSISSIPPI")
```

<!-- out -->
```text
count: 34650
formula: '11! / 4! 4! 2!'
```
<!-- /out -->

```python
D.derangements(5), D.stirling2(5, 2), D.catalan(4), D.partitions(7), D.pigeonhole(25, 7)
```

<!-- out -->
```text
(44, 15, 14, 15, at_least: 4
formula: '⌈25/7⌉')
```
<!-- /out -->

## Recurrence relations

```python
D.solve_recurrence("a(n) = 5a(n-1) - 6a(n-2)", "a(0)=1, a(1)=0")
```

<!-- out -->
```text
solution:
              n      n
    a(n) = 3⋅2  - 2⋅3 
characteristic_equation:
     2              
    r  - 5⋅r + 6 = 0
roots: {3: 1, 2: 1}
```
<!-- /out -->

Subscript notation and a non-homogeneous term:

```python
D.solve_recurrence("a_n = 6a_{n-1} - 9a_{n-2} + 2^n", "a_0=1, a_1=4").solution
```

<!-- out -->
```text
Eq(a(n), 2**(n + 2) + 5*3**(n - 1)*n - 3**(n + 1))
```
<!-- /out -->

```python
D.solve_recurrence("F(n) = F(n-1) + F(n-2)", "F(0)=0, F(1)=1").solution
```

<!-- out -->
```text
Eq(F(n), sqrt(5)*(-(1 - sqrt(5))**n + (1 + sqrt(5))**n)/(5*2**n))
```
<!-- /out -->

```python
D.solve_recurrence("a_n = a_{n-1} + 2n", {0: 1}).solution
```

<!-- out -->
```text
Eq(a(n), n*(n + 1) + 1)
```
<!-- /out -->

Generating functions:

```python
D.generating_function("2^n"), D.generating_function("n")
```

<!-- out -->
```text
(-1/(2*x - 1), x/(x - 1)**2)
```
<!-- /out -->
