# 15 · Graph theory

Everything is in `sf.graphs`. Edges are written `"A-B, B-C:4"` (`:w` sets a weight) or given as a list of tuples.

**Use this for** degree sequences and the handshake lemma, connectivity, trees and bipartite graphs, Euler and Hamiltonian paths, colouring and the chromatic polynomial, planarity and Euler's formula, minimum spanning trees, shortest paths, traversals and graph matrices.

## Building and summarising

```python
import symfn as sf
G = sf.graphs

g = G.Graph("A-B, B-C, C-D, D-A, A-C")
g.summary()
```

<!-- out -->
```text
vertices: 4
edges: 5
degrees: {'A': 3, 'B': 2, 'C': 3, 'D': 2}
degree_sequence: [3, 3, 2, 2]
handshake: 'Σ deg = 10 = 2 × 5'
connected: True
bipartite: False
tree: False
planar: True
```
<!-- /out -->

```python
g.adjacency_matrix(), g.incidence_matrix().matrix
```

<!-- out -->
```text
(order: ['A', 'B', 'C', 'D']
matrix:
    ⎡0  1  1  1⎤
    ⎢          ⎥
    ⎢1  0  1  0⎥
    ⎢          ⎥
    ⎢1  1  0  1⎥
    ⎢          ⎥
    ⎣1  0  1  0⎦, Matrix([
[1, 1, 1, 0, 0],
[1, 0, 0, 1, 0],
[0, 0, 1, 1, 1],
[0, 1, 0, 0, 1]]))
```
<!-- /out -->

## Euler and Hamilton

```python
g.euler()
```

<!-- out -->
```text
type: 'Euler path (not circuit)'
odd_vertices: ['A', 'C']
walk: ['A', 'B', 'C', 'A', 'D', 'C']
```
<!-- /out -->

```python
G.Graph("1-2, 2-3, 3-4, 4-1").euler(), G.complete(5).euler().type
```

<!-- out -->
```text
(type: 'Euler circuit'
odd_vertices: []
walk: ['1', '4', '3', '2', '1'], 'Euler circuit')
```
<!-- /out -->

```python
g.hamiltonian(), G.Graph("1-2, 2-3, 2-4").hamiltonian(cycle=False)
```

<!-- out -->
```text
(exists: True
kind: 'cycle'
route: ['A', 'B', 'C', 'D', 'A'], exists: False
kind: 'path')
```
<!-- /out -->

## Colouring

```python
c = g.chromatic_number()
c
```

<!-- out -->
```text
chromatic_number: 3
colouring: {'A': 0, 'B': 2, 'C': 1, 'D': 2}
```
<!-- /out -->

```python
g.chromatic_polynomial()
```

<!-- out -->
```text
lamda**4 - 5*lamda**3 + 8*lamda**2 - 4*lamda
```
<!-- /out -->

```python
g.plot(colouring=c.colouring)
```

<!-- out -->
![plot](images/15-Graphs-1.png)
<!-- /out -->

## Planarity

```python
G.complete(4).euler_formula()
```

<!-- out -->
```text
planar: True
v: 4
e: 6
f: 4
check: '4 − 6 + 4 = 2'
```
<!-- /out -->

```python
G.complete(5).is_planar(), G.bipartite_complete(3, 3).is_planar()
```

<!-- out -->
```text
(False, False)
```
<!-- /out -->

## Spanning trees and shortest paths

```python
w = G.Graph("A-B:4, A-C:1, B-C:2, B-D:5, C-D:8, D-E:3, C-E:9")
w.mst()
```

<!-- out -->
```text
algorithm: 'kruskal'
table:
    step  edge  weight
    ────  ────  ──────
       1   A–C       1
       2   B–C       2
       3   D–E       3
       4   B–D       5
total_weight: 11
```
<!-- /out -->

```python
w.mst("prim").total_weight
```

<!-- out -->
```text
11.0
```
<!-- /out -->

```python
w.shortest_path("A", "E")
```

<!-- out -->
```text
table:
    vertex  distance           path
    ──────  ────────  ─────────────
         A         0              A
         B         3      A → C → B
         C         1          A → C
         D         8  A → C → B → D
         E        10      A → C → E
distance: 10
path: ['A', 'C', 'E']
```
<!-- /out -->

```python
w.plot()
```

<!-- out -->
![plot](images/15-Graphs-2.png)
<!-- /out -->

## Traversals, isomorphism, complements

```python
t = G.Graph("1-2, 1-3, 2-4, 2-5, 3-6")
t.is_tree(), t.bfs("1"), t.dfs("1")
```

<!-- out -->
```text
(True, ['1', '2', '3', '4', '5', '6'], ['1', '2', '4', '5', '3', '6'])
```
<!-- /out -->

```python
G.cycle(5).isomorphic(G.cycle(5).complement()), G.Graph("1-2,2-3,3-4,4-1").is_bipartite()
```

<!-- out -->
```text
(True, True)
```
<!-- /out -->

Directed graphs:

```python
d = G.Graph("A-B:2, B-C:1, A-C:5", directed=True)
d.shortest_path("A").table
```

<!-- out -->
```text
vertex  distance       path
──────  ────────  ─────────
     A         0          A
     B         2      A → B
     C         3  A → B → C
```
<!-- /out -->
