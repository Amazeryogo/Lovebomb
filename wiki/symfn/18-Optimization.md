# 18 · Linear programming

Everything is in `sf.optimize`. Variables are ≥ 0. Constraints are strings with `<=`, `>=` or `=` (or ≤ and ≥).

**Use this for** the simplex method with every tableau printed, the Big-M method for ≥ and = constraints, spotting unbounded and infeasible problems, and the graphical method for two variables.

## Maximise with the simplex method

```python
import symfn as sf
O = sf.optimize

r = O.simplex("3x + 5y", ["x <= 4", "2y <= 12", "3x + 2y <= 18"])
r.status, r.solution, r.optimum
```

<!-- out -->
```text
('optimal', {'x': 2, 'y': 6}, 36)
```
<!-- /out -->

Every tableau, from the first to the optimum:

```python
r.tableaux
```

<!-- out -->
```text
Tableau 1
  basis  C_B      b  x  y  s1  s2  s3  ratio
───────  ───  ─────  ─  ─  ──  ──  ──  ─────
     s1    0      4  1  0   1   0   0       
     s2    0     12  0  2   0   1   0      6
     s3    0     18  3  2   0   0   1      9
Cj − Zj       Z = 0  3  5   0   0   0       

Tableau 2
  basis  C_B       b  x  y  s1    s2  s3  ratio
───────  ───  ──────  ─  ─  ──  ────  ──  ─────
     s1    0       4  1  0   1     0   0      4
      y    5       6  0  1   0   1/2   0       
     s3    0       6  3  0   0    -1   1      2
Cj − Zj       Z = 30  3  0   0  -5/2   0       

Tableau 3
  basis  C_B       b  x  y  s1    s2    s3  ratio
───────  ───  ──────  ─  ─  ──  ────  ────  ─────
     s1    0       2  0  0   1   1/3  -1/3       
      y    5       6  0  1   0   1/2     0       
      x    3       2  1  0   0  -1/3   1/3       
Cj − Zj       Z = 36  0  0   0  -3/2    -1       
```
<!-- /out -->

## Minimise with ≥ constraints (Big-M)

```python
r = O.simplex("12x1 + 16x2", ["10x1 + 20x2 >= 120", "8x1 + 8x2 >= 80"], maximize=False, variables="x1 x2")
r.solution, r.optimum
```

<!-- out -->
```text
({'x1': 8, 'x2': 2}, 128)
```
<!-- /out -->

```python
r.tableaux[0]
```

<!-- out -->
```text
Tableau 1
  basis  C_B           b         x1         x2  s1  s2  A1  A2  ratio
───────  ───  ──────────  ─────────  ─────────  ──  ──  ──  ──  ─────
     A1   -M         120         10         20  -1   0   1   0      6
     A2   -M          80          8          8   0  -1   0   1     10
Cj − Zj       Z = -200*M  18*M - 12  28*M - 16  -M  -M   0   0       
```
<!-- /out -->

Equality constraints:

```python
O.simplex("3x + 2y", ["x + y = 4", "x + 3y <= 6", "x <= 3"])
```

<!-- out -->
```text
status: 'optimal'
solution: {'x': 3, 'y': 1}
optimum: 11
sense: 'max'
tableaux:
    Tableau 1
      basis  C_B         b      x      y  s1  s2  A1  ratio
    ───────  ───  ────────  ─────  ─────  ──  ──  ──  ─────
         A1   -M         4      1      1   0   0   1      4
         s1    0         6      1      3   1   0   0      6
         s2    0         3      1      0   0   1   0      3
    Cj − Zj       Z = -4*M  M + 3  M + 2   0   0   0       
    
    Tableau 2
      basis  C_B          b  x      y  s1      s2  A1  ratio
    ───────  ───  ─────────  ─  ─────  ──  ──────  ──  ─────
         A1   -M          1  0      1   0      -1   1      1
         s1    0          3  0      3   1      -1   0      1
          x    3          3  1      0   0       1   0       
    Cj − Zj       Z = 9 - M  0  M + 2   0  -M - 3   0       
    
    Tableau 3
      basis  C_B       b  x  y  s1  s2      A1  ratio
    ───────  ───  ──────  ─  ─  ──  ──  ──────  ─────
          y    2       1  0  1   0  -1       1       
         s1    0       0  0  0   1   2      -3       
          x    3       3  1  0   0   1       0       
    Cj − Zj       Z = 11  0  0   0  -1  -M - 2       
```
<!-- /out -->

## When there's no finite optimum

```python
O.simplex("2x + y", ["x - y <= 10", "2x <= 40"]).status
```

<!-- out -->
```text
'unbounded'
```
<!-- /out -->

```python
O.simplex("x + y", ["x - y >= 1", "-x + y >= 1"]).status
```

<!-- out -->
```text
'infeasible'
```
<!-- /out -->

## Graphical method (two variables)

```python
O.lp_graphical("3x + 5y", ["x <= 4", "2y <= 12", "3x + 2y <= 18"])
```

<!-- out -->
```text
table:
    (x, y)   Z
    ──────  ──
    (0, 0)   0
    (0, 6)  30
    (2, 6)  36
    (4, 0)  12
    (4, 3)  27
optimum: 36
at: {'x': 2, 'y': 6}
note: "if the region is unbounded, check the objective doesn't improve without limit"
```

![plot](images/18-Optimization-1.png)
<!-- /out -->

```python
O.lp_graphical("2x + 3y", ["x + y >= 5", "x + 3y >= 9", "x <= 8", "y <= 6"], maximize=False)
```

<!-- out -->
```text
table:
      (x, y)   Z
    ────────  ──
      (0, 5)  15
      (0, 6)  18
      (3, 2)  12
    (8, 1/3)  17
      (8, 6)  34
optimum: 12
at: {'x': 3, 'y': 2}
note: "if the region is unbounded, check the objective doesn't improve without limit"
```

![plot](images/18-Optimization-2.png)
<!-- /out -->
