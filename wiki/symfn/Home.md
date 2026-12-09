# symfn wiki

← back to the [lovebomb wiki](../Home.md) (engineering and science toolkits built on symfn)

symfn turns maths you type as plain strings into objects that print, solve and plot themselves. A set of toolkits covering a full engineering-maths syllabus sits on top of that.

Every code block in this wiki has been run: the output under it is real, and so is every plot. To regenerate the outputs after changing the library, run `python wiki/build.py`. To confirm they're still current without changing anything, run `python wiki/build.py --check`.

## A two-minute tour

```python
import symfn as sf

f = sf.parse("f(x,y,z) = xy + 6zx + xy")
print(f.equation())
print(f(1, 2, 3))
```

<!-- out -->
```text
f(x, y, z) = 2⋅x⋅y + 6⋅x⋅z
22.0
```
<!-- /out -->

```python
g = sf.parse("g(x) = x^3 sin x")
sf.parse("g'")                      # derivatives by name, as on paper
```

<!-- out -->
```text
         3             2       
gₓ(x) = x ⋅cos(x) + 3⋅x ⋅sin(x)
```
<!-- /out -->

```python
ode = sf.parse("y'' + 3y' + 2y = sin(x)")
ode.solution(ics="y(0)=0, y'(0)=1")
```

<!-- out -->
```text
                              -x      -2⋅x
       sin(x)   3⋅cos(x)   3⋅ℯ     6⋅ℯ    
y(x) = ────── - ──────── + ───── - ───────
         10        10        2        5   
```
<!-- /out -->

```python
sf.parse("u_t = k u_xx").solution()   # heat equation, by separation of variables
```

<!-- out -->
```text
                                           2  
                                       -k⋅λ ⋅t
u(x, t) = (C₁⋅sin(λ⋅x) + C₂⋅cos(λ⋅x))⋅ℯ       
  [separable solutions (product form); λ is the separation constant. Superpose over λ and fit boundary conditions for a specific solution]
```
<!-- /out -->

```python
sf.linalg.eigen("2 1; 1 2").table
```

<!-- out -->
```text
eigenvalue  algebraic mult.  geometric mult.  eigenvector(s)
──────────  ───────────────  ───────────────  ──────────────
         1                1                1         [1, -1]
         3                1                1          [1, 1]
```
<!-- /out -->

## Pages

| Page | What's in it |
|---|---|
| [01 Parsing and notation](01-Parsing-and-notation.md) | how strings become objects; implicit multiplication; headers; gotchas |
| [02 Functions](02-Functions.md) | `Fn` and `Relation`: evaluate, substitute, differentiate, `f'`/`f_x`, save/load |
| [03 ODEs](03-ODEs.md) | solving, initial and boundary conditions, ODE types, CF/PI, Legendre, systems, trajectories |
| [04 PDEs](04-PDEs.md) | classification, separation of variables, numerical heat/wave/Burgers, forming PDEs, Lagrange, Charpit |
| [05 Linear algebra](05-Linear-algebra.md) | rank, row operations, AX = B, eigen, Cayley–Hamilton, quadratic forms, vector spaces |
| [06 Calculus](06-Calculus.md) | MVTs, Taylor, curvature, partials, Jacobians, extrema, multiple integrals |
| [07 Vector calculus](07-Vector-calculus.md) | grad/div/curl, line and surface integrals, Green, Stokes, Gauss |
| [08 Transforms](08-Transforms.md) | Laplace, Fourier series and transforms, harmonic analysis, Z-transform |
| [09 Complex analysis](09-Complex-analysis.md) | Cauchy–Riemann, Milne-Thomson, bilinear maps, Laurent, residues |
| [10 Numerical methods](10-Numerical-methods.md) | root finding, interpolation, quadrature, Euler/RK4/Milne/Adams, all with tables |
| [11 Probability](11-Probability.md) | random variables, distributions, MGFs, Bayes, joint distributions, regression, random processes |
| [12 Statistics](12-Statistics.md) | confidence intervals, z/t/χ²/F tests |
| [13 Markov chains and queues](13-Markov-and-queues.md) | transition matrices, steady state, classification, M/M/1 |
| [14 Discrete maths](14-Discrete-maths.md) | logic, sets, relations, posets and lattices, counting, recurrences |
| [15 Graphs](15-Graphs.md) | Euler/Hamilton, colouring, planarity, spanning trees, shortest paths |
| [16 Algebraic structures](16-Algebraic-structures.md) | groups, subgroups, cosets, rings, fields |
| [17 Number theory](17-Number-theory.md) | Euclid, congruences, CRT, Fermat/Euler, RSA |
| [18 Optimization](18-Optimization.md) | simplex with tableaux, Big-M, the graphical method |
| [19 Advanced topics](19-Advanced-topics.md) | calculus of variations, tensors, FEM/Galerkin, Legendre/Bessel, Sturm–Liouville |
| [20 Plotting](20-Plotting.md) | every plot, ranges, kinds, saving, subplots, headless use |
| [21 Recipes](21-Recipes.md) | worked use cases: circuits, signals, batch files, report-ready LaTeX |
| [22 FAQ](22-FAQ.md) | errors you'll meet and what they mean |

## Conventions used everywhere

- **Strings in.** Anywhere a function, matrix, vector or limit is expected you can pass a string (`"x^2 sin x"`, `"1 2; 3 4"`, `"[x, y, z]"`) or a SymPy object.
- **Reports out.** Toolkit functions return a `Result`: a dict you can also read with dots (`r.rank`, `r["rank"]`) that prints as a report. Step-by-step work comes back as a `Table`, a `Steps` list or a list of tableaux.
- **Exact by default.** Answers stay exact (fractions, surds, π) unless you feed in floats.
- **Free parameters are positive.** Constants like `k`, `w` and `a` are treated as positive, which gives textbook sin/cos answers instead of complex exponentials. Pass `assume="real"` or `assume=None` to `parse` to change that.
- **Named functions are remembered.** `sf.defined` lists them, and later strings can use them (`"f'"`, `"h(x) = f(x) + 1"`). `sf.forget()` clears the list.
