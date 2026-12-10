# 21 · Recipes

Worked use cases that combine several parts of the library.

## Series RLC circuit: step response, two ways

L q″ + R q′ + q/C = E, starting from rest. First as an ODE, using the textbook values L = 1, R = 6, C = 1/9, E = 18:

```python
import lovebomb as lb

rlc = lb.parse("L q'' + R q' + q/Cap = E", func="q", vars="t")
q = rlc.solution(ics="q(0)=0, q'(0)=0", L=1, R=6, Cap="1/9", E=18)
q
```

<!-- out -->
```text
                   -3⋅t    
q(t) = (-6⋅t - 2)⋅ℯ     + 2
```
<!-- /out -->

The current is the derivative of the charge:

```python
lb.defined["q"] = q
lb.parse("q'")
```

<!-- out -->
```text
                        -3⋅t      -3⋅t
qₜ(t) = - 3⋅(-6⋅t - 2)⋅ℯ     - 6⋅ℯ    
```
<!-- /out -->

Then by Laplace transform, with the working shown:

```python
lb.transforms.solve_laplace("q'' + 6q' + 9q = 18", "q(0)=0, q'(0)=0")
```

<!-- out -->
```text
transformed_equation:
       2                 18
    Y⋅s  + 6⋅Y⋅s + 9⋅Y = ──
                         s 
Y_s:
        2        6       2
    - ───── - ──────── + ─
      s + 3          2   s
              (s + 3)     
solution:
                  -3⋅t          -3⋅t
    q(t) = - 6⋅t⋅ℯ     + 2 - 2⋅ℯ    
```
<!-- /out -->

```python
q.plot([0, 3])
```

<!-- out -->
![plot](images/21-Recipes-1.png)
<!-- /out -->

## RC charging: the time constant

```python
rc = lb.parse("R C dv/dt + v = V", func="v", vars="t").solution(ics="v(0)=0")
rc
```

<!-- out -->
```text
              -t 
              ───
              C⋅R
v(t) = V - V⋅ℯ   
```
<!-- /out -->

The time constant is when v reaches 1 − 1/e ≈ 63.2% of V:

```python
rc(1.0, R=1000, C=1e-3, V=5) / 5
```

<!-- out -->
```text
0.6321205588285577
```
<!-- /out -->

## Square wave: harmonics and how the series converges

```python
sq = lb.transforms.fourier_series([("-1", "-pi", 0), ("1", 0, "pi")], terms=7)
sq.bn, sq.table
```

<!-- out -->
```text
(2*(1 - (-1)**n)/(pi*n), n  aₙ        bₙ
─  ──  ────────
1   0   1.27324
2   0         0
3   0  0.424413
4   0         0
5   0  0.254648
6   0         0
7   0  0.181891)
```
<!-- /out -->

```python
sq.plot()
```

<!-- out -->
![plot](images/21-Recipes-2.png)
<!-- /out -->

## Impulse response from a transfer function

H(s) = 1/(s² + 2s + 5):

```python
h = lb.transforms.inverse_laplace("1/(s^2 + 2s + 5)")
h
```

<!-- out -->
```text
exp(-t)*sin(2*t)/2
```
<!-- /out -->

```python
lb.parse(f"h(t) = {h}").plot([0, 6])
```

<!-- out -->
![plot](images/21-Recipes-3.png)
<!-- /out -->

## Checking homework

Is my derivative right?

```python
lb.parse("y(x) = x^2 e^(3x) sin x")
mine = lb.parse("mine(x) = e^(3x) (2x sin x + 3x^2 sin x + x^2 cos x)")
(lb.parse("y'").expr - mine.expr).simplify() == 0
```

<!-- out -->
```text
True
```
<!-- /out -->

Is my integral right? (Differentiate the answer.)

```python
ans = lb.parse("ans(x) = x tan x + log(cos x)")
lb.parse("ans'").simplify()            # should give back the integrand x sec²x
```

<!-- out -->
```text
             x   
ansₓ(x) = ───────
             2   
          cos (x)
```
<!-- /out -->

## A worked solution for a report

Any result can be written out as LaTeX:

```python
e = lb.linalg.eigen("2 1; 1 2")
import sympy as sp
print(sp.latex(e.characteristic_equation))
print(lb.parse("y'' + y = 0").solution(ics="y(0)=1, y'(0)=0").latex())
```

<!-- out -->
```text
\left(\lambda - 3\right) \left(\lambda - 1\right) = 0
y{\left(x \right)} = \cos{\left(x \right)}
```
<!-- /out -->

## A file of equations, solved and plotted in one go

```python
with open("problems.txt", "w") as fh:
    fh.write('''# week 5 problems
p1: y' + 2y = e^(-x)
p2: y'' + 4y = 0
p3: x^2 y'' + x y' - y = 0
''')

for obj in lb.load("problems.txt"):
    print(f"{obj.name}: {obj.solution()}")
```

<!-- out -->
```text
p1: y(x) = (C1*exp(-x) + 1)*exp(-x)
p2: y(x) = C1*sin(2*x) + C2*cos(2*x)
p3: y(x) = C1/x + C2*x
```
<!-- /out -->

Save the solutions to a new file that `lb.load` can read back:

```python
sols = [o.solution() for o in lb.load("problems.txt")]
lb.save(sols, "solutions.txt")
print(open("solutions.txt").read())
```

<!-- out -->
```text
y(x) = (C1*exp(-x) + 1)*exp(-x)
y(x) = C1*sin(2*x) + C2*cos(2*x)
y(x) = C1/x + C2*x
```
<!-- /out -->

## Monte Carlo against theory

```python
import numpy as np
rng = np.random.default_rng(0)
sims = rng.binomial(10, 0.5, 100_000)
theory = lb.probability.binomial(10, 0.5).prob(8, 10)
round(float((sims >= 8).mean()), 4), round(theory, 4)
```

<!-- out -->
```text
(0.0551, 0.0547)
```
<!-- /out -->

## Tabulating a function for a datasheet

```python
from lovebomb import Table
v = lb.parse("v(t) = 5 (1 - e^(-t/2))")
Table(["t (s)", "v (V)"], [[t, round(v(t), 4)] for t in range(0, 11, 2)])
```

<!-- out -->
```text
t (s)   v (V)
─────  ──────
    0       0
    2  3.1606
    4  4.3233
    6  4.7511
    8  4.9084
   10  4.9663
```
<!-- /out -->
