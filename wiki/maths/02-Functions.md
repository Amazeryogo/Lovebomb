# 02 · Functions (`Fn`) and equations (`Relation`)

**Use them to** evaluate formulas, check derivatives and integrals, compose functions, find roots, tabulate values and plot.

## Creating and evaluating

```python
import lovebomb as lb

f = lb.parse("f(x,y,z) = xy + 6zx + xy")
f(1, 2, 3)
```

<!-- out -->
```text
22.0
```
<!-- /out -->

Arrays evaluate element-wise (fast, compiled once):

```python
import numpy as np
g = lb.parse("g(x) = x^3 sin x")
g(np.array([0.0, 0.5, 1.0]))
```

<!-- out -->
```text
array([0.        , 0.05992819, 0.84147098])
```
<!-- /out -->

Symbols give an expression back:

```python
import sympy as sp
t = sp.Symbol("t")
g(2 * t)
```

<!-- out -->
```text
8*t**3*sin(2*t)
```
<!-- /out -->

Parameters are passed by name:

```python
p = lb.parse("p(x) = a x^2 + b")
p(3, a=2, b=1)
```

<!-- out -->
```text
19.0
```
<!-- /out -->

```python raises
p(3)
```

<!-- out -->
```text
ValueError: p has free parameter(s) a, b; pass them, e.g. p(..., a=1)
```
<!-- /out -->

## Substituting and simplifying

```python
p.subs(a=2, b="pi")
```

<!-- out -->
```text
          2    
p(x) = 2⋅x  + π
```
<!-- /out -->

```python
lb.parse("r(x) = (x^2 - 1)/(x - 1)").simplify()
```

<!-- out -->
```text
r(x) = x + 1
```
<!-- /out -->

```python
lb.parse("s(x) = (x + 1)^3").expand()
```

<!-- out -->
```text
        3      2          
s(x) = x  + 3⋅x  + 3⋅x + 1
```
<!-- /out -->

## Differentiating: by method or by name

```python
f.diff("x"), f.diff("y", 2)
```

<!-- out -->
```text
(fₓ(x, y, z) = 2⋅y + 6⋅z, f_yy(x, y, z) = 0)
```
<!-- /out -->

Once a function is named, later strings can refer to it:

```python
lb.parse("g'")
```

<!-- out -->
```text
         3             2       
gₓ(x) = x ⋅cos(x) + 3⋅x ⋅sin(x)
```
<!-- /out -->

```python
lb.parse("g''")
```

<!-- out -->
```text
           ⎛   2                               ⎞
gₓₓ(x) = x⋅⎝- x ⋅sin(x) + 6⋅x⋅cos(x) + 6⋅sin(x)⎠
```
<!-- /out -->

```python
lb.parse("f_x"), lb.parse("df/dz"), lb.parse("f_xz")
```

<!-- out -->
```text
(fₓ(x, y, z) = 2⋅y + 6⋅z, f_z(x, y, z) = 6⋅x, f_xz(x, y, z) = 6)
```
<!-- /out -->

For a function of several variables, `f'` is ambiguous, so it's refused:

```python raises
lb.parse("f'")
```

<!-- out -->
```text
ParseError: f has 3 variables, so f' is ambiguous — write f_x (or df/dx)
```
<!-- /out -->

## Building new functions from old ones

```python
lb.parse("h(x) = g'(x) + 2 g(x)")
```

<!-- out -->
```text
          3           3             2       
h(x) = 2⋅x ⋅sin(x) + x ⋅cos(x) + 3⋅x ⋅sin(x)
  [from g'(x) + 2 g(x), with g(x) = x^3*sin(x)]
```
<!-- /out -->

```python
lb.parse("k = g' + g")                 # bare name: variables come from g
```

<!-- out -->
```text
        3           3             2       
k(x) = x ⋅sin(x) + x ⋅cos(x) + 3⋅x ⋅sin(x)
  [from g' + g, with g(x) = x^3*sin(x)]
```
<!-- /out -->

```python
lb.parse("q(t) = f(t, t^2, 1)")        # composition
```

<!-- out -->
```text
          3      
q(t) = 2⋅t  + 6⋅t
  [from f(t, t^2, 1), with f(x, y, z) = 2*x*y + 6*x*z]
```
<!-- /out -->

Powers, products and nested calls of named functions work the same way. The result notes what it was built from:

```python
lb.parse("p(x) = x^2 + 1")
lb.parse("r(x) = p(x)^3")
```

<!-- out -->
```text
               3
       ⎛ 2    ⎞ 
r(x) = ⎝x  + 1⎠ 
  [from p(x)^3, with p(x) = x^2 + 1]
```
<!-- /out -->

```python
lb.parse("w(x) = p(sin x) / p(x)")
```

<!-- out -->
```text
          2       
       sin (x) + 1
w(x) = ───────────
          2       
         x  + 1   
  [from p(sin x) / p(x), with p(x) = x^2 + 1]
```
<!-- /out -->

The new function holds the formula as it was when you wrote it. If you later redefine `p`, `r` keeps the old one and lovebomb warns you, naming every function that needs parsing again. Writing `P(x)` when only `p` exists also gets a warning, because an undefined name is kept as an unknown function.

```python
lb.parse("g'(pi)")                     # a value
```

<!-- out -->
```text
         3
expr = -π 
```
<!-- /out -->

Everything named so far is in the registry:

```python
lb.defined
```

<!-- out -->
```text
f(x, y, z) = 2*x*y + 6*x*z
g(x) = x^3*sin(x)
p(x) = x^2 + 1
r(x) = (x^2 + 1)^3
s(x) = (x + 1)^3
g_x(x) = x^3*cos(x) + 3*x^2*sin(x)
g_xx(x) = x*(-x^2*sin(x) + 6*x*cos(x) + 6*sin(x))
f_x(x, y, z) = 2*y + 6*z
f_z(x, y, z) = 6*x
f_xz(x, y, z) = 6
h(x) = 2*x^3*sin(x) + x^3*cos(x) + 3*x^2*sin(x)
k(x) = x^3*sin(x) + x^3*cos(x) + 3*x^2*sin(x)
q(t) = 2*t^3 + 6*t
w(x) = (sin(x)^2 + 1)/(x^2 + 1)
```
<!-- /out -->

```python
lb.forget("k")                          # remove one; lb.forget() clears all
"k" in lb.defined
```

<!-- out -->
```text
False
```
<!-- /out -->

## Integrating

```python
g.integrate()                           # antiderivative, named G
```

<!-- out -->
```text
          3             2                               
G(x) = - x ⋅cos(x) + 3⋅x ⋅sin(x) + 6⋅x⋅cos(x) - 6⋅sin(x)
```
<!-- /out -->

```python
g.integrate(bounds=(0, "pi"))
```

<!-- out -->
```text
-6*pi + pi**3
```
<!-- /out -->

```python
f.integrate("x", bounds=(0, 1))         # integrate out x, leaving a function of y, z
```

<!-- out -->
```text
F(y, z) = y + 3⋅z
```
<!-- /out -->

## Roots and solving

`solution()` on a function solves f = 0:

```python
lb.parse("c(x) = x^3 - 6x^2 + 11x - 6").solution()
```

<!-- out -->
```text
[1, 2, 3]
```
<!-- /out -->

A `Relation` solves for the variable you name:

```python
circle = lb.parse("x^2 + y^2 = 4")
circle.solution("y")
```

<!-- out -->
```text
           ________
          ╱      2 
y(x) = -╲╱  4 - x  

          ________
         ╱      2 
y(x) = ╲╱  4 - x  
```
<!-- /out -->

```python
lb.parse("x^2 - 5x + 6 = 0").solution()
```

<!-- out -->
```text
[2, 3]
```
<!-- /out -->

## Gradient

```python
f.gradient()
```

<!-- out -->
```text
[fₓ(x, y, z) = 2⋅y + 6⋅z, f_y(x, y, z) = 2⋅x, f_z(x, y, z) = 6⋅x]
```
<!-- /out -->

## Speed: compile once, call many times

Calls are compiled the first time and cached after that. For raw NumPy speed you can take the compiled function directly:

```python
fast = g.lambdify()
fast(np.linspace(0, 1, 5))
```

<!-- out -->
```text
array([0.        , 0.00386569, 0.05992819, 0.28756635, 0.84147098])
```
<!-- /out -->

## Saving and loading

`save` writes one line per object; `load` reads them back as working objects. Later lines can use functions defined on earlier lines:

```python
lb.save([f, f.diff("x"), g], "mine.txt")
lb.parse("heat: u_t = k u_xx").save("mine.txt")      # append one
print(open("mine.txt").read())
```

<!-- out -->
```text
f(x, y, z) = 2*x*y + 6*x*z
f_x(x, y, z) = 2*y + 6*z
g(x) = x^3*sin(x)
heat: u(x, t): u_t = k*u_xx
```
<!-- /out -->

```python
objs = lb.load("mine.txt")
[type(o).__name__ for o in objs]
```

<!-- out -->
```text
['Fn', 'Fn', 'Fn', 'PDE']
```
<!-- /out -->

```python
with open("chain.txt", "w") as fh:
    fh.write("# a comment\nu(x) = x^4\nup = u'\nupp = u''\n")
lb.load("chain.txt")[-1]
```

<!-- out -->
```text
             2
upp(x) = 12⋅x 
  [from u'', with u(x) = x^4]
```
<!-- /out -->

## Plotting

One variable gives a line; poles are handled:

```python
lb.parse("tn(x) = tan x").plot([-4, 4])
```

<!-- out -->
![plot](images/02-Functions-1.png)
<!-- /out -->

Two free variables give a surface. Positional arguments follow the variables: `[start, end]` for a range, a number to fix that variable:

```python
f.plot([-2, 2], [-2, 2], 1)
```

<!-- out -->
![plot](images/02-Functions-2.png)
<!-- /out -->

```python
f.plot([-2, 2], [-2, 2], 1, kind="contour")
```

<!-- out -->
![plot](images/02-Functions-3.png)
<!-- /out -->

An equation in x and y draws its curve:

```python
circle.plot([-3, 3], [-3, 3])
```

<!-- out -->
![plot](images/02-Functions-4.png)
<!-- /out -->

See [20 Plotting](20-Plotting.md) for every option.
