# 01 · Parsing and notation

`lb.parse(text)` reads a string and decides what kind of object it is:

| You write | You get |
|---|---|
| `f(x, y) = …` | `Fn`: an explicit function |
| `y = m x + c` (a bare name on the left) | `Fn`: variables guessed from x, y, z, t |
| an expression with no `=` | `Fn` (anonymous) |
| derivatives of one unknown in one variable | `ODE` |
| derivatives of one unknown in several variables | `PDE` |
| anything else with `=` | `Relation` (a plain equation) |

**Use it when:** you want to type maths the way it looks on paper and then work with it in code.

## Implicit multiplication

Juxtaposition means multiplication. Identifiers are split against the variables you declared:

```python
import lovebomb as lb

lb.parse("f(x,y,z) = xy + 6zx + xy")
```

<!-- out -->
```text
f(x, y, z) = 2⋅x⋅y + 6⋅x⋅z
```
<!-- /out -->

```python
lb.parse("g(x) = 2(x+1)(x-1) + 3x^2")
```

<!-- out -->
```text
          2                    
g(x) = 3⋅x  + (x - 1)⋅(2⋅x + 2)
```
<!-- /out -->

A bare function name takes exactly the next term, as in textbooks:

```python
lb.parse("h(u, v) = sin u cos v + sin 2u")
```

<!-- out -->
```text
h(u, v) = sin(u)⋅cos(v) + sin(2⋅u)
```
<!-- /out -->

```python
lb.parse("k(x) = sinx cosx + e^x + |x|")      # sinx = sin(x); e is Euler's number; |x| = Abs(x)
```

<!-- out -->
```text
        x                      
k(x) = ℯ  + sin(x)⋅cos(x) + │x│
```
<!-- /out -->

Unicode works too:

```python
lb.parse("p(x) = x² + π·x − √x")
```

<!-- out -->
```text
              2      
p(x) = -√x + x  + π⋅x
```
<!-- /out -->

Greek letter names are single symbols, and `lambda` is fine:

```python
lb.parse("w(t) = A e^(-alpha t) cos(omega t + phi) + lambda")
```

<!-- out -->
```text
          -α⋅t                 
w(t) = A⋅ℯ    ⋅cos(ω⋅t + φ) + λ
```
<!-- /out -->

## Variables and parameters

Everything you declare in the brackets is a variable. Any other symbol is a parameter:

```python
f = lb.parse("f(x) = a x^2 + b x + c")
f.vars, f.params
```

<!-- out -->
```text
((x,), (a, b, c))
```
<!-- /out -->

With a bare name on the left, x, y, z and t are taken as variables:

```python
lb.parse("y = m x + c")
```

<!-- out -->
```text
y(x) = c + m⋅x
```
<!-- /out -->

## Labels and signatures

`label:` names the object. `u(r, theta):` declares the unknown and its variables, which you need when variables have multi-letter names:

```python
lb.parse("heat: u_t = k u_xx").name
```

<!-- out -->
```text
'heat'
```
<!-- /out -->

```python
lb.parse("u(r, theta): u_rr + u_r/r + u_thetatheta/r^2 = 0")
```

<!-- out -->
```text
                              2              
                             ∂               
               ∂             ───(u(r, θ))    
 2             ──(u(r, θ))     2             
∂              ∂r            ∂θ              
───(u(r, θ)) + ─────────── + ──────────── = 0
  2                 r              2         
∂r                                r          
```
<!-- /out -->

## Derivative notations

All of these mean the same derivative:

```python
for s in ["y'' + y = 0", "y''(t) + y(t) = 0", "d2y/dx2 + y = 0", "d^2y/dx^2 + y = 0"]:
    print(f"{s:22} → {lb.parse(s)}")
```

<!-- out -->
```text
y'' + y = 0            → y + y'' = 0
y''(t) + y(t) = 0      → y + y'' = 0
d2y/dx2 + y = 0        → y + y'' = 0
d^2y/dx^2 + y = 0      → y + y'' = 0
```
<!-- /out -->

```python
for s in ["u_t = k u_xx", "du/dt = k d2u/dx2", "∂u/∂t = k ∂²u/∂x²", "u_{t} = k u_{xx}"]:
    print(f"{s:22} → {lb.parse(s)}")
```

<!-- out -->
```text
u_t = k u_xx           → u_t = k*u_xx
du/dt = k d2u/dx2      → u_t = k*u_xx
∂u/∂t = k ∂²u/∂x²      → u_t = k*u_xx
u_{t} = k u_{xx}       → u_t = k*u_xx
```
<!-- /out -->

## Output formats

```python
ode = lb.parse("y'' + 3y' + 2y = sin(x)")
print(ode.equation())                     # pretty (default)
print(ode.equation("text", notation="prime"))
print(ode.equation("latex"))
```

<!-- out -->
```text
                       2                
           d          d                 
2⋅y(x) + 3⋅──(y(x)) + ───(y(x)) = sin(x)
           dx           2               
                      dx                
2*y + 3*y' + y'' = sin(x)
2 y{\left(x \right)} + 3 \frac{d}{d x} y{\left(x \right)} + \frac{d^{2}}{d x^{2}} y{\left(x \right)} = \sin{\left(x \right)}
```
<!-- /out -->

In Jupyter, objects render as LaTeX automatically.

## Binding a name for you

`define` parses and creates the variable in one step:

```python
lb.define("q(x) = x^2 - 4")
q(3)
```

<!-- out -->
```text
5.0
```
<!-- /out -->

## Gotchas

- `1/xy` means (1/x)·y, the same as in Python. Write `1/(xy)` if you mean the other.
- A multi-letter variable must be declared (`f(rho) = …` or a `u(r, theta):` header). Otherwise `rho` with variable `r` might be split.
- With spaces, `cos 2 pi x` reads as cos(2)·πx. Write `cos(2 pi x)` or `cos 2πx`.
- `e` is Euler's number unless you declare a variable called `e`.

Mistakes raise a `ParseError` that says what went wrong:

```python raises
lb.parse("x + = 2")
```

<!-- out -->
```text
ParseError: the expression ends with '+' — something is missing after it
    x +
      ^
```
<!-- /out -->
