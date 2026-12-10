# 22 · Maths FAQ and troubleshooting

### `ParseError`

The string isn't valid maths. The message says what's wrong and points at the spot: a bracket that's never closed, an operator with nothing after it, two operators in a row, or a character that isn't maths. If a variable name got split, declare it: `f(rho) = …`.

```python raises
import lovebomb as lb
lb.parse("f(x) = (x + 1")
```

<!-- out -->
```text
ParseError: this '(' is never closed — add a ')'
    (x + 1
    ^
```
<!-- /out -->

### `f' is ambiguous`

`f` has more than one variable. Say which derivative you want: `f_x`, `df/dy`, `f_xy`.

### My answer has `C1`, `C2` in it

Those are the arbitrary constants of a general solution. Give initial conditions (`ics="y(0)=1, y'(0)=0"`), or set them when plotting (`.plot([0, 10], C1=1, C2=0)`).

### I got sin/cos where I expected exponentials (or the other way round)

Free parameters are assumed positive. `y'' + w^2 y = 0` gives sin(wx) and cos(wx) rather than e^(±iwx). For other assumptions, use `lb.parse(..., assume="real")` or `assume=None`.

### `E` isn't Euler's number?

Correct. Lower-case `e` is Euler's number; capital `E` is a free symbol, so it can stand for an EMF, Young's modulus or a field. SymPy's own printouts (not lovebomb's text output) may still write Euler's number as `E`.

### Comparing results with my own `Symbol("s")` gives False

SymPy treats symbols with different assumptions as different symbols. In the Laplace tools `s` and `t` are positive, so compare by string (`str(F) == "1/(s + 1)"`) or use the symbol that comes out of the result:

```python
F = lb.transforms.laplace("e^(-t)")
s = next(iter(F.free_symbols))
F, s.is_positive, F.subs(s, 1)
```

<!-- out -->
```text
(1/(s + 1), True, 1/2)
```
<!-- /out -->

### A defined function took over my equation

Named functions are remembered (`lb.defined`), and later strings can refer to them. A string whose derivatives belong to an unknown you haven't defined is always read as a differential equation, so `u_t = k u_xx` stays a PDE even if a function `k` exists. To start clean:

```python
lb.forget()
len(lb.defined)
```

<!-- out -->
```text
0
```
<!-- /out -->

### Solving is slow or never finishes

Hard non-linear ODEs can take SymPy a long time. Use `ode.solution(timeout=10)` to give up after 10 seconds, or skip the symbolic step and go numerical: `ode.plot(ics=..., method="numeric")` or `ode.solve_numeric(...)`. Repeat calls are cached.

### Plots don't appear / "FigureCanvasAgg is non-interactive"

You're on a machine with no display, or on the `Agg` backend. Use `save="plot.png", show=False`. In Jupyter, plots appear inline automatically.

### Matplotlib warns about too many open figures

Close each figure in loops: `fig, _ = obj.plot(..., show=False); plt.close(fig)`.

### `import lovebomb.linalg` works but my editor can't see it

The toolkits are namespaces created when `lovebomb` is imported. `import lovebomb as lb` followed by `lb.linalg…` gives the best autocompletion.

### How do I regenerate this wiki?

`python wiki/build.py` reruns every example and refreshes the outputs and images. `python wiki/build.py --check` fails if any example errors or its output has changed, which makes it useful in CI.
