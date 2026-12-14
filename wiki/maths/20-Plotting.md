# 20 · Plotting

Every `.plot()` returns `(fig, ax)`, so you can adjust anything with matplotlib afterwards.

| Object | What you get |
|---|---|
| `Fn`, 1 free variable | line (poles are broken, extreme values clipped) |
| `Fn`, 2 free variables | `kind="surface"` (default), `"contour"` or `"heatmap"` |
| `Fn`, 3 free variables | 3-D scatter coloured by value |
| `Relation` | lhs − rhs with roots marked (1 variable), or the curve (2 variables) |
| `ODE` | the solution through the given conditions (exact if possible, else numerical) |
| `ODESystem` | each unknown against time, or `phase=True` |
| `PDE` | `kind="surface"`, `"heatmap"` or `"lines"` |

## Ranges

Positional arguments follow the variables in order: `[start, end]` is a range, a number fixes that variable, and `None` keeps the default (−5 to 5). You can also name them:

```python
import lovebomb as lb

f = lb.parse("f(x,y,z) = xy + 6zx + xy")
f.plot([-2, 2], [0, 3], 1)                 # same as f.plot(x=[-2, 2], y=[0, 3], z=1)
```

<!-- out -->
![plot](images/20-Plotting-1.png)
<!-- /out -->

```python
f.plot([-2, 2], [-2, 2], [-2, 2])          # 3 ranges → coloured scatter
```

<!-- out -->
![plot](images/20-Plotting-2.png)
<!-- /out -->

## Kinds and resolution

```python
g = lb.parse("g(x, y) = sin x cos y")
g.plot([-3, 3], [-3, 3], kind="contour")
```

<!-- out -->
![plot](images/20-Plotting-3.png)
<!-- /out -->

```python
g.plot([-3, 3], [-3, 3], kind="heatmap", n=300)
```

<!-- out -->
![plot](images/20-Plotting-4.png)
<!-- /out -->

Parameters are passed by name:

```python
lb.parse("d(t) = A e^(-b t) cos(w t)").plot([0, 10], A=1, b=0.3, w=4)
```

<!-- out -->
![plot](images/20-Plotting-5.png)
<!-- /out -->

## Several functions on one plot

`lb.plot` draws any number of one-variable functions on the same axes, each in its own colour, with a legend. Pass parsed functions, strings or Python functions; give the range by the variable's name:

```python
lb.parse("f(x) = x^2 + 1")
lb.parse("g(x) = f(x)^3")
lb.plot(lb.defined["f"], lb.defined["g"], "sin x", x=[-1.5, 1.5], show=False)
```

<!-- out -->
![plot](images/20-Plotting-6.png)
<!-- /out -->

A list of values for one parameter draws one curve per value:

```python
lb.plot("A exp(-k t)", t=[0, 5], A=2, k=[0.5, 1, 2], show=False)
```

<!-- out -->
![plot](images/20-Plotting-7.png)
<!-- /out -->

`labels=[...]` replaces the legend text; `title=`, `xlabel=`, `ylabel=`, `save=` and `ax=` work as elsewhere.

## Putting several plots side by side

For separate panels, pass `ax=` and set `show=False`:

```python
import matplotlib.pyplot as plt

fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.5))
lb.parse("s1(x) = sin x").plot([0, 6.3], ax=a1, show=False)
lb.parse("s2(x) = sin x / x").plot([-20, 20], ax=a2, show=False)
fig.tight_layout()
```

<!-- out -->
![plot](images/20-Plotting-8.png)
<!-- /out -->

## Customising afterwards

```python
fig, ax = lb.parse("q(x) = x^2 - 2").plot([-2, 2], show=False)
ax.axhline(0, color="grey", lw=0.8)
ax.set_title("my own title")
fig
```

<!-- out -->
```text
<Figure size 700x440 with 1 Axes>
```

![plot](images/20-Plotting-9.png)
<!-- /out -->

## Saving to files (and headless machines)

`save=` writes the file; `show=False` skips the window. On a machine with no display (SSH, a server), set `MPLBACKEND=Agg` before starting Python.

```python
fig, ax = lb.parse("u(x) = x^3 - x").plot([-2, 2], save="cubic.png", show=False)
import os; os.path.getsize("cubic.png") > 0
```

<!-- out -->
```text
True
```

![plot](images/20-Plotting-10.png)
<!-- /out -->

When you save many plots in a loop, close each one so they don't pile up in memory:

```python
for k in range(1, 4):
    fig, _ = lb.parse(f"h{k}(x) = sin({k} x)").plot([0, 6.3], save=f"h{k}.png", show=False)
    plt.close(fig)
sorted(p for p in os.listdir() if p.startswith("h"))
```

<!-- out -->
```text
['h1.png', 'h2.png', 'h3.png']
```
<!-- /out -->

## Plots that live in the toolkits

| Call | Page |
|---|---|
| `fourier_series(...).plot()`, `half_range_series(...).plot()` | [08](08-Transforms.md) |
| `complex.conformal_plot(map, x_range, y_range)` | [09](09-Complex-analysis.md) |
| `probability.binomial(...).plot()` and the other distributions | [11](11-Probability.md) |
| `markov.MarkovChain(...).plot()` | [13](13-Markov-and-queues.md) |
| `discrete.Poset(...).plot()`, `BinaryRelation(...).plot()` | [14](14-Discrete-maths.md) |
| `graphs.Graph(...).plot(colouring=...)` | [15](15-Graphs.md) |
| `optimize.lp_graphical(...)` | [18](18-Optimization.md) |
| `advanced.sturm_liouville(...).plot()` | [19](19-Advanced-topics.md) |
