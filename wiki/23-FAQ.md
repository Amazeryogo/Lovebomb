# 23 · FAQ

## Does lovebomb need symfn?

Yes, and it ships in the same repo: `symfn/` sits next to `lovebomb/`, so running from the repo root (or `pip install -e .`, which installs both) is all it takes. lovebomb uses symfn for parsing, ODE/PDE solving, transforms, linear algebra and plotting style. If Python ever picks up some other `symfn` (an old install, or a stray folder called `symfn`), `import lovebomb` explains which one it found and how to fix it.

## How do I write numbers?

`lb.value` reads engineering notation. Suffixes: `T G M k c m u µ n p f` and `meg`. `M` is mega, `m` is milli, `K` is kelvin (not kilo). A unit after the number is ignored (`"4.7 kΩ"`, `"100nF"`). Phasors: `"230∠-30"` or `"230<-30"` (degrees, or add `rad`).

```python
import lovebomb as lb

lb.value("10 kΩ"), lb.value("4.7nF"), lb.value("1meg"), lb.value("300 K"), lb.value("5+3j")
```

<!-- out -->
```text
(10000, 47/10000000000, 1000000, 300, 5 + 3*I)
```
<!-- /out -->

## Why does a result show a float when I passed integers?

Results keep exact values when the problem allows (fractions, surds, π). Floats appear where the method is numeric (Newton iterations, load flow, ODE integration) or the input had decimals. `Result` prints floats rounded to 6 significant figures; the stored value is the full float.

## How are AC phasors and power defined?

Source phasors are RMS, so complex power is S = V I*. For peak phasors use `complex_power(..., rms=False)`.

## Which sign conventions do circuits use?

Element voltage is V(first node) − V(second node); element current flows first → second node; power is absorbed power (passive sign convention). So a source delivering power shows negative P, and `I(V1)` is the current entering the + terminal.

## How do I keep a plot instead of showing it?

Every plotting call takes `show=False, save="name.png"` and returns `(fig, ax)`.

```python
fig, ax = lb.control.TF("1/(s^2+s+1)").plot_step(show=False)
type(fig).__name__
```

<!-- out -->
```text
'Figure'
```

![plot](images/23-FAQ-1.png)
<!-- /out -->

## Something isn't covered

Topics that are descriptive (cell biology, manufacturing processes, operating systems, databases, VLSI layout, code-based design, steam tables, organic mechanisms) are deliberately left out: lovebomb only covers what symfn can compute.

## Errors

Bad input raises a normal exception with a message:

```python raises
lb.circuits.Circuit("X1 1 0 5")
```

<!-- out -->
```text
ValueError: unknown element type 'X1'
```
<!-- /out -->

## Rebuilding the wiki

```text
python wiki/build.py            # run every example in both wikis, refresh outputs and images
python wiki/build.py --check    # fail if any example errors or its printed output changed
```
