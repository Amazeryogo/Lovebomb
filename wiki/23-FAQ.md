# 23 · FAQ

## How do I write numbers?

With units, the way you'd write them on paper: `"4.7 kΩ"`, `"100nF"`, `"5 m"`, `"2 mm"`, `"18 kN/m^3"`, `"9.81 m/s^2"`, `"25 °C"`, `"1 atm"`, `"3 ft"`, `"1.2 AU"`, `"2 M_sun"`. A number with a unit stays a `Quantity`: arithmetic checks dimensions (`lb.value("5 K") + lb.value("5 mm")` is an error), `.to("mm")` changes the display unit, `.si` is the exact SI value, and functions receive the SI value (°C as kelvin). Angles stay in degrees, since that's what every function here expects (`"0.5 rad"` becomes 28.65°). Engineering shorthand still works for the unambiguous prefixes (`"4.7k"`, `"2.2u"`, `"10n"`, `"1meg"`, `"5G"`), and phasors are `"230∠-30"` or `"230<-30"` (degrees, or add `rad`).

```python
import lovebomb as lb

lb.value("10 kΩ"), lb.value("4.7nF"), lb.value("1meg"), lb.value("300 K"), lb.value("5+3j")
```

<!-- out -->
```text
(10 kΩ, 4.7 nF, 1000000, 300 K, 5 + 3*I)
```
<!-- /out -->

`m`, `M`, `K` and `T` straight after a number are refused because they mean different things to different people (milli or metres, mega or molar, kilo or kelvin, tera or tesla). The error says what to write instead. In a netlist they follow SPICE: `4.7K` is kilo and `10m` is milli.

To get a value in a particular unit, and check it's the right kind of quantity, use `unit=`:

```python
lb.value("18000 N/m^3", unit="kN/m^3"), lb.in_units("300 K", "°C")
```

<!-- out -->
```text
(18, 537/20)
```
<!-- /out -->

Parameters whose names carry a unit (`T_C`, `L_km`, `E_MeV`, `angle_deg`) convert what you pass: `T_C="300 K"` arrives as 26.85.

## Why does a result show a float when I passed integers?

Results keep exact values when the problem allows (fractions, surds, π). Floats appear where the method is numeric (Newton iterations, load flow, ODE integration) or the input had decimals. Results print numbers as decimals to 6 significant figures, with the exact form beside them when it's short (`18.6667  (= 56/3)`); the stored value is never rounded. `lb.display(numbers="exact")`, `"decimal"` or `"both"` and `lb.display(digits=…)` change the printing.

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

Topics that are descriptive (cell biology, manufacturing processes, operating systems, databases, VLSI layout, code-based design, steam tables, organic mechanisms) are deliberately left out: lovebomb only covers what it can compute.

## Errors

Bad input raises `lb.InputError` (a `ValueError`) whose message says what was wrong and what to write instead. Misspelt functions, methods, keywords, options and result keys come with a "did you mean":

```python raises
lb.circuits.Circuit("X1 1 0 5")
```

<!-- out -->
```text
InputError: unknown element 'X1': the first letter sets the type — R resistor, L inductor, C capacitor, V/I independent sources, E/G/F/H controlled sources, K coupling, U or OA op-amp
```
<!-- /out -->

```python raises
lb.mechanics.euler_buckling(200e9, 8e-6, 3, ends="fixd")
```

<!-- out -->
```text
InputError: lb.mechanics.euler_buckling(): ends='fixd' isn't an option. Did you mean 'fixed'? The options are 'cantilever', 'fixed', 'fixed_pinned', 'pinned'.
```
<!-- /out -->

```python raises
lb.circuits.Circut
```

<!-- out -->
```text
AttributeError: lb.circuits has no 'Circut'. Did you mean 'Circuit'? lb.find('Circut') searches every toolkit.
```
<!-- /out -->

## Rebuilding the wiki

```text
python wiki/build.py            # run every example, refresh outputs and images
python wiki/build.py --check    # fail if any example errors or its printed output changed (writes nothing)
```
