# lovebomb wiki

**lovebomb** turns maths and engineering problems you type as plain text into answers that print, solve and plot themselves. Strings go in (`"x^2 sin x"`, `"y'' + 3y' + 2y = sin x"`, `"10/(s(s+2)(s+5))"`, a SPICE netlist, `"18 kN/m^3"`), and readable results come out: a `Result` you can also read with dots, step tables, and plots.

Every example on these pages was run by `wiki/build.py`; the output under each block is real.

## A two-minute tour

```python
import lovebomb as lb

f = lb.parse("f(x, y) = x y + 6 x")
f(1, 2)
```

<!-- out -->
```text
8.0
```
<!-- /out -->

```python
lb.parse("y'' + 3y' + 2y = sin x").solution()
```

<!-- out -->
```text
           -2⋅x       -x   sin(x)   3⋅cos(x)
y(x) = C₁⋅ℯ     + C₂⋅ℯ   + ────── - ────────
                             10        10   
```
<!-- /out -->

```python
c = lb.circuits.Circuit("""
V1 1 0 10
R1 1 2 4.7k
R2 2 0 4.7k
""")
c.dc().V("2")
```

<!-- out -->
```text
5
```
<!-- /out -->

```python
lb.mechanics.Beam("6 m").point("10 kN", at="2 m").udl("4 kN/m").solve()
```

<!-- out -->
```text
R_a: 18666.7  (= 56000/3)
R_b: 15333.3  (= 46000/3)
V:
    V(x), shear force:
        0 < x < 2:  18666.7 - 4000·x
        2 < x < 6:  8666.67 - 4000·x
M:
    M(x), bending moment:
        0 < x < 2:  18666.7·x - 2000·x^2
        2 < x < 6:  20000 + 8666.67·x - 2000·x^2
M_max: 29388.9
at: 2.166
slope:
    EI·θ(x), slope:
        0 < x < 2:  -58222.2 + 9333.33·x^2 - 666.667·x^3
        2 < x < 6:  -78222.2 + 20000·x + 4333.33·x^2 - 666.667·x^3
deflection:
    EI·y(x), deflection:
        0 < x < 2:  -58222.2·x + 3111.11·x^3 - 166.667·x^4
        2 < x < 6:  13333.3 - 78222.2·x + 10000·x^2 + 1444.44·x^3 - 166.667·x^4
EI_y_max: -105971
y_max_at: 2.901
contraflexure: None
```
<!-- /out -->

```python
lb.formula("E = h c / lambda")(lambda_="500 nm")
```

<!-- out -->
```text
E: 3.97289e-19 J
formula: E = c·h/λ
constants: h, c
```
<!-- /out -->

```python
lb.find("escape velocity")
```

<!-- out -->
```text
function               what it does
─────────────────────  ───────────────────────────────────────────────────────────────────────────────────
astro.escape_velocity  v_esc = √(2GM/R) and circular orbit speed √(GM/R) at the surface (or any radius R).
```
<!-- /out -->

## Writing numbers and units

`lb.value` (and every function that takes a number) reads numbers the way you'd write them on paper. A number with a unit stays a quantity that knows its unit:

```python
lb.value("4.7 kΩ"), lb.value("100nF"), lb.value("5 m"), lb.value("18 kN/m^3"), lb.value("25 °C")
```

<!-- out -->
```text
(4.7 kΩ, 100 nF, 5 m, 18 kN/m^3, 25 °C)
```
<!-- /out -->

So arithmetic checks units, and `.to()` changes the unit a result is shown in:

```python
lb.value("5 mm") + lb.value("2 cm"), (lb.value("100 m") / lb.value("9.58 s")).to("km/h")
```

<!-- out -->
```text
(25 mm, 37.5783 km/h)
```
<!-- /out -->

```python raises
lb.value("5 K") + lb.value("5 mm")
```

<!-- out -->
```text
UnitError: can't add 5 K (a temperature) and 5 mm (a length): they're different kinds of quantity
```
<!-- /out -->

Engineering shorthand gives plain numbers, and angles are plain numbers in degrees:

```python
lb.value("4.7k"), lb.value("2.2u"), lb.value("30°"), lb.value("0.5 rad")
```

<!-- out -->
```text
(4700, 11/5000000, 30, 90/pi)
```
<!-- /out -->

Shorthand that could mean two things is refused with a message saying what to write:

```python raises
lb.value("5m")
```

<!-- out -->
```text
UnitError: '5m' is ambiguous: 'm' can be milli or metres. Write '5 m' for metres, or give the full unit for milli ('5 mm', '5 mA', '5 mH', …) or '5e-3'.
```
<!-- /out -->

```python raises
lb.value("4.7K")
```

<!-- out -->
```text
UnitError: '4.7K' is ambiguous: capital K is kelvin, but '4.7K' on a schematic means kilo. Write '4.7k' for kilo or '4.7 K' (with a space) for kelvin.
```
<!-- /out -->

Typos get a suggestion, and `unit=` converts and checks the kind of quantity:

```python raises
lb.value("1 Mpa")
```

<!-- out -->
```text
UnitError: '1 Mpa': unknown unit 'Mpa' in 'Mpa'. Did you mean 'MPa' or 'mPa'?
```
<!-- /out -->

```python
lb.value("300 K", unit="°C"), lb.value("1 atm").value_in("kPa")
```

<!-- out -->
```text
(537/20, 4053/40)
```
<!-- /out -->

## Errors that say what to do

```python raises
lb.civil.bearing_capacity(10, 18, 30, 2, 1, shape="strp")
```

<!-- out -->
```text
InputError: lb.civil.bearing_capacity(): shape='strp' isn't an option. Did you mean 'strip'? The options are 'circular', 'square', 'strip'.
```
<!-- /out -->

```python raises
lb.circuits.Circuit("V1 1 0 10\nR1 1 2\nR2 2 0 1k")
```

<!-- out -->
```text
InputError: 'R1 1 2': R1 needs a value. Write it like: R1 1 2 1k
```
<!-- /out -->

```python raises
lb.mechanics.Beam(6).point(10, at=8)
```

<!-- out -->
```text
InputError: point load at x = 8 is off the beam: the span runs from x = 0 to x = 6
```
<!-- /out -->

```python raises
lb.control.TF("10/(s(s+2)(s+5)")
```

<!-- out -->
```text
ParseError: this '(' is never closed — add a ')'
    10/(s(s+2)(s+5)
       ^
```
<!-- /out -->

## Pages

**Maths**

| # | Page | Covers |
|---|------|--------|
| M01 | [Parsing and notation](maths/01-Parsing-and-notation.md) | how strings become objects; implicit multiplication; headers; gotchas |
| M02 | [Functions](maths/02-Functions.md) | `Fn` and `Relation`: evaluate, substitute, differentiate, `f'`/`f_x`, save/load |
| M03 | [ODEs](maths/03-ODEs.md) | solving, initial and boundary conditions, ODE types, CF/PI, Legendre, systems, trajectories |
| M04 | [PDEs](maths/04-PDEs.md) | classification, separation of variables, numerical heat/wave/Burgers, forming PDEs, Lagrange, Charpit |
| M05 | [Linear algebra](maths/05-Linear-algebra.md) | rank, row operations, AX = B, eigen, Cayley–Hamilton, quadratic forms, vector spaces |
| M06 | [Calculus](maths/06-Calculus.md) | MVTs, Taylor, curvature, partials, Jacobians, extrema, multiple integrals |
| M07 | [Vector calculus](maths/07-Vector-calculus.md) | grad/div/curl, line and surface integrals, Green, Stokes, Gauss |
| M08 | [Transforms](maths/08-Transforms.md) | Laplace, Fourier series and transforms, harmonic analysis, Z-transform |
| M09 | [Complex analysis](maths/09-Complex-analysis.md) | Cauchy–Riemann, Milne-Thomson, bilinear maps, Laurent, residues |
| M10 | [Numerical methods](maths/10-Numerical-methods.md) | root finding, interpolation, quadrature, Euler/RK4/Milne/Adams, all with tables |
| M11 | [Probability](maths/11-Probability.md) | random variables, distributions, MGFs, Bayes, joint distributions, regression, random processes |
| M12 | [Statistics](maths/12-Statistics.md) | confidence intervals, z/t/χ²/F tests |
| M13 | [Markov chains and queues](maths/13-Markov-and-queues.md) | transition matrices, steady state, classification, M/M/1 |
| M14 | [Discrete maths](maths/14-Discrete-maths.md) | logic, sets, relations, posets and lattices, counting, recurrences |
| M15 | [Graphs](maths/15-Graphs.md) | Euler/Hamilton, colouring, planarity, spanning trees, shortest paths |
| M16 | [Algebraic structures](maths/16-Algebraic-structures.md) | groups, subgroups, cosets, rings, fields |
| M17 | [Number theory](maths/17-Number-theory.md) | Euclid, congruences, CRT, Fermat/Euler, RSA |
| M18 | [Optimization](maths/18-Optimization.md) | simplex with tableaux, Big-M, the graphical method |
| M19 | [Advanced topics](maths/19-Advanced-topics.md) | calculus of variations, tensors, FEM/Galerkin, Legendre/Bessel, Sturm–Liouville |
| M20 | [Plotting](maths/20-Plotting.md) | every plot, ranges, kinds, saving, subplots, headless use |
| M21 | [Recipes](maths/21-Recipes.md) | worked use cases: circuits, signals, batch files, report-ready LaTeX |
| M22 | [Maths FAQ](maths/22-FAQ.md) | errors you'll meet and what they mean |

**Science and engineering**

| # | Page | Covers |
|---|------|--------|
| 01 | [Circuits](01-Circuits.md) | netlists by MNA (DC/AC/Laplace), theorems, transients, loop & cut-set analysis, two-ports, synthesis, bridges, 3-phase |
| 02 | [Control](02-Control.md) | transfer functions, specs, Routh, root locus, Bode/Nyquist, Mason, PID, state space, Lyapunov |
| 03 | [Electronics](03-Electronics.md) | diodes, rectifiers, Zener, BJT/MOSFET bias, h-parameters, op-amps, oscillators, power amps, digital logic, ADC/DAC |
| 04 | [Signals & communication](04-Signals.md) | system properties, convolution, sampling, z-domain, DFT/FFT, FIR/IIR, AM/FM/PCM, BER, information theory, antennas |
| 05 | [Electromagnetics](05-Electromagnetics.md) | fields by integration, Maxwell checks, waves, transmission lines, Smith chart, waveguides, images |
| 06 | [Power & machines](06-Power.md) | DC machines, transformers, induction & synchronous machines, power electronics, load flow, faults, stability |
| 07 | [Mechanics](07-Mechanics.md) | statics, trusses, friction, sections, Mohr, beams, torsion, buckling, vibrations, mechanisms |
| 08 | [Thermal & fluids](08-Thermal-and-fluids.md) | processes, cycles, conduction, fins, transients, exchangers, Bernoulli, pipes, turbomachines |
| 09 | [Civil](09-Civil.md) | soils, consolidation, earth pressure, bearing capacity, open channels, hydrology, traffic, CPM/PERT |
| 10 | [Chemical engineering](10-Chemical-engineering.md) | balances, VLE, McCabe–Thiele, reactors, RTD, mass transfer, process control |
| 11 | [Chemistry](11-Chemistry.md) | electrochemistry, solar cells, kinetics, Hückel, crystal field, group theory, spectroscopy, water, polymers |
| 12 | [Biology](12-Biology.md) | enzymes, growth, populations, epidemics, genetics, membranes, pharmacokinetics, sequences |
| 13 | [Quantum mechanics](13-Quantum.md) | operators, standard systems, angular momentum, perturbation, variational, WKB, Born, quantum circuits |
| 14 | [Classical mechanics](14-Classical-mechanics.md) | Lagrangians, Hamiltonians, Poisson brackets, central forces, normal modes |
| 15 | [Statistical physics](15-Statistical-physics.md) | partition functions, van der Waals, Maxwell relations, quantum gases, blackbody, Ising |
| 16 | [Solid state](16-Solid-state.md) | crystals, diffraction, phonons, Kronig–Penney, semiconductors, magnetism, superconductors |
| 17 | [Optics & lasers](17-Optics.md) | interference, diffraction, polarisation, lenses, lasers, fibres |
| 18 | [Atomic & nuclear](18-Atomic-and-nuclear.md) | spectra, Zeeman, term symbols, molecular spectra, decay chains, SEMF, Q-values |
| 19 | [Relativity](19-Relativity.md) | Lorentz transformations, four-momentum, Einstein tensor, Schwarzschild, cosmology |
| 20 | [Mathematical methods](20-Mathematical-methods.md) | special functions, Green's functions, curvilinear operators, phase planes, Jordan form, series |
| 21 | [Earth & climate](21-Earth-and-climate.md) | seismology, dating, gravity, atmosphere, radiative balance |
| 22 | [Computing & data](22-Computing.md) | algorithm analysis, IEEE-754, regression, PCA, k-means, PageRank, queues |
| 24 | [Astrophysics](24-Astrophysics.md) | Kepler, orbits, Hohmann transfers, stars, magnitudes, parallax, compact objects, Jeans mass, Lane–Emden, exoplanets, redshift |
| 26 | [Finance](26-Finance.md) | present value, loans, bonds, yield curves, options, portfolios, CAPM, VaR, GARCH, Itô calculus, HJM, credit |
| 25 | [Formulas](25-Formulas.md) | `E = h c / lambda` from text or a file: constants recognised, solve for any variable, units of the answer, chaining |
| 23 | [FAQ](23-FAQ.md) | conventions, units, how results print, errors, building the wiki |

## Conventions in one place

- **Numbers and units**: SI prefixes and units are read (`"4.7 kΩ"`, `"2 mm"`, `"18 kN/m^3"`, `"25 °C"`, `"1 AU"`) into quantities that keep their unit, so adding a length to a temperature is an error; functions work with their SI values. Engineering shorthand works too (`"4.7k"`, `"2.2u"`, `"1meg"`), but `m`, `M`, `K` and `T` straight after a number are refused as ambiguous: write `"5 m"` or `"5 mm"`. Angles are in degrees (`"30°"`, `"0.5 rad"` → 28.65). Inside a netlist, SPICE habits apply: `4.7K` is kilo and `10m` is milli.
- **Results**: a `Result` is a dict that prints as a report; `r.V_th` and `r["V_th"]` are the same, and a misspelt key suggests the right one. Numbers print as decimals with the exact form beside them when it's short (`18.6667  (= 56/3)`); the exact value is what's stored. `lb.display(numbers="decimal")` or `"exact"` changes that.
- **Tables**: `t["V"]` is a column, `t["R1"]` the row that starts with R1.
- **Symbols**: `lb.s` (Laplace), `lb.t` (time, positive), `lb.w` (ω). Unknown names in strings become positive symbols.
- **Plots**: every `plot=True` / `.plot()` call returns `(fig, ax)` and accepts `show=False, save="file.png"`.
- **Finding things**: `lb.find("words")` searches every toolkit; `lb.TOOLKITS` lists them.
