# lovebomb wiki

**lovebomb** is a library on top of **symfn** (in this same repo; its own wiki is [symfn/Home.md](symfn/Home.md)) for engineering and science coursework. Every function takes strings or numbers (`"4.7k"`, `"230∠-30"`, `"10/(s(s+2)(s+5))"`), does the work with symfn's parser, solvers and transforms, and gives back a printable `Result` / `Table` you can also read with dots.

Every example on these pages was run by `wiki/build.py`; the output under each block is real.

```python
import lovebomb as lb

lb.value("4.7k"), lb.value("2.2u"), lb.value("230∠-30")
```

<!-- out -->
```text
(4700, 11/5000000, 115*sqrt(3) - 115*I)
```
<!-- /out -->

## Pages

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
| 23 | [FAQ](23-FAQ.md) | conventions, units, how results print, building the wiki |
| — | [symfn wiki](symfn/Home.md) | the foundation: parsing, functions, ODEs, PDEs, linear algebra, calculus, transforms, complex analysis, numerics, probability, statistics, discrete maths, graphs, algebra, number theory, optimisation |

## Conventions in one place

- **Numbers**: `value()` reads engineering suffixes (`T G M k c m u µ n p f`, `meg`), so `"1M"` is mega and `"1m"` is milli; `K` is kelvin. Phasors use `∠` or `<` with degrees.
- **Results**: a `Result` is a dict that prints as a report; `r.V_th` and `r["V_th"]` are the same. Floats are rounded for display; exact SymPy values are kept wherever the problem allows them.
- **Symbols**: `lb.s` (Laplace), `lb.t` (time, positive), `lb.w` (ω). Unknown names in strings become positive symbols.
- **Plots**: every `plot=True` / `.plot()` call returns `(fig, ax)` and accepts `show=False, save="file.png"`.
