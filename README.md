# lovebomb

Type maths and engineering problems the way you'd write them on paper, and get answers that print, solve and plot themselves.

```python
import lovebomb as lb

lb.parse("y'' + 3y' + 2y = sin x").solution()          # y(x) = C1 e^(−2x) + C2 e^(−x) + sin x/10 − 3cos x/10

c = lb.circuits.Circuit("""
V1 1 0 10
R1 1 2 4.7k
R2 2 0 4.7k
""")
c.dc().V("2")                                            # 5

lb.mechanics.Beam("6 m").point("10 kN", at="2 m").udl("4 kN/m").solve()
lb.control.TF("10/(s(s+2)(s+5))").margins()
lb.astro.kepler(a="1 AU")                                # P ≈ 365.25 days

lb.finance.loan("₹20,00,000", "9%", years=20)            # 17,994.52 a month
lb.finance.black_scholes(100, 100, "5%", "20%", T=1)     # call 10.45, put 5.57

lb.formula("E = h c / lambda")(lambda_="500 nm")        # E = 3.97289e-19 J

lb.find("bearing capacity")                              # which function does …?
```

It covers a full engineering-maths syllabus (calculus, ODEs and PDEs, linear algebra, transforms, complex analysis, numerical methods, probability and statistics, discrete maths, optimisation), plus 23 science and engineering toolkits, from circuits and control to thermodynamics, soils, chemistry, quantum mechanics and astrophysics, and a financial mathematics toolkit.

## Install

```bash
pip install -e .              # from this folder; needs sympy, numpy, scipy, matplotlib, networkx
```

Installing is optional: run Python from this folder and `import lovebomb` finds the package next to it.

## Numbers and units

Anywhere a number goes, you can write it with units. A number with a unit stays a quantity that knows its unit, so arithmetic is checked:

```python
lb.value("5 mm") + lb.value("2 cm")          # 25 mm
lb.value("100 m") / lb.value("9.58 s")       # 10.4384 m/s      → .to("km/h") gives 37.5783 km/h
lb.value("2 kg") * lb.value("9.81 m/s^2")    # 19.62 N
lb.value("5 K") + lb.value("5 mm")           # UnitError: can't add 5 K (a temperature) and 5 mm (a length)
lb.value("1 atm").value_in("kPa")            # 101.325
lb.value("4.7k"), lb.value("2.2u")           # engineering shorthand: plain numbers 4700, 2.2e-6
```

Every toolkit function takes quantities (or strings with units) and works in SI internally. `q.si` is the exact SI value. Angles are plain numbers in degrees (`"30°"`, `"0.5 rad"`).

Shorthand that could mean two things is refused, with the fix in the message. `"5m"` could be milli or metres, `"4.7K"` kilo or kelvin, `"1M"` mega or molar, `"10T"` tera or tesla. Inside a netlist, SPICE habits apply (`4.7K` is kilo, `10m` is milli).

## Results you can read

Functions return a `Result`: a dict that prints as a report and that you can read with dots. Numbers print as decimals, with the exact value alongside when it's short:

```text
R_a: 18.6667  (= 56/3)
R_b: 15.3333  (= 46/3)
M(x), bending moment:
    0 < x < 2:  18.6667·x − 2·x^2
    2 < x < 6:  20 + 8.66667·x − 2·x^2
```

Stored values are never rounded. To change the printing, use `lb.display(numbers="decimal" | "exact" | "both", digits=6)`. Circuit results read the way they print: `r.V("2")`, `r["V(2)"]`, `r["I(R1)"]`, `r.elements["R1"]`.

## Formulas from text

```python
f = lb.formula("E = hc/lambda")     # h, c recognised; 'hc' is read as h·c
f(lambda_="500 nm")                 # E = 3.97289e-19 J   (a quantity: .to("eV") → 2.47968 eV)
f(E="2 eV")                         # λ = 6.19921e-07 m
f.solve_for("lambda")               # λ = c·h/E

fs = lb.load_formulas("physics.txt")    # one formula per line, 'label: E = h f', # comments
fs(lambda_="500 nm")                    # chains them: E from λ, then f from E, …
```

## Equations from LaTeX, PDFs and images

LaTeX works anywhere an equation goes, and `lb.from_latex` shows the text it becomes:

```python
lb.formula(r"E = \frac{hc}{\lambda}")(lambda_="500 nm")                  # E = 3.97289e-19 J
lb.parse(r"\frac{d^2 y}{dx^2} + 3\frac{dy}{dx} + 2y = \sin x").solution()
lb.from_latex(r"\frac{\partial u}{\partial t} = \alpha \frac{\partial^2 u}{\partial x^2}")   # 'u_t = alpha u_xx'
```

`lb.read_equations` finds and reads the equations in a PDF or a picture, on your own computer:

```python
eqs = lb.read_equations("paper.pdf")          # numbered display equations: label, page, equation
eqs["2.14"].formula()(lambda_="500 nm")       # use one as a formula
eqs[0].parse().solution()                     # or as an ODE, PDE or function
eqs["2.14"].show()                            # the picture it was read from, to check
eqs.save("paper_equations.txt")               # lb.load / lb.load_formulas read it back
lb.read_equations("board.jpg", layout="lines")   # a photo: every line is an equation
```

Pages are rendered with pypdfium2, and lovebomb finds the equations itself: centred blocks set apart from paragraphs, with numbers like `(2.14)` at the margin kept as labels. Each one is read into LaTeX by [pix2tex](https://github.com/lukas-blecher/LaTeX-OCR), an open-source model. Install with `pip install "lovebomb[ocr]"`; the first use downloads pix2tex's weights (about 100 MB), and after that nothing leaves your machine. Pass `recognizer=` to use a different reader. Check what was read against `.show()`: on clean typeset pages nearly every symbol comes out right, but pix2tex sometimes swaps a letter's case (`v` for `V`), and handwriting is harder. Integrals, sums, inequalities and matrices are listed but can't be converted into something to solve.

## Errors that tell you what to do

Bad input raises `lb.InputError` with a plain-language message, and suggests a fix when you've misspelt something:

```text
lb.civil.bearing_capacity(): shape='strp' isn't an option. Did you mean 'strip'? The options are 'circular', 'square', 'strip'.
'R1 1 2': R1 needs a value. Write it like: R1 1 2 1k
nodes 2, 3 are not connected to ground (node 0), so their voltages are undefined. Check the node numbers on R1.
point load at x = 8 is off the beam: the span runs from x = 0 to x = 6
this '(' is never closed — add a ')'
    10/(s(s+2)(s+5)
       ^
lb.circuits has no 'Circut'. Did you mean 'Circuit'?
this result has no 'Ra'. Did you mean 'R_a'?
```

## Toolkits

`lb.TOOLKITS` lists them, `lb.find("words")` searches them, and `help(lb.thermal.fin)` explains any one.

### Maths

**Calculus & linear algebra**
- `linalg`: `rank`, `echelon`, `rref`, `normal_form` (PAQ), `inverse`, `solve_system` (Gauss / Gauss–Jordan with consistency), `eigen`, `cayley_hamilton` (verify, A⁻¹, Aⁿ), `diagonalize` (orthogonal when symmetric), `quadratic_form` (canonical form, rank, index, signature, nature), plus vector and inner-product spaces: `is_independent`, `basis`, `coordinates`, `null_space`, `gram_schmidt` (also for functions with `interval=`)
- `calculus`: `rolle`, `lagrange_mvt`, `cauchy_mvt`, `taylor`, `maclaurin` (one or several variables), `curvature` (explicit, parametric, polar, implicit), `evolute`, `involute`, `total_derivative`, `implicit_derivative`, `euler_homogeneous`, `jacobian`, `extrema` (rt − s²), `lagrange_multipliers`, `integral`, `improper`, `beta`, `gamma`, `wallis`, `change_order`, `change_variables` (polar, cylindrical, spherical), `area`, `volume`, `centroid`, `moment_of_inertia`

**Differential equations, vector calculus, Laplace**
- core: `ODE.types` (exact, linear, Bernoulli, Cauchy–Euler, Legendre …), `.complementary_function()`, `.particular_integral()`, `.solution(hint=...)` (variation of parameters etc.), two-point BVPs via `ics`, `lb.system(...)`, `lb.orthogonal_trajectories` (Cartesian and polar)
- `vector`: `grad`, `div`, `curl`, `laplacian`, `directional_derivative`, `unit_normal`, `angle_between_surfaces`, `is_solenoidal`, `is_irrotational`, `scalar_potential`, `line_integral`, `surface_integral`, `volume_integral`, `green`, `stokes`, `gauss` (box, sphere or cylinder)
- `transforms`: `laplace`, `inverse_laplace`, `laplace_periodic`, `convolution`, `solve_laplace` (shows Y(s))

**Complex analysis, Fourier, PDEs**
- `complex`: `cauchy_riemann` (Cartesian and polar), `is_harmonic`, `harmonic_conjugate`, `milne_thomson`, `bilinear`, `fixed_points`, `conformal_plot`, `contour_integral`, `singularities`, `residue(s)`, `laurent` (with `annulus=`), `residue_integral`, `real_integral` (trigonometric and infinite)
- `transforms`: `fourier_series`, `half_range_series` (sine and cosine; `.plot()` shows the partial sum), `harmonic_analysis`, `parseval`, `fourier_transform` (complex, sine, cosine), `inverse_fourier_transform`, `z_transform`, `inverse_z`
- `pde_tools`: `form_pde` (eliminate constants or arbitrary functions), `lagrange` (Pp + Qq = R), `charpit` (standard forms I–IV plus Charpit's equations); core `PDE.type`, `.solution()` (separation of variables for wave, heat and Laplace)

**Numerical methods, probability & statistics**
- `numerical`: `bisection`, `regula_falsi`, `newton_raphson`, `secant`, `fixed_point`, `difference_table`, `newton_forward`, `newton_backward`, `lagrange_interpolation`, `divided_difference`, `derivative_from_table`, `trapezoidal`, `simpson_13`, `simpson_38`, `taylor_method`, `euler`, `modified_euler`, `rk4`, `milne`, `adams_bashforth` (all with tables)
- `probability`: `bayes`, `discrete_rv`, `continuous_rv` (solves for k; mean, variance, CDF, MGF, moments), `binomial`, `poisson`, `normal`, `exponential`, `uniform`, `joint_discrete`, `joint_continuous`, `regression`, `correlation`, `rank_correlation`, `random_process` (mean, autocorrelation, WSS, PSD), `white_noise`
- `stats`: `sampling_mean` (CLT), `ci_mean`, `ci_proportion`, `z_test`, `z_test_two`, `z_test_proportion`, `z_test_two_proportions`, `t_test`, `t_test_two`, `t_test_paired`, `chi2_goodness`, `chi2_independence`, `f_test`
- `markov`: `MarkovChain` (`n_step`, `chapman_kolmogorov`, `distribution`, `steady_state`, `classify`, `plot`), `mm1`

**Further topics**
- `linalg` covers vector and inner-product spaces (above); `transforms` covers Z-transforms; `probability` covers random processes
- `optimize`: `simplex` (Big-M, every tableau), `lp_graphical`
- `discrete`: `truth_table`, `classify`, `equivalent`, `cnf`, `dnf`, `valid_argument`, `quantified`, `power_set`, `inclusion_exclusion`, `BinaryRelation` (properties, closures via Warshall, equivalence classes), `Poset` (Hasse diagram, lub/glb, lattice/distributive/complemented), `permutations`, `combinations`, `arrangements`, `derangements`, `stirling2`, `catalan`, `pigeonhole`, `solve_recurrence` (with characteristic equation), `generating_function`
- `graphs`: `Graph` (`summary`, `euler`, `hamiltonian`, `chromatic_number`, `chromatic_polynomial`, `is_planar`, `euler_formula`, `mst`, `shortest_path`, `bfs`, `dfs`, matrices, `plot`)
- `algebra`: `Structure` (closure → semigroup → monoid → group, orders, generators, subgroups, cosets, normality, Cayley tables), `Ring` (zero divisors, units, integral domain, field), `Zn`, `Un`, `symmetric_group`, `Zn_ring`
- `numbertheory`: `gcd`, `extended_gcd`, `mod_inverse`, `mod_pow`, `solve_congruence`, `crt`, `phi`, `fermat`, `euler_theorem`, `order`, `primitive_roots`, `rsa_keygen`, `rsa_encrypt`, `rsa_decrypt`
- `advanced`: `euler_lagrange` (with constraints; Beltrami identity), `Metric` (Christoffel symbols, geodesics, Riemann, Ricci), `metric_from_embedding`, `fem_1d`, `galerkin`, `legendre`, `legendre_series`, `bessel`, `sturm_liouville`

### Science and engineering

| Toolkit | Covers |
|---------|--------|
| `circuits` | MNA netlists (R, L, C, K, V, I, E, G, F, H, op-amps), DC/AC/Laplace, Thevenin/Norton/max power, superposition, transients and switching, tie-set/cut-set/loop analysis, two-ports, Foster/Cauer synthesis, positive-real tests, resonance, waveforms, AC power, three-phase, bridges |
| `control` | TF algebra, step/impulse/ramp, second-order specs, error constants, Routh (both special cases, K range), root locus, Bode/margins, Nyquist, Mason, PID/Ziegler–Nichols, lead design, state space (e^{At}, controllability, Ackermann, observers, discretisation), Lyapunov, describing functions |
| `electronics` | diodes, rectifiers/filters, Zener, BJT bias as netlists, MOSFET/JFET bias, hybrid-π and h-parameters, op-amp stages, oscillators from Barkhausen, power amps, 555, feedback, Quine–McCluskey, K-maps, codes, counter design, ADC/DAC |
| `signals` | energy/power, system properties, convolution, sampling, z-domain, DFT/FFT steps, FIR windows, Butterworth/Chebyshev, bilinear/impulse invariance, AM/FM/PCM/DM, BER, entropy, Huffman, channel capacity, block codes, CRC, noise, link budgets, cellular, antennas |
| `em` | fields of charge distributions by integration, Gauss, Maxwell checks, C and L, Biot–Savart, Faraday, magnetic circuits, plane waves, reflection, transmission lines, stubs, Smith chart, waveguides, cavities, images, multipoles, Legendre solutions |
| `power` | DC machines, transformers, induction and synchronous machines, controlled rectifiers, choppers, inverter harmonics, per unit, line constants, ABCD, sag, corona, strings, cables, Y-bus, load flow, symmetrical components, faults, swing equation, equal area, economic dispatch, drives, switchgear, measurements |
| `mechanics` | resultants, equilibrium, trusses (joints and stiffness), friction, belts, sections, kinematics, Mohr, rosettes, beams, torsion, buckling, cylinders, springs, vibrations, mechanisms, gears, cams, flywheels, balancing, design, influence lines, FEM |
| `thermal` | processes, cycles, refrigeration, psychrometry, conduction, fins, transients, exchangers, radiation, convection, hydrostatics, Bernoulli, pipe flow, boundary layers, dimensional analysis, pumps and turbines |
| `civil` | soil phases, permeability, consolidation, settlement, shear strength, earth pressure, bearing capacity, slopes, open channels, hydrology, traffic, surveying, CPM/PERT, crashing |
| `chemical` | balances, stoichiometry, combustion, VLE, flash, McCabe–Thiele, reactors, Levenspiel, multiple reactions, Arrhenius, RTD, diffusion, absorption, drying, process control |
| `chemistry` | electrochemistry, batteries, fuel cells, corrosion, solar cells, kinetics, equilibrium, adsorption, Hückel, crystal field, character tables and vibrational analysis, spectroscopy, water hardness, polymers |
| `biology` | enzymes, growth, chemostats, predator–prey, competition, Leslie, SIR/SEIR, Punnett/χ², Hardy–Weinberg, linkage, selection, drift, membrane potentials, FitzHugh–Nagumo, pharmacokinetics, sequences, ANOVA |
| `earth` | seismology, epicentres, refraction, magnitudes, dating and isochrons, gravity anomalies, isostasy, atmosphere, Coriolis/geostrophic/thermal wind, radiative balance, climate forcing, energy-balance model, ocean waves |
| `computing` | master theorem, recurrences, growth comparison, loop counts, IEEE-754, regression, logistic regression, gradient descent, PCA, k-means, metrics, PageRank, queues, Amdahl, caches |
| `quantum` | wavefunctions, standard systems, operators, angular momentum, spin, CG coefficients, perturbation, variational, WKB, Born, two-level systems, qubits and density matrices |
| `classical` | Lagrangian/Hamiltonian mechanics, Poisson brackets, variational problems, central forces, Kepler, normal modes, inertia tensors, rotating frames, scattering |
| `statmech` | partition functions, gases, Maxwell relations, quantum gases, blackbody, Einstein/Debye solids, Ising |
| `solidstate` | crystals, Miller planes, structure factors, reciprocal lattices, phonons, Kronig–Penney, semiconductors, Hall effect, p–n junctions, magnetism, superconductors, dielectrics |
| `optics` | interference, diffraction, polarisation, lenses and ray matrices, lasers, Gaussian beams, fibres |
| `atomic` | Bohr model and series, fine structure, Zeeman, term symbols, rotation–vibration spectra, decay chains, SEMF, Q-values |
| `relativity` | Lorentz kinematics, four-momentum, thresholds, Doppler, Einstein tensor, Schwarzschild, precession, cosmology |
| `astro` | Kepler's third law, vis-viva orbits, Hohmann transfers, Hill sphere, Roche limit, Stefan–Boltzmann stars, magnitudes and distance modulus, parallax, main-sequence scalings, Schwarzschild/Eddington/Chandrasekhar/Hawking, Jeans mass, Lane–Emden polytropes, transits, radial velocity, redshift |
| `finance` | present value, loans, NPV/IRR, bonds (yield, duration, convexity), yield curves, forwards, Black–Scholes and Greeks, trees, implied volatility, option strategies, portfolios, CAPM, VaR, GARCH, Itô's lemma, simulated SDEs, HJM, CVA, Ross recovery |
| `mathphys` | special functions, Green's functions, curvilinear operators, Picard, phase planes, Jordan form, series tests |

Descriptive topics with nothing to compute (cell biology, manufacturing, operating systems, databases, VLSI layout, code-based RCC/steel design, steam tables, organic mechanisms) are left out on purpose.

## Writing maths

| You type | Means |
|---|---|
| `xy + 6zx`, `2(x+1)`, `sinx`, `e^x`, `|x|` | implicit multiplication, as on paper |
| `y'`, `y''(t)`, `dy/dx`, `d^2y/dx^2` | ODE derivatives |
| `u_t`, `u_xx`, `u_{xt}`, `∂u/∂t`, `d2u/dx2` | PDE derivatives |
| `u(r,theta): u_rr + u_r/r + …` | declare unknown and variables explicitly (needed for multi-letter variables) |
| `heat: u_t = k u_xx` | give the object a name |
| `"y(0)=1, y'(0)=0"` or `{"y(0)": 1}` | initial/boundary conditions |
| `u(t - a)`, `delta(t - a)` | unit step and Dirac delta (in `transforms`) |
| `i`, `j` | √−1 (in `complex`) |

When an implicit product could be read two ways (`1/xy`), write the `*` or the brackets. Multi-letter variables need declaring: `f(rho, v) = rho v^2`.

Named functions are remembered, so later strings can use them:

```python
g  = lb.parse("g(x) = x^3 sin x")
lb.parse("g'")                          # derivative by name; f_x, df/dz, d^2f/dxdz for partials
lb.parse("h(x) = g'(x) + 2 g(x)")       # build new functions from old ones
lb.parse("k(x) = g(x)^3")               # powers, products, g(sin x): composition works too
lb.plot(g, "x^2", "cos x", x=[0, 3])    # several functions on one plot, with a legend
lb.defined; lb.forget()                 # what's registered; clear it
lb.save([g], "mine.txt"); lb.load("mine.txt")
```

### How it works

1. **Parsing.** The string is normalised (unicode `²`, `∂`, `π`, `|x|`), an optional header is stripped (`heat:` label, `u(x,t):` signature), and derivative notations — `y''`, `dy/dx`, `d²y/dx²`, `∂u/∂t`, `u_xx`, `u_{xt}` — are swapped for placeholders that stand for `sympy.Derivative` objects. Identifiers are then tokenised: `xy` is split against the declared variables (`x·y`), `6zx` becomes `6·z·x`, and a bare function takes exactly the next term (`sin u cos v` = sin(u)·cos(v), `sin 2x` = sin(2x)). Finally SymPy builds the expression.
2. **Classification.** `f(x, y) = …` → `Fn`; derivatives of one unknown in one variable → `ODE`; in several → `PDE`; anything else with an `=` → `Relation`. `lb.system(...)` handles simultaneous ODEs.
3. **Solving.** ODEs go to `sympy.dsolve`, plus a Legendre/Cauchy–Euler solver SymPy lacks (`ax+b = eᶻ`). PDEs try `pdsolve`, then product/sum separation of variables (separation constant −λ²). Free parameters are assumed positive, so you get sin/cos rather than complex exponentials (`assume="real"` or `None` to change that).
4. **Numerics.** When there's no closed form: ODEs via SciPy `solve_ivp`; evolution PDEs (`u_t = F`, `u_tt = F` in one space variable) via the method of lines with Dirichlet, Neumann or periodic boundaries.
5. **Output.** `equation()` returns pretty unicode, `"latex"` or `"text"`; objects render as LaTeX in Jupyter. Toolkit functions return a `Result` (a dict you can read with dots) and print step tables: row operations, iteration tables, simplex tableaux.

### Limits worth knowing

- Symbolic solving is SymPy's: hard nonlinear ODEs may have no closed form (`.plot()` falls back to numerics automatically).
- PDE numerics cover one space dimension plus time, using central differences. They're fine for smooth problems; shocks will wiggle.
- `change_order` handles regions bounded by curves it can invert; for anything stranger, split the region by hand.
- Laurent series in annuli work for rational functions.

## Wiki

[`wiki/Home.md`](wiki/Home.md) has a page per toolkit: over 800 runnable examples, each with its real output and plots. `wiki.html` is the whole wiki as a single page you can open in a browser.

## Layout and development

```text
lovebomb/__init__.py      the public API: lb.parse, lb.value, lb.formula, lb.find, the toolkits
lovebomb/_maths.py        parsing, Fn/ODE/PDE objects and the maths toolkits
lovebomb/_engineering.py  units, formulas and the science and engineering toolkits
wiki/                     the wiki (science pages here, maths pages in wiki/maths/)
tests/                    textbook checks
examples/                 maths_demo.py, science_demo.py, equations.txt
```

```bash
pytest -q                          # tests
python wiki/build.py               # rerun every wiki example and refresh outputs and plots
python wiki/build.py --check       # verify the wiki still matches the code (writes nothing)
python wiki/build_html.py          # regenerate wiki.html (pip install markdown pygments)
```

lovebomb used to ship as two packages, `symfn` (maths) and `lovebomb` (science). They're now one: what was `symfn.X` is `lovebomb.X`, e.g. `sf.parse` → `lb.parse` and `sf.linalg` → `lb.linalg`.
