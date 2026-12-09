# lovebomb + symfn

Two libraries in one repo:

- **symfn** — type maths as strings (`"f(x,y,z) = xy + 6zx"`, `"y'' + 3y' + 2y = sin x"`, `"u_t = k u_xx"`) and get objects that format, solve and plot themselves, plus toolkits for a whole engineering-maths syllabus.
- **lovebomb** — engineering and science toolkits built on symfn: circuits, control, electronics, signals, EM, power, mechanics, thermal, civil, chemical, chemistry, biology, earth, computing, quantum, classical, statistical and solid-state physics, optics, atomic, relativity and mathematical methods.

```text
lovebomb/__init__.py  lovebomb, the whole library in one file
symfn/__init__.py     symfn, the whole library in one file
wiki.html             both wikis as one page (open it in a browser; plots load from wiki/)
wiki/                 lovebomb wiki (Home.md) — symfn's is in wiki/symfn/
tests/                textbook checks for both
examples/             lovebomb_demo.py, symfn_demo.py, equations.txt
```

## Setup

```bash
cd lovebomb                      # this folder
pip install -e .              # installs both lovebomb and symfn (needs sympy, numpy, scipy, matplotlib, networkx)
pytest -q                     # 60 tests (WIKI=1 pytest also re-runs every wiki example)
python wiki/build.py          # rebuild both wikis; --check to verify they still match the code
python wiki/build_html.py     # regenerate wiki.html from the wiki pages (pip install markdown pygments)
```

Installing is optional: run anything from this folder and Python finds `lovebomb/` and `symfn/` next to each other. If you previously installed an older symfn on its own, `pip install -e .` here replaces it.

---

## lovebomb

```python
import lovebomb as lb

# circuits: SPICE-style netlists solved by modified nodal analysis
c = lb.circuits.Circuit("""
V1 1 0 10
R1 1 2 2
L1 2 3 1
C1 3 0 0.25
""")
c.dc()                                  # node voltages, element V / I / P, power balance
c.transient("V(3)")                     # 10 − (20√3/3) e^(−t) sin(√3 t + π/3)
c.thevenin("3", mode="s")               # also: ac(omega=…), superposition, loop_analysis, two_port, transfer

# control
G = lb.control.TF("10/(s(s+2)(s+5))")
G.routh(); G.margins(); G.root_locus(); G.bode()
lb.control.TF("K/(s(s+1)(s+3))").routh()          # stable for 0 < K < 12, oscillates at √3 rad/s

# mechanics
lb.mechanics.Beam(6).point(10, 2).udl(4).solve()  # reactions, V(x), M(x), slope, deflection
lb.mechanics.truss(nodes, members, supports, loads)

# anything else, e.g.
lb.power.load_flow(Y, buses)                       # Newton–Raphson or Gauss–Seidel with the iteration table
lb.chemical.mccabe_thiele(2.5, 0.5, 0.95, 0.05, R_ratio=2, plot=True)
lb.chemistry.reduce_representation("Td", None, atoms_unmoved=[5, 2, 1, 1, 3])
lb.quantum.circuit("|00>", [("H", 0), ("CNOT", 0, 1)])
lb.biology.linkage(None, three_point={...})
```

### Toolkits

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
| `mathphys` | special functions, Green's functions, curvilinear operators, Picard, phase planes, Jordan form, series tests |

Descriptive topics with nothing to compute (cell biology, manufacturing, operating systems, databases, VLSI layout, code-based RCC/steel design, steam tables, organic mechanisms) are left out on purpose.

### Wiki

[`wiki/Home.md`](wiki/Home.md) has a page per toolkit with over 400 runnable examples; every output and plot under them was produced by running the code.

`lovebomb/__init__.py` is the whole library in one file; search for a section banner such as `# circuits` to jump to a toolkit. The toolkits are namespaces (`lb.circuits`, `lb.control`, …) and can also be imported directly: `from lovebomb.circuits import Circuit`.

---

## symfn

```python
import symfn as sf

f = sf.parse("f(x,y,z) = xy + 6zx + xy")
f.equation()        # f(x, y, z) = 2⋅x⋅y + 6⋅x⋅z
f(1, 2, 3)          # 22.0
f.plot([-2, 2], [0, 3], 1)   # per variable, in order: [start, end] = range, number = fixed
f.plot(x=[-2, 2], z=1)        # same thing by name; None or omitted = default range (−5, 5)

ode = sf.parse("y'' + 3y' + 2y = sin(x)")
ode.solution()                          # y(x) = C1 e^(−2x) + C2 e^(−x) + sin x/10 − 3cos x/10
ode.solution(ics="y(0)=0, y'(0)=1")
ode.plot("y(0)=1, y'(0)=0", [0, 20])

heat = sf.parse("u_t = k u_xx")
heat.type                                # 'parabolic'
heat.solution()                          # (C1 sin λx + C2 cos λx) e^(−kλ²t)   (separation of variables)
heat.plot("sin(pi x)", [0, 1], [0, 0.5], k=0.1)          # numerical, method of lines

objs = sf.load("equations.txt")          # one object per line → list

# named functions are remembered, so strings can refer to them
g   = sf.parse("g(x) = x^3 sin x")
gp  = sf.parse("g'")                     # g_x(x) = x³cos x + 3x²sin x   (g'', dg/dx, d^2g/dx^2 too)
fx  = sf.parse("f_x")                    # partials: f_x, f_xy, df/dz, d^2f/dxdz   (f' is ambiguous for f(x,y,z))
h   = sf.parse("h(x) = g'(x) + 2 g(x)")  # build new functions from old ones
q   = sf.parse("q(t) = f(t, t^2, 1)")    # composition
sf.parse("g'(pi)")                       # values:  expr = −π³
sf.defined                               # everything registered; sf.forget("g") / sf.forget() to clear

sf.save([f, fx], "mine.txt")             # one line each; sf.load reads them back
gp.save("mine.txt")                      # append a single object
```

References resolve in definitions (`name(args) = …`, `name = …`) and in bare expressions. A full equation such as `y'' + y = 0` is still an ODE even if a function `y` exists. Files loaded with `sf.load` can refer to functions defined on earlier lines. `f.diff("x")` does the same as `parse("f_x")` if you prefer methods.

### Wiki

[`wiki/symfn/Home.md`](wiki/symfn/Home.md) has a page for every area: use cases, plus 420 runnable examples with their real output and plots.

### How it works

1. **Parsing** (`_parser.py`). The string is normalised (unicode `²`, `∂`, `π`, `|x|`), an optional header is stripped (`heat:` label, `u(x,t):` signature), and derivative notations — `y''`, `dy/dx`, `d²y/dx²`, `∂u/∂t`, `u_xx`, `u_{xt}` — are swapped for placeholders that stand for `sympy.Derivative` objects. Identifiers are then tokenised: `xy` is split against the declared variables (`x·y`), `6zx` becomes `6·z·x`, and a bare function takes exactly the next term (`sin u cos v` = sin(u)·cos(v), `sin 2x` = sin(2x)). Finally SymPy builds the expression.
2. **Classification.** `f(x, y) = …` → `Fn`; derivatives of one unknown in one variable → `ODE`; in several → `PDE`; anything else with an `=` → `Relation`. `sf.system(...)` handles simultaneous ODEs.
3. **Solving.** ODEs go to `sympy.dsolve`, plus a Legendre/Cauchy–Euler solver SymPy lacks (`ax+b = eᶻ`). PDEs try `pdsolve`, then product/sum separation of variables (separation constant −λ²). Free parameters are assumed positive, so you get sin/cos rather than complex exponentials (`assume="real"` or `None` to change that).
4. **Numerics.** When there's no closed form: ODEs via SciPy `solve_ivp`; evolution PDEs (`u_t = F`, `u_tt = F` in one space variable) via the method of lines with Dirichlet, Neumann or periodic boundaries.
5. **Output.** `equation()` returns pretty unicode, `"latex"` or `"text"`; objects render as LaTeX in Jupyter. Toolkit functions return a `Result` (a dict you can read with dots) and print step tables: row operations, iteration tables, simplex tableaux.

### Writing input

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

When an implicit product could be read two ways (`1/xy`), write the `*` or the brackets.

### Syllabus map

Everything is in one file, `symfn/__init__.py`. Each toolkit is a namespace: use `sf.linalg.eigen(...)`, `sf.complex.residues(...)`, or `from symfn.linalg import eigen`. SciPy and networkx load only when a function first needs them, so `import symfn` takes about 0.3 s.

**Calculus & linear algebra**
- `linalg`: `rank`, `echelon`, `rref`, `normal_form` (PAQ), `inverse`, `solve_system` (Gauss / Gauss–Jordan with consistency), `eigen`, `cayley_hamilton` (verify, A⁻¹, Aⁿ), `diagonalize` (orthogonal when symmetric), `quadratic_form` (canonical form, rank, index, signature, nature), plus vector and inner-product spaces: `is_independent`, `basis`, `coordinates`, `null_space`, `gram_schmidt` (also for functions with `interval=`)
- `calculus`: `rolle`, `lagrange_mvt`, `cauchy_mvt`, `taylor`, `maclaurin` (one or several variables), `curvature` (explicit, parametric, polar, implicit), `evolute`, `involute`, `total_derivative`, `implicit_derivative`, `euler_homogeneous`, `jacobian`, `extrema` (rt − s²), `lagrange_multipliers`, `integral`, `improper`, `beta`, `gamma`, `wallis`, `change_order`, `change_variables` (polar, cylindrical, spherical), `area`, `volume`, `centroid`, `moment_of_inertia`

**Differential equations, vector calculus, Laplace**
- core: `ODE.types` (exact, linear, Bernoulli, Cauchy–Euler, Legendre …), `.complementary_function()`, `.particular_integral()`, `.solution(hint=...)` (variation of parameters etc.), two-point BVPs via `ics`, `sf.system(...)`, `sf.orthogonal_trajectories` (Cartesian and polar)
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

### Limits worth knowing

- Symbolic solving is SymPy's: hard nonlinear ODEs may have no closed form (`.plot()` falls back to numerics automatically).
- PDE numerics cover one space dimension plus time, using central differences. They're fine for smooth problems; shocks will wiggle.
- `change_order` handles regions bounded by curves it can invert; for anything stranger, split the region by hand.
- Laurent series in annuli work for rational functions.
