"""Textbook checks for lovebomb. Run: pytest -q."""
import math
import time

import numpy as np
import pytest
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.linalg import expm

import lovebomb as lb


def close(a, b, rel=1e-3):
    return math.isclose(float(a), float(b), rel_tol=rel, abs_tol=1e-12)


# ----------------------------------------------------------------------------- core
def test_engineering_values():
    assert lb.value("4.7k") == 4700
    assert lb.value("2.2u") == sp.Rational(11, 5000000)
    assert lb.value("1 meg") == 10 ** 6 and lb.value("5 mA") == sp.Rational(1, 200)
    assert lb.value("2 K") == 2                      # kelvin, not kilo
    assert lb.value("4.7 kΩ") == 4700 and lb.value("100nF") == sp.Rational(1, 10 ** 7)
    assert lb.value("5 m") == 5 and lb.value("2 mm") == sp.Rational(1, 500)
    assert lb.value("18 kN/m^3") == 18000 and lb.value("10 W/(m K)") == 10
    assert lb.value("3 ft") == sp.Rational("0.9144") and lb.value("25 °C") == sp.Rational("298.15")
    assert lb.value("30°") == 30 and lb.value("1 AU") == 149597870700
    assert lb.value("18000 N/m^3", unit="kN/m^3") == 18 and lb.value("300 K", unit="°C") == sp.Rational("26.85")
    assert str(lb.value("2a")) == "2*a"                   # still maths when it isn't a unit
    for ambiguous in ("5m", "4.7K", "1M", "10T"):
        with pytest.raises(lb.InputError, match="ambiguous"):
            lb.value(ambiguous)
    with pytest.raises(lb.InputError, match="MPa"):
        lb.value("1 Mpa")                                # typo → suggestion
    with pytest.raises(lb.InputError, match="force"):
        lb.value("5 m", unit="kN")                       # wrong kind of quantity
    assert close(abs(complex(lb.phasor("10∠-36.87"))), 10)


# ----------------------------------------------------------------------------- circuits
def test_divider_and_thevenin():
    c = lb.circuits.Circuit("V1 1 0 10\nR1 1 2 2\nR2 2 0 3")
    r = c.dc()
    assert r.v("2") == 6 and r.i("V1") == -2 and r.p("V1") == -20
    th = c.thevenin("2")
    assert th.exact["V_th"] == 6 and th.exact["R_th"] == sp.Rational(6, 5)


def test_dependent_source_and_opamp():
    d = lb.circuits.Circuit("V1 1 0 12\nR1 1 2 4\nR2 2 0 6\nG1 2 0 2 0 0.1")
    assert d.thevenin("2").exact["V_th"] == sp.Rational(180, 31)
    oa = lb.circuits.Circuit("Vin in 0 1\nR1 in n 1k\nRf n out 10k\nOA1 0 n out")
    assert oa.solve_for("out") == -10


def test_rc_and_rlc_transients():
    rc = lb.circuits.Circuit("V1 1 0 10\nR1 1 2 1k\nC1 2 0 1u")
    v = rc.transient("V(2)")["V(2)"]
    assert sp.simplify(v - (10 - 10 * sp.exp(-1000 * lb.t))) == 0
    rlc = lb.circuits.Circuit("V1 1 0 10\nR1 1 2 2\nL1 2 3 1\nC1 3 0 0.25")
    v3 = rlc.transient("V(3)")["V(3)"]
    assert close(v3.subs(lb.t, 100), 10)


@pytest.mark.parametrize("R, L, C", [
    ("100", "10m", "1u"),      # underdamped, sin and cos of an irrational frequency
    ("101", "10m", "1u"),      # underdamped, no tidy phase angle
    ("200", "10m", "1u"),      # critically damped
    ("250", "10m", "1u"),      # overdamped, rational poles
    ("230", "10m", "1u"),      # overdamped, irrational poles
    ("10k", "10m", "1u"),      # very stiff: e^(-at) cosh(bt) would overflow
])
def test_rlc_transient_with_real_component_values_is_quick_and_right(R, L, C):
    # SymPy used to factor e^(-5000 t) as a degree-5000 polynomial, taking minutes
    start = time.perf_counter()
    res = lb.circuits.Circuit(f"V1 1 0 10\nR1 1 2 {R}\nL1 2 3 {L}\nC1 3 0 {C}").transient("V(3)", "I(L1)")
    assert time.perf_counter() - start < 5         # about 0.2 s; the margin is for slow CI machines
    r, l, c = (float(lb.value(x + unit)) for x, unit in ((R, "ohm"), (L, "H"), (C, "F")))
    # the same circuit as an ODE in v (capacitor) and i, solved numerically
    slowest = min(abs(np.roots([1, r / l, 1 / (l * c)]).real))
    ts = np.linspace(0, 8 / slowest, 100)
    ref = solve_ivp(lambda _, y: [y[1] / c, (10 - r * y[1] - y[0]) / l], (0, ts[-1]), [0, 0],
                    t_eval=ts, method="Radau", rtol=1e-8, atol=1e-11)
    for got, want in zip(res.values(), ref.y):
        assert np.allclose(sp.lambdify(lb.t, got, "numpy")(ts), want, rtol=0, atol=1e-6 * abs(want).max())


def test_transient_leaves_unrelated_fast_rates_as_a_plain_sum():
    # poles at -5000 and -5003 share no useful common factor
    f = lb.transforms.inverse_laplace("1/((s + 5000)(s + 5003))")
    assert str(f) == "exp(-5000*t)/3 - exp(-5003*t)/3"


@pytest.mark.parametrize("sections", [2, 5])
def test_multi_loop_transient_is_quick_and_right(sections):
    # an R-L-C ladder: the denominator has no exact factors, so its poles are found numerically
    n = sections
    net = "V1 a0 0 10\n" + "\n".join(f"R{k} a{k - 1} b{k} 50\nL{k} b{k} a{k} 10m\nC{k} a{k} 0 {k}u"
                                     for k in range(1, n + 1))
    start = time.perf_counter()
    res = lb.circuits.Circuit(net).transient("V(a1)", f"V(a{n})", "I(L1)")
    assert time.perf_counter() - start < 5         # about 0.3 s; the margin is for slow CI machines

    def ladder(_, y):
        v, i = [10, *y[:n]], [*y[n:], 0]
        return ([(i[k] - i[k + 1]) / ((k + 1) * 1e-6) for k in range(n)]
                + [(v[k] - v[k + 1] - 50 * i[k]) / 1e-2 for k in range(n)])
    ts = np.linspace(0, 1e-2, 100)
    ref = solve_ivp(ladder, (0, ts[-1]), [0] * (2 * n), t_eval=ts, method="Radau", rtol=1e-8, atol=1e-11).y
    for got, want in zip(res.values(), (ref[0], ref[n - 1], ref[n])):
        assert np.allclose(sp.lambdify(lb.t, got, "numpy")(ts), want, rtol=0, atol=1e-6 * abs(want).max())


@pytest.mark.parametrize("den", [
    "s^3 + 0.0003s^2 + 4*10^(-8)*s + 10^(-12)",         # slow poles, which used to be merged into one
    "s^3 + 3*10^7*s^2 + 4*10^14*s + 10^21",             # fast poles
    "(s^3 + s^2 + 3s + 1)^2",                           # repeated complex poles
    "(s + 1)(s + 1.0001)(s^3 + 2s^2 + 3s + 1)",         # nearly equal poles
])
def test_numeric_inverse_laplace_at_any_time_scale(den):
    f = lb.control.TF(f"1/({den})").impulse()
    d = np.array(sp.Poly(lb.value(den), lb.s).all_coeffs(), dtype=float)
    T = 5 / min(abs(np.roots(d).real))
    # the impulse response of the companion form, with time measured in units of T
    a = d[1:] / d[0] * T ** np.arange(1, len(d))
    A = np.eye(len(a), k=1)
    A[-1] = -a[::-1]
    ts = np.linspace(0.02, 1, 50)
    want = np.array([expm(A * u)[0, -1] for u in ts]) * T ** (len(a) - 1) / d[0]
    got = sp.lambdify(lb.t, f, "numpy")(ts * T)
    assert np.allclose(got, want, rtol=0, atol=1e-6 * abs(want).max())


def test_switching_and_loop_analysis():
    before = lb.circuits.Circuit("V1 1 0 10\nR1 1 2 2\nL1 2 0 1")
    after = lb.circuits.Circuit("R1 2 0 4\nL1 2 0 1").with_ics(before.initial_conditions())
    assert sp.simplify(after.transient("I(L1)")["I(L1)"] - 5 * sp.exp(-4 * lb.t)) == 0
    c = lb.circuits.Circuit("V1 1 0 10\nR1 1 2 2\nR2 2 0 4\nR3 2 3 1\nV2 3 0 5")
    la = c.loop_analysis()
    assert la.B.shape == (2, 5)
    assert (lb.circuits.Circuit("V1 1 0 10\nR1 1 2 2\nR2 2 0 4\nR3 2 3 1\nV2 3 0 5").cutset().Q * la.B.T).is_zero_matrix


def test_two_port_and_synthesis():
    tp = lb.circuits.Circuit("R1 1 3 2\nR2 3 2 3\nR3 3 0 5").two_port(("1", "0"), ("2", "0"), mode="dc")
    assert tp.Z == sp.Matrix([[7, 5], [5, 8]]) and tp.reciprocal
    assert lb.circuits.TwoPort(ABCD="[[1, 2], [0, 1]]").Z is None
    f1 = lb.circuits.foster1("2(s^2+1)(s^2+9)/(s(s^2+4))").elements
    assert [r[1] for r in f1] == ["L", "C", "C", "L"]
    c1 = lb.circuits.cauer1("(s^4+4s^2+3)/(s^3+2s)").elements
    assert [r[4] for r in c1] == [1, sp.Rational(1, 2), 4, sp.Rational(1, 6)]


def test_ac_power_and_three_phase():
    assert close(lb.circuits.three_phase(400, "8+6j", "delta").P, 38400)
    assert close(lb.circuits.resonance(10, "0.1", "10u").Q, 10)
    w = lb.circuits.waveform("10 sin t", "2 pi")
    assert w.rms == 5 * sp.sqrt(2) and close(w.form_factor_value, 1.11072)


# ----------------------------------------------------------------------------- control
def test_routh_cases():
    r = lb.control.routh("s^5+2s^4+24s^3+48s^2-25s-50")
    assert r.rhp_roots == 1 and set(r.jw_axis_roots) == {5 * sp.I, -5 * sp.I}
    k = lb.control.TF("K/(s(s+1)(s+3))").routh()
    assert k.K_marginal == 12 and k.omega_oscillation == sp.sqrt(3)
    assert lb.control.routh("s^5+2s^4+2s^3+4s^2+11s+10").rhp_roots == 2


def test_second_order_specs_and_margins():
    sp_ = lb.control.TF("25/(s^2+6s+25)").specs()
    assert sp_.zeta == sp.Rational(3, 5) and close(sp_.Mp_percent, 9.478)
    m = lb.control.TF("10/(s(s+2)(s+5))").margins()
    assert close(m.GM, 7) and close(m.PM_deg, 55.64, 1e-2)


def test_state_space():
    ss = lb.control.StateSpace("0 1; -2 -3", "0; 1", "1 0")
    assert ss.place([-4, -5]).K == sp.Matrix([[18, 6]])
    assert ss.observer([-10, -10]).L == sp.Matrix([17, 47])
    e = ss.stm()
    assert sp.simplify(e[0, 0] - (2 * sp.exp(-lb.t) - sp.exp(-2 * lb.t))) == 0


def test_mason():
    m = lb.control.mason([("R", "1", 1), ("1", "2", "G1"), ("2", "3", "G2"), ("3", "C", 1), ("3", "2", "-H1"),
                          ("3", "1", "-H2")], "R", "C")
    G1, G2, H1, H2 = sp.symbols("G1 G2 H1 H2", positive=True)
    assert sp.simplify(m.transfer - G1 * G2 / (1 + G2 * H1 + G1 * G2 * H2)) == 0


# ----------------------------------------------------------------------------- electronics & digital
def test_rectifier_and_amplifiers():
    assert close(lb.electronics.rectifier(10, "1k", "half").ripple_factor, 1.21136)
    h = lb.electronics.h_amplifier("1.1k", 50, "10k", hre="2.5e-4", hoe="25u")
    assert close(h.A_I, -40) and close(h.R_i, 1000) and close(h.A_V, -400)
    assert lb.electronics.phase_shift_oscillator().required_gain == 29


def test_digital():
    q = lb.electronics.quine_mccluskey([0, 1, 2, 5, 6, 7, 8, 9, 10, 14], 4)
    assert q.minimal_SOP == "B'C' + CD' + A'BD"
    assert lb.electronics.hamming("1011").codeword == "0110011"
    assert lb.electronics.hamming(received="0111011").error_position == 4
    c = lb.electronics.counter_design([0, 1, 3, 7, 6, 4], "JK")
    assert c.inputs["J0"] == "Q2'" and c.inputs["K2"] == "Q1'"


# ----------------------------------------------------------------------------- signals
def test_signals():
    assert lb.signals.energy_power("e^(-2t) u(t)").energy == sp.Rational(1, 4)
    p = lb.signals.system_properties("y(t) = x(2t)")
    assert p.linear and not p.time_invariant and not p.causal
    assert lb.signals.convolve_discrete([1, 2, 3], [1, 1]).y == [1, 3, 5, 3]
    assert lb.signals.dft([1, 2, 3, 4]).X[1] == -2 + 2 * sp.I
    assert lb.signals.crc("1101011011", "10011").remainder == "1110"


def test_information_and_modulation():
    assert lb.signals.entropy(["1/2", "1/4", "1/8", "1/8"]).H == sp.Rational(7, 4)
    assert close(lb.signals.huffman([0.4, 0.2, 0.2, 0.1, 0.1]).L_avg, 2.2)
    assert close(lb.signals.am(0.5, Pc=100).P_total, 112.5)
    assert lb.signals.cellular(SIR_dB=18).N == 7


# ----------------------------------------------------------------------------- electromagnetics
def test_em():
    mc = lb.em.maxwell_check(E="[0, E0 cos(w t - k z), 0]", H="[-H0 cos(w t - k z), 0, 0]")
    cond = mc.conditions[0]
    k = next(v for key, v in cond.items() if key.name == "k")
    names = {q.name: q for q in k.free_symbols}
    assert sp.simplify(k ** 2 - names["epsilon"] * names["mu"] * names["w"] ** 2) == 0
    assert close(lb.em.plane_wave("1 MHz", sigma=5.8e7).skin_depth, 6.6086e-5)
    tl = lb.em.transmission_line(50, "100+50j", length="0.125λ", wavelength=1)
    assert close(tl.VSWR, 2.618) and abs(complex(tl.Z_in) - (50 - 50j)) < 1e-6
    assert lb.em.waveguide(0.02286, 0.01016, f="10G").dominant == "TE10"


# ----------------------------------------------------------------------------- power
def test_power_systems():
    ed = lb.power.economic_dispatch(["0.004P^2 + 5.3P + 500", "0.006P^2 + 5.5P + 400", "0.009P^2 + 5.8P + 200"], 800)
    assert close(ed.lambda_, 8.5)
    ea = lb.power.equal_area(1, 2, 0, 2, H=5, f=50)
    assert close(ea.delta_cr_deg, 79.56)
    assert close(lb.power.string_efficiency(3, 0.1).string_efficiency_percent, 86.77)
    assert close(lb.power.controlled_rectifier(325, 30, "3ph_full", "RL").V_dc_value, 465.53)
    Y = lb.power.ybus([(1, 2, "0.02+0.04j", 0), (1, 3, "0.01+0.03j", 0), (2, 3, "0.0125+0.025j", 0)]).Y
    nr = lb.power.load_flow(Y, [{"type": "slack", "V": 1.05}, {"type": "PQ", "P": -2.566, "Q": -1.102},
                                {"type": "PQ", "P": -1.386, "Q": -0.452}])
    gs = lb.power.load_flow(Y, [{"type": "slack", "V": 1.05}, {"type": "PQ", "P": -2.566, "Q": -1.102},
                                {"type": "PQ", "P": -1.386, "Q": -0.452}], method="gauss")
    assert close(nr.losses, gs.losses, 1e-4)


def test_machines():
    assert close(lb.power.dc_emf(4, "21 mWb", 728, 1800, 2).E, 917.28)
    sp_ = lb.power.salient_pole(1, 1, 0.8, 1.0, 0.6)
    assert close(sp_.delta_deg, 19.44) and close(sp_.E0, 1.775)
    assert close(lb.power.inverter_harmonics("square", 100, 11).THD_percent, 48.34)


# ----------------------------------------------------------------------------- mechanics
def test_beams():
    b = lb.mechanics.Beam(6, supports=("pin", 0, "roller", 6))
    b.point(10, 2)
    b.udl(4, 0, 6)
    r = b.solve()
    assert r.R_a == sp.Rational(56, 3) and r.R_b == sp.Rational(46, 3)
    c = lb.mechanics.Beam(4, supports=("fixed",)).point(5, 4)
    rc = c.solve()
    assert rc.M_fixed == -20 and sp.simplify(rc.deflection.subs(lb.mechanics.x, 4) + sp.Rational(320, 3) / sp.Symbol("EI", positive=True)) == 0


def test_truss_and_vibrations():
    tr = lb.mechanics.truss({"A": (0, 0), "B": (4, 0), "C": (2, 3)}, [("A", "B"), ("A", "C"), ("B", "C")],
                            {"A": "pin", "B": "roller_y"}, {"C": (0, -10)})
    assert close(tr.members[0][1], 3.33333)
    s = lb.mechanics.sdof(1, 100, 4, x0=0.1, solve=False)
    assert s.zeta == sp.Rational(1, 5)
    assert lb.mechanics.two_dof(1, 1, 1, 1, 1).modes[1][0] == sp.sqrt(3)
    assert close(lb.mechanics.mohr(80, -40, 30).tau_max, 67.082)


# ----------------------------------------------------------------------------- thermal / civil / chemical
def test_thermo_fluids():
    assert close(lb.thermal.air_cycle("otto", r=8).efficiency, 0.5647)
    assert close(lb.thermal.lmtd(150, 90, 30, 70).LMTD, 69.52)
    assert close(lb.thermal.friction_factor(1e5, 0.0002).f, 0.0190, 1e-2)
    bp = lb.thermal.buckingham_pi(["F", "rho", "V", "D", "mu"], [[1, 1, -2], [1, -3, 0], [0, 1, -1], [0, 1, 0], [1, -1, -1]])
    assert bp.count == 2


def test_civil():
    acts = {"A": (3, []), "B": (5, ["A"]), "C": (2, ["A"]), "D": (4, ["C"]), "E": (3, ["B", "D"])}
    assert lb.civil.cpm(acts).project_duration == 12
    assert close(lb.civil.earth_pressure(6, 18, 30).thrust, 108)
    assert close(lb.civil.hydraulic_jump(0.3, 6).y2, 1.3414)


def test_chemical():
    mt = lb.chemical.mccabe_thiele(2.5, 0.5, 0.95, 0.05, R_ratio=2)
    assert close(mt.R_min, 1.1)
    assert lb.chemical.reactor("cstr", k=0.5, order=1, X=0.8).tau == 8
    assert lb.chemical.series_reactions(1, "1/2").t_max == sp.log(4)
    mb = lb.chemical.material_balance(["F = D + W", "0.4 F = 0.95 D + 0.05 W", "F = 100"], "F D W")
    assert sp.Rational(350, 9) in mb.solution.values()


# ----------------------------------------------------------------------------- chemistry & biology
def test_chemistry():
    h = lb.chemistry.huckel("butadiene")
    assert close(h.delocalisation_beta, 0.4721)
    assert lb.chemistry.reduce_representation("Td", None, atoms_unmoved=[5, 2, 1, 1, 3]).total_vibrational_modes == 9
    assert lb.chemistry.cfse(metal="Fe", oxidation=2, spin="low").unpaired == 0
    assert close(lb.chemistry.cell(0.34, -0.76, 2).E0, 1.10)


def test_biology():
    assert lb.biology.punnett("AaBb", "AaBb").phenotype_ratio == "9:3:3:1"
    hw = lb.biology.hardy_weinberg(q2=0.0001)
    assert close(hw.carriers, 0.0198)
    lk = lb.biology.linkage(None, three_point={"ABC": 390, "abc": 380, "ABc": 60, "abC": 55, "Abc": 40, "aBC": 45,
                                               "AbC": 15, "aBc": 15})
    assert lk.middle_gene_index == 1 and close(lk.distance_1, 11.5)
    assert lb.biology.growth("logistic", r="1/2", K=1000, N0=10).matches_ode_solution


# ----------------------------------------------------------------------------- physics
def test_quantum():
    assert lb.quantum.commutator("x", "p").operator == sp.I * sp.Symbol("hbar", positive=True)
    ho = lb.quantum.harmonic_oscillator(1)
    assert sp.simplify(ho.dxdp - sp.Rational(3, 2) * sp.Symbol("hbar", positive=True)) == 0
    v = lb.quantum.variational("e^(-a x^2)", "m w^2 x^2/2")
    assert sp.simplify(v.E_min - sp.Symbol("hbar", positive=True) * sp.Symbol("w", positive=True) / 2) == 0
    assert lb.quantum.density_matrix([1 / 2 ** 0.5, 0, 0, 1 / 2 ** 0.5]).entanglement_entropy == 1


def test_classical_statmech_solid():
    vdw = lb.statmech.van_der_waals()
    assert vdw.Z_c == sp.Rational(3, 8)
    assert lb.classical.hamiltonian("m/2 (x'^2) - k x^2/2", "x").H.has(sp.Symbol("p_x"))
    assert lb.solidstate.crystal("fcc").APF == sp.sqrt(2) * sp.pi / 6
    assert lb.atomic.term_symbols("d6").ground == "5D4"


def test_relativity_and_mathphys():
    assert lb.relativity.schwarzschild(check=True).einstein_is_zero
    assert lb.relativity.velocity_addition(0.5, 0.5).w == sp.Rational(4, 5)
    assert lb.mathphys.special("hermite", 3).recurrence_holds
    pp = lb.mathphys.phase_plane("x(3 - x - 2y)", "y(2 - x - y)")
    assert any(r[2] == "saddle (unstable)" for r in pp.equilibria)


# ----------------------------------------------------------------------------- earth & computing
def test_earth_and_computing():
    assert close(lb.earth.sp_distance(10, 6, 3.5).distance, 84)
    assert close(lb.earth.isochron([(0.5, 0.7105), (1.0, 0.7176), (2.0, 0.7318), (3.0, 0.7460)], half_life="48.8e9").age, 9.927e8)
    assert lb.computing.master_theorem(2, 2, "n").case == 2
    assert lb.computing.loop_count("1", [("i", 1, "n"), ("j", 1, "i")]).count == lb.computing.n * (lb.computing.n + 1) / 2
    assert lb.computing.pagerank([[0, 1, 1], [0, 0, 1], [1, 0, 0]]).exact[2] == sp.Rational(703, 1769)


def test_plots_run(tmp_path):
    import matplotlib
    matplotlib.use("Agg")
    lb.control.TF("10/(s(s+2)(s+5))").bode(show=False, save=tmp_path / "b.png")
    lb.mechanics.Beam(4).point(1, 2).plot(show=False, save=tmp_path / "beam.png")
    assert (tmp_path / "b.png").exists() and (tmp_path / "beam.png").exists()


@pytest.mark.parametrize("F, exact", [
    # 1/((s + a)^2 + w^2)^2  ->  e^(-at) (sin wt - wt cos wt)/(2 w^3)
    ("1/(s^2 + 7s/10 + 33/10)^2", lambda t, a=.35, w=math.sqrt(3.3 - .35 ** 2):
        math.exp(-a * t) * (math.sin(w * t) - w * t * math.cos(w * t)) / (2 * w ** 3)),
    # s/(s^2 + w^2)^2  ->  t sin(wt)/(2w)
    ("s/(s^2 + 2/7)^2", lambda t, w=math.sqrt(2 / 7): t * math.sin(w * t) / (2 * w)),
    # 1/(s^2 + w^2)^3  ->  ((3 - w^2 t^2) sin wt - 3wt cos wt)/(8 w^5)
    ("3/(3s^2 + 1)^3", lambda t, w=math.sqrt(1 / 3):
        ((3 - (w * t) ** 2) * math.sin(w * t) - 3 * w * t * math.cos(w * t)) / (8 * w ** 5) / 9),
    ("exp(-2s)/(s^2 + 1/3)^2", lambda t, w=math.sqrt(1 / 3): 0 if t < 2 else
        (math.sin(w * (t - 2)) - w * (t - 2) * math.cos(w * (t - 2))) / (2 * w ** 3)),
])
def test_inverse_laplace_repeated_complex_poles_with_fractions(F, exact):
    """SymPy's own transform is on the wrong branch here once wt passes pi, without a warning."""
    f = lb.transforms.inverse_laplace(F)
    assert not f.has(sp.I)
    var = next(x for x in f.free_symbols if x.name == "t")
    for at in (0.7, 1.9, 3.1, 6.4, 17.3):
        assert abs(complex(f.subs(var, at)) - exact(at)) < 1e-9 * max(1, abs(exact(at)))
