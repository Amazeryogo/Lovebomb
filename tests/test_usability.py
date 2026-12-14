"""Units, errors, readable results, formulas, astro and the merged namespace. Run: pytest -q"""
import math
import re
from pathlib import Path

import pytest

import lovebomb as lb


def close(a, b, rel=1e-3):
    return math.isclose(float(a), float(b), rel_tol=rel)


# ---------------------------------------------------------------- one package
def test_single_package_namespace():
    assert "parse" in dir(lb) and "linalg" in dir(lb) and "circuits" in dir(lb) and "astro" in dir(lb)
    assert "INK" not in dir(lb) and "Circuit" not in dir(lb)          # internals stay internal
    assert lb.complex is lb.complex_analysis
    with pytest.raises(AttributeError, match="lb.find"):
        lb.Circuit


def test_no_function_defined_twice():
    """Two top-level defs with one name silently replace each other in the shared module namespace."""
    for f in ("_engineering.py", "_maths.py"):
        src = (Path(lb.__file__).parent / f).read_text()
        names = re.findall(r"^(?:def|class) (\w+)", src, re.M)
        dupes = sorted({n for n in names if names.count(n) > 1})
        assert not dupes, f"{f}: defined more than once: {dupes}"


def test_find():
    assert "thermal.fin" in repr(lb.find("fin"))
    assert "astro.escape_velocity" in repr(lb.find("escape velocity"))
    assert "nothing matches" in lb.find("zzzzqq")


# ---------------------------------------------------------------- errors
def test_friendly_call_errors():
    with pytest.raises(lb.InputError, match="needs Df"):
        lb.civil.bearing_capacity(10, 18, 30, 2)
    with pytest.raises(lb.InputError, match="Did you mean 'shape'"):
        lb.civil.bearing_capacity(10, 18, 30, 2, 1, shap="strip")
    with pytest.raises(lb.InputError, match="Did you mean 'strip'"):
        lb.civil.bearing_capacity(10, 18, 30, 2, 1, shape="strp")
    with pytest.raises(lb.InputError, match="'cantilever', 'fixed', 'fixed_pinned', 'pinned'"):
        lb.mechanics.euler_buckling(200e9, 8e-6, 3, "fixd")
    with pytest.raises(AttributeError, match="Did you mean 'Circuit'"):
        lb.circuits.Circut
    with pytest.raises(AttributeError, match="Did you mean 'R_a'"):
        lb.mechanics.Beam(6).point(10, 2).solve().Ra
    with pytest.raises(AttributeError, match="Did you mean 'thevenin'"):
        lb.circuits.Circuit("V1 1 0 1\nR1 1 0 1").thevnin


def test_parse_errors_point_at_the_problem():
    with pytest.raises(lb.ParseError, match="never closed"):
        lb.control.TF("10/(s(s+2)(s+5)")
    with pytest.raises(lb.ParseError, match="two operators in a row"):
        lb.parse("f(x) = x^^2")
    with pytest.raises(lb.ParseError, match="ends with '\\+'"):
        lb.parse("f(x) = x +")


def test_netlist_validation():
    C = lb.circuits.Circuit
    with pytest.raises(lb.InputError, match="R1 needs a value"):
        C("V1 1 0 10\nR1 1 2\nR2 2 0 1k")
    with pytest.raises(lb.InputError, match="not connected to ground"):
        C("V1 1 0 10\nR1 2 3 1k")
    with pytest.raises(lb.InputError, match="no ground node"):
        C("V1 1 2 10\nR1 1 2 1k")
    with pytest.raises(lb.InputError, match="first letter sets the type"):
        C("V1 1 0 10\nX1 1 0 1k")
    with pytest.raises(lb.InputError, match="SPICE"):
        C("V1 1 0 10\nR1 1 0 1M")
    r = C("V1 1 0 10\nR1 1 2 4.7K\nR2 2 0 4.7k").dc()                 # 4.7K is kilo in a netlist
    assert r.V("2") == 5 and r["V(2)"] == 5 and close(r["I(R1)"], 10 / 9400)
    assert close(r.nodes["2"].V, 5) and r.elements["R1"].element == "R1"
    with pytest.raises(KeyError, match="the nodes are 1, 2"):
        r.v("9")


def test_beam_validation_and_readable_diagrams():
    with pytest.raises(lb.InputError, match="off the beam"):
        lb.mechanics.Beam(6).point(10, 8)
    with pytest.raises(lb.InputError, match="right of the start"):
        lb.mechanics.Beam(6).udl(4, 4, 2)
    with pytest.raises(lb.InputError, match="positive length"):
        lb.mechanics.Beam(0)
    r = lb.mechanics.Beam("6 m").point("10 kN", at="2 m").udl("4 kN/m").solve()
    assert close(r.R_a, 56000 / 3) and close(r.M(3), 28000) and close(r.V(1), 44000 / 3)
    assert "0 < x < 2" in repr(r.M) and "δ" not in repr(r)


def test_unit_suffixed_parameters_convert():
    a = lb.earth.saturation_vapour_pressure(T_C="300 K").e_s_Pa
    b = lb.earth.saturation_vapour_pressure(T_C=26.85).e_s_Pa
    assert close(a, b, 1e-9)
    with pytest.raises(lb.UnitError, match="temperature"):
        lb.earth.saturation_vapour_pressure(T_C="5 m")


# ---------------------------------------------------------------- display
def test_numbers_print_as_decimals_with_exact_alongside():
    r = lb.mechanics.Beam(6).point(10, 2).udl(4).solve()
    assert "R_a: 18.6667  (= 56/3)" in repr(r)
    try:
        lb.display(numbers="exact")
        assert "R_a: 56/3" in repr(r)
        lb.display(numbers="decimal")
        assert "R_a: 18.6667\n" in repr(r)
    finally:
        lb.display(numbers="both")
    with pytest.raises(lb.InputError):
        lb.display(numbers="pretty")


# ---------------------------------------------------------------- formulas
def test_formula_constants_and_units():
    f = lb.formula("E = hc/lambda")
    E = f(lambda_="500 nm")["E"]
    assert close(E, 6.62607015e-34 * 299792458 / 500e-9) and E.unit == "J"
    lam = f(E="2 eV")["λ"]
    assert close(lam, 6.19921e-7) and lam.unit == "m"
    assert str(f.solve_for("lambda")["λ"]) == "c*h/E"
    assert lb.formula("PE = m g h")(m="2 kg", h="10 m")["PE"].unit == "J"      # h passed → a height
    assert lb.formula("v = sqrt(2 g h)")(h="20 m")["v"].unit == "m/s"
    with pytest.raises(lb.InputError, match="lambda_"):
        f(lam="1 m")


def test_formula_file_chains(tmp_path):
    p = tmp_path / "physics.txt"
    p.write_text("# light\nphoton: E = h c / lambda\nplanck: E = h f\n")
    fs = lb.load_formulas(str(p))
    assert [f.name for f in fs] == ["photon", "planck"]
    out = fs(lambda_="500 nm")
    assert close(out["f"], 299792458 / 500e-9) and out["f"].unit == "Hz"
    assert fs["planck"].text == "E = h f"


# ---------------------------------------------------------------- astro
def test_astro_textbook_values():
    A = lb.astro
    assert close(A.kepler(a="1 AU").P_days, 365.25)
    assert close(A.escape_velocity(M="1 M_earth", R="1 R_earth").v_escape_m_s, 11180)
    assert close(A.star(R="1 R_sun", T="5772 K").L_Lsun, 1.0)
    assert close(A.parallax("768.07 mas").d_ly, 4.246)
    assert close(A.compact_object("1 M_sun").r_s_km, 2.953)
    assert close(A.chandrasekhar_limit().M_Msun, 1.434)
    assert close(A.lane_emden(1).xi_1, math.pi, 1e-6) and close(A.lane_emden(3).xi_1, 6.89685, 1e-5)
    assert close(A.hohmann(r1="1 AU", r2="1.524 AU").transfer_time_days, 258.9)
    assert close(A.magnitude(m=0.03, M=0.58).d_pc, 7.76)
    with pytest.raises(lb.InputError, match="exactly two"):
        A.star(L="1 L_sun")
    # classical.kepler is a different function and must not be shadowed by astro.kepler
    assert "e" in lb.classical.kepler.__signature__.parameters


# ---------------------------------------------------------------- quantities
def test_values_keep_their_units_and_arithmetic_is_checked():
    v = lb.value
    assert repr(v("5 mm") + v("2 cm")) == "25 mm"
    assert repr((v("100 m") / v("9.58 s")).to("km/h")) == "37.5783 km/h"
    assert repr(v("2 kg") * v("9.81 m/s^2")) == "19.62 N"
    assert repr(v("1 atm").to("kPa")) == "101.325 kPa"
    assert v("10 mm") / v("2 mm") == 5                       # same units cancel to a plain number
    assert repr(v("25 °C") + v("5 K")) == "30 °C"
    for bad in (lambda: v("5 K") + v("5 mm"), lambda: v("5 mm") + 3, lambda: v("5 mm") < v("2 s"),
                lambda: v("5 mm").to("kg"), lambda: v("25 °C") + v("25 °C")):
        with pytest.raises(lb.UnitError):
            bad()
    assert v("4.7k") == 4700 and not isinstance(v("4.7k"), lb.Quantity)   # shorthand stays a number
    assert v("30°") == 30 and not isinstance(v("30°"), lb.Quantity)        # angles: plain degrees


def test_toolkits_and_formulas_accept_quantities():
    v = lb.value
    r = lb.mechanics.Beam(v("6 m")).point(v("10 kN"), at=v("2 m")).solve()
    assert close(r.R_a, 20000 / 3)
    assert close(lb.astro.kepler(a=v("1 AU")).P_days, 365.25)
    with pytest.raises(lb.UnitError, match="temperature"):
        lb.earth.saturation_vapour_pressure(T_C=v("5 m"))
    E = lb.formula("E = hc/lambda")(lambda_=v("500 nm"))["E"]
    assert isinstance(E, lb.Quantity) and close(E.value_in("eV"), 2.47968)
    with pytest.raises(lb.UnitError, match="an energy"):
        E + v("1 m")


# ---------------------------------------------------------------- composing and plotting several functions
def test_functions_built_from_other_functions():
    lb.forget()
    lb.parse("f(x) = x^2 + 1")
    g = lb.parse("g(x) = f(x)^3")
    assert g(2) == 125 and g.uses == ("f",) and "from f(x)^3, with f(x) = x^2 + 1" in repr(g)
    assert str(lb.parse("k(x) = f(sin x)").expr) == "sin(x)**2 + 1"
    assert str(lb.parse("q(x) = f'(x)^2").expr) == "4*x**2"
    with pytest.warns(UserWarning, match="g, k, q were built from the old f"):
        lb.parse("f(x) = x + 1")
    with pytest.warns(UserWarning, match="Did you mean f"):
        lb.parse("u(x) = F(x)^2")
    lb.forget()


def test_plot_several_functions(tmp_path):
    lb.forget()
    f = lb.parse("f(x) = x^2 + 1")
    g = lb.parse("g(x) = f(x)^3")
    fig, ax = lb.plot(f, g, "sin x", lambda x: 3 * x, x=[-1, 1], show=False)
    assert [l.get_label() for l in ax.get_lines() if not l.get_label().startswith("_")] == ["f(x) = x^2 + 1", "g(x) = (x^2 + 1)^3", "sin x", "<lambda>"]
    fig, ax = lb.plot("A exp(-k t)", t=[0, 5], A=2, k=[0.5, 1, 2], show=False, save=str(tmp_path / "p.png"))
    assert len(ax.get_legend().get_texts()) == 3 and (tmp_path / "p.png").exists()
    with pytest.raises(lb.InputError, match="parameter a"):
        lb.plot("a x^2", x=[0, 1], show=False)
    with pytest.raises(lb.InputError, match="more than one variable"):
        lb.plot(lb.parse("h(x, y) = x + y"), show=False)
    lb.forget()


# ---------------------------------------------------------------- LaTeX and reading documents
@pytest.mark.parametrize("tex, text", [
    (r"E = \frac{hc}{\lambda}", "E = (h c)/lambda"),
    (r"$E = mc^2$", "E = m c^2"),
    (r"\frac{\partial u}{\partial t} = \alpha \frac{\partial^2 u}{\partial x^2}", "u_t = alpha u_xx"),
    (r"\ddot{x} + \omega^2 x = 0", "x'' + omega^2 x = 0"),
    (r"\frac{d^2 y}{dx^2} + 3\frac{dy}{dx} + 2y = \sin x", "d^2y/dx^2 + 3 dy/dx + 2 y = sin(x)"),
    (r"\frac{\mathrm{d}N}{\mathrm{d}t} = -\lambda N", "dN/dt = - lambda N"),
    (r"T_{\mathrm{eff}} = \left(\frac{L}{4\pi R^2 \sigma}\right)^{1/4}", "T_eff = (L/(4 pi R^2 sigma))^(1/4)"),
    (r"\lambda_{\max} T = b", "lambda_max T = b"),
    (r"y = \sin^2 x + \cos^2(x)", "y = sin(x)^2 + cos(x)^2"),
    (r"x = \sqrt[3]{a b}", "x = (a b)^(1/3)"),
    (r"P V = n R T \label{eq:gas}", "P V = n R T"),
])
def test_from_latex(tex, text):
    assert lb.from_latex(tex) == text


def test_latex_goes_straight_into_parse_and_formula():
    lb.forget()
    assert lb.from_latex(r"\begin{align} E &= h f \\ p &= \frac{h}{\lambda} \end{align}") == ["E = h f", "p = h/lambda"]
    sol = lb.parse(r"\frac{d^2 y}{dx^2} + 3\frac{dy}{dx} + 2y = \sin x").solution()
    assert "sin(x)/10" in str(sol)
    assert lb.parse(r"heat: \frac{\partial u}{\partial t} = k \frac{\partial^2 u}{\partial x^2}").name == "heat"
    assert close(lb.formula(r"E = \frac{hc}{\lambda}")(lambda_="500 nm")["E"], 3.97289e-19)
    for bad, why in [(r"\int_0^1 x\,dx", "integrals"), (r"a \leq b", "inequalities"), (r"x = \pm 1", "±")]:
        with pytest.raises(lb.InputError, match=why):
            lb.from_latex(bad)
    lb.forget()


def _page(path, equations, dpi=120):
    """Draw a textbook-like page: paragraphs, then centred numbered equations between them."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(8.27, 11.69))
    line = "The energy of a photon is proportional to its frequency, as Planck found for black-body light"
    y = 0.93
    for tex, num in equations:
        for _ in range(3):
            fig.text(0.1, y, line, fontsize=11)
            y -= 0.022
        y -= 0.02
        fig.text(0.5, y, tex, fontsize=13, ha="center", va="center")
        fig.text(0.9, y, f"({num})", fontsize=11, ha="right", va="center")
        y -= 0.045
    for _ in range(3):
        fig.text(0.1, y, line, fontsize=11)
        y -= 0.022
    fig.savefig(path, dpi=dpi)
    plt.close(fig)


def _reader(answers):
    """Stands in for pix2tex: returns the answers in the order pictures are read
    (each equation, then its number if it has one)."""
    it = iter(answers)
    return lambda img: next(it)


def test_find_equations_on_a_page(tmp_path):
    from PIL import Image
    from lovebomb._ocr import find_equations
    path = tmp_path / "page.png"
    _page(path, [(r"$E = h\nu$", "2.1"), (r"$E = \dfrac{hc}{\lambda}$", "2.2"),
                 (r"$\dfrac{d^2 y}{dx^2} + \omega^2 y = 0$", "2.3")])
    found = find_equations(Image.open(path), layout="page")
    assert len(found) == 3 and all(num is not None for _, num in found)        # paragraphs skipped, numbers split off
    assert found[1][0][3] - found[1][0][1] > 1.8 * (found[0][0][3] - found[0][0][1])   # the fraction stays whole


def test_read_equations_from_a_page(tmp_path):
    path = tmp_path / "page.png"
    _page(path, [(r"$E = h\nu$", "2.1"), (r"$E = \dfrac{hc}{\lambda}$", "2.2"), (r"$x + y$", "2.3")])
    eqs = lb.read_equations(str(path), layout="page",
                            recognizer=_reader([r"E = h \nu", "(2.1)", r"E = \frac{h c}{\lambda} \, .", r"(2.2)", r"x + y", "(2.3)"]))
    assert [e.label for e in eqs] == ["2.1", "2.2"]                 # 'x + y' isn't an equation: dropped
    assert eqs["2.2"].text == "E = (h c)/lambda" and eqs["2.2"].show().width > 30
    assert close(eqs["2.2"].formula()(lambda_="500 nm")["E"], 3.97289e-19)
    fs = lb.load_formulas(eqs.save(str(tmp_path / "eqs.txt")))
    assert [f.name for f in fs] == ["eq_2_1", "eq_2_2"]
    with pytest.raises(KeyError, match="the labels are 2.1, 2.2"):
        eqs["9"]


def test_read_equations_lines_and_checks(tmp_path):
    from PIL import Image
    img = Image.new("RGB", (400, 200), "white")
    from PIL import ImageDraw
    d = ImageDraw.Draw(img)
    d.text((20, 30), "F = m a", fill="black")
    d.text((20, 110), "p = m v", fill="black")
    eqs = lb.read_equations(img, layout="lines", recognizer=_reader([r"F = m a \qquad (3)", r"\int f = 1"]))
    assert eqs[0].label == "3" and eqs[0].text == "F = m a"
    assert eqs[1].text is None and "integrals" in eqs[1].problem and "✗" in repr(eqs)
    with pytest.raises(lb.InputError, match="no file"):
        lb.read_equations(str(tmp_path / "missing.pdf"), recognizer=_reader([]))
    (tmp_path / "a.docx").write_bytes(b"x")
    with pytest.raises(lb.InputError, match="can read"):
        lb.read_equations(str(tmp_path / "a.docx"), recognizer=_reader([]))


def test_read_equations_with_pix2tex(tmp_path):
    """The real reader end to end, on a PDF drawn here. Skipped unless lovebomb[ocr] is installed."""
    pytest.importorskip("pix2tex")
    pytest.importorskip("pypdfium2")
    import warnings
    eqs_in = [(r"$E = h\nu$", "2.1"), (r"$E = \dfrac{hc}{\lambda}$", "2.2"),
              (r"$\dfrac{d^2 y}{dx^2} + \omega^2 y = 0$", "2.3"), (r"$F = G\,\dfrac{m_1 m_2}{r^2}$", "2.4"),
              (r"$\dfrac{\partial u}{\partial t} = \alpha\,\dfrac{\partial^2 u}{\partial x^2}$", "2.5")]
    pdf = tmp_path / "doc.pdf"
    import matplotlib.pyplot as plt
    _page(pdf, eqs_in)          # savefig picks PDF from the suffix
    plt.close("all")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        eqs = lb.read_equations(str(pdf))
    assert [e.label for e in eqs] == ["2.1", "2.2", "2.3", "2.4", "2.5"]
    texts = [e.text for e in eqs]
    # pix2tex sometimes misreads a letter's case, so require most, not all, to be exact
    expected = ["E = h nu", "E = (h c)/lambda", "d^2y/dx^2 + omega^2 y = 0", "F = G (m_1 m_2)/(r^2)", "u_t = alpha u_xx"]
    assert sum(t == e for t, e in zip(texts, expected)) >= 4, texts
    assert type(eqs["2.3"].parse()).__name__ == "ODE"
