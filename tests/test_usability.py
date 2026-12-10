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
