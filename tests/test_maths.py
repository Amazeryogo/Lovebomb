"""Known textbook answers, one or more per syllabus area. Run: pytest -q"""
import math

import matplotlib
import numpy as np
import pytest
import sympy as sp

matplotlib.use("Agg")

import lovebomb as lb

x, y, t = sp.symbols("x y t")


def same(a, b):
    return sp.simplify(sp.sympify(a) - sp.sympify(b)) == 0


# ------------------------------------------------------------------ core
def test_function_parsing_and_eval():
    f = lb.parse("f(x,y,z) = xy + 6zx + xy")
    assert str(f) == "f(x, y, z) = 2*x*y + 6*x*z"
    assert f(1, 2, 3) == 22.0
    assert same(f.diff("x").expr, "2*y + 6*z".replace("y", "y"))


@pytest.mark.parametrize("text,expected", [
    ("g(u, v) = sin u cos v", "sin(u)*cos(v)"),
    ("g(x) = 3x^2 + 2sinx - e^x", "3*x**2 - exp(x) + 2*sin(x)"),
    ("g(x) = sin 2x", "sin(2*x)"),
    ("g(x) = |x| + 2(x+1)", "2*x + Abs(x) + 2"),
])
def test_textbook_notation(text, expected):
    assert str(lb.parse(text).expr) == expected


def test_ode_solution_and_ics():
    ode = lb.parse("y'' + 3y' + 2y = sin(x)")
    s = ode.solution(ics="y(0)=0, y'(0)=1")
    X = s.vars[0]
    assert same(s.expr, sp.sin(X) / 10 - 3 * sp.cos(X) / 10 + sp.Rational(3, 2) * sp.exp(-X) - sp.Rational(6, 5) * sp.exp(-2 * X))


def test_legendre_linear_ode():
    o = lb.parse("(2x+3)^2 y'' - 2(2x+3) y' - 12 y = 6x")
    assert "Legendre linear" in o.types
    sol = o.solution()
    X = sol.vars[0]
    lhs = (2 * X + 3) ** 2 * sp.diff(sol.expr, X, 2) - 2 * (2 * X + 3) * sp.diff(sol.expr, X) - 12 * sol.expr
    assert sp.simplify(lhs - 6 * X) == 0


def test_pde_separation_and_type():
    heat = lb.parse("u_t = k u_xx")
    assert heat.type == "parabolic"
    assert lb.parse("u_tt = c^2 u_xx").type == "hyperbolic"
    assert lb.parse("u_xx + u_yy = 0").type == "elliptic"
    assert "lamda" in str(heat.solution().expr)


def test_heat_numeric_matches_exact():
    xg, tg, U = lb.parse("u_t = k u_xx").solve_numeric("sin(pi x)", x=(0, 1), t=(0, 0.5), k=0.1)
    exact = np.exp(-0.1 * np.pi**2 * 0.5) * np.sin(np.pi * xg)
    assert np.abs(U[-1] - exact).max() < 1e-3


def test_system_and_load(tmp_path):
    s = lb.system("x' = 3x + 4y", "y' = -4x + 3y")
    sols = s.solution(ics="x(0)=1, y(0)=0")
    T = sols[0].vars[0]
    assert same(sols[0].expr, sp.exp(3 * T) * sp.cos(4 * T))
    p = tmp_path / "eq.txt"
    p.write_text("# c\nf(x) = x^2\n\nheat: u_t = k u_xx\n")
    objs = lb.load(p)
    assert [type(o).__name__ for o in objs] == ["Fn", "PDE"]


# ------------------------------------------------------------------ linear algebra
def test_linalg():
    la = lb.linalg
    assert la.echelon("1 2 3; 2 4 7; 3 6 10").rank == 2
    r = la.solve_system(["x + y + z = 6", "x - y + 2z = 5", "3x + y + z = 8"])
    assert {k.name: v for k, v in r.solution.items()} == {"x": 1, "y": 2, "z": 3}
    assert la.eigen("8 -6 2; -6 7 -4; 2 -4 3").eigenvalues == [0, 3, 15]
    assert la.quadratic_form("3x^2 + 5y^2 + 3z^2 - 2yz + 2zx - 2xy").nature == "positive definite"
    assert la.cayley_hamilton("2 -1 1; -1 2 -1; 1 -1 2").verified
    nf = la.normal_form("1 2 3 4; 2 1 4 3; 3 0 5 -10")
    assert nf.rank == 3


# ------------------------------------------------------------------ calculus
def test_calculus():
    c = lb.calculus
    assert c.rolle("x^2 - 5x + 6", 2, 3).c == [sp.Rational(5, 2)]
    assert same(c.curvature(implicit="x^3 + y^3 - 3a x y", at=("3a/2", "3a/2")).radius, 3 * sp.sqrt(2) * sp.Symbol("a", positive=True) / 16)
    assert c.extrema("x^3 + y^3 - 3x - 12y + 20").points[0].nature in ("maximum", "minimum", "saddle point")
    assert c.change_order("x y", ("y", "x^2", "2 - x"), ("x", 0, 1)).agree
    assert c.integral("x y", ("y", 0, "x"), ("x", 0, 1)) == sp.Rational(1, 8)
    assert same(c.change_variables("e^(-(x^2+y^2))", ("r", 0, "oo"), ("theta", 0, "pi/2")).value, sp.pi / 4)


# ------------------------------------------------------------------ transforms
def test_transforms():
    T = lb.transforms
    assert str(T.laplace("t^2 e^(-3t)")) == "2/(s + 3)**3"
    r = T.solve_laplace("y'' + 4y' + 3y = e^(-t)", "y(0)=1, y'(0)=1")
    tt = sp.Symbol("t", positive=True)
    assert same(r.solution.rhs, sp.Rational(7, 4) * sp.exp(-tt) + tt * sp.exp(-tt) / 2 - sp.Rational(3, 4) * sp.exp(-3 * tt))
    fs = T.fourier_series("x^2")
    n = sp.Symbol("n", integer=True, positive=True)
    assert same(fs.a0, 2 * sp.pi**2 / 3) and same(fs.an, 4 * (-1) ** n / n**2)
    assert "cos(a)" in str(T.z_transform("cos(a n)"))
    assert T.inverse_z("z/((z-1)(z-2))").f_n == 2 ** sp.Symbol("n", integer=True, positive=True) - 1


# ------------------------------------------------------------------ vector calculus, complex
def test_vector():
    V = lb.vector
    assert V.green("x y + y^2", "x^2", [("y", "x^2", "x"), ("x", 0, 1)]).verified
    assert V.gauss("[4x z, -y^2, y z]", ("box", (0, 1), (0, 1), (0, 1))).surface_integral == sp.Rational(3, 2)
    assert V.stokes("[y, z, x]", "[sin u cos v, sin u sin v, cos u]", (0, "pi/2"), (0, "2pi"),
                    [("[cos t, sin t, 0]", (0, "2pi"))]).verified


def test_complex():
    C = lb.complex
    assert C.cauchy_riemann("z^3").cr_satisfied
    assert same(C.real_integral("1/(5 + 4cos theta)", "trig").value, 2 * sp.pi / 3)
    assert same(C.real_integral("cos(x)/(x^2+1)").value, sp.pi / sp.E)
    assert C.residue_integral("(4 - 3z)/(z(z-1)(z-2))", 0, "3/2").value == 2 * sp.pi * sp.I


# ------------------------------------------------------------------ PDE tools, numerical
def test_pde_tools():
    P = lb.pde_tools
    assert "a**2*r" in str(P.form_pde("z = f(x + a y) + g(x - a y)").pde)
    ints = P.lagrange("y - z", "z - x", "x - y").integrals
    assert len(ints) == 2
    assert P.charpit("z = p x + q y + p q").form.startswith("IV")


def test_numerical():
    N = lb.numerical
    assert abs(N.newton_raphson("x^3 - 2x - 5", 2).root - 2.0945514815) < 1e-9
    assert abs(N.newton_forward([1891, 1901, 1911, 1921, 1931], [46, 66, 81, 93, 101], at=1895).value_float - 54.8528) < 1e-4
    assert abs(N.simpson_13("1/(1+x^2)", 0, 1, 6).value - math.pi / 4) < 1e-5
    assert abs(N.milne("x - y^2", 0, 0, 0.2, 1, start=[0, 0.02, 0.0795, 0.1762]).y - 0.3046) < 1e-3


# ------------------------------------------------------------------ probability, statistics, markov
def test_probability_stats():
    P, S = lb.probability, lb.stats
    assert P.bayes([0.3, 0.45, 0.25], [0.03, 0.02, 0.01]).posteriors["A1"] == sp.Rational(18, 41)
    assert P.joint_continuous("k(x + y)", (0, 1), (0, 1)).correlation == sp.Rational(-1, 11)
    assert abs(S.z_test(mean=48, mu0=50, sigma=5, n=36).statistic + 2.4) < 1e-12
    mc = lb.markov.MarkovChain("0 2/3 1/3; 1/2 0 1/2; 1/2 1/2 0")
    assert list(mc.steady_state().values()) == [sp.Rational(1, 3), sp.Rational(10, 27), sp.Rational(8, 27)]
    assert lb.markov.mm1(4, 6).Ls == 2


# ------------------------------------------------------------------ discrete, graphs, algebra, NT, LP
def test_discrete_and_friends():
    D = lb.discrete
    assert D.classify("(p -> q) <-> (~q -> ~p)") == "tautology"
    assert D.Poset([1, 2, 3, 4, 6, 12], "divides").is_lattice()
    assert D.solve_recurrence("a(n) = 5a(n-1) - 6a(n-2)", "a(0)=1, a(1)=0").solution.rhs.subs(sp.Symbol("n"), 3) is not None
    g = lb.graphs.Graph("A-B:4, A-C:1, B-C:2, B-D:5, C-D:8, D-E:3, C-E:9")
    assert g.mst().total_weight == 11
    assert lb.algebra.symmetric_group(3).kind() == "group"
    assert lb.algebra.Zn_ring(7).check().kind == "field"
    k = lb.numbertheory.rsa_keygen(61, 53, 17)
    assert k.d == 2753 and lb.numbertheory.rsa_encrypt(65, 17, 3233) == 2790
    lp = lb.optimize.simplex("3x + 5y", ["x <= 4", "2y <= 12", "3x + 2y <= 18"])
    assert lp.optimum == 36


def test_advanced():
    A = lb.advanced
    assert same(A.euler_lagrange("sqrt(1 + y'^2)", bcs="y(0)=0, y(1)=1").extremal.expr, sp.Symbol("x"))
    s = A.metric_from_embedding(["a sin(theta) cos(phi)", "a sin(theta) sin(phi)", "a cos(theta)"], "theta phi")
    assert same(s.ricci_scalar(), 2 / sp.Symbol("a", positive=True) ** 2)
    assert A.fem_1d(elements=4).nodal_values[2] == sp.Rational(1, 8)
    ev = A.sturm_liouville(modes=3).eigenvalues
    assert all(abs(a - b) < 1e-3 for a, b in zip(ev, [1, 4, 9]))


def test_save_load_round_trip(tmp_path):
    f = lb.parse("f(x,y,z) = xy + 6zx + xy")
    g = lb.parse("g(x) = x^3 sin x")
    objs = [f, f.diff("x"), g.diff(), g.diff(n=2), g.integrate(),
            lb.parse("osc: y''(t) + w^2 y(t) = 0"), lb.parse("heat: u_t = k u_xx"),
            lb.parse("circle: x^2 + y^2 = 4")]
    p = tmp_path / "mine.txt"
    lb.save(objs, p)
    f.diff("z").save(p)
    back = lb.load(p)
    assert [str(o) for o in back] == [str(o) for o in objs + [f.diff("z")]]
    assert [type(o) for o in back] == [type(o) for o in objs + [f.diff("z")]]
    assert back[1](1, 2, 3) == 22.0


def test_references_to_defined_functions(tmp_path):
    env = {}
    f = lb.parse("f(x,y,z) = xy + 6zx + xy", env=env)
    g = lb.parse("g(x) = x^3 sin x", env=env)
    X = g.vars[0]
    assert str(lb.parse("g'", env=env)) == str(g.diff())
    assert str(lb.parse("g''", env=env)) == str(g.diff(n=2))
    assert str(lb.parse("dg/dx", env=env)) == str(g.diff())
    assert str(lb.parse("f_x", env=env)) == str(f.diff("x"))
    assert lb.parse("f_xy", env=env).expr == 2
    assert lb.parse("df/dz", env=env).expr == 6 * f.vars[0]
    h = lb.parse("h(x) = g'(x) + 2 g(x)", env=env)
    assert sp.simplify(h.expr - (sp.diff(g.expr, X) + 2 * g.expr)) == 0
    assert lb.parse("f(1,2,3)", env=env).expr == 22
    assert lb.parse("q(t) = f(t, t^2, 1)", env=env).name == "q"
    assert "g_x" in env and "h" in env and "expr" not in env
    with pytest.raises(lb.ParseError):
        lb.parse("f'", env=env)
    assert type(lb.parse("g'' + g = 0", env=env)).__name__ == "ODE"   # equations stay ODEs
    p = tmp_path / "chain.txt"
    p.write_text("u(x) = x^4\nup = u'\nupp = u''\n")
    env2 = {}
    objs = lb.load(p, env=env2)
    assert str(objs[2].expr) == "12*x**2"


def test_eigen_single_nonzero_component():
    r = lb.linalg.eigen("2 0; 0 3")
    assert r.eigenvalues == [2, 3]
    assert r.eigenvectors[2] == [[1, 0]] and r.eigenvectors[3] == [[0, 1]]


def test_single_file_namespaces():
    import lovebomb.linalg as L
    from lovebomb.complex import residues
    assert L.eigen is lb.linalg.eigen and lb.complex is lb.complex_analysis
    assert complex(1, 2) == 1 + 2j          # the builtin isn't shadowed
    assert callable(residues)


def test_plot_positional_ranges():
    import matplotlib.pyplot as plt
    f = lb.parse("f(x,y,z) = xy + 6zx + xy", env={})
    fig, ax = f.plot([-2, 2], [0, 3], 1, show=False)              # x range, y range, z fixed
    assert ax.get_xlim()[0] <= -2 and ax.get_xlim()[1] >= 2
    f.plot(None, [0, 3], z=2, show=False)                          # None = default range
    with pytest.raises(TypeError):
        f.plot([0, 1, 2], show=False)                              # not [start, end]
    with pytest.raises(TypeError):
        f.plot([0, 1], x=[0, 2], show=False)                       # given twice
    g = lb.parse("g(x) = x^3 sin x", env={})
    fig, ax = g.plot([0, 4], show=False)
    assert abs(ax.get_lines()[0].get_xdata()[-1] - 4) < 1e-12
    ode = lb.parse("y'' + y = 0")
    fig, ax = ode.plot("y(0)=1, y'(0)=0", [0, 7], show=False)
    assert abs(ax.get_lines()[0].get_xdata()[-1] - 7) < 1e-9
    heat = lb.parse("u_t = k u_xx")
    heat.plot("sin(pi x)", [0, 1], [0, 0.2], k=0.1, nx=31, nt=21, show=False)
    heat.plot(ic="sin(pi x)", x=[0, 1], t=[0, 0.2], k=0.1, nx=31, nt=21, show=False)   # old style
    lb.parse("circle: x^2 + y^2 = 4").plot([-3, 3], [-3, 3], show=False)
    lb.system("x' = y", "y' = -x").plot("x(0)=1, y(0)=0", [0, 5], show=False)
    plt.close("all")


def test_registry_does_not_hijack_differential_equations():
    env = {}
    lb.parse("k(x) = sin x", env=env)                 # a function that happens to be called k
    heat = lb.parse("heat: u_t = k u_xx", env=env)
    assert type(heat).__name__ == "PDE" and heat.name == "heat"
    assert type(lb.parse("u_t = k u_xx", env=env)).__name__ == "PDE"
    lb.parse("g(x) = x^2", env=env)
    assert str(lb.parse("w = g' + k", env=env).expr) == "2*x + sin(x)"   # references still work


def test_capital_E_is_a_parameter_and_e_round_trips(tmp_path):
    rl = lb.parse("L di/dt + R i = E", func="i")
    sol = rl.solution(ics="i(0)=0")
    assert {p.name for p in sol.params} == {"E", "L", "R"}
    f = lb.parse("f(x) = e x + E", env={})
    assert {p.name for p in f.params} == {"E"} and str(f) == "f(x) = E + e*x"
    p = tmp_path / "e.txt"
    lb.save([f], p)
    assert str(lb.load(p, env={})[0].expr) == str(f.expr)


def test_system_with_parameters_cases():
    r = lb.linalg.solve_system(["x + y + z = 6", "x + 2y + 3z = 10", "x + 2y + lamda z = mu"])
    rows = [tuple(row) for row in r.cases.rows]
    assert ("lamda = 3, mu = 10", "infinitely many solutions") in rows
    assert ("lamda = 3, mu ≠ 10", "no solution") in rows


def test_vector_strings_keep_inner_brackets():
    v = lb.vector.surface_integral("1", "[a sin(u) cos(v), a sin(u) sin(v), a cos(u)]",
                                   (0, "pi/2"), (0, "2pi"), scalar=True)
    assert str(v) == "2*pi*a**2"
    assert lb.vector.curl("(x y, y z, z x)") == lb.vector.curl("[x y, y z, z x]")


def test_multi_letter_function_names_in_references():
    env = {}
    lb.parse("ans(x) = x tan x + log(cos x)", env=env)
    d = lb.parse("ans'", env=env)
    assert type(d).__name__ == "Fn" and d.name == "ans_x"
    assert sp.simplify(d.expr - d.vars[0] / sp.cos(d.vars[0]) ** 2) == 0
    assert type(lb.parse("xy' = y")).__name__ == "ODE"       # x·y' still an ODE in y


# ---------------------------------------------------------------- safety, describe, mathml

import pytest as _pytest


@_pytest.mark.parametrize("text", [
    "x.__class__",
    "f(x) = x.__class__.__mro__",
    "sin('x')",
    'f(x) = sin("x")',
    "f(x) = x[0]",
    "f(x) = (x for x in x)",
    "f(x) = {x}",
    "f(x) = x; x",
])
def test_parse_refuses_python(text):
    with _pytest.raises(lb.ParseError):
        lb.parse(text)


def test_parse_still_reads_decimals_and_lambda():
    assert lb.parse("f(x) = 2.5x + .5")(2) == 5.5
    assert "lamda" in str(lb.parse("f(x) = lambda x"))


def test_describe_one_variable():
    d = lb.parse("f(x) = x^3 - x").describe(x=[-2, 2])
    assert d.free == ("x",) and d.ranges == {"x": (-2.0, 2.0)}
    assert d.min == -6 and d.max == 6 and d.argmin == -2 and d.argmax == 2
    assert d.zeros == _pytest.approx([-1, 0, 1], abs=1e-9)
    assert d.poles == [] and d.undefined is False
    assert d.integral == _pytest.approx(0, abs=1e-9)
    assert str(d.derivative) == "3*x**2 - 1"


def test_describe_holes_poles_and_domains():
    sinc = lb.parse("f(x) = sin x / x").describe(x=[-10, 10])
    assert sinc.poles == [] and sinc.undefined is False
    assert sinc.integral == _pytest.approx(3.3166951884, rel=1e-6)
    tan = lb.parse("f(x) = tan x").describe(x=[-3, 3])
    assert len(tan.poles) == 2 and tan.integral is None and tan.max is None
    root = lb.parse("f(x) = sqrt x").describe(x=[-1, 4])
    assert root.undefined is True and root.max == 2 and root.poles == []


def test_describe_parameters_and_two_variables():
    d = lb.parse("y = a x^2 - 4").describe(x=[-3, 3], a=1)
    assert d.fixed == {"a": 1} and d.zeros == _pytest.approx([-2, 2])
    with _pytest.raises(ValueError):
        lb.parse("y = a x^2").describe(x=[-3, 3])
    d2 = lb.parse("f(x, y) = sin x cos y").describe(x=["-pi", "pi"], y=[-3, 3])
    assert d2.min == _pytest.approx(-1, abs=1e-3) and d2.max == _pytest.approx(1, abs=1e-3)
    with _pytest.raises(ValueError):
        lb.parse("f(x) = x").describe(x=[2, 1])


def test_mathml():
    m = lb.parse("f(x) = sin x / x").mathml()
    assert m.startswith('<math xmlns="http://www.w3.org/1998/Math/MathML" display="inline">')
    assert "<mfrac>" in m and m.endswith("</math>")
    assert 'display="block"' in lb.parse("x^2 + y^2 = 1").mathml("block")
