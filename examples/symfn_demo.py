"""A tour of symfn. Run: python examples/symfn_demo.py"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))   # run from anywhere, installed or not

import symfn as sf

# --- strings → objects ----------------------------------------------------------
f = sf.parse("f(x,y,z) = xy + 6zx + xy")
print(f.equation(), "\n f(1,2,3) =", f(1, 2, 3))

ode = sf.parse("y'' + 3y' + 2y = sin(x)")
print(ode.types, "\n", ode.solution(ics="y(0)=0, y'(0)=1"))

heat = sf.parse("u_t = k u_xx")
print(heat.type, "\n", heat.solution())

for obj in sf.load(Path(__file__).with_name("equations.txt")):
    print(f"{type(obj).__name__:9} {obj}")

# --- a few syllabus toolkits ----------------------------------------------------
print(sf.linalg.solve_system(["x + y + z = 6", "x - y + 2z = 5", "3x + y + z = 8"]).status)
print(sf.linalg.quadratic_form("3x^2 + 5y^2 + 3z^2 - 2yz + 2zx - 2xy").canonical_form)
print(sf.transforms.solve_laplace("y'' + 4y' + 3y = e^(-t)", "y(0)=1, y'(0)=1").solution)
print(sf.complex.real_integral("cos(x)/(x^2+1)").value)
print(sf.numerical.rk4("x + y^2", 0, 1, 0.1, 2).table)
print(sf.stats.t_test([63, 63, 66, 67, 68, 69, 70, 70, 71, 71], 66).decision)
print(sf.discrete.truth_table("(p -> q) <-> (~q -> ~p)"))
print(sf.optimize.simplex("3x + 5y", ["x <= 4", "2y <= 12", "3x + 2y <= 18"]).solution)

# --- plots (close each window to continue) ---------------------------------------
f.plot(z=1)
ode.plot(ics="y(0)=1, y'(0)=0", x=(0, 20))
heat.plot(ic="sin(pi x) + 0.5 sin(3 pi x)", x=(0, 1), t=(0, 0.3), k=0.1)
sf.transforms.fourier_series([("-pi", "-pi", 0), ("x", 0, "pi")], terms=8).plot()
