"""A tour of lovebomb. Run: python examples/lovebomb_demo.py (close each plot window to continue)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))   # run from anywhere, installed or not

import lovebomb as lb

# a circuit, solved three ways
c = lb.circuits.Circuit("""
V1 1 0 10
R1 1 2 2
L1 2 3 1
C1 3 0 0.25
""")
print(c.dc())
print(c.transient("V(3)"))
c.plot("V(3)", "I(L1)")

# control: stability margins and a Bode plot
G = lb.control.TF("10/(s(s+2)(s+5))")
print(G.routh())
print(G.margins())
G.bode()

# a beam
b = lb.mechanics.Beam(6, supports=("pin", 0, "roller", 6)).point(10, 2).udl(4)
print(b.solve())
b.plot()

# chemistry and biology
print(lb.chemistry.huckel("benzene"))
print(lb.biology.sir(0.3, 0.1, N=1000, I0=1))

# quantum circuit
print(lb.quantum.circuit("|00>", [("H", 0), ("CNOT", 0, 1)]))
