# 25 · Formulas from text

**Use it for** turning a formula you'd write on paper, like `E = hc/λ`, into something you can solve for any of its variables, with units. Keep your own formulas in a text file and load them all at once.

## One formula

```python
import lovebomb as lb

f = lb.formula("E = hc/lambda")
f
```

<!-- out -->
```text
E = hc/lambda
    variables: E, λ
    constants: h = Planck constant (6.62607e-34 J s); c = speed of light (2.99792e+08 m/s)
```
<!-- /out -->

`h` and `c` are recognised as Planck's constant and the speed of light, and `hc` is read as h·c. Give values for all variables but one, with units if you like, and you get the missing one. Its unit is worked out from the inputs:

```python
f(lambda_="500 nm")
```

<!-- out -->
```text
E: 3.97289e-19 J
formula: E = c·h/λ
constants: h, c
```
<!-- /out -->

```python
f(E="2 eV")
```

<!-- out -->
```text
λ: 6.19921e-7 m
formula: λ = c·h/E
constants: h, c
```
<!-- /out -->

Python won't let you write `lambda=` as a keyword argument, so use `lambda_=` (or `**{"λ": …}`). To rearrange the formula without numbers:

```python
f.solve_for("lambda")
```

<!-- out -->
```text
λ:
    c⋅h
    ───
     E 
```
<!-- /out -->

## Constants

These names are read as constants. A value you pass always takes priority, so in `PE = m g h` you can still use `h` as a height:

```python
lb.formula("PE = m g h")(m="2 kg", h="10 m")
```

<!-- out -->
```text
PE: 196.133 J
formula: PE = g·h·m
constants: g
```
<!-- /out -->

```python
lb.formula("F = G m1 m2 / r^2")(m1="1 M_earth", m2="70 kg", r="1 R_earth")
```

<!-- out -->
```text
F: 685.892 N
formula: F = G·m1·m2/r^2
constants: G
```
<!-- /out -->

The full list (pass `constants=False` to turn them off, or a list of names to keep only some):

```python
lb.formula_constants()
```

<!-- out -->
```text
name             value  unit          what
─────────  ───────────  ────────────  ─────────────────────────
h          6.62607e-34  J s           Planck constant
hbar       1.05457e-34  J s           reduced Planck constant
ħ          1.05457e-34  J s           reduced Planck constant
c            2.99792e8  m/s           speed of light
G           6.6743e-11  m^3/(kg s^2)  gravitational constant
g              9.80665  m/s^2         standard gravity
k_B        1.38065e-23  J/K           Boltzmann constant
kB         1.38065e-23  J/K           Boltzmann constant
N_A         6.02214e23  1/mol         Avogadro constant
R_gas          8.31446  J/(mol K)     gas constant
sigma_SB    5.67037e-8  W/(m^2 K^4)   Stefan–Boltzmann constant
eps0       8.85419e-12  F/m           vacuum permittivity
epsilon_0  8.85419e-12  F/m           vacuum permittivity
ε0         8.85419e-12  F/m           vacuum permittivity
mu0         1.25664e-6  H/m           vacuum permeability
mu_0        1.25664e-6  H/m           vacuum permeability
μ0          1.25664e-6  H/m           vacuum permeability
m_e        9.10938e-31  kg            electron mass
m_p        1.67262e-27  kg            proton mass
m_n        1.67493e-27  kg            neutron mass
q_e        1.60218e-19  C             elementary charge
e_charge   1.60218e-19  C             elementary charge
a0         5.29177e-11  m             Bohr radius
M_sun       1.98847e30  kg            solar mass
R_sun          6.957e8  m             solar radius
L_sun         3.828e26  W             solar luminosity
M_earth      5.9722e24  kg            Earth mass
R_earth       6.3781e6  m             Earth radius
AU          1.49598e11  m             astronomical unit
pc          3.08568e16  m             parsec
ly          9.46073e15  m             light year
```
<!-- /out -->

## A file of formulas

One formula per line; `#` starts a comment and `label:` names a line. Here the file's text is written out first so the example runs anywhere:

```python
open("physics.txt", "w").write("""
# light
photon: E = h c / lambda
planck: E = h f
# mechanics
kinetic: KE = 1/2 m v^2
momentum: p = m v
de_broglie: lambda = h / p
""")

fs = lb.load_formulas("physics.txt")
fs
```

<!-- out -->
```text
photon: E = h c / lambda
    variables: E, λ
    constants: h = Planck constant (6.62607e-34 J s); c = speed of light (2.99792e+08 m/s)
planck: E = h f
    variables: E, f
    constants: h = Planck constant (6.62607e-34 J s)
kinetic: KE = 1/2 m v^2
    variables: KE, m, v
momentum: p = m v
    variables: p, m, v
de_broglie: lambda = h / p
    variables: λ, p
    constants: h = Planck constant (6.62607e-34 J s)
```
<!-- /out -->

Pick one by its label:

```python
fs["kinetic"](m="1500 kg", v="20 m/s")
```

<!-- out -->
```text
KE: 300000 J
formula: KE = m·v^2/2
```
<!-- /out -->

Or give what you know and let the set chain the formulas together. Each step shows which formula it used:

```python
fs(lambda_="500 nm")
```

<!-- out -->
```text
E: 3.97289e-19 J
f: 5.99585e14 Hz
p: 1.32521e-27 m kg/s
steps:
    found  value               using
    ─────  ──────────────────  ──────────
    E      3.97289e-19 J       photon
    f      5.99585e14 Hz       planck
    p      1.32521e-27 m kg/s  de_broglie
```
<!-- /out -->

Mistakes get a plain-language message:

```python raises
f(lam="500 nm")
```

<!-- out -->
```text
InputError: 'lam' isn't in 'E = hc/lambda'. Did you mean 'lambda_'? Its variables are E, λ
```
<!-- /out -->

```python raises
lb.formula("E = h c / (lambda")
```

<!-- out -->
```text
ParseError: in formula 'E = h c / (lambda': this '(' is never closed — add a ')'
    h c / (lamda
          ^
```
<!-- /out -->

## From LaTeX

Paste LaTeX straight in: `lb.parse`, `lb.formula` and `lb.load_formulas` convert it. `lb.from_latex` shows what it becomes:

```python
lb.from_latex(r"T_{\mathrm{eff}} = \left(\frac{L}{4\pi R^2 \sigma}\right)^{1/4}")
```

<!-- out -->
```text
'T_eff = (L/(4 pi R^2 sigma))^(1/4)'
```
<!-- /out -->

```python
lb.formula(r"E = \frac{hc}{\lambda}")(lambda_="500 nm")
```

<!-- out -->
```text
E: 3.97289e-19 J
formula: E = c·h/λ
constants: h, c
```
<!-- /out -->

Derivatives become the notation `lb.parse` uses for ODEs and PDEs:

```python
lb.from_latex(r"\frac{\partial u}{\partial t} = \alpha \frac{\partial^2 u}{\partial x^2}"), lb.from_latex(r"\ddot{x} + \omega^2 x = 0")
```

<!-- out -->
```text
('u_t = alpha u_xx', "x'' + omega^2 x = 0")
```
<!-- /out -->

An `align` block gives one string per line. Integrals, sums, inequalities and ± are refused with the reason:

```python raises
lb.from_latex(r"\int_0^1 x^2\,dx = \frac{1}{3}")
```

<!-- out -->
```text
InputError: \int: integrals can't be turned into an equation to solve (lb.calculus does integrals)
    in: \int_0^1 x^2\,dx = \frac{1}{3}
```
<!-- /out -->

## From PDFs and pictures

`lb.read_equations` finds and reads the equations in a PDF or a picture (PNG, JPEG, …), all on your own computer:

```py
eqs = lb.read_equations("chapter2.pdf", pages="3-5")
eqs                                    # label, page, equation
eqs["2.14"].latex                      # as read
eqs["2.14"].show()                     # the picture it came from
eqs["2.14"].formula()(lambda_="500 nm")
eqs[0].parse()                         # Fn, ODE, PDE or Relation
eqs.formulas()                         # all of them as a FormulaSet that chains
eqs.save("chapter2.txt")               # 'eq_2_14: E = (h c)/lambda' lines
lb.read_equations("board.jpg", layout="lines")    # photo of a board: one equation per line
lb.read_equations("eq.png", layout="single")      # a cropped picture of one equation
```

How it works:

1. PDF pages are rendered to pictures with pypdfium2 (`dpi=200` by default; raise it for small type).
2. lovebomb finds the equations. It groups lines of ink into blocks and keeps the ones that are centred and set apart, unlike paragraphs. A number at the right margin, like `(2.14)`, is cut off and kept as the label. With `layout="lines"` every line counts. `layout="auto"` guesses which.
3. Each equation picture is read into LaTeX by [pix2tex](https://github.com/lukas-blecher/LaTeX-OCR) (LaTeX-OCR, MIT licence).
4. The LaTeX is converted with `lb.from_latex`. Lines without `=` are dropped unless `keep_all=True`.

```bash
pip install "lovebomb[ocr]"      # pix2tex and pypdfium2
```

The first use downloads pix2tex's model weights (about 100 MB); after that it works offline. On a clean typeset page the numbers and nearly every symbol come out right; pix2tex sometimes swaps a letter's case (`v` for `V`, `c` for `C`), and photos and handwriting are harder, so compare `.latex` with `.show()` before relying on a reading. A reading with unbalanced brackets is retried at other sizes automatically. To use another reader, pass a function from picture to LaTeX: `recognizer=my_reader`. Equations that can't be turned into text (integrals, sums, matrices) stay in the list with their LaTeX and the reason, and `save` writes them as comments.
