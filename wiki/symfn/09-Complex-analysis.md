# 09 · Complex analysis

Everything is in `sf.complex` (also available as `sf.complex_analysis`). Here `i` and `j` both mean √−1, and z = x + iy.

**Use this for** checking analyticity (Cauchy–Riemann, Cartesian and polar), harmonic functions and conjugates, building f(z) by Milne-Thomson, bilinear (Möbius) maps, conformal-mapping pictures, contour integrals, singularities and residues, Taylor and Laurent series, and real integrals by residues.

## Analyticity

```python
import symfn as sf
C = sf.complex

r = C.cauchy_riemann("z^3")
r.u, r.v, r.cr_satisfied, r.derivative
```

<!-- out -->
```text
(x*(x**2 - 3*y**2), y*(3*x**2 - y**2), True, 3*z**2)
```
<!-- /out -->

```python
C.cauchy_riemann("conjugate(z)").cr_satisfied
```

<!-- out -->
```text
False
```
<!-- /out -->

```python
C.cauchy_riemann(u="x^2 - y^2", v="2x y").derivative
```

<!-- out -->
```text
2*z
```
<!-- /out -->

Polar form:

```python
C.cauchy_riemann(u="r^2 cos(2 theta)", v="r^2 sin(2 theta)", polar=True).cr_satisfied
```

<!-- out -->
```text
True
```
<!-- /out -->

## Harmonic functions

```python
C.is_harmonic("e^x cos y"), C.harmonic_conjugate("e^x cos y")
```

<!-- out -->
```text
(True, exp(x)*sin(y))
```
<!-- /out -->

## Milne-Thomson

Build an analytic f(z) from its real or imaginary part:

```python
C.milne_thomson(u="x^3 - 3x y^2 + 3x^2 - 3y^2 + 1")
```

<!-- out -->
```text
f_prime: 3⋅z⋅(z + 2)
f:
     2        
    z ⋅(z + 3)
note: 'f(z) + C (C real if u given, imaginary if v given)'
```
<!-- /out -->

```python
C.milne_thomson(v="e^x (x sin y + y cos y)").f
```

<!-- out -->
```text
z*exp(z)
```
<!-- /out -->

## Bilinear (Möbius) transformations

```python
C.bilinear(["1", "i", "-1"], ["i", "0", "-i"])
```

<!-- out -->
```text
map:
        -z + ⅈ
    w = ──────
        z + ⅈ 
a_b_c_d: ([-1, I], [1, I])
fixed_points: [-1/2 - I/2 + sqrt(6)*sqrt(I)/2, -1/2 - sqrt(6)*sqrt(I)/2 - I/2]
```
<!-- /out -->

```python
C.bilinear(["0", "1", "oo"], ["-1", "-i", "1"]).map      # ∞ is written "oo"
```

<!-- out -->
```text
Eq(w, (z - I)/(z + I))
```
<!-- /out -->

```python
C.fixed_points("(z - 1)/(z + 1)")
```

<!-- out -->
```text
[-I, I]
```
<!-- /out -->

A picture of where grid lines go under w = z²:

```python
C.conformal_plot("z^2", (0.1, 2), (-1.5, 1.5))
```

<!-- out -->
![plot](images/09-Complex-analysis-1.png)
<!-- /out -->

## Singularities and residues

```python
C.singularities("(z^2 + 1)/(z^2 (z - 2))")
```

<!-- out -->
```text
point             type  residue
─────  ───────────────  ───────
    2      simple pole      5/4
    0  pole of order 2     -1/4
```
<!-- /out -->

```python
print(C.singularities("sin(z)/z"))
print(C.singularities("e^(1/z)"))
```

<!-- out -->
```text
point       type  residue
─────  ─────────  ───────
    0  removable        0
point                   type  residue
─────  ─────────────────────  ───────
    0  essential singularity        1
```
<!-- /out -->

```python
C.residues("1/((z - 1)^2 (z + 2))")
```

<!-- out -->
```text
{-2: 1/9, 1: -1/9}
```
<!-- /out -->

## Taylor and Laurent series

Near a point:

```python
C.laurent("e^z/(z - 1)^2", 1, n=3).series
```

<!-- out -->
```text
E*(z - 1)**2/24 + E*(z - 1)/6 + E/2 + E/(z - 1) + E/(z - 1)**2
```
<!-- /out -->

In different annuli of the same function:

```python
for ann in [(0, 1), (1, 2), (2, "oo")]:
    print(ann, C.laurent("1/((z - 1)(z - 2))", 0, n=3, annulus=ann).series)
```

<!-- out -->
```text
(0, 1) 7*z**2/8 + 3*z/4 + 1/2
(1, 2) -z**2/8 - z/4 - 1/2 - 1/z - 1/z**2 - 1/z**3
(2, 'oo') z**(-2) + 3/z**3
```
<!-- /out -->

## Contour integrals

```python
C.contour_integral("conjugate(z)", "e^(i t)")              # around the unit circle
```

<!-- out -->
```text
2*I*pi
```
<!-- /out -->

```python
C.contour_integral("z^2", "t + i t^2", (0, 1))             # along the parabola y = x²
```

<!-- out -->
```text
-2/3 + 2*I/3
```
<!-- /out -->

By the residue theorem:

```python
C.residue_integral("(4 - 3z)/(z (z - 1)(z - 2))", 0, "3/2")
```

<!-- out -->
```text
table:
    singularity  inside?  residue
    ───────────  ───────  ───────
              2    False       -1
              1     True       -1
              0     True        2
value: 2⋅ⅈ⋅π
```
<!-- /out -->

## Real integrals by residues

Trigonometric, ∫₀^{2π} F(cos θ, sin θ) dθ, over the unit circle:

```python
C.real_integral("1/(5 + 4 cos theta)", "trig").value
```

<!-- out -->
```text
2*pi/3
```
<!-- /out -->

```python
C.real_integral("1/(2 + cos theta)", "trig").value
```

<!-- out -->
```text
2*sqrt(3)*pi/3
```
<!-- /out -->

Infinite range, ∫₋∞^∞ via the upper half-plane:

```python
C.real_integral("1/(x^2 + 1)^2").value, C.real_integral("cos(x)/(x^2 + 1)").value
```

<!-- out -->
```text
(pi/2, pi*exp(-1))
```
<!-- /out -->

```python
C.real_integral("x sin(x)/(x^2 + 1)")
```

<!-- out -->
```text
table:
    pole  in upper half?    residue
    ────  ──────────────  ─────────
      -I           False           
       I            True  exp(-1)/2
value:
       -1
    π⋅ℯ  
```
<!-- /out -->
