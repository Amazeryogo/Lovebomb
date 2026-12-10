# 07 · Vector calculus

Everything is in `lb.vector`. Fields are written `"[P, Q, R]"`, scalar point functions as plain expressions, and curves and surfaces in parametric form.

**Use this for** gradient, divergence and curl, directional derivatives, normals and angles between surfaces, solenoidal and irrotational fields and their potentials, line, surface and volume integrals, and verifying Green's, Stokes' and the divergence theorems.

## Differential operators

```python
import lovebomb as lb
V = lb.vector

V.grad("x^2 y + y z^2"), V.grad("x^2 y + y z^2", at="[1, 1, 1]")
```

<!-- out -->
```text
([2*x*y, x**2 + z**2, 2*y*z], [2, 2, 2])
```
<!-- /out -->

```python
V.div("[x^2 y, y z, x z]"), V.curl("[x y, y z, z x]"), V.laplacian("x^2 + y^2 + z^2")
```

<!-- out -->
```text
(2*x*y + x + z, [-y, -z, -x], 6)
```
<!-- /out -->

## Directional derivatives, normals and angles

```python
V.directional_derivative("x y^2 + y z^3", at="[2, -1, 1]", direction="[1, 2, 2]")
```

<!-- out -->
```text
gradient: [1, -3, -3]
value: -3.66667  (= -11/3)
maximum: 4.3589  (= √19)
max_direction: [1, -3, -3]
```
<!-- /out -->

```python
V.unit_normal("x^2 + y^2 - z", at="[1, 1, 2]")
```

<!-- out -->
```text
[2/3, 2/3, -1/3]
```
<!-- /out -->

```python
V.angle_between_surfaces("x^2 + y^2 + z^2 - 9", "z - x^2 - y^2 + 3", "[2, -1, 2]")
```

<!-- out -->
```text
cos_theta: 0.581914  (= 8·√(21)/63)
angle: 0.949716  (= acos(8·√(21)/63))
degrees: 54.4147
```
<!-- /out -->

## Solenoidal and irrotational fields

```python
V.is_solenoidal("[x + 3y, y - 2z, x - 2z]")
```

<!-- out -->
```text
True
```
<!-- /out -->

```python
F = "[2x y + z^3, x^2, 3x z^2]"
V.is_irrotational(F), V.scalar_potential(F)
```

<!-- out -->
```text
(True, x*(x*y + z**3))
```
<!-- /out -->

## Line integrals

The work done along a curve r(t):

```python
V.line_integral("[3x^2 + 6y, -14y z, 20x z^2]", "[t, t^2, t^3]", (0, 1))
```

<!-- out -->
```text
5
```
<!-- /out -->

A scalar line integral ∫ φ ds:

```python
V.line_integral("x y", "[cos t, sin t]", (0, "pi/2"), scalar=True)
```

<!-- out -->
```text
1/2
```
<!-- /out -->

A path made of segments:

```python
square = [("[t, 0]", (0, 1)), ("[1, t]", (0, 1)), ("[1 - t, 1]", (0, 1)), ("[0, 1 - t]", (0, 1))]
V.line_integral("[-y, x]", square, None)          # = 2 × area
```

<!-- out -->
```text
2
```
<!-- /out -->

## Surface and volume integrals

Flux through the plane 2x + 3y + 6z = 12 in the first octant:

```python
V.surface_integral("[18 z, -12, 3 y]", "[u, v, (12 - 2u - 3v)/6]", (0, 6), (0, "(12 - 2u)/3"))
```

<!-- out -->
```text
24
```
<!-- /out -->

The area of a hemisphere as a scalar surface integral:

```python
V.surface_integral("1", "[a sin(u) cos(v), a sin(u) sin(v), a cos(u)]", (0, "pi/2"), (0, "2pi"), scalar=True)
```

<!-- out -->
```text
2*pi*a**2
```
<!-- /out -->

```python
V.volume_integral("x y z", ("z", 0, 1), ("y", 0, 1), ("x", 0, 1))
```

<!-- out -->
```text
1/8
```
<!-- /out -->

## Green's theorem

Give the region as type-I limits; the boundary is built and traversed anticlockwise for you:

```python
V.green("x y + y^2", "x^2", [("y", "x^2", "x"), ("x", 0, 1)])
```

<!-- out -->
```text
line_integral: -0.05  (= -1/20)
double_integral: -0.05  (= -1/20)
verified: True
```
<!-- /out -->

## Divergence theorem (Gauss)

Boxes, spheres and cylinders:

```python
V.gauss("[4x z, -y^2, y z]", ("box", (0, 1), (0, 1), (0, 1)))
```

<!-- out -->
```text
divergence: -y + 4⋅z
volume_integral: 1.5  (= 3/2)
surface_integral: 1.5  (= 3/2)
faces: [2, 0, -1, 0, 0.5, 0]
verified: True
```
<!-- /out -->

```python
V.gauss("[x, y, z]", ("sphere", "a")).volume_integral
```

<!-- out -->
```text
4*pi*a**3
```
<!-- /out -->

```python
V.gauss("[x^3, y^3, z^3]", ("cylinder", "a", "h")).verified
```

<!-- out -->
```text
True
```
<!-- /out -->

## Stokes' theorem

Give a surface r(u, v) and its boundary pieces (oriented by the right-hand rule):

```python
V.stokes("[y, z, x]", "[sin u cos v, sin u sin v, cos u]", (0, "pi/2"), (0, "2pi"),
         [("[cos t, sin t, 0]", (0, "2pi"))])
```

<!-- out -->
```text
curl: [-1, -1, -1]
surface_integral: -3.14159  (= -π)
line_integral: -3.14159  (= -π)
verified: True
```
<!-- /out -->
