# 6. Hyperbolic geometry in the Poincaré disc

In the hyperbolic plane the angles of a triangle add up to less than $\pi$, and what is missing is its area: large triangles are thin, and none has an area above $\pi$. The Poincaré disc draws the whole plane inside a circle with the angles as they are. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S11 — The angle defect of a triangle is its area

**Statement.** The Poincaré disc is $\lvert z \rvert < 1$ with the metric

$$ds = \frac{2\, \lvert dz \rvert}{1 - \lvert z \rvert^2}, \qquad dA = \frac{4\, dx\, dy}{(1 - \lvert z \rvert^2)^2}, \qquad K = -1.$$

Its geodesics are the arcs of circles that meet the unit circle at right angles, and the diameters. A geodesic triangle with angles $\alpha, \beta, \gamma$ has the area

$$A = \pi - (\alpha + \beta + \gamma).$$

![Triangles in the Poincaré disc](figures/hyperbolic-triangles.svg)

*Figure: the regular triangles with angles 50°, 30° and 10° around the centre of the disc, and the triangle with angles $\pi/2, \pi/3, \pi/7$ with one corner at the centre. The smaller the angles, the closer the corners are to the unit circle.*

![Angle sum against area](figures/hyperbolic-defect.svg)

*Figure: the sum of the angles of 150 random triangles, measured at the corners, against their area, integrated from the metric (dots), and the line $\pi - A$. In the Euclidean plane all dots would lie at $\pi$.*

**Assumptions and where they break.** The three corners lie inside the disc and not on one geodesic. A corner on the unit circle is infinitely far away and has the angle 0; the formula still holds, but the integral for the area becomes improper. Near the circle the factor $1/(1 - \lvert z \rvert^2)$ magnifies rounding, so the checks keep $\lvert z \rvert \le 0.9$.

**Proof outline.** This is the Gauss–Bonnet theorem (S09) with $K = -1$: the sides have no geodesic curvature and the corners turn by $\pi$ minus the angle, so $-A + 3\pi - (\alpha + \beta + \gamma) = 2\pi$. For the area as an integral along the boundary, $dA = d\Big(\frac{2 (x\, dy - y\, dx)}{1 - \lvert z \rvert^2}\Big)$. The maps $z \mapsto (z - a)/(1 - \bar a z)$ keep the metric and carry $a$ to the centre, where geodesics are diameters. See Anderson, *Hyperbolic Geometry*, 2nd edition, chapters 4 and 5; Beardon, *The Geometry of Discrete Groups*, section 7.13.

**Code.** `disc_move` in `src/hyperbolic.c` applies the map that carries a point to the centre; `disc_distance` and `disc_angle` use it to measure at the centre; `disc_segment` returns a point of the geodesic between two points with its derivative; `disc_triangle_area` integrates the area form along the three sides by Gauss quadrature and does not use the angles.

**Numerical check.** `test_defect_equals_area`: for 300 random triangles with $\lvert z \rvert \le 0.9$ the defect equals the area within $1 \times 10^{-8}$; the area in turn agrees within $1 \times 10^{-8}$ with an integral in polar coordinates around one corner, written in the test from the equation of the circle that carries the opposite side. `test_triangle_2_3_7`: the triangle built from the angles $\pi/2, \pi/3, \pi/7$ by the second law of cosines has these angles and the area $\pi/42$ within $1 \times 10^{-8}$. `test_distance`: $d(0, r) = \ln\frac{1 + r}{1 - r}$, the law of cosines $\cosh c = \cosh a \cosh b - \sinh a \sinh b \cos \gamma$ holds within $1 \times 10^{-8}$, and distances, angles and areas do not change when the triangle is moved. `test_segment_is_geodesic`: the points of a segment lie on a circle orthogonal to the unit circle and the distances along it add up.
