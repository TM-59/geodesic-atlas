# geodesic-atlas

Geometry and topology in C11: curvature, geodesics, Gauss–Bonnet and knot invariants, each theorem checked numerically.

Plain C11 with only `libm`. Every theorem the code relies on is stated in the theory handbook ([docs/theory](docs/theory/README.md)) with its assumptions, a proof outline or a reference, a figure, the function that implements it and the test that checks it numerically.

## Models

### Gaussian curvature of surfaces

For a surface $r(u, v)$ the Gaussian curvature is $K = (LN - M^2)/(EG - F^2)$, the ratio of the determinants of the second and first fundamental forms. The code takes the derivatives of any parametrization by central differences of step $h$ and is compared with the closed forms of the sphere ($K = 1/R^2$), the torus ($K = \cos v / (r(R + r\cos v))$) and the saddle $z = xy$ ($K = -1/(1 + x^2 + y^2)^2$), and with itself under a change of parametrization ([src/surface.c](src/surface.c), theory in [docs/theory/01-gaussian-curvature.md](docs/theory/01-gaussian-curvature.md)).

![Gaussian curvature of the torus around the tube](docs/theory/figures/torus.svg)

![Gaussian curvature of the saddle against the distance from the axis](docs/theory/figures/saddle.svg)

What `make test` compares with theory (measured on the current code, step $h = 10^{-4}$):

| Check | Measured | Theory | Tolerance |
|---|---|---|---|
| Sphere, $R = 1$ and $R = 2.5$, 20 points each | largest relative error $4.5 \times 10^{-8}$ | $K = 1/R^2$ | $1 \times 10^{-6}$ |
| Torus $(R, r) = (2, 1)$ and $(3, 0.5)$, 26 points each | largest error $1.0 \times 10^{-7}$ of the largest $\lvert K \rvert$ | $K = \cos v / (r(R + r\cos v))$ | $1 \times 10^{-6}$ |
| Torus $(2, 1)$, inner equator $v = \pi$ | $-1.000000014$ | $-1/(r(R - r)) = -1$ | $1 \times 10^{-6}$ (relative) |
| Saddle $z = xy$, 36 points in $[-2, 1.5]^2$ | largest relative error $1.2 \times 10^{-8}$ | $K = -1/(1 + x^2 + y^2)^2$ | $1 \times 10^{-6}$ |
| Hemisphere as a graph, polar saddle | largest relative error $7.7 \times 10^{-8}$ | same $K$ as the other parametrization | $1 \times 10^{-6}$ |
| Order of the error in $h$, $h = 0.02 \to 0.01$ | 2.000126 | 2 | 1 % |

The torus has positive curvature on its outer half, negative on its inner half and zero on the top and bottom circles; the saddle is negative everywhere. The error falls as $h^2$ until rounding, which grows like $\varepsilon / h^2$, takes over below $h \approx 10^{-4}$ (figure in the handbook).

### Geodesics

The geodesic equations are integrated on any surface of the atlas, with the Christoffel symbols taken from the parametrization by sixth-order differences. On the sphere the result is compared with great circles, on the torus with Clairaut's relation $\rho\cos\psi = c$, which also decides whether a geodesic winds around the tube ([src/geodesic.c](src/geodesic.c), theory in [docs/theory/02-geodesics.md](docs/theory/02-geodesics.md)).

![Geodesics of the torus](docs/theory/figures/geodesic-torus.svg)

| Check | Measured | Theory | Tolerance |
|---|---|---|---|
| Great-circle distance between the ends, 60 geodesics up to length $3R$ | largest difference $3.1 \times 10^{-11}$ of the radius | the length of the geodesic | $1 \times 10^{-8}$ |
| Christoffel symbols of the sphere and the torus | largest error $1.4 \times 10^{-12}$ | closed forms | $1 \times 10^{-9}$ |
| $\rho^2 \dot u$ along 14 geodesics of length 40 on two tori | largest drift $9.9 \times 10^{-11}$ | constant (Clairaut) | $1 \times 10^{-8}$ |
| Geodesics that cross the inner equator | 8 of 14 | exactly those with $\lvert c \rvert < R - r$ | exact |

### Euler characteristic of meshes

$V - E + F$ of a triangulated surface depends on the surface only: 2 for the sphere, 0 for the torus, 1 for the disc. Meshes of spheres, of any surface of the atlas and of connected sums are counted at every refinement ([src/mesh.c](src/mesh.c), theory in [docs/theory/03-euler-characteristic.md](docs/theory/03-euler-characteristic.md)).

### Gauss–Bonnet theorem

The curvature of a surface adds up to $2\pi\chi$. On a mesh the curvature sits in the angle defects of the vertices; for a smooth region the geodesic curvature of its sides and the turning at its corners are added ([src/gauss_bonnet.c](src/gauss_bonnet.c), theory in [docs/theory/04-gauss-bonnet.md](docs/theory/04-gauss-bonnet.md)).

![Curvature of the torus accumulated around the tube](docs/theory/figures/gauss-bonnet-torus.svg)

![The three terms for polar rectangles on the saddle](docs/theory/figures/gauss-bonnet-saddle.svg)

| Check | Measured | Theory | Tolerance |
|---|---|---|---|
| $V - E + F$ of the sphere, 0 to 5 refinements (up to 20480 triangles) | 2 at every level | $2 - 2g = 2$ | exact |
| 7 torus grids, each refined 0 to 3 times; double and triple torus | 0; $-2$ and $-4$ | $2 - 2g$ | exact |
| Sum of the angle defects of 22 meshes, as built and with every vertex moved at random | largest error $2.4 \times 10^{-12}$ | $2\pi(V - E + F)$ | $1 \times 10^{-6}$ |
| $\int K\, dA$ over the sphere and the torus | errors $2.1 \times 10^{-8}$ and $5.1 \times 10^{-8}$ | $4\pi$ and 0 | $1 \times 10^{-6}$ |
| Inside, sides and corners of 8 rectangles on four parametrizations | largest error $1.9 \times 10^{-8}$ | $2\pi$ | $1 \times 10^{-6}$ |

### Parallel transport and holonomy

A tangent vector carried around a closed path without turning comes back rotated by the curvature inside the path. The transport equation is integrated along any path on any surface of the atlas ([src/holonomy.c](src/holonomy.c), theory in [docs/theory/05-holonomy.md](docs/theory/05-holonomy.md)).

![Rotation of a transported vector against the enclosed curvature](docs/theory/figures/holonomy.svg)

### Hyperbolic triangles

In the Poincaré disc the angles of a triangle add up to $\pi$ minus its area. The angles are measured at the corners, the area is integrated along the sides from the metric ([src/hyperbolic.c](src/hyperbolic.c), theory in [docs/theory/06-hyperbolic.md](docs/theory/06-hyperbolic.md)).

![Triangles in the Poincaré disc](docs/theory/figures/hyperbolic-triangles.svg)

| Check | Measured | Theory | Tolerance |
|---|---|---|---|
| Rotation around 12 circles of latitude | largest error $2.2 \times 10^{-9}$ | $2\pi(1 - \sin v_0)$ | $1 \times 10^{-6}$ |
| Rotation around 10 ellipses on the sphere and the torus, 6 circles on the saddle | largest error $1.1 \times 10^{-9}$ | $\int K\, dA$ | $1 \times 10^{-6}$ |
| Lengths and angle of two vectors after a loop on three surfaces | largest change $5.2 \times 10^{-10}$ | unchanged | $1 \times 10^{-8}$ |
| Angle defect of 300 hyperbolic triangles against the area along the sides | largest difference $3.1 \times 10^{-15}$ | equal | $1 \times 10^{-8}$ |
| That area against an integral in polar coordinates | largest difference $2.9 \times 10^{-10}$ | equal | $1 \times 10^{-8}$ |
| Area of the triangle with the angles $\pi/2, \pi/3, \pi/7$ | error $9.7 \times 10^{-17}$ | $\pi/42$ | $1 \times 10^{-8}$ |

## Running

```sh
make               # build the tests and the figure generator
make test          # the models against theory (under a second)
make check         # build, tests and the theory handbook check
make theory-figs   # regenerate docs/theory/figures and values.md
make theory-check  # docs/theory against the code
```

Needs a C11 compiler and `make`; the handbook check needs Python 3 (standard library only).

## Planned models

Geometry and topology: Knot invariants: the Alexander polynomial, Linking number of two curves, Brouwer fixed-point theorem.

## License

MIT, see [LICENSE](LICENSE).
