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

Geometry and topology: Gauss–Bonnet theorem, Euler characteristic of meshes, Parallel transport and holonomy, Hyperbolic geometry in the Poincaré disc, Knot invariants: the Alexander polynomial, Linking number of two curves, Brouwer fixed-point theorem.

## License

MIT, see [LICENSE](LICENSE).
