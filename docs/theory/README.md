# Theory handbook

Why the program is correct, from the repository alone: every theorem the code relies on, each stated in Markdown **with a figure**, its assumptions, a proof outline or a reference, the place in the code that implements it, and the test that checks it numerically within a stated tolerance.

- Conventions: a surface is a smooth map $r(u, v)$ into $\mathbb{R}^3$ with $r_u \times r_v \ne 0$; subscripts are partial derivatives. The first fundamental form is $E = r_u \cdot r_u$, $F = r_u \cdot r_v$, $G = r_v \cdot r_v$, the unit normal is $n = r_u \times r_v / \lvert r_u \times r_v \rvert$ and the second fundamental form is $L = r_{uu} \cdot n$, $M = r_{uv} \cdot n$, $N = r_{vv} \cdot n$.
- Derivatives are central differences with step $h$; unless a check says otherwise $h = 10^{-4}$.
- Figures and the numbers quoted in the text are produced by the code itself: `make theory-figs` rewrites [figures/](figures/) and [figures/values.md](figures/values.md).
- `make theory-check` fails when a statement has no figure, a link or figure is broken, a referenced function or test no longer exists, or a public function is missing from the tables below.

## Pages

1. [Gaussian curvature of surfaces](01-gaussian-curvature.md) — the formula from the two fundamental forms, the sphere, the torus, the saddle and the independence of the parametrization
2. [Geodesics](02-geodesics.md) — the geodesic equations from the Christoffel symbols, great circles, and Clairaut's relation on the torus
3. [The Euler characteristic of meshes](03-euler-characteristic.md) — $V - E + F$ does not depend on the triangulation
4. [The Gauss–Bonnet theorem](04-gauss-bonnet.md) — total curvature is $2\pi\chi$, for triangulated surfaces and for smooth regions with a boundary
5. [Parallel transport and holonomy](05-holonomy.md) — a vector carried around a loop turns by the curvature inside
6. [Hyperbolic geometry in the Poincaré disc](06-hyperbolic.md) — the angles of a triangle add up to $\pi$ minus its area

## How the pieces depend on each other

```mermaid
flowchart TD
    S01["S01 K = (LN - M^2)/(EG - F^2); the sphere has K = 1/R^2"] --> S02["S02 torus: K = cos v / (r (R + r cos v))"]
    S01 --> S03["S03 saddle z = xy: K = -1/(1 + x^2 + y^2)^2"]
    S01 --> S04["S04 K does not depend on the parametrization"]
    S03 --> S04
    S05["S05 geodesic equations; great circles on the sphere"]
    S01 --> S05
    S05 --> S06["S06 Clairaut on the torus: rho cos(psi) is constant"]
    S07["S07 V - E + F = 2 - 2g"]
    S07 --> S08["S08 angle defects add up to 2 pi chi"]
    S01 --> S09["S09 curvature, sides and corners add up to 2 pi chi"]
    S05 --> S09
    S09 --> S10["S10 rotation around a loop = enclosed curvature"]
    S05 --> S10
    S09 --> S11["S11 hyperbolic triangle: angle sum = pi - area"]
```

## Coverage: statement → page → figure → code → test

| ID | Statement | Page | Figure | Code | Test |
|---|---|---|---|---|---|
| S01 | The Gaussian curvature is $K = (LN - M^2)/(EG - F^2)$; on the sphere of radius $R$ it is $K = 1/R^2$ at every point; central differences of step $h$ give it with an error of order $h^2$ | [1](01-gaussian-curvature.md) | `figures/sphere.svg`, `figures/step-order.svg` | `src/surface.c#curvature_from_forms`, `src/surface.c#fundamental_forms`, `src/surface.c#gaussian_curvature`, `src/surface.c#sphere`, `src/surface.c#surface_point` | `tests/test_surface.c#test_curvature_formula`, `tests/test_surface.c#test_sphere_curvature`, `tests/test_surface.c#test_central_differences_are_second_order` |
| S02 | The torus $((R + r\cos v)\cos u, (R + r\cos v)\sin u, r\sin v)$ with $R > r > 0$ has $K = \cos v / \big(r (R + r\cos v)\big)$: positive on the outer half, negative on the inner half, zero on the top and bottom circles | [1](01-gaussian-curvature.md) | `figures/torus.svg` | `src/surface.c#torus`, `src/surface.c#gaussian_curvature` | `tests/test_surface.c#test_torus_curvature` |
| S03 | The saddle $z = xy$ has $K = -1/(1 + x^2 + y^2)^2$, negative everywhere and $-1$ at the origin | [1](01-gaussian-curvature.md) | `figures/saddle.svg` | `src/surface.c#saddle`, `src/surface.c#gaussian_curvature` | `tests/test_surface.c#test_saddle_curvature` |
| S04 | $K$ at a point does not depend on the parametrization: the hemisphere as a graph has $K = 1/R^2$, and the saddle in polar coordinates gives the same $K$ as the graph although the fundamental forms differ | [1](01-gaussian-curvature.md) | `figures/invariance.svg` | `src/surface.c#sphere_graph`, `src/surface.c#saddle_polar`, `src/surface.c#gaussian_curvature` | `tests/test_surface.c#test_curvature_does_not_depend_on_parametrization` |
| S05 | A geodesic satisfies $\ddot x^k + \Gamma^k_{ij} \dot x^i \dot x^j = 0$; on the sphere it is a great circle, so the distance between its ends equals its length up to $\pi R$ | [2](02-geodesics.md) | `figures/geodesic-sphere.svg` | `src/geodesic.c#christoffel_symbols`, `src/geodesic.c#geodesic`, `src/geodesic.c#unit_direction` | `tests/test_geodesic.c#test_christoffel_symbols`, `tests/test_geodesic.c#test_sphere_geodesics_are_great_circles` |
| S06 | On the torus $\rho \cos\psi = c$ is constant along a geodesic, which passes the inner equator if $\lvert c \rvert < R - r$ and stays at $\rho \ge \lvert c \rvert$ otherwise | [2](02-geodesics.md) | `figures/geodesic-torus.svg` | `src/geodesic.c#geodesic`, `src/geodesic.c#clairaut_constant` | `tests/test_geodesic.c#test_clairaut_relation` |
| S07 | $\chi = V - E + F$ is the same for every triangulation of a surface: 2 for the sphere, 0 for the torus, 1 for the disc, and $\chi(A) + \chi(B) - 2$ for a connected sum | [3](03-euler-characteristic.md) | `figures/euler-characteristic.svg` | `src/mesh.c#mesh_counts`, `src/mesh.c#mesh_sphere`, `src/mesh.c#mesh_grid`, `src/mesh.c#mesh_refine`, `src/mesh.c#mesh_join` | `tests/test_mesh.c#test_sphere_meshes`, `tests/test_mesh.c#test_grid_meshes`, `tests/test_mesh.c#test_connected_sum`, `tests/test_mesh.c#test_midpoint_counts` |
| S08 | The angle defects of a triangulated surface, $2\pi - \theta$ inside and $\pi - \theta$ on the boundary, add up to $2\pi\chi$ | [4](04-gauss-bonnet.md) | `figures/gauss-bonnet-torus.svg` | `src/gauss_bonnet.c#angle_defects` | `tests/test_gauss_bonnet.c#test_angle_defects`, `tests/test_gauss_bonnet.c#test_defects_approach_curvature` |
| S09 | $\int K\, dA + \int k_g\, ds + \sum \alpha_i = 2\pi\chi$ for a region with corners; $\int K\, dA = 2\pi\chi$ for a closed surface | [4](04-gauss-bonnet.md) | `figures/gauss-bonnet-saddle.svg` | `src/gauss_bonnet.c#region_curvature`, `src/gauss_bonnet.c#boundary_curvature`, `src/gauss_bonnet.c#corner_turning` | `tests/test_gauss_bonnet.c#test_closed_surfaces`, `tests/test_gauss_bonnet.c#test_region_with_boundary` |
| S10 | Parallel transport around a loop that bounds a disc $D$ rotates every tangent vector by $\int_D K\, dA$ up to full turns; it keeps lengths and angles | [5](05-holonomy.md) | `figures/holonomy.svg` | `src/holonomy.c#parallel_transport`, `src/holonomy.c#rotation_angle` | `tests/test_holonomy.c#test_latitude_circles`, `tests/test_holonomy.c#test_loops_with_curvature`, `tests/test_holonomy.c#test_transport_keeps_lengths_and_angles`, `tests/test_holonomy.c#test_rectangle_on_torus` |
| S11 | A geodesic triangle in the Poincaré disc ($K = -1$) has the area $\pi - (\alpha + \beta + \gamma)$ | [6](06-hyperbolic.md) | `figures/hyperbolic-triangles.svg`, `figures/hyperbolic-defect.svg` | `src/hyperbolic.c#disc_triangle_area`, `src/hyperbolic.c#disc_angle`, `src/hyperbolic.c#disc_distance`, `src/hyperbolic.c#disc_segment`, `src/hyperbolic.c#disc_move` | `tests/test_hyperbolic.c#test_defect_equals_area`, `tests/test_hyperbolic.c#test_triangle_2_3_7`, `tests/test_hyperbolic.c#test_distance`, `tests/test_hyperbolic.c#test_segment_is_geodesic` |

## Checks and tolerances

The closed forms are written out again in `tests/test_surface.c`, independently of `src/surface.c`. Points are kept away from the places where a parametrization is singular ($r_u \times r_v = 0$): the poles of the sphere, the rim of the hemisphere graph and the origin of the polar saddle.

| Test | What is compared | Tolerance |
|---|---|---|
| `test_curvature_formula` | `curvature_from_forms` on hand-made forms against $(LN - M^2)/(EG - F^2)$ worked out by hand | $1 \times 10^{-15}$ (relative) |
| `test_sphere_curvature` | the point $r(u, v)$ against $(R\cos v\cos u, R\cos v\sin u, R\sin v)$; $E$, $F$, $G$ against $R^2\cos^2 v$, 0, $R^2$; $K$ against $1/R^2$ for $R = 1$ and $R = 2.5$ on 20 points with latitude $\lvert v \rvert \le 1.3$ | $1 \times 10^{-15}$ (relative to $R$); $1 \times 10^{-6}$ (relative; $F$ absolute); $1 \times 10^{-6}$ (relative) |
| `test_central_differences_are_second_order` | observed order $\log_2(e_{h}/e_{h/2})$ of the error $e_h = \lvert K - 1 \rvert$ on the unit sphere at $(u, v) = (0.3, 0.4)$, $h = 0.02$ | within 1 % of 2 |
| `test_torus_curvature` | $K$ against $\cos v / (r(R + r\cos v))$ for $(R, r) = (2, 1)$ and $(3, 0.5)$, $v = k\pi/6$, $u = 0$ and $u = 1.1$, error divided by the largest $\lvert K \rvert = 1/(r(R - r))$; $K$ at $v = 0$ and $v = \pi$ against $1/(r(R + r))$ and $-1/(r(R - r))$; the sign of $K$ on each half | $1 \times 10^{-6}$; $1 \times 10^{-6}$ (relative); exact |
| `test_saddle_curvature` | $K$ against $-1/(1 + x^2 + y^2)^2$ on a $6 \times 6$ grid of $x, y \in [-2, 1.5]$ | $1 \times 10^{-6}$ (relative) |
| `test_curvature_does_not_depend_on_parametrization` | hemisphere graph $K$ against $1/R^2$ for $u^2 + v^2 \le R^2/2$; polar saddle $K$ at $(\rho, \theta)$ against graph saddle $K$ at $(\rho\cos\theta, \rho\sin\theta)$ for $\rho = 0.3, 1, 2$; $G$ of the two saddles differs by more than 0.1 | $1 \times 10^{-6}$ (relative); exact |
| `test_christoffel_symbols` | the six symbols of the sphere of radius 2.5 and the torus $(2, 1)$ at six points against the closed forms | $1 \times 10^{-9}$ (absolute) |
| `test_sphere_geodesics_are_great_circles` | for $R = 1$ and 2.5, five directions and lengths $0.5 R, \dots, 3R$: the great-circle distance between the ends against the length; the end point against $\cos(t/R)\, p + R\sin(t/R)\, w$ | $1 \times 10^{-8} R$ |
| `test_clairaut_relation` | 14 geodesics of length 40 on two tori: $\rho^2 \dot u$ against its first value, the squared speed against 1, $\rho \ge \lvert c \rvert$; the inner equator is crossed if and only if $\lvert c \rvert < R - r$ | $1 \times 10^{-8}$; $1 \times 10^{-8}$; $1 \times 10^{-8}$; exact |
| `test_sphere_meshes` | icosahedron after 0 to 5 refinements: $V = 10 \cdot 4^k + 2$, $E = 30 \cdot 4^k$, $F = 20 \cdot 4^k$, $\chi = 2$; the vertices lie on the unit sphere | exact; $1 \times 10^{-14}$ |
| `test_grid_meshes` | 7 grid sizes, each refined 0 to 3 times: torus $\chi = 0$, open grid $\chi = 1$, grid closed in one direction $\chi = 0$; boundary edges only where there is a boundary | exact |
| `test_connected_sum` | sphere # sphere, sphere # torus, torus # torus and three tori, refined 0 to 2 times: 2, 0, $-2$, $-4$ | exact |
| `test_midpoint_counts` | counts after one refinement against $V + E$, $2E + 3F$, $4F$ | exact |
| `test_angle_defects` | the sum of the defects against $2\pi(V - E + F)$ for 6 spheres, 15 grids (torus, annulus, disc) and a double torus, as built and with every vertex moved at random | $1 \times 10^{-6}$ (absolute) |
| `test_defects_approach_curvature` | the defects of the upper half of the sphere refined 5 times against $2\pi$ | 1 % |
| `test_closed_surfaces` | $\int K\, dA$ over the sphere against $4\pi$ and over the torus against 0 | $1 \times 10^{-6}$ (absolute) |
| `test_region_with_boundary` | the three terms against $2\pi$ for two rectangles on the sphere, the torus and the saddle in two parametrizations; the curvature inside against $(u_1 - u_0)(\sin v_1 - \sin v_0)$ on the first two; the sides against 0 on the graph $z = xy$, whose coordinate lines are straight; every term counts in polar coordinates | $1 \times 10^{-6}$ (absolute); more than 0.01 |
| `test_latitude_circles` | the rotation around circles of latitude $v_0$ against $2\pi(1 - \sin v_0)$, for two radii and six latitudes | $1 \times 10^{-6}$ (absolute) |
| `test_loops_with_curvature` | the rotation around 5 ellipses on the sphere and the torus against $\int \cos v\, du\, dv$, and around 6 circles on the saddle against $2\pi(1/\sqrt{1 + \rho^2} - 1)$, some of them run backwards | $1 \times 10^{-6}$ (absolute) |
| `test_transport_keeps_lengths_and_angles` | the products of two vectors before and after a loop on the sphere, the torus and the saddle; both turn by the same angle | $1 \times 10^{-8}$ (absolute) |
| `test_rectangle_on_torus` | the rotation around a rectangle of parameters against $(u_1 - u_0)(\sin v_1 - \sin v_0)$ | $1 \times 10^{-6}$ (absolute) |
| `test_defect_equals_area` | 300 random triangles with $\lvert z \rvert \le 0.9$: $\pi$ minus the angles against the area, and the area against an integral in polar coordinates around one corner | $1 \times 10^{-8}$ (absolute) |
| `test_triangle_2_3_7` | the triangle with the angles $\pi/2, \pi/3, \pi/7$ built from its sides: the angles, and the area against $\pi/42$ | $1 \times 10^{-8}$ (relative; area absolute) |
| `test_distance` | $d(0, r)$ against $\ln\frac{1 + r}{1 - r}$; the law of cosines on 200 triangles; distance, angle and area after moving the triangle | $1 \times 10^{-12}$ (absolute); $1 \times 10^{-8}$ (relative); $1 \times 10^{-8}$ (absolute) |
| `test_segment_is_geodesic` | points of 200 segments against the circle orthogonal to the unit circle; the distances to both ends add up | $1 \times 10^{-12}$; $1 \times 10^{-8}$ (absolute) |
| `test_worse_keeps_nan` | the helper `worse` that folds the largest error: `worse(NaN, 1)` and `worse(1, NaN)` are NaN, so an error seeded with NaN for a refused call stays NaN; `worse(1, 2)` and `worse(2, 1)` are 2 | exact |

## Public functions that state no law

These are plumbing; they appear here so that the check can tell "not a law" from "forgotten".

| Function | What it is |
|---|---|
| `src/mesh.c#mesh_free` | releases a mesh |
| `src/svg.c#svg_plot` | writes the line and point charts of this handbook (`make theory-figs`) |
