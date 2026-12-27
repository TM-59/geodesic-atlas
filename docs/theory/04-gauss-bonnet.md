# 4. The Gauss–Bonnet theorem

Curvature is measured at a point, the Euler characteristic counts the triangles of the whole surface. The theorem of Gauss and Bonnet says that the first, added up, gives the second: however a sphere is dented, its total curvature stays $4\pi$. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S08 — Triangulated surfaces: the angle defects add up to 2πχ

**Statement.** For a vertex $p$ of a triangulated surface let $\theta(p)$ be the sum of the angles of the triangles at $p$, and

$$K(p) = 2\pi - \theta(p) \ \text{ inside}, \qquad K(p) = \pi - \theta(p) \ \text{ on the boundary}.$$

Then $\sum_p K(p) = 2\pi\chi$, exactly, for any position of the vertices.

![Curvature of the torus accumulated around the tube](figures/gauss-bonnet-torus.svg)

*Figure: the curvature of the torus $(2, 1)$ between $-\pi$ and the angle $v$ around the tube: the sum of the angle defects of a mesh of 96 by 48 cells (dots) and the integral $2\pi (\sin v)$ of $K$ (line). The inner half contributes $-4\pi$, the outer half $4\pi$, the total is 0.*

**Assumptions and where they break.** Every triangle has a positive area, or its angles are not defined, every edge belongs to at most two triangles, and the triangles are listed with a consistent orientation. The defects approximate $\int K\, dA$ over the neighbourhood of a vertex on a fine mesh of good triangles, but their sum needs no such limit.

**Proof outline.** The angles of all triangles add up to $\pi F$. With $V_b$ boundary vertices, which are as many as the boundary edges, $\sum K(p) = 2\pi V - \pi V_b - \pi F$. Counting the sides of the triangles gives $3F = 2E - V_b$, so $\pi F = 2\pi E - \pi V_b - 2\pi F$, and the sum is $2\pi(V - E + F)$. See Banchoff, "Critical points and curvature for embedded polyhedra", *Journal of Differential Geometry* 1 (1967) 245–256.

**Code.** `angle_defects` in `src/gauss_bonnet.c` computes $K(p)$ for every vertex, with the angles from the arctangent of cross and dot product, and returns the sum.

**Numerical check.** `test_angle_defects`: for the sphere refined 0 to 5 times, torus meshes, an open grid, an annulus and a double torus, before and after every vertex is moved by a random amount, the sum equals $2\pi(V - E + F)$ within $1 \times 10^{-6}$. `test_defects_approach_curvature`: on the sphere refined 5 times the defects of the northern half, vertices on the equator counted half, add up to $2\pi$ within 1 %.

## S09 — Smooth regions with a boundary

**Statement.** For a region $D$ of a surface bounded by smooth arcs that meet at corners with turning angles $\alpha_i$,

$$\int_D K\, dA + \int_{\partial D} k_g\, ds + \sum_i \alpha_i = 2\pi \chi(D),$$

where $k_g$ is the geodesic curvature of the boundary, traversed with $D$ on the left. For a closed surface only the first term is left. For a rectangle of parameters $[u_0, u_1] \times [v_0, v_1]$ the right side is $2\pi$, and along the coordinate lines

$$k_g\, ds = \sqrt{EG - F^2}\ \frac{\Gamma^v_{uu}}{E}\, du \quad (v \text{ constant}), \qquad k_g\, ds = -\sqrt{EG - F^2}\ \frac{\Gamma^u_{vv}}{G}\, dv \quad (u \text{ constant}).$$

![The three terms for polar rectangles on the saddle](figures/gauss-bonnet-saddle.svg)

*Figure: the three terms for the regions $0.4 \le \rho \le a$, $0.2 \le \theta \le 1.1$ of the saddle $z = xy$ in polar coordinates, against $a$. The curvature inside becomes more negative, the corners turn by other angles than $\pi/2$ and the sides bend; the sum stays at $2\pi$.*

**Assumptions and where they break.** The parametrization is regular on the closed rectangle. The full sphere in longitude and latitude is singular at the poles, but the integral of $K\, dA = \cos v\, du\, dv$ exists and the quadrature never evaluates the poles themselves.

**Proof outline.** For a small triangle in orthogonal coordinates the formula follows from Green's theorem applied to $k_g\, ds$ and the turning of the tangent; adding the triangles of a triangulation of $D$ cancels the inner edges and leaves $2\pi(V - E + F)$. See do Carmo, *Differential Geometry of Curves and Surfaces*, section 4-5.

**Code.** `region_curvature` in `src/gauss_bonnet.c` integrates $K \sqrt{EG - F^2}$ over a rectangle of parameters by five-point Gauss quadrature in cells, with $K$ from `gaussian_curvature`; `boundary_curvature` integrates $k_g$ along the four sides with the symbols of `christoffel_symbols`; `corner_turning` adds the four turning angles.

**Numerical check.** `test_closed_surfaces`: the integral over the whole sphere is $4\pi$ and over the torus 0, within $1 \times 10^{-6}$. `test_region_with_boundary`: for two rectangles on each of the sphere, the torus, the saddle as a graph and the saddle in polar coordinates, the three terms add up to $2\pi$ within $1 \times 10^{-6}$. On the sphere and the torus $\int K\, dA = (u_1 - u_0)(\sin v_1 - \sin v_0)$ within $1 \times 10^{-6}$. The coordinate lines of the graph $z = xy$ are straight lines, so there the sides contribute 0 within $1 \times 10^{-6}$; in polar coordinates the sides, the inside and the deviation of the corners from $2\pi$ are all larger than 0.01.
