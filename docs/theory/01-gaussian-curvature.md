# 1. Gaussian curvature of surfaces

The Gaussian curvature $K$ measures how a surface bends at a point: it is the product of the two principal curvatures, positive where the surface lies on one side of its tangent plane (a sphere, the outside of a doughnut), negative where it crosses it (a saddle), zero where it bends in one direction only (a cylinder). It is computed here from a parametrization $r(u, v)$ by central differences and compared with the closed forms of three surfaces. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S01 — The formula from the fundamental forms, and the sphere

**Statement.** At a regular point of a surface $r(u, v)$, with $E, F, G$ and $L, M, N$ the coefficients of the first and second fundamental forms,

$$K = \kappa_1 \kappa_2 = \frac{LN - M^2}{EG - F^2}.$$

The sphere of radius $R$, $r(u, v) = (R\cos v\cos u,\ R\cos v\sin u,\ R\sin v)$ with longitude $u$ and latitude $v$, has $E = R^2\cos^2 v$, $F = 0$, $G = R^2$, $L = -R\cos^2 v$, $M = 0$, $N = -R$ (for the outward normal) and therefore

$$K = \frac{R^2\cos^2 v}{R^4\cos^2 v} = \frac{1}{R^2}$$

at every point. With derivatives replaced by central differences of step $h$, the computed $K$ differs from the exact one by $c\,h^2 + O(h^4)$ as long as rounding is negligible.

![Gaussian curvature of two spheres against latitude](figures/sphere.svg)

*Figure: $K$ computed by central differences (dots) against the latitude $v$ for spheres of radius 1 and 2.5, and the constants $1/R^2$ (lines).*

![Error of the computed curvature against the step](figures/step-order.svg)

*Figure: $\log_{10}$ of the error $\lvert K - 1 \rvert$ on the unit sphere at $(u, v) = (0.3, 0.4)$ against $\log_{10} h$ (dots), and a line of slope 2. For large $h$ the truncation error $c\,h^2$ dominates; for small $h$ rounding, which grows like $\varepsilon / h^2$, takes over.*

**Assumptions and where they break.** $r$ is three times continuously differentiable and regular ($EG - F^2 > 0$). On the sphere the parametrization is singular at the poles $v = \pm\pi/2$, where $E = 0$ and the normal is undefined; the formula needs a regular point, not a different curvature, so the checks stay at $\lvert v \rvert \le 1.3$. The second differences lose about half the significant digits to rounding: with $\varepsilon \approx 2.2 \times 10^{-16}$ the rounding error of $r_{uu}$ is of order $\varepsilon \lvert r \rvert / h^2$, so a step $h$ much smaller than $\varepsilon^{1/4}$ makes $K$ worse, not better.

**Proof outline.** The shape operator maps a tangent vector to the derivative of the normal along it; in the basis $r_u, r_v$ its matrix is $\mathrm{I}^{-1}\mathrm{II}$ with $\mathrm{I} = \begin{pmatrix} E & F \\ F & G \end{pmatrix}$ and $\mathrm{II} = \begin{pmatrix} L & M \\ M & N \end{pmatrix}$. Its eigenvalues are the principal curvatures, so $K = \det(\mathrm{I}^{-1}\mathrm{II}) = \det \mathrm{II} / \det \mathrm{I}$. Reversing the normal changes the sign of $L, M, N$ and leaves $LN - M^2$ unchanged. For the sphere, $r_u = R\cos v\,(-\sin u, \cos u, 0)$, $r_v = R(-\sin v\cos u, -\sin v\sin u, \cos v)$ and $n = r / R$, from which the six coefficients follow. A central difference $(f(u + h) - f(u - h))/(2h)$ errs by $\frac{h^2}{6} f''' + O(h^4)$ and the second difference by $\frac{h^2}{12} f'''' + O(h^4)$, so each coefficient, and $K$ as a smooth function of them, errs by $O(h^2)$. See do Carmo, *Differential Geometry of Curves and Surfaces*, section 3-3.

**Code.** `surface_point` evaluates a surface; `sphere` returns the sphere of a given radius. `fundamental_forms` in `src/surface.c` computes $r_u, r_v, r_{uu}, r_{uv}, r_{vv}$ by central differences of step $h$ (the mixed derivative from the four corner points) and returns $E, F, G, L, M, N$; `curvature_from_forms` evaluates $(LN - M^2)/(EG - F^2)$ and `gaussian_curvature` chains the two.

**Numerical check.** `test_curvature_formula` checks `curvature_from_forms` on hand-made forms. `test_sphere_curvature`: with $h = 10^{-4}$, $E$ and $G$ equal $R^2\cos^2 v$ and $R^2$ within a relative $1 \times 10^{-6}$, $\lvert F \rvert \le 10^{-6}$, and $K$ equals $1/R^2$ within a relative $1 \times 10^{-6}$ on 20 points for $R = 1$ and $R = 2.5$. `test_central_differences_are_second_order`: from $h = 0.02$ to $h = 0.01$ the error falls by a factor whose base-2 logarithm is within 1 % of 2.

## S02 — The torus

**Statement.** The torus with centre-line radius $R$ and tube radius $r$, $0 < r < R$,

$$r(u, v) = \big((R + r\cos v)\cos u,\ (R + r\cos v)\sin u,\ r\sin v\big),$$

has $E = (R + r\cos v)^2$, $F = 0$, $G = r^2$, $L = -\cos v\,(R + r\cos v)$, $M = 0$, $N = -r$ and

$$K = \frac{\cos v}{r\,(R + r\cos v)}.$$

$K$ is largest, $\frac{1}{r(R + r)}$, on the outer equator $v = 0$, smallest, $-\frac{1}{r(R - r)}$, on the inner equator $v = \pi$, positive for $\lvert v \rvert < \pi/2$, negative for $\lvert v \rvert > \pi/2$ and zero on the top and bottom circles $v = \pm\pi/2$. It does not depend on $u$.

![Gaussian curvature of the torus around the tube](figures/torus.svg)

*Figure: $K$ computed by central differences (dots) against the angle $v$ around the tube for $(R, r) = (2, 1)$ and $(3, 0.5)$, and the closed form (lines). The dashed line marks $v = \pi/2$, the top circle, where $K = 0$.*

**Assumptions and where they break.** $R > r$, so the torus does not cross itself and the parametrization is regular everywhere ($EG - F^2 = r^2(R + r\cos v)^2 > 0$). For $R = r$ the inner equator collapses to a point and $K$ is unbounded there; for $R < r$ the surface intersects itself (a spindle torus). Near $v = \pm\pi/2$, $K$ is close to zero, so the check compares errors with the largest $\lvert K \rvert$ rather than with $K$ itself.

**Proof outline.** $r_u = (R + r\cos v)(-\sin u, \cos u, 0)$ and $r_v = r(-\sin v\cos u, -\sin v\sin u, \cos v)$ are orthogonal, which gives $E, F, G$. The outward normal is $n = (\cos v\cos u, \cos v\sin u, \sin v)$; with $r_{uu} = -(R + r\cos v)(\cos u, \sin u, 0)$, $r_{uv} = r\sin v(\sin u, -\cos u, 0)$ and $r_{vv} = -r(\cos v\cos u, \cos v\sin u, \sin v)$ the dot products give $L, M, N$, and S01 gives $K = \frac{\cos v\,(R + r\cos v)\,r}{r^2 (R + r\cos v)^2}$. See do Carmo, section 3-3, example 4.

**Code.** `torus` in `src/surface.c` returns the torus with the given radii; `gaussian_curvature` computes $K$ as in S01.

**Numerical check.** `test_torus_curvature`: for $(R, r) = (2, 1)$ and $(3, 0.5)$, at $v = k\pi/6$ for $k = -6, \dots, 6$ and $u = 0$ and $u = 1.1$, the error of $K$ divided by $1/(r(R - r))$ is at most $1 \times 10^{-6}$; $K$ at $v = 0$ and $v = \pi$ equals $1/(r(R + r))$ and $-1/(r(R - r))$ within a relative $1 \times 10^{-6}$; $K > 0$ at every sample with $\lvert v \rvert < \pi/2$ and $K < 0$ at every sample with $\lvert v \rvert > \pi/2$.

## S03 — The saddle

**Statement.** The hyperbolic paraboloid $z = xy$, as the graph $r(x, y) = (x, y, xy)$, has

$$K = -\frac{1}{(1 + x^2 + y^2)^2}.$$

It is negative at every point, equals $-1$ at the origin and tends to 0 like $-1/\rho^4$ with the distance $\rho = \sqrt{x^2 + y^2}$ from the axis.

![Gaussian curvature of the saddle against the distance from the axis](figures/saddle.svg)

*Figure: $K$ computed by central differences along three directions from the origin (dots) against $\rho$, and $-1/(1 + \rho^2)^2$ (line). The three directions give the same values: $K$ depends on $\rho$ only.*

**Assumptions and where they break.** A graph $z = f(x, y)$ is regular everywhere, so there is no singular point. The formula is specific to $f = xy$; for a general graph $K = (f_{xx} f_{yy} - f_{xy}^2)/(1 + f_x^2 + f_y^2)^2$.

**Proof outline.** For a graph, $r_x = (1, 0, f_x)$, $r_y = (0, 1, f_y)$, so $E = 1 + f_x^2$, $F = f_x f_y$, $G = 1 + f_y^2$ and $EG - F^2 = 1 + f_x^2 + f_y^2$. The unit normal is $(-f_x, -f_y, 1)/\sqrt{1 + f_x^2 + f_y^2}$ and $r_{xx} = (0, 0, f_{xx})$ and so on, so $L, M, N = (f_{xx}, f_{xy}, f_{yy})/\sqrt{1 + f_x^2 + f_y^2}$ and S01 gives the general formula above. With $f = xy$: $f_x = y$, $f_y = x$, $f_{xx} = f_{yy} = 0$ and $f_{xy} = 1$. See do Carmo, section 3-3.

**Code.** `saddle` in `src/surface.c` returns the graph of $xy$; `gaussian_curvature` computes $K$ as in S01.

**Numerical check.** `test_saddle_curvature`: on the $6 \times 6$ grid $x, y \in \{-2, -1, -0.3, 0, 0.5, 1.5\}$, $K$ equals $-1/(1 + x^2 + y^2)^2$ within a relative $1 \times 10^{-6}$.

## S04 — The curvature does not depend on the parametrization

**Statement.** If $\tilde r(s, t) = r(u(s, t), v(s, t))$ is a regular reparametrization of the same surface, the Gaussian curvature of $\tilde r$ at $(s, t)$ equals that of $r$ at $(u, v)$, although $E, F, G$ and $L, M, N$ change. In particular the upper hemisphere as the graph $(u, v, \sqrt{R^2 - u^2 - v^2})$ has $K = 1/R^2$ like the spherical coordinates of S01, and the saddle in polar coordinates, $(\rho\cos\theta,\ \rho\sin\theta,\ \rho^2\cos\theta\sin\theta)$, has at $(\rho, \theta)$ the curvature of the graph of S03 at $(\rho\cos\theta, \rho\sin\theta)$.

![First fundamental form and curvature of the saddle in two parametrizations](figures/invariance.svg)

*Figure: along the ray $\theta = 1$ of the saddle, the coefficient $G$ of the graph parametrization and of the polar one (two different curves), and $K$ of both (dots for the polar one on the line for the graph): the forms differ, the curvature does not.*

**Assumptions and where they break.** The change of parameters is a diffeomorphism with non-zero Jacobian. The polar saddle is singular at $\rho = 0$ ($r_\theta = 0$) and the hemisphere graph at the rim $u^2 + v^2 = R^2$, where the derivatives of the square root blow up; the checks keep $\rho \ge 0.3$ and $u^2 + v^2 \le R^2/2$.

**Proof outline.** With $J$ the Jacobian of $(s, t) \mapsto (u, v)$, the forms transform as $\tilde{\mathrm{I}} = J^{\mathsf T} \mathrm{I} J$ and $\tilde{\mathrm{II}} = \pm J^{\mathsf T} \mathrm{II} J$ (the sign follows the orientation of the normal), so $\det \tilde{\mathrm{II}} / \det \tilde{\mathrm{I}} = (\det J)^2 \det \mathrm{II} / \big((\det J)^2 \det \mathrm{I}\big)$. More strongly, Gauss's Theorema Egregium says $K$ depends on $E, F, G$ and their derivatives only (do Carmo, section 4-3), so it is unchanged even by bending without stretching.

**Code.** `sphere_graph` and `saddle_polar` in `src/surface.c` return the two other parametrizations; `gaussian_curvature` is the same code as for S01–S03 and knows nothing about which parametrization it is given.

**Numerical check.** `test_curvature_does_not_depend_on_parametrization`: the hemisphere graph of radius 1 and 2 has $K = 1/R^2$ within a relative $1 \times 10^{-6}$ at points with $u^2 + v^2 \le R^2/2$; the polar saddle at $\rho = 0.3, 1, 2$ and $\theta = 0.2, 1, 2.5, 4$ has the curvature of the graph saddle at the same point within a relative $1 \times 10^{-6}$, while $G$ of the two differs by more than 0.1 at every one of those points.
