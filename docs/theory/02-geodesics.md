# 2. Geodesics

A geodesic is the curve a point follows on a surface when nothing turns it to the left or to the right: a great circle on the sphere, and on a torus curves that either wind around the tube or stay on its outside. It is computed here from the geodesic equations, with Christoffel symbols taken from the parametrization by differences, for any surface of the atlas. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S05 — The geodesic equations, and great circles on the sphere

**Statement.** A curve $(u(t), v(t))$ of constant speed on a surface $r(u, v)$ is a geodesic if and only if, with $x^1 = u$, $x^2 = v$,

$$\ddot x^k + \sum_{i, j} \Gamma^k_{ij}\, \dot x^i \dot x^j = 0, \qquad \Gamma^k_{ij} = \sum_l g^{kl}\, r_{ij} \cdot r_l,$$

where $g^{kl}$ is the inverse of the first fundamental form. On the sphere of radius $R$ the geodesic that leaves $p$ in the unit direction $w$ is the great circle

$$\gamma(t) = \cos(t / R)\, p + R \sin(t / R)\, w,$$

so after a length $t < \pi R$ the great-circle distance between its ends is $t$.

![Geodesics of the sphere and great circles](figures/geodesic-sphere.svg)

*Figure: latitude against longitude along three geodesics that leave the point $(0, 0)$ of the unit sphere at 20°, 40° and 60° to the equator: integrated (dots) and the great circles (lines).*

**Assumptions and where they break.** The surface is regular and three times differentiable along the curve. The coordinates of the sphere are singular at the poles, where $\Gamma^u_{uv} = -\tan v$ grows without bound; the geodesics of the checks stay at $\lvert v \rvert \le 1.2$. Beyond the length $\pi R$ the great circle is still a geodesic but no longer the shortest way.

**Proof outline.** The acceleration of $r(u(t), v(t))$ is $\sum r_k \ddot x^k + \sum r_{ij} \dot x^i \dot x^j$. A geodesic is a curve whose acceleration has no tangential part; taking the product with $r_l$ and multiplying by $g^{kl}$ gives the equations. For the great circle $\ddot \gamma = -\gamma / R^2$ points along the normal, and the solution of the equations with given start and direction is unique. See do Carmo, *Differential Geometry of Curves and Surfaces*, section 4-4.

**Code.** `christoffel_symbols` in `src/geodesic.c` computes the first and second derivatives of $r$ by central differences of sixth order with step 0.02, whose truncation and rounding errors are both near $10^{-12}$, and solves for the six symbols. `geodesic` integrates the equations with the classical Runge–Kutta method of fourth order; `unit_direction` gives the coordinates of the unit tangent vector at an angle to $r_u$.

**Numerical check.** `test_christoffel_symbols`: the six symbols equal the closed forms of the sphere ($\Gamma^u_{uv} = -\tan v$, $\Gamma^v_{uu} = \sin v \cos v$, the others 0) and of the torus ($\Gamma^u_{uv} = -r \sin v / (R + r\cos v)$, $\Gamma^v_{uu} = (R + r \cos v) \sin v / r$) within $1 \times 10^{-9}$. `test_sphere_geodesics_are_great_circles`: for spheres of radius 1 and 2.5, five directions and lengths up to $3R$, the great-circle distance between the ends equals the length, and the end lies at $\gamma(t)$, both within $1 \times 10^{-8}$ of the radius.

## S06 — Clairaut's relation on the torus

**Statement.** On a surface of revolution let $\rho$ be the distance from the axis and $\psi$ the angle between a geodesic and the circle of latitude. Then

$$\rho \cos \psi = c$$

is constant along the geodesic. On the torus $\rho = R + r\cos v$, so a geodesic with $\lvert c \rvert < R - r$ winds around the tube, and one with $\lvert c \rvert > R - r$ stays where $\rho \ge \lvert c \rvert$ and never reaches the inner equator.

![Geodesics of the torus](figures/geodesic-torus.svg)

*Figure: the angle $v$ around the tube against the length along geodesics of the torus $(R, r) = (2, 1)$ that start on the outer equator. The one that starts steeply ($c = 0.6 < R - r = 1$) runs through the inner equator $v = \pi$, the others ($c = 1.5$ and $2.5$) swing about the outer one.*

**Assumptions and where they break.** The relation needs the rotational symmetry; on a surface without it nothing of the kind is conserved. It is necessary but not sufficient: every circle of latitude satisfies it, but only those where $\rho$ is stationary, here the two equators, are geodesics. A geodesic with $\lvert c \rvert = R - r$ approaches the inner equator without reaching it.

**Proof outline.** With $E = \rho(v)^2$, $F = 0$ and $G$ independent of $u$, the first geodesic equation reads $\frac{d}{dt}(\rho^2 \dot u) = 0$. For unit speed $\rho \dot u = \cos \psi$, so $\rho^2 \dot u = \rho \cos \psi$. Since $\lvert \cos \psi \rvert \le 1$, $\rho \ge \lvert c \rvert$ everywhere. See do Carmo, section 4-4, example 5.

**Code.** `geodesic` as for S05; `clairaut_constant` returns $\rho^2 \dot u = r_u \cdot \dot r$ for a point and a velocity, with $r_u$ from the same differences.

**Numerical check.** `test_clairaut_relation`: along seven geodesics of length 40 on each of the tori $(2, 1)$ and $(3, 0.5)$, $\rho^2 \dot u$, evaluated in the test from the closed form of $\rho$, stays within $1 \times 10^{-8}$ of its first value and the speed within $1 \times 10^{-8}$ of 1; the model's `clairaut_constant` agrees; $\rho$ never falls below $\lvert c \rvert - 10^{-8}$; and the geodesic crosses the inner equator exactly when $\lvert c \rvert < R - r$.
