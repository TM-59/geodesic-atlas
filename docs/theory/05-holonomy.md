# 5. Parallel transport and holonomy

Carry an arrow along a closed path on a surface without ever turning it, and it comes back turned. The angle does not depend on the arrow, only on the curvature the path encloses: this is how a Foucault pendulum measures the latitude. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S10 — The rotation around a loop is the enclosed curvature

**Statement.** A tangent vector $w = w^u r_u + w^v r_v$ is parallel along the curve $x(t)$ if

$$\dot w^k + \sum_{i, j} \Gamma^k_{ij}\, \dot x^i w^j = 0.$$

Parallel transport keeps lengths and angles. Around a closed curve that bounds a disc $D$ on its left it rotates every tangent vector by the same angle,

$$\alpha = \int_D K\, dA \pmod{2\pi},$$

counted from $r_u$ towards $r_v$. For the circle of latitude $v_0$ on a sphere of any radius, $\alpha = 2\pi(1 - \sin v_0)$.

![Rotation of a transported vector against the enclosed curvature](figures/holonomy.svg)

*Figure: the rotation found by transporting a vector around circles of latitude on the sphere, ellipses in the parameters of the torus and circles on the saddle, against the integral of $K$ over the enclosed region, on the line $y = x$. Every loop encloses less than $\pi$ in absolute value, so the angle is read off without adding turns. The saddle turns the vector backwards.*

**Assumptions and where they break.** The loop bounds a disc; around the hole of a torus there is no enclosed region and the statement says nothing. The rotation is known only up to full turns. The transport equation is integrated in coordinates, so the loop has to avoid their singular points, although the region may contain them: the circle of latitude encloses the pole.

**Proof outline.** The equation says that the derivative of $w$ in space has no tangential part, so $\frac{d}{dt}(w \cdot w') = 0$ for two parallel fields. The angle between a parallel vector and the tangent of the curve changes at the rate $-k_g$; after one turn around $D$ the tangent has itself turned by $2\pi$ (corners included), and so the vector by $2\pi - \int k_g\, ds - \sum \alpha_i = \int_D K\, dA$ by the Gauss–Bonnet theorem (S09). See do Carmo, *Differential Geometry of Curves and Surfaces*, sections 4-4 and 4-5.

**Code.** `parallel_transport` in `src/holonomy.c` integrates the two equations along a path given as a function, with the symbols of `christoffel_symbols` and the Runge–Kutta method of fourth order; `rotation_angle` measures the signed angle between two tangent vectors at a point.

**Numerical check.** `test_latitude_circles`: on spheres of radius 1 and 2.5 and at six latitudes the rotation equals $2\pi(1 - \sin v_0)$ within $1 \times 10^{-6}$. `test_loops_with_curvature`: for ellipses in the parameters on the sphere and the torus, where $K\, dA = \cos v\, du\, dv$, and for circles of radius $\rho$ on the saddle, where $\int K\, dA = 2\pi(1/\sqrt{1 + \rho^2} - 1)$, the rotation equals the enclosed curvature within $1 \times 10^{-6}$, and a loop run backwards gives the opposite angle. `test_transport_keeps_lengths_and_angles`: two vectors keep their lengths and their angle within $1 \times 10^{-8}$ and turn by the same angle. `test_rectangle_on_torus`: around a rectangle of parameters, side by side, the rotation is $(u_1 - u_0)(\sin v_1 - \sin v_0)$ within $1 \times 10^{-6}$.
