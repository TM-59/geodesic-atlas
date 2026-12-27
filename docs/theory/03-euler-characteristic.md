# 3. The Euler characteristic of meshes

Cut a surface into triangles and count: vertices minus edges plus faces. The three numbers depend on the triangulation, the result only on the surface. It is 2 for everything that can be deformed into a sphere and 0 for a torus. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S07 — V − E + F is an invariant of the surface

**Statement.** For a triangulated surface with $V$ vertices, $E$ edges and $F$ triangles,

$$\chi = V - E + F$$

does not depend on the triangulation. A closed orientable surface of genus $g$ (a sphere with $g$ handles) has $\chi = 2 - 2g$: 2 for the sphere, 0 for the torus, $-2$ for the double torus. Every boundary circle lowers it by one: a disc has $\chi = 1$, an annulus $\chi = 0$. Joining two closed surfaces by cutting a triangle out of each and gluing the edges gives

$$\chi(A \mathbin{\#} B) = \chi(A) + \chi(B) - 2.$$

![Euler characteristic at every refinement](figures/euler-characteristic.svg)

*Figure: $V - E + F$ after 0 to 4 refinements, each of which cuts every triangle into four, for a sphere, a disc, a torus and a double torus. The counts grow about fourfold at every step, the characteristic does not move.*

**Assumptions and where they break.** The mesh is a surface: every edge belongs to one triangle (on the boundary) or to two. Three triangles at an edge, or two parts that touch in a single vertex, still give a number $V - E + F$, but the formula with the genus does not apply. A vertex that belongs to no triangle must not be counted; `mesh_counts` ignores it.

**Proof outline.** Cutting every triangle into four by its edge midpoints gives $V' = V + E$, $E' = 2E + 3F$ and $F' = 4F$, so $V' - E' + F' = V - E + F$. In the same way every elementary change of a triangulation leaves $\chi$ unchanged, and two triangulations of a surface have a common refinement. Gluing along a triangle loses 3 vertices, 3 edges and 2 faces, which is 2 in total. See Hatcher, *Algebraic Topology*, section 2.2 (theorem 2.44); Richeson, *Euler's Gem*, chapters 12 and 17.

**Code.** `mesh_counts` in `src/mesh.c` sorts the edges of all triangles and counts the different ones, those of the boundary and the vertices in use. `mesh_sphere` refines an icosahedron and moves the vertices to the unit sphere; `mesh_grid` triangulates a rectangle of parameters of any surface of the atlas, closed up in either direction; `mesh_refine` cuts every triangle into four; `mesh_join` forms the connected sum.

**Numerical check.** `test_sphere_meshes`: for 0 to 5 refinements of the icosahedron $V = 10 \cdot 4^k + 2$, $E = 30 \cdot 4^k$, $F = 20 \cdot 4^k$, no boundary and $\chi = 2$. `test_grid_meshes`: torus grids of 7 sizes, each refined 0 to 3 times, have $\chi = 0$ and no boundary, an open grid has $\chi = 1$ and a grid closed in one direction $\chi = 0$ with a boundary. `test_connected_sum`: sphere with sphere, sphere with torus, torus with torus and three tori give 2, 0, $-2$ and $-4$ at every refinement. `test_midpoint_counts`: the counts after a refinement equal $V + E$, $2E + 3F$, $4F$.
