/* The terms of the Gauss-Bonnet theorem. Theory: docs/theory/04-gauss-bonnet.md. */
#ifndef GAUSS_BONNET_H
#define GAUSS_BONNET_H

#include "mesh.h"

/* Writes 2 pi (pi on the boundary) minus the angles of the triangles at each vertex and returns the
 * sum. A vertex without a triangle gets 0. Returns NaN when memory runs out. */
double angle_defects(const Mesh *m, double *defect);

/* The integral of K dA over [u0, u1] x [v0, v1], by Gauss quadrature in cells x cells cells. */
double region_curvature(const Surface *s, double u0, double u1, double v0, double v1, int cells);

/* The integral of the geodesic curvature along the four sides of the rectangle, with the rectangle
 * on the left. */
double boundary_curvature(const Surface *s, double u0, double u1, double v0, double v1, int cells);

/* The sum of the turning angles at the four corners of the rectangle. */
double corner_turning(const Surface *s, double u0, double u1, double v0, double v1);

#endif
