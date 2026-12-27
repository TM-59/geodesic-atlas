/* Parallel transport of tangent vectors along a path. Theory: docs/theory/05-holonomy.md. */
#ifndef HOLONOMY_H
#define HOLONOMY_H

#include "geodesic.h"

/* The tangent vector u r_u + v r_v. */
typedef struct {
    double u, v;
} TangentVector;

/* A path: the point and the velocity in the parameters at t in [0, 1]; data is passed through. */
typedef GeodesicState (*Path)(const void *data, double t);

/* The vector w at the start of the path carried to its end in the given number of steps. */
TangentVector parallel_transport(const Surface *s, Path path, const void *data, int steps,
                                 TangentVector w);

/* The angle in (-pi, pi] from p to q at the point (u, v), positive from r_u towards r_v. */
double rotation_angle(const Surface *s, double u, double v, TangentVector p, TangentVector q);

#endif
