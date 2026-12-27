/* Geodesics of a parametrized surface from its Christoffel symbols.
 * Theory: docs/theory/02-geodesics.md. */
#ifndef GEODESIC_H
#define GEODESIC_H

#include "surface.h"

/* The Christoffel symbols of the second kind; k_ij is the symbol with upper index k. */
typedef struct {
    double u_uu, u_uv, u_vv;
    double v_uu, v_uv, v_vv;
} Christoffel;

/* A point of a curve on the surface and its velocity in the coordinates u, v. */
typedef struct {
    double u, v, du, dv;
} GeodesicState;

/* The symbols at (u, v), with derivatives of the parametrization by sixth-order differences. */
Christoffel christoffel_symbols(const Surface *s, double u, double v);

/* The point (u, v) with the unit velocity at the given angle from r_u towards r_v. */
GeodesicState unit_direction(const Surface *s, double u, double v, double angle);

/* Follows the geodesic from start for the parameter length t in the given number of Runge-Kutta
 * steps; t is the length of the curve when the velocity is a unit vector. */
GeodesicState geodesic(const Surface *s, GeodesicState start, double t, int steps);

/* The product of r_u with the velocity: rho cos(psi) at unit speed on a surface of revolution. */
double clairaut_constant(const Surface *s, GeodesicState x);

#endif
