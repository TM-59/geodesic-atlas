/* Parametrized surfaces in R^3 and their Gaussian curvature from the two fundamental forms,
 * with derivatives by central differences. Theory: docs/theory/01-gaussian-curvature.md. */
#ifndef SURFACE_H
#define SURFACE_H

typedef struct {
    double x, y, z;
} Vec3;

typedef struct Surface Surface;

/* A surface r(u, v): at evaluates it, a and b are its shape parameters. */
struct Surface {
    Vec3 (*at)(const Surface *s, double u, double v);
    double a, b;
};

/* Coefficients of the first (E, F, G) and second (L, M, N) fundamental forms at one point. */
typedef struct {
    double E, F, G;
    double L, M, N;
} FundamentalForms;

/* Sphere of radius a: (a cos v cos u, a cos v sin u, a sin v), longitude u, latitude v. */
Surface sphere(double radius);

/* Upper hemisphere of radius a as the graph (u, v, sqrt(a^2 - u^2 - v^2)). */
Surface sphere_graph(double radius);

/* Torus ((a + b cos v) cos u, (a + b cos v) sin u, b sin v): centre-line radius a, tube radius b. */
Surface torus(double centre, double tube);

/* The saddle z = xy as the graph (u, v, u v). */
Surface saddle(void);

/* The same saddle in polar coordinates: (u cos v, u sin v, u^2 cos v sin v). */
Surface saddle_polar(void);

/* r(u, v). */
Vec3 surface_point(const Surface *s, double u, double v);

/* E, F, G, L, M, N at (u, v) with central differences of step h; the normal is r_u x r_v / |r_u x r_v|. */
FundamentalForms fundamental_forms(const Surface *s, double u, double v, double h);

/* (LN - M^2) / (EG - F^2). */
double curvature_from_forms(FundamentalForms f);

/* The Gaussian curvature at (u, v): curvature_from_forms of fundamental_forms with step h. */
double gaussian_curvature(const Surface *s, double u, double v, double h);

#endif
