/* Stubs: the model is not written yet, so every check against theory fails. */
#include "surface.h"

#include <math.h>

Surface sphere(double radius)
{
    Surface s = {0, radius, 0};
    return s;
}

Surface sphere_graph(double radius)
{
    Surface s = {0, radius, 0};
    return s;
}

Surface torus(double centre, double tube)
{
    Surface s = {0, centre, tube};
    return s;
}

Surface saddle(void)
{
    Surface s = {0, 0, 0};
    return s;
}

Surface saddle_polar(void)
{
    Surface s = {0, 0, 0};
    return s;
}

Vec3 surface_point(const Surface *s, double u, double v)
{
    (void)s;
    (void)u;
    (void)v;
    Vec3 p = {NAN, NAN, NAN};
    return p;
}

FundamentalForms fundamental_forms(const Surface *s, double u, double v, double h)
{
    (void)s;
    (void)u;
    (void)v;
    (void)h;
    FundamentalForms f = {NAN, NAN, NAN, NAN, NAN, NAN};
    return f;
}

double curvature_from_forms(FundamentalForms f)
{
    (void)f;
    return NAN;
}

double gaussian_curvature(const Surface *s, double u, double v, double h)
{
    (void)s;
    (void)u;
    (void)v;
    (void)h;
    return NAN;
}
