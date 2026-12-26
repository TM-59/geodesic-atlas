/* Parametrized surfaces and their Gaussian curvature: docs/theory/01-gaussian-curvature.md. */
#include "surface.h"

#include <math.h>

static Vec3 vec(double x, double y, double z)
{
    Vec3 p = {x, y, z};
    return p;
}

/* (a p + b q + c r) / d, the combinations the difference quotients need. */
static Vec3 comb(double a, Vec3 p, double b, Vec3 q, double c, Vec3 r, double d)
{
    return vec((a * p.x + b * q.x + c * r.x) / d, (a * p.y + b * q.y + c * r.y) / d,
               (a * p.z + b * q.z + c * r.z) / d);
}

static double dot(Vec3 p, Vec3 q)
{
    return p.x * q.x + p.y * q.y + p.z * q.z;
}

static Vec3 cross(Vec3 p, Vec3 q)
{
    return vec(p.y * q.z - p.z * q.y, p.z * q.x - p.x * q.z, p.x * q.y - p.y * q.x);
}

static Vec3 sphere_at(const Surface *s, double u, double v)
{
    return vec(s->a * cos(v) * cos(u), s->a * cos(v) * sin(u), s->a * sin(v));
}

static Vec3 sphere_graph_at(const Surface *s, double u, double v)
{
    return vec(u, v, sqrt(s->a * s->a - u * u - v * v));
}

static Vec3 torus_at(const Surface *s, double u, double v)
{
    double w = s->a + s->b * cos(v);
    return vec(w * cos(u), w * sin(u), s->b * sin(v));
}

static Vec3 saddle_at(const Surface *s, double u, double v)
{
    (void)s;
    return vec(u, v, u * v);
}

static Vec3 saddle_polar_at(const Surface *s, double u, double v)
{
    (void)s;
    return vec(u * cos(v), u * sin(v), u * u * cos(v) * sin(v));
}

Surface sphere(double radius)
{
    Surface s = {sphere_at, radius, 0};
    return s;
}

Surface sphere_graph(double radius)
{
    Surface s = {sphere_graph_at, radius, 0};
    return s;
}

Surface torus(double centre, double tube)
{
    Surface s = {torus_at, centre, tube};
    return s;
}

Surface saddle(void)
{
    Surface s = {saddle_at, 0, 0};
    return s;
}

Surface saddle_polar(void)
{
    Surface s = {saddle_polar_at, 0, 0};
    return s;
}

Vec3 surface_point(const Surface *s, double u, double v)
{
    return s->at(s, u, v);
}

FundamentalForms fundamental_forms(const Surface *s, double u, double v, double h)
{
    Vec3 c = surface_point(s, u, v);
    Vec3 e = surface_point(s, u + h, v), w = surface_point(s, u - h, v);
    Vec3 n = surface_point(s, u, v + h), so = surface_point(s, u, v - h);
    Vec3 ne = surface_point(s, u + h, v + h), nw = surface_point(s, u - h, v + h);
    Vec3 se = surface_point(s, u + h, v - h), sw = surface_point(s, u - h, v - h);

    /* First derivatives (f(+h) - f(-h)) / 2h, second (f(+h) - 2 f(0) + f(-h)) / h^2, mixed from the
     * four corners (f(+,+) - f(+,-) - f(-,+) + f(-,-)) / 4h^2. */
    Vec3 ru = comb(1, e, -1, w, 0, c, 2 * h);
    Vec3 rv = comb(1, n, -1, so, 0, c, 2 * h);
    Vec3 ruu = comb(1, e, -2, c, 1, w, h * h);
    Vec3 rvv = comb(1, n, -2, c, 1, so, h * h);
    Vec3 ruv = comb(1, comb(1, ne, -1, se, 0, c, 1), -1, comb(1, nw, -1, sw, 0, c, 1), 0, c,
                    4 * h * h);

    Vec3 normal = cross(ru, rv);
    double len = sqrt(dot(normal, normal));
    normal = vec(normal.x / len, normal.y / len, normal.z / len);

    FundamentalForms f = {dot(ru, ru),      dot(ru, rv),      dot(rv, rv),
                          dot(ruu, normal), dot(ruv, normal), dot(rvv, normal)};
    return f;
}

double curvature_from_forms(FundamentalForms f)
{
    return (f.L * f.N - f.M * f.M) / (f.E * f.G - f.F * f.F);
}

double gaussian_curvature(const Surface *s, double u, double v, double h)
{
    return curvature_from_forms(fundamental_forms(s, u, v, h));
}
