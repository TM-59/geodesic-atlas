/* Geodesics by the Runge-Kutta method: docs/theory/02-geodesics.md. */
#include "geodesic.h"

#include <math.h>

/* First and second derivatives of the parametrization at one point. */
typedef struct {
    Vec3 u, v, uu, uv, vv;
} Jet;

static double dot(Vec3 p, Vec3 q)
{
    return p.x * q.x + p.y * q.y + p.z * q.z;
}

/* p += a q */
static void add(Vec3 *p, double a, Vec3 q)
{
    p->x += a * q.x;
    p->y += a * q.y;
    p->z += a * q.z;
}

/* Sixth-order central differences: the weights of f(k h) for k = 0..3, the first derivative being
 * odd and the second even in k. Truncation (h^6) and rounding (eps / h^2) are both near 1e-12. */
static const double STEP = 0.02;
static const double FIRST[4] = {0, 3.0 / 4, -3.0 / 20, 1.0 / 60};
static const double SECOND[4] = {-49.0 / 18, 3.0 / 2, -3.0 / 20, 1.0 / 90};

static Jet derivatives(const Surface *s, double u, double v)
{
    Jet d = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    const double h = STEP, hh = h * h;
    for (int i = -3; i <= 3; i++) {
        int k = i < 0 ? -i : i, sign = i < 0 ? -1 : 1;
        Vec3 pu = surface_point(s, u + i * h, v), pv = surface_point(s, u, v + i * h);
        add(&d.u, sign * FIRST[k] / h, pu);
        add(&d.v, sign * FIRST[k] / h, pv);
        add(&d.uu, SECOND[k] / hh, pu);
        add(&d.vv, SECOND[k] / hh, pv);
        for (int j = -3; j <= 3 && i != 0; j++) {
            if (j != 0) {
                double w = sign * FIRST[k] * (j < 0 ? -FIRST[-j] : FIRST[j]);
                add(&d.uv, w / hh, surface_point(s, u + i * h, v + j * h));
            }
        }
    }
    return d;
}

Christoffel christoffel_symbols(const Surface *s, double u, double v)
{
    Jet d = derivatives(s, u, v);
    double E = dot(d.u, d.u), F = dot(d.u, d.v), G = dot(d.v, d.v), det = E * G - F * F;
    /* r_ij = Gamma^u_ij r_u + Gamma^v_ij r_v + normal part; solve for each second derivative. */
#define UPPER_U(q) ((G * dot(q, d.u) - F * dot(q, d.v)) / det)
#define UPPER_V(q) ((E * dot(q, d.v) - F * dot(q, d.u)) / det)
    Christoffel c = {UPPER_U(d.uu), UPPER_U(d.uv), UPPER_U(d.vv),
                     UPPER_V(d.uu), UPPER_V(d.uv), UPPER_V(d.vv)};
#undef UPPER_U
#undef UPPER_V
    return c;
}

GeodesicState unit_direction(const Surface *s, double u, double v, double angle)
{
    Jet d = derivatives(s, u, v);
    double E = dot(d.u, d.u), F = dot(d.u, d.v), G = dot(d.v, d.v);
    /* The unit vectors r_u / |r_u| and the part of r_v orthogonal to r_u, normalised. */
    double height = sqrt(G - F * F / E);
    GeodesicState x = {u, v, cos(angle) / sqrt(E) - sin(angle) * F / (E * height),
                       sin(angle) / height};
    return x;
}

static GeodesicState rate(const Surface *s, GeodesicState x)
{
    Christoffel c = christoffel_symbols(s, x.u, x.v);
    double uu = x.du * x.du, uv = 2 * x.du * x.dv, vv = x.dv * x.dv;
    GeodesicState r = {x.du, x.dv, -(c.u_uu * uu + c.u_uv * uv + c.u_vv * vv),
                       -(c.v_uu * uu + c.v_uv * uv + c.v_vv * vv)};
    return r;
}

/* x + h k */
static GeodesicState shifted(GeodesicState x, double h, GeodesicState k)
{
    GeodesicState y = {x.u + h * k.u, x.v + h * k.v, x.du + h * k.du, x.dv + h * k.dv};
    return y;
}

GeodesicState geodesic(const Surface *s, GeodesicState x, double t, int steps)
{
    double h = t / steps;
    for (int i = 0; i < steps; i++) {
        GeodesicState a = rate(s, x);
        GeodesicState b = rate(s, shifted(x, h / 2, a));
        GeodesicState c = rate(s, shifted(x, h / 2, b));
        GeodesicState d = rate(s, shifted(x, h, c));
        x = shifted(shifted(x, h / 6, a), h / 3, b);
        x = shifted(shifted(x, h / 3, c), h / 6, d);
    }
    return x;
}

double clairaut_constant(const Surface *s, GeodesicState x)
{
    Jet d = derivatives(s, x.u, x.v);
    return dot(d.u, d.u) * x.du + dot(d.u, d.v) * x.dv;
}
