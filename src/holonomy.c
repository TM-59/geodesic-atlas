/* Parallel transport by the Runge-Kutta method: docs/theory/05-holonomy.md. */
#include "holonomy.h"

#include <math.h>

/* dw^k/dt = -Gamma^k_ij x'^i w^j at the point x with the symbols c. */
static TangentVector rate(Christoffel c, GeodesicState x, TangentVector w)
{
    double uu = x.du * w.u, uv = x.du * w.v + x.dv * w.u, vv = x.dv * w.v;
    TangentVector r = {-(c.u_uu * uu + c.u_uv * uv + c.u_vv * vv),
                       -(c.v_uu * uu + c.v_uv * uv + c.v_vv * vv)};
    return r;
}

/* w + h k */
static TangentVector shifted(TangentVector w, double h, TangentVector k)
{
    TangentVector r = {w.u + h * k.u, w.v + h * k.v};
    return r;
}

TangentVector parallel_transport(const Surface *s, Path path, const void *data, int steps,
                                 TangentVector w)
{
    double h = 1.0 / steps;
    GeodesicState x = path(data, 0);
    Christoffel here = christoffel_symbols(s, x.u, x.v);
    for (int i = 0; i < steps; i++) {
        GeodesicState y = path(data, (i + 0.5) * h), z = path(data, (i + 1) * h);
        Christoffel middle = christoffel_symbols(s, y.u, y.v);
        Christoffel next = christoffel_symbols(s, z.u, z.v);
        TangentVector a = rate(here, x, w);
        TangentVector b = rate(middle, y, shifted(w, h / 2, a));
        TangentVector c = rate(middle, y, shifted(w, h / 2, b));
        TangentVector d = rate(next, z, shifted(w, h, c));
        w = shifted(shifted(w, h / 6, a), h / 3, b);
        w = shifted(shifted(w, h / 3, c), h / 6, d);
        x = z;
        here = next;
    }
    return w;
}

double rotation_angle(const Surface *s, double u, double v, TangentVector p, TangentVector q)
{
    FundamentalForms f = fundamental_forms(s, u, v, 1e-4);
    double product = f.E * p.u * q.u + f.F * (p.u * q.v + p.v * q.u) + f.G * p.v * q.v;
    double area = sqrt(f.E * f.G - f.F * f.F) * (p.u * q.v - p.v * q.u);
    return atan2(area, product);
}
