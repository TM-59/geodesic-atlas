/* The Poincare disc: docs/theory/06-hyperbolic.md. */
#include "hyperbolic.h"

#include <math.h>

static DiscPoint point(double x, double y)
{
    DiscPoint p = {x, y};
    return p;
}

static double square(DiscPoint z)
{
    return z.x * z.x + z.y * z.y;
}

/* The products and quotients of complex numbers. */
static DiscPoint times(DiscPoint p, DiscPoint q)
{
    return point(p.x * q.x - p.y * q.y, p.x * q.y + p.y * q.x);
}

static DiscPoint over(DiscPoint p, DiscPoint q)
{
    double s = square(q);
    return point((p.x * q.x + p.y * q.y) / s, (p.y * q.x - p.x * q.y) / s);
}

DiscPoint disc_move(DiscPoint z, DiscPoint a)
{
    DiscPoint az = times(point(a.x, -a.y), z);
    return over(point(z.x - a.x, z.y - a.y), point(1 - az.x, -az.y));
}

double disc_distance(DiscPoint a, DiscPoint b)
{
    double dx = a.x - b.x, dy = a.y - b.y;
    return 2 * asinh(sqrt((dx * dx + dy * dy) / ((1 - square(a)) * (1 - square(b)))));
}

double disc_angle(DiscPoint a, DiscPoint b, DiscPoint c)
{
    /* The map keeps angles, and geodesics through the centre are straight. */
    DiscPoint p = disc_move(b, a), q = disc_move(c, a);
    return fabs(atan2(p.x * q.y - p.y * q.x, p.x * q.x + p.y * q.y));
}

DiscPoint disc_segment(DiscPoint a, DiscPoint b, double t, DiscPoint *derivative)
{
    /* With a at the centre the geodesic is a diameter and the point at distance s is tanh(s / 2). */
    DiscPoint w = disc_move(b, a);
    double r = sqrt(square(w)), half = disc_distance(a, b) / 2;
    if (r == 0) {
        *derivative = point(0, 0);
        return a;
    }
    double at = tanh(t * half), speed = half * (1 - at * at);
    DiscPoint e = point(w.x / r, w.y / r), z = point(e.x * at, e.y * at);
    /* Back by (z + a) / (1 + conj(a) z), whose derivative is (1 - |a|^2) / (1 + conj(a) z)^2. */
    DiscPoint az = times(point(a.x, -a.y), z), low = point(1 + az.x, az.y);
    DiscPoint d = over(e, times(low, low));
    double scale = speed * (1 - square(a));
    *derivative = point(scale * d.x, scale * d.y);
    return over(point(z.x + a.x, z.y + a.y), low);
}

/* The integral of 2 (x dy - y dx) / (1 - |z|^2) along the geodesic from a to b, by five-point Gauss
 * quadrature on equal pieces. */
static double side(DiscPoint a, DiscPoint b)
{
    enum { PIECES = 64 };
    static const double node[3] = {0, 0.53846931010568309, 0.90617984593866399};
    static const double weight[3] = {0.56888888888888889, 0.47862867049936647, 0.23692688505618909};
    double sum = 0;
    for (int i = 0; i < PIECES; i++) {
        for (int k = -2; k <= 2; k++) {
            int j = k < 0 ? -k : k;
            double t = (i + 0.5 + (k < 0 ? -node[j] : node[j]) / 2) / PIECES;
            DiscPoint d, z = disc_segment(a, b, t, &d);
            sum += weight[j] / (2 * PIECES) * 2 * (z.x * d.y - z.y * d.x) / (1 - square(z));
        }
    }
    return sum;
}

double disc_triangle_area(DiscPoint a, DiscPoint b, DiscPoint c)
{
    return fabs(side(a, b) + side(b, c) + side(c, a));
}
