/* Geodesics against theory: docs/theory/02-geodesics.md (S05, S06).
 * The closed forms of the sphere and the torus are written out here, independently of
 * src/geodesic.c. */
#include "../src/geodesic.h"
#include "check.h"

#include <math.h>

static double pi(void)
{
    return acos(-1.0);
}

/* The larger of m and |d|, and NaN when either is NaN. */
static double worse(double m, double d)
{
    d = fabs(d);
    return (isnan(m) || isnan(d)) ? NAN : (d <= m ? m : d);
}

/* S05: the six symbols on the sphere and the torus. */
static void test_christoffel_symbols(void)
{
    const double vs[6] = {-1.2, -0.7, 0.0, 0.4, 0.9, 1.2};
    Surface ball = sphere(2.5), ring = torus(2, 1);
    double err_sphere = 0, err_torus = 0;
    for (int i = 0; i < 6; i++) {
        double v = vs[i], t = 2.5 * v, rho = 2 + cos(t);
        Christoffel a = christoffel_symbols(&ball, 0.3 + i, v);
        Christoffel b = christoffel_symbols(&ring, 0.3 + i, t);
        err_sphere = worse(err_sphere, a.u_uv + tan(v));
        err_sphere = worse(err_sphere, a.v_uu - sin(v) * cos(v));
        err_torus = worse(err_torus, b.u_uv + sin(t) / rho);
        err_torus = worse(err_torus, b.v_uu - rho * sin(t));
        const double zero[8] = {a.u_uu, a.u_vv, a.v_uv, a.v_vv, b.u_uu, b.u_vv, b.v_uv, b.v_vv};
        for (int k = 0; k < 8; k++) {
            err_sphere = worse(err_sphere, zero[k]);
        }
    }
    CHECK_LE(err_sphere, 1e-9);
    CHECK_LE(err_torus, 1e-9);
}

/* S05: distance between the ends = length, and the end point of the great circle. */
static void test_sphere_geodesics_are_great_circles(void)
{
    const double radii[2] = {1.0, 2.5}, angles[5] = {0.0, 0.4, 0.8, 2.2, -2.9};
    double err_distance = 0, err_point = 0;
    for (int r = 0; r < 2; r++) {
        double R = radii[r];
        Surface s = sphere(R);
        for (int a = 0; a < 5; a++) {
            for (int k = 1; k <= 6; k++) {
                double length = 0.5 * k * R, u = 0.3, v = 0.2;
                GeodesicState start = unit_direction(&s, u, v, angles[a]);
                GeodesicState end = geodesic(&s, start, length, 600);
                Vec3 q = surface_point(&s, end.u, end.v);
                double ca = cos(angles[a]), sa = sin(angles[a]);
                const double p[3] = {cos(v) * cos(u), cos(v) * sin(u), sin(v)};
                /* East and north at (u, v). */
                const double w[3] = {-ca * sin(u) - sa * sin(v) * cos(u),
                                     ca * cos(u) - sa * sin(v) * sin(u), sa * cos(v)};
                const double x[3] = {q.x / R, q.y / R, q.z / R};
                double along = 0, across = 0;
                for (int i = 0; i < 3; i++) {
                    double want = cos(length / R) * p[i] + sin(length / R) * w[i];
                    err_point = worse(err_point, x[i] - want);
                    double cross = p[(i + 1) % 3] * x[(i + 2) % 3] - p[(i + 2) % 3] * x[(i + 1) % 3];
                    along += p[i] * x[i];
                    across += cross * cross;
                }
                err_distance = worse(err_distance, atan2(sqrt(across), along) - length / R);
            }
        }
    }
    CHECK_LE(err_distance, 1e-8);
    CHECK_LE(err_point, 1e-8);
}

/* S06: rho^2 u' along geodesics of two tori, and which of them reach the inner equator. */
static void test_clairaut_relation(void)
{
    const double big[2] = {2.0, 3.0}, small[2] = {1.0, 0.5};
    const double angles[7] = {0.2, 0.6, 0.9, 1.2, 1.4, 1.5, -1.3};
    double err_c = 0, err_speed = 0, err_model = 0;
    int bad = 0, winding = 0;
    for (int t = 0; t < 2; t++) {
        double R = big[t], r = small[t];
        Surface s = torus(R, r);
        for (int a = 0; a < 7; a++) {
            GeodesicState x = unit_direction(&s, 0.0, 0.0, angles[a]);
            double c = (R + r) * cos(angles[a]);
            int inner = 0;
            for (int i = 0; i < 2000; i++) {
                x = geodesic(&s, x, 0.02, 2);
                double rho = R + r * cos(x.v);
                err_c = worse(err_c, rho * rho * x.du - c);
                err_model = worse(err_model, clairaut_constant(&s, x) - c);
                err_speed = worse(err_speed, rho * rho * x.du * x.du + r * r * x.dv * x.dv - 1);
                bad += rho < c - 1e-8;
                inner = inner || fabs(x.v) > pi();
            }
            bad += inner != (c < R - r);
            winding += inner;
        }
    }
    printf("  %d of 14 geodesics wind around the tube\n", winding);
    CHECK(winding >= 3 && winding <= 11);
    CHECK_LE(err_c, 1e-8);
    CHECK_LE(err_model, 1e-8);
    CHECK_LE(err_speed, 1e-8);
    CHECK(bad == 0);
}

int main(void)
{
    RUN(test_christoffel_symbols);
    RUN(test_sphere_geodesics_are_great_circles);
    RUN(test_clairaut_relation);
    CHECK_DONE();
}
