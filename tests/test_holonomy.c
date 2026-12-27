/* Parallel transport against the enclosed curvature: docs/theory/05-holonomy.md (S10).
 * The integrals of K are closed forms or a trapezoidal sum of -sin v du, written out here. */
#include "../src/holonomy.h"
#include "check.h"

#include <math.h>

static double pi(void)
{
    return acos(-1.0);
}

static double worse(double m, double d)
{
    d = fabs(d);
    return (isnan(m) || isnan(d)) ? NAN : (d <= m ? m : d);
}

/* The difference of two angles without full turns. */
static double turn_error(double got, double want)
{
    return remainder(got - want, 2 * pi());
}

/* An ellipse in the plane of the parameters, run counter-clockwise for sense = 1. */
typedef struct {
    double u, v, a, b, sense;
} Ellipse;

static GeodesicState ellipse_at(const void *data, double t)
{
    const Ellipse *e = data;
    double w = 2 * pi() * e->sense, c = cos(w * t), s = sin(w * t);
    GeodesicState x = {e->u + e->a * c, e->v + e->b * s, -e->a * w * s, e->b * w * c};
    return x;
}

/* A straight segment in the plane of the parameters; {u0, v0, u1, v1}. */
static GeodesicState segment_at(const void *data, double t)
{
    const double *p = data;
    GeodesicState x = {p[0] + t * (p[2] - p[0]), p[1] + t * (p[3] - p[1]), p[2] - p[0], p[3] - p[1]};
    return x;
}

static double rotation(const Surface *s, Path path, const void *data, TangentVector w)
{
    GeodesicState x = path(data, 0);
    return rotation_angle(s, x.u, x.v, w, parallel_transport(s, path, data, 400, w));
}

static void test_latitude_circles(void)
{
    const double latitudes[6] = {-0.9, -0.3, 0.0, 0.5, 0.8, 1.2};
    const TangentVector w = {0.7, -0.4};
    double err = 0;
    for (int r = 0; r < 2; r++) {
        Surface s = sphere(r ? 2.5 : 1.0);
        for (int i = 0; i < 6; i++) {
            const double circle[4] = {0.3, latitudes[i], 0.3 + 2 * pi(), latitudes[i]};
            double got = rotation(&s, segment_at, circle, w);
            err = worse(err, turn_error(got, 2 * pi() * (1 - sin(latitudes[i]))));
        }
    }
    CHECK_LE(err, 1e-6);
}

/* The integral of cos v du dv over the ellipse: by Green's theorem that of -sin v du around it. */
static double cosine_inside(const Ellipse *e)
{
    enum { N = 64 };
    double sum = 0;
    for (int i = 0; i < N; i++) {
        GeodesicState x = ellipse_at(e, (double)i / N);
        sum -= sin(x.v) * x.du / N;
    }
    return sum;
}

static void test_loops_with_curvature(void)
{
    const Ellipse loops[5] = {{0.4, 0.3, 0.8, 0.6, 1}, {1.0, -0.4, 0.5, 0.7, 1},
                              {0.0, 0.0, 1.0, 1.0, 1}, {2.0, 0.6, 0.9, 0.4, -1},
                              {3.0, -0.2, 0.3, 0.9, -1}};
    const TangentVector w = {0.2, 0.9};
    double err_round = 0, err_saddle = 0;
    for (int k = 0; k < 2; k++) {
        Surface s = k ? torus(2, 1) : sphere(2.5);
        for (int i = 0; i < 5; i++) {
            double want = cosine_inside(&loops[i]);
            CHECK(want * loops[i].sense > 0.1);
            err_round = worse(err_round, turn_error(rotation(&s, ellipse_at, &loops[i], w), want));
        }
    }
    Surface s = saddle();
    for (int i = 1; i <= 6; i++) {
        double rho = 0.3 * i;
        Ellipse circle = {0, 0, rho, rho, i % 2 ? 1 : -1};
        double want = circle.sense * 2 * pi() * (1 / sqrt(1 + rho * rho) - 1);
        err_saddle = worse(err_saddle, turn_error(rotation(&s, ellipse_at, &circle, w), want));
    }
    CHECK_LE(err_round, 1e-6);
    CHECK_LE(err_saddle, 1e-6);
}

static double product(const Surface *s, double u, double v, TangentVector p, TangentVector q)
{
    FundamentalForms f = fundamental_forms(s, u, v, 1e-4);
    return f.E * p.u * q.u + f.F * (p.u * q.v + p.v * q.u) + f.G * p.v * q.v;
}

static void test_transport_keeps_lengths_and_angles(void)
{
    const Ellipse loop = {0.1, 0.2, 1.1, 0.9, 1};
    const TangentVector p = {1.0, 0.3}, q = {-0.4, 0.8};
    Surface s[3] = {sphere(1), torus(2, 1), saddle()};
    double err = 0, err_turn = 0;
    for (int i = 0; i < 3; i++) {
        GeodesicState x = ellipse_at(&loop, 0);
        TangentVector a = parallel_transport(&s[i], ellipse_at, &loop, 400, p);
        TangentVector b = parallel_transport(&s[i], ellipse_at, &loop, 400, q);
        err = worse(err, product(&s[i], x.u, x.v, a, a) - product(&s[i], x.u, x.v, p, p));
        err = worse(err, product(&s[i], x.u, x.v, b, b) - product(&s[i], x.u, x.v, q, q));
        err = worse(err, product(&s[i], x.u, x.v, a, b) - product(&s[i], x.u, x.v, p, q));
        err_turn = worse(err_turn, turn_error(rotation_angle(&s[i], x.u, x.v, p, a),
                                              rotation_angle(&s[i], x.u, x.v, q, b)));
    }
    CHECK_LE(err, 1e-8);
    CHECK_LE(err_turn, 1e-8);
}

static void test_rectangle_on_torus(void)
{
    const double u0 = 0.2, u1 = 1.5, v0 = -0.5, v1 = 2.0;
    const double side[4][4] = {{u0, v0, u1, v0}, {u1, v0, u1, v1}, {u1, v1, u0, v1}, {u0, v1, u0, v0}};
    const TangentVector start = {0.5, 0.5};
    Surface s = torus(2, 1);
    TangentVector w = start;
    for (int i = 0; i < 4; i++) {
        w = parallel_transport(&s, segment_at, side[i], 200, w);
    }
    double want = (u1 - u0) * (sin(v1) - sin(v0)), got = rotation_angle(&s, u0, v0, start, w);
    printf("  rotation %.9f, enclosed curvature %.9f\n", got, want);
    CHECK_LE(fabs(turn_error(got, want)), 1e-6);
}

int main(void)
{
    RUN(test_latitude_circles);
    RUN(test_loops_with_curvature);
    RUN(test_transport_keeps_lengths_and_angles);
    RUN(test_rectangle_on_torus);
    CHECK_DONE();
}
