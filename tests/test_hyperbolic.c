/* Triangles in the Poincare disc: docs/theory/06-hyperbolic.md (S11).
 * The reference area is an integral in polar coordinates around one corner that does not use
 * src/hyperbolic.c except to move that corner to the centre. */
#include "../src/hyperbolic.h"
#include "check.h"

#include <math.h>
#include <stdint.h>

static double pi(void)
{
    return acos(-1.0);
}

static double worse(double m, double d)
{
    d = fabs(d);
    return (isnan(m) || isnan(d)) ? NAN : (d <= m ? m : d);
}

static double uniform(void)
{
    static uint64_t state = 11;
    state = state * 6364136223846793005u + 1442695040888963407u;
    return (double)(state >> 11) / 9007199254740992.0;
}

/* A random point with |z| <= 0.9. */
static DiscPoint random_point(void)
{
    double r = 0.9 * sqrt(uniform()), t = 2 * pi() * uniform();
    DiscPoint p = {r * cos(t), r * sin(t)};
    return p;
}

/* A triangle whose corners are not close to one geodesic, seen from the first corner. */
static void random_triangle(DiscPoint p[3])
{
    double cross;
    do {
        for (int i = 0; i < 3; i++) {
            p[i] = random_point();
        }
        DiscPoint b = disc_move(p[1], p[0]), c = disc_move(p[2], p[0]);
        cross = b.x * c.y - b.y * c.x;
    } while (fabs(cross) < 0.05);
}

/* The side opposite the centre lies on the circle |z|^2 - 2 z.m + 1 = 0; the integral of 4 r dr /
 * (1 - r^2)^2 from 0 to it is 2 r^2 / (1 - r^2), summed over the angle by Simpson's rule. The sum
 * peaks at the two ends when these corners are near the unit circle, so the angle runs like
 * (1 - cos(pi s)) / 2, which puts more points there. */
static double polar_area(const DiscPoint p[3])
{
    enum { N = 4000 };
    DiscPoint b = disc_move(p[1], p[0]), c = disc_move(p[2], p[0]);
    double cross = b.x * c.y - b.y * c.x;
    double sb = (b.x * b.x + b.y * b.y + 1) / 2, sc = (c.x * c.x + c.y * c.y + 1) / 2;
    double mx = (sb * c.y - sc * b.y) / cross, my = (sc * b.x - sb * c.x) / cross;
    double from = atan2(b.y, b.x), angle = atan2(cross, b.x * c.x + b.y * c.y), sum = 0;
    for (int i = 0; i <= N; i++) {
        double w = pi() * i / N, t = from + angle * (1 - cos(w)) / 2;
        double q = mx * cos(t) + my * sin(t), r = 1 / (q + sqrt(q * q - 1));
        sum += (i % 2 ? 4 : 2) * 2 * r * r / (1 - r * r) * sin(w) * pi() / 2;
    }
    return fabs(sum * angle / N / 3);
}

static double defect(const DiscPoint p[3])
{
    return pi() - disc_angle(p[0], p[1], p[2]) - disc_angle(p[1], p[2], p[0]) -
           disc_angle(p[2], p[0], p[1]);
}

static void test_defect_equals_area(void)
{
    double err = 0, err_area = 0, least = 10, most = 0;
    for (int i = 0; i < 300; i++) {
        DiscPoint p[3];
        random_triangle(p);
        double area = disc_triangle_area(p[0], p[1], p[2]);
        err = worse(err, defect(p) - area);
        err_area = worse(err_area, area - polar_area(p));
        least = fmin(least, area);
        most = fmax(most, area);
    }
    printf("  areas from %.4f to %.4f\n", least, most);
    CHECK(least < 0.2 && most > 1.5);
    CHECK_LE(err, 1e-8);
    CHECK_LE(err_area, 1e-8);
}

static void test_triangle_2_3_7(void)
{
    const double a = pi() / 2, b = pi() / 3, c = pi() / 7;
    /* The sides that leave the corner with the angle a = pi/2 at the centre. */
    double to_b = acosh((cos(a) * cos(b) + cos(c)) / (sin(a) * sin(b)));
    double to_c = acosh((cos(a) * cos(c) + cos(b)) / (sin(a) * sin(c)));
    const DiscPoint p[3] = {{0, 0}, {tanh(to_b / 2), 0}, {0, tanh(to_c / 2)}};
    CHECK_REL(disc_angle(p[0], p[1], p[2]), a, 1e-8);
    CHECK_REL(disc_angle(p[1], p[2], p[0]), b, 1e-8);
    CHECK_REL(disc_angle(p[2], p[0], p[1]), c, 1e-8);
    CHECK_LE(fabs(disc_triangle_area(p[0], p[1], p[2]) - pi() / 42), 1e-8);
}

static void test_distance(void)
{
    const DiscPoint centre = {0, 0};
    double err_radius = 0, err_cosines = 0, err_move = 0;
    for (int i = 1; i < 10; i++) {
        DiscPoint p = {0.06 * i, -0.08 * i};
        err_radius = worse(err_radius, disc_distance(centre, p) - log((1 + 0.1 * i) / (1 - 0.1 * i)));
    }
    for (int i = 0; i < 200; i++) {
        DiscPoint p[3], q[3], to = random_point();
        random_triangle(p);
        double a = disc_distance(p[0], p[1]), b = disc_distance(p[0], p[2]);
        double c = disc_distance(p[1], p[2]), angle = disc_angle(p[0], p[1], p[2]);
        err_cosines = worse(err_cosines, (cosh(a) * cosh(b) - sinh(a) * sinh(b) * cos(angle)) /
                                             cosh(c) - 1);
        for (int k = 0; k < 3; k++) {
            q[k] = disc_move(p[k], to);
        }
        err_move = worse(err_move, disc_distance(q[1], q[2]) - c);
        err_move = worse(err_move, disc_angle(q[0], q[1], q[2]) - angle);
        err_move = worse(err_move, disc_triangle_area(q[0], q[1], q[2]) -
                                       disc_triangle_area(p[0], p[1], p[2]));
    }
    CHECK_LE(err_radius, 1e-12);
    CHECK_LE(err_cosines, 1e-8);
    CHECK_LE(err_move, 1e-8);
}

static void test_segment_is_geodesic(void)
{
    double err_circle = 0, err_sum = 0;
    for (int i = 0; i < 200; i++) {
        DiscPoint p[3], d;
        random_triangle(p);
        DiscPoint b = p[1], c = p[2];
        double cross = b.x * c.y - b.y * c.x;
        double sb = (b.x * b.x + b.y * b.y + 1) / 2, sc = (c.x * c.x + c.y * c.y + 1) / 2;
        for (int k = 0; k <= 8; k++) {
            DiscPoint z = disc_segment(b, c, k / 8.0, &d);
            err_sum = worse(err_sum, disc_distance(b, z) + disc_distance(z, c) - disc_distance(b, c));
            /* |z|^2 - 2 z.m + 1 = 0 times the determinant, so that diameters need no exception. */
            err_circle = worse(err_circle, cross * (z.x * z.x + z.y * z.y + 1) / 2 -
                                               z.x * (sb * c.y - sc * b.y) -
                                               z.y * (sc * b.x - sb * c.x));
        }
    }
    CHECK_LE(err_circle, 1e-12);
    CHECK_LE(err_sum, 1e-8);
}

int main(void)
{
    RUN(test_defect_equals_area);
    RUN(test_triangle_2_3_7);
    RUN(test_distance);
    RUN(test_segment_is_geodesic);
    CHECK_DONE();
}
