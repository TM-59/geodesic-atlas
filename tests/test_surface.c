/* Gaussian curvature against theory: docs/theory/01-gaussian-curvature.md (S01-S04).
 * The closed forms are written out here again, independently of src/surface.c, so a wrong formula
 * there cannot pass. */
#include "../src/surface.h"
#include "check.h"

#include <math.h>
#include <stdlib.h>

static const double H = 1e-4;
static const double TOL = 1e-6;

static double pi(void)
{
    return acos(-1.0);
}

/* The larger of m and d, and NaN when either is NaN (fmax would drop it and let a NaN pass). */
static double worse(double m, double d)
{
    return (isnan(m) || isnan(d)) ? NAN : (d <= m ? m : d);
}

/* worse keeps a NaN held in either argument, so an error seeded with NaN for a refused call stays
 * NaN after finite values are folded in. */
static void test_worse_keeps_nan(void)
{
    CHECK(isnan(worse(NAN, 1.0)));
    CHECK(isnan(worse(1.0, NAN)));
    CHECK(worse(1.0, 2.0) == 2.0);
    CHECK(worse(2.0, 1.0) == 2.0);
}

static double rel(double got, double want)
{
    return fabs(got - want) / fabs(want);
}

/* S01: the formula itself on forms worked out by hand. */
static void test_curvature_formula(void)
{
    FundamentalForms a = {1, 0, 1, 2, 0, 3};       /* (2 * 3 - 0) / (1 - 0) = 6 */
    FundamentalForms b = {2, 1, 3, 1, 2, -1};      /* (-1 - 4) / (6 - 1) = -1 */
    FundamentalForms c = {4, 0, 4, -2, 0, -2};     /* (4 - 0) / 16 = 0.25 */
    CHECK_REL(curvature_from_forms(a), 6.0, 1e-15);
    CHECK_REL(curvature_from_forms(b), -1.0, 1e-15);
    CHECK_REL(curvature_from_forms(c), 0.25, 1e-15);
}

/* S01: E = R^2 cos^2 v, F = 0, G = R^2 and K = 1 / R^2 on the sphere, away from the poles. */
static void test_sphere_curvature(void)
{
    const double radii[2] = {1.0, 2.5};
    const double us[4] = {0.0, 1.0, 2.5, 4.0};
    const double vs[5] = {-1.2, -0.5, 0.0, 0.7, 1.3};
    for (int r = 0; r < 2; r++) {
        double R = radii[r], ep = 0, ek = 0, eform = 0, f = 0;
        Surface s = sphere(R);
        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 5; j++) {
                double u = us[i], v = vs[j];
                Vec3 p = surface_point(&s, u, v);
                ep = worse(ep, fabs(p.x - R * cos(v) * cos(u)) / R);
                ep = worse(ep, fabs(p.y - R * cos(v) * sin(u)) / R);
                ep = worse(ep, fabs(p.z - R * sin(v)) / R);
                FundamentalForms ff = fundamental_forms(&s, u, v, H);
                eform = worse(eform, rel(ff.E, R * R * cos(v) * cos(v)));
                eform = worse(eform, rel(ff.G, R * R));
                f = worse(f, fabs(ff.F));
                ek = worse(ek, rel(gaussian_curvature(&s, u, v, H), 1 / (R * R)));
            }
        }
        CHECK_LE(ep, 1e-15);
        CHECK_LE(eform, TOL);
        CHECK_LE(f, TOL);
        CHECK_LE(ek, TOL);
    }
}

/* S01: the central-difference error of K falls as h^2. */
static void test_central_differences_are_second_order(void)
{
    Surface s = sphere(1.0);
    double e1 = fabs(gaussian_curvature(&s, 0.3, 0.4, 0.02) - 1);
    double e2 = fabs(gaussian_curvature(&s, 0.3, 0.4, 0.01) - 1);
    CHECK_REL(log2(e1 / e2), 2.0, 0.01);
}

/* S02: K = cos v / (r (R + r cos v)) on the torus, with its sign on each half. */
static void test_torus_curvature(void)
{
    const double big[2] = {2.0, 3.0}, small[2] = {1.0, 0.5}, us[2] = {0.0, 1.1};
    for (int t = 0; t < 2; t++) {
        double R = big[t], r = small[t], kmax = 1 / (r * (R - r)), err = 0;
        int sign_ok = 1;
        Surface s = torus(R, r);
        for (int i = 0; i < 2; i++) {
            for (int k = -6; k <= 6; k++) {
                double v = k * pi() / 6, want = cos(v) / (r * (R + r * cos(v)));
                double got = gaussian_curvature(&s, us[i], v, H);
                err = worse(err, fabs(got - want) / kmax);
                if (abs(k) < 3 && !(got > 0)) {
                    sign_ok = 0;
                }
                if (abs(k) > 3 && !(got < 0)) {
                    sign_ok = 0;
                }
            }
        }
        CHECK_LE(err, TOL);
        CHECK(sign_ok);
        CHECK_REL(gaussian_curvature(&s, 0.5, 0.0, H), 1 / (r * (R + r)), TOL);
        CHECK_REL(gaussian_curvature(&s, 0.5, pi(), H), -1 / (r * (R - r)), TOL);
    }
}

/* S03: K = -1 / (1 + x^2 + y^2)^2 on the saddle z = xy. */
static void test_saddle_curvature(void)
{
    const double g[6] = {-2.0, -1.0, -0.3, 0.0, 0.5, 1.5};
    Surface s = saddle();
    double err = 0;
    for (int i = 0; i < 6; i++) {
        for (int j = 0; j < 6; j++) {
            double x = g[i], y = g[j], d = 1 + x * x + y * y;
            err = worse(err, rel(gaussian_curvature(&s, x, y, H), -1 / (d * d)));
        }
    }
    CHECK_LE(err, TOL);
    CHECK_REL(gaussian_curvature(&s, 0.0, 0.0, H), -1.0, TOL);
}

/* S04: the hemisphere graph and the polar saddle give the curvature of S01 and S03. */
static void test_curvature_does_not_depend_on_parametrization(void)
{
    const double g[3] = {-0.5, 0.0, 0.4};
    for (int r = 1; r <= 2; r++) {
        Surface s = sphere_graph(r);
        double err = 0;
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                err = worse(err, rel(gaussian_curvature(&s, g[i] * r, g[j] * r, H), 1.0 / (r * r)));
            }
        }
        CHECK_LE(err, TOL);
    }
    const double rhos[3] = {0.3, 1.0, 2.0}, thetas[4] = {0.2, 1.0, 2.5, 4.0};
    Surface graph = saddle(), polar = saddle_polar();
    double err = 0;
    int forms_differ = 1;
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 4; j++) {
            double rho = rhos[i], th = thetas[j], x = rho * cos(th), y = rho * sin(th);
            err = worse(err, rel(gaussian_curvature(&polar, rho, th, H),
                                 gaussian_curvature(&graph, x, y, H)));
            double gp = fundamental_forms(&polar, rho, th, H).G;
            double gg = fundamental_forms(&graph, x, y, H).G;
            if (!(fabs(gp - gg) > 0.1)) {
                forms_differ = 0;
            }
        }
    }
    CHECK_LE(err, TOL);
    CHECK(forms_differ);
}

int main(void)
{
    RUN(test_curvature_formula);
    RUN(test_sphere_curvature);
    RUN(test_central_differences_are_second_order);
    RUN(test_torus_curvature);
    RUN(test_saddle_curvature);
    RUN(test_curvature_does_not_depend_on_parametrization);
    RUN(test_worse_keeps_nan);
    CHECK_DONE();
}
