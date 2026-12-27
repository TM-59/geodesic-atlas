/* The Gauss-Bonnet theorem: docs/theory/04-gauss-bonnet.md (S08, S09). */
#include "../src/gauss_bonnet.h"
#include "check.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>

static double pi(void)
{
    return acos(-1.0);
}

static double worse(double m, double d)
{
    d = fabs(d);
    return (isnan(m) || isnan(d)) ? NAN : (d <= m ? m : d);
}

static double noise(void)
{
    static uint64_t state = 5;
    state = state * 6364136223846793005u + 1442695040888963407u;
    return (double)(state >> 11) / 9007199254740992.0 - 0.5;
}

/* |sum of the defects - 2 pi (V - E + F)| for the mesh and again after moving every vertex; the
 * mesh is released. */
static double defect_error(Mesh *m, double shake)
{
    double err = 0, *defect = malloc((size_t)m->nv * sizeof *defect);
    MeshCounts c = mesh_counts(m);
    double want = 2 * pi() * (c.vertices - c.edges + c.faces);
    if (!defect) {
        return NAN;
    }
    for (int round = 0; round < 2; round++) {
        err = worse(err, angle_defects(m, defect) - want);
        for (int i = 0; i < m->nv; i++) {
            m->p[i].x += shake * noise();
            m->p[i].y += shake * noise();
            m->p[i].z += shake * noise();
        }
    }
    free(defect);
    mesh_free(m);
    return err;
}

static void test_angle_defects(void)
{
    Surface ring = torus(2, 1), flat = saddle();
    Mesh m, other;
    double err = 0;
    int failed = 0;
    for (int k = 0; k <= 5; k++) {
        failed |= mesh_sphere(&m, k);
        err = worse(err, defect_error(&m, 0.3));
    }
    for (int n = 4; n <= 40; n += 9) {
        failed |= mesh_grid(&m, &ring, 0, 2 * pi(), n, 1, 0, 2 * pi(), n + 2, 1);
        err = worse(err, defect_error(&m, 0.2));
        failed |= mesh_grid(&m, &ring, 0, 2 * pi(), n, 1, -1, 1, n + 2, 0);
        err = worse(err, defect_error(&m, 0.2));
        failed |= mesh_grid(&m, &flat, -1, 1, n, 0, -1, 1, n + 2, 0);
        err = worse(err, defect_error(&m, 0.2));
    }
    failed |= mesh_grid(&other, &ring, 0, 2 * pi(), 12, 1, 0, 2 * pi(), 9, 1);
    failed |= mesh_join(&m, &other, 0, &other, 100);
    MeshCounts c = mesh_counts(&m);
    CHECK(c.vertices - c.edges + c.faces == -2);
    err = worse(err, defect_error(&m, 0.1));
    mesh_free(&other);
    CHECK(!failed);
    CHECK_LE(err, 1e-6);
}

static void test_defects_approach_curvature(void)
{
    Mesh m;
    CHECK(mesh_sphere(&m, 5) == 0);
    double sum = 0, *defect = malloc((size_t)m.nv * sizeof *defect);
    CHECK(defect != NULL);
    angle_defects(&m, defect);
    for (int i = 0; i < m.nv; i++) {
        double z = m.p[i].z;
        sum += fabs(z) < 1e-12 ? defect[i] / 2 : z > 0 ? defect[i] : 0;
    }
    CHECK_REL(sum, 2 * pi(), 0.01);
    free(defect);
    mesh_free(&m);
}

static void test_closed_surfaces(void)
{
    Surface ball = sphere(2.5), ring = torus(2, 1);
    double on_sphere = region_curvature(&ball, 0, 2 * pi(), -pi() / 2, pi() / 2, 32);
    double on_torus = region_curvature(&ring, 0, 2 * pi(), -pi(), pi(), 32);
    CHECK_LE(fabs(on_sphere - 4 * pi()), 1e-6);
    CHECK_LE(fabs(on_torus), 1e-6);
}

static void test_region_with_boundary(void)
{
    /* u0, u1, v0, v1; the last two for polar coordinates, which are singular at u = 0. */
    const double box[4][4] = {{0.2, 1.7, -0.4, 1.1}, {-1.0, 0.5, 0.3, 0.9},
                              {0.5, 1.5, 0.2, 1.1}, {0.4, 1.2, 0.3, 0.9}};
    Surface s[4] = {sphere(2.5), torus(2, 1), saddle(), saddle_polar()};
    double err = 0, err_inside = 0, straight = 0;
    for (int i = 0; i < 4; i++) {
        for (int b = 0; b < 2; b++) {
            const double *x = box[i < 3 ? b : b + 2];
            double u0 = x[0], u1 = x[1], v0 = x[2], v1 = x[3];
            double inside = region_curvature(&s[i], u0, u1, v0, v1, 16);
            double side = boundary_curvature(&s[i], u0, u1, v0, v1, 16);
            double corner = corner_turning(&s[i], u0, u1, v0, v1);
            printf("  %.6f + %.6f + %.6f\n", inside, side, corner);
            err = worse(err, inside + side + corner - 2 * pi());
            if (i < 2) {
                err_inside = worse(err_inside, inside - (u1 - u0) * (sin(v1) - sin(v0)));
            } else if (i == 2) {
                straight = worse(straight, side);
            } else {
                CHECK(fabs(inside) > 0.01 && fabs(side) > 0.01 &&
                      fabs(corner - 2 * pi()) > 0.01);
            }
        }
    }
    CHECK_LE(err, 1e-6);
    CHECK_LE(err_inside, 1e-6);
    CHECK_LE(straight, 1e-6);
}

int main(void)
{
    RUN(test_angle_defects);
    RUN(test_defects_approach_curvature);
    RUN(test_closed_surfaces);
    RUN(test_region_with_boundary);
    CHECK_DONE();
}
