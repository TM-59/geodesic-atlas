/* The Euler characteristic of triangulated surfaces: docs/theory/03-euler-characteristic.md (S07). */
#include "../src/mesh.h"
#include "check.h"

#include <math.h>

static double pi(void)
{
    return acos(-1.0);
}

static int torus_mesh(Mesh *m, int nu, int nv)
{
    Surface s = torus(2, 1);
    return mesh_grid(m, &s, 0, 2 * pi(), nu, 1, 0, 2 * pi(), nv, 1);
}

/* chi and the number of boundary edges (0 or not) are as expected after 0..levels refinements. */
static int stays(const Mesh *m, int levels, int chi, int has_boundary)
{
    MeshCounts c = mesh_counts(m);
    if (c.vertices - c.edges + c.faces != chi || (c.boundary > 0) != has_boundary) {
        return 0;
    }
    Mesh finer;
    if (levels == 0 || mesh_refine(&finer, m) != 0) {
        return levels == 0;
    }
    int ok = stays(&finer, levels - 1, chi, has_boundary);
    mesh_free(&finer);
    return ok;
}

static void test_sphere_meshes(void)
{
    for (int k = 0, power = 1; k <= 5; k++, power *= 4) {
        Mesh m;
        CHECK(mesh_sphere(&m, k) == 0);
        MeshCounts c = mesh_counts(&m);
        printf("  level %d: V = %d, E = %d, F = %d\n", k, c.vertices, c.edges, c.faces);
        CHECK(c.vertices == 10 * power + 2 && c.edges == 30 * power && c.faces == 20 * power);
        CHECK(c.boundary == 0 && c.vertices - c.edges + c.faces == 2);
        double off = 0;
        for (int i = 0; i < m.nv; i++) {
            Vec3 p = m.p[i];
            off = fmax(off, fabs(p.x * p.x + p.y * p.y + p.z * p.z - 1));
        }
        CHECK(off <= 1e-14);
        mesh_free(&m);
    }
}

static void test_grid_meshes(void)
{
    const int nu[7] = {3, 4, 5, 8, 13, 24, 40}, nv[7] = {3, 7, 5, 6, 9, 12, 30};
    for (int i = 0; i < 7; i++) {
        Mesh m;
        CHECK(torus_mesh(&m, nu[i], nv[i]) == 0 && m.nf == 2 * nu[i] * nv[i]);
        CHECK(stays(&m, 3, 0, 0));
        mesh_free(&m);
        Surface s = saddle(), ring = torus(2, 1);
        CHECK(mesh_grid(&m, &s, -1, 1, nu[i], 0, -1, 1, nv[i], 0) == 0);
        CHECK(stays(&m, 3, 1, 1));
        mesh_free(&m);
        CHECK(mesh_grid(&m, &ring, 0, 2 * pi(), nu[i], 1, -1, 1, nv[i], 0) == 0);
        CHECK(stays(&m, 3, 0, 1));
        mesh_free(&m);
    }
}

static void test_connected_sum(void)
{
    Mesh ball, ring, both, twice, thrice;
    CHECK(mesh_sphere(&ball, 1) == 0 && torus_mesh(&ring, 8, 6) == 0);
    CHECK(mesh_join(&both, &ball, 3, &ball, 0) == 0 && stays(&both, 2, 2, 0));
    mesh_free(&both);
    CHECK(mesh_join(&both, &ball, 0, &ring, 5) == 0 && stays(&both, 2, 0, 0));
    mesh_free(&both);
    CHECK(mesh_join(&twice, &ring, 0, &ring, 40) == 0 && stays(&twice, 2, -2, 0));
    CHECK(mesh_join(&thrice, &twice, 90, &ring, 40) == 0 && stays(&thrice, 2, -4, 0));
    mesh_free(&twice);
    mesh_free(&thrice);
    mesh_free(&ball);
    mesh_free(&ring);
}

static void test_midpoint_counts(void)
{
    Surface s = saddle();
    Mesh m, finer;
    CHECK(mesh_grid(&m, &s, -1, 1, 5, 0, -1, 1, 4, 0) == 0 && mesh_refine(&finer, &m) == 0);
    MeshCounts a = mesh_counts(&m), b = mesh_counts(&finer);
    CHECK(b.vertices == a.vertices + a.edges);
    CHECK(b.edges == 2 * a.edges + 3 * a.faces);
    CHECK(b.faces == 4 * a.faces && b.boundary == 2 * a.boundary);
    mesh_free(&m);
    mesh_free(&finer);
}

int main(void)
{
    RUN(test_sphere_meshes);
    RUN(test_grid_meshes);
    RUN(test_connected_sum);
    RUN(test_midpoint_counts);
    CHECK_DONE();
}
