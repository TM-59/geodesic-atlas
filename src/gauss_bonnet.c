/* Total curvature of meshes and of smooth regions: docs/theory/04-gauss-bonnet.md. */
#include "gauss_bonnet.h"

#include "geodesic.h"

#include <math.h>
#include <stdlib.h>

/* The step of the central differences for the fundamental forms. */
static const double H = 1e-4;

/* The angle at a between the directions to b and c. */
static double angle_at(Vec3 a, Vec3 b, Vec3 c)
{
    double px = b.x - a.x, py = b.y - a.y, pz = b.z - a.z;
    double qx = c.x - a.x, qy = c.y - a.y, qz = c.z - a.z;
    double x = py * qz - pz * qy, y = pz * qx - px * qz, z = px * qy - py * qx;
    return atan2(sqrt(x * x + y * y + z * z), px * qx + py * qy + pz * qz);
}

double angle_defects(const Mesh *m, double *defect)
{
    const double pi = acos(-1.0);
    double sum = 0;
    /* The neighbours that follow v in its triangles minus those that come before it: around an inner
     * vertex every neighbour does both, so the sum of the indices cancels and the vertex is inner;
     * at a boundary vertex the first and the last neighbour are different and remain. */
    long long *open = calloc((size_t)m->nv + 1, sizeof *open);
    if (!open) {
        return NAN;
    }
    for (int i = 0; i < m->nv; i++) {
        defect[i] = 0;
    }
    for (int f = 0; f < m->nf; f++) {
        for (int k = 0; k < 3; k++) {
            int a = m->tri[f][k], b = m->tri[f][(k + 1) % 3], c = m->tri[f][(k + 2) % 3];
            defect[a] += angle_at(m->p[a], m->p[b], m->p[c]);
            open[a] += b - c;
        }
    }
    for (int i = 0; i < m->nv; i++) {
        if (defect[i] > 0) {
            defect[i] = (open[i] ? pi : 2 * pi) - defect[i];
            sum += defect[i];
        }
    }
    free(open);
    return sum;
}

/* Five-point Gauss quadrature on [-1, 1]. */
static const double NODE[5] = {-0.90617984593866399, -0.53846931010568309, 0, 0.53846931010568309,
                               0.90617984593866399};
static const double WEIGHT[5] = {0.23692688505618909, 0.47862867049936647, 0.56888888888888889,
                                 0.47862867049936647, 0.23692688505618909};

/* The i-th of the 5 cells nodes in [a, b]; its weight goes to *w. */
static double node(double a, double b, int cells, int i, double *w)
{
    double half = (b - a) / cells / 2;
    *w = half * WEIGHT[i % 5];
    return a + half * (2 * (i / 5) + 1 + NODE[i % 5]);
}

static double area_element(FundamentalForms f)
{
    return sqrt(f.E * f.G - f.F * f.F);
}

double region_curvature(const Surface *s, double u0, double u1, double v0, double v1, int cells)
{
    double sum = 0, wu, wv;
    for (int i = 0; i < 5 * cells; i++) {
        double u = node(u0, u1, cells, i, &wu);
        for (int j = 0; j < 5 * cells; j++) {
            double v = node(v0, v1, cells, j, &wv);
            FundamentalForms f = fundamental_forms(s, u, v, H);
            sum += wu * wv * curvature_from_forms(f) * area_element(f);
        }
    }
    return sum;
}

/* k_g ds / du along v = constant, in the direction of increasing u. */
static double along_u(const Surface *s, double u, double v)
{
    FundamentalForms f = fundamental_forms(s, u, v, H);
    return area_element(f) * christoffel_symbols(s, u, v).v_uu / f.E;
}

/* k_g ds / dv along u = constant, in the direction of increasing v. */
static double along_v(const Surface *s, double u, double v)
{
    FundamentalForms f = fundamental_forms(s, u, v, H);
    return -area_element(f) * christoffel_symbols(s, u, v).u_vv / f.G;
}

double boundary_curvature(const Surface *s, double u0, double u1, double v0, double v1, int cells)
{
    double sum = 0, w;
    for (int i = 0; i < 5 * cells; i++) {
        double u = node(u0, u1, cells, i, &w);
        sum += w * (along_u(s, u, v0) - along_u(s, u, v1));
        double v = node(v0, v1, cells, i, &w);
        sum += w * (along_v(s, u1, v) - along_v(s, u0, v));
    }
    return sum;
}

/* The angle between r_u and r_v. */
static double coordinate_angle(const Surface *s, double u, double v)
{
    FundamentalForms f = fundamental_forms(s, u, v, H);
    return atan2(area_element(f), f.F);
}

double corner_turning(const Surface *s, double u0, double u1, double v0, double v1)
{
    /* Inside the rectangle the corners measure this angle at two opposite corners and the rest to pi
     * at the other two; each turns the boundary by pi minus the inner angle. */
    return 2 * acos(-1.0) - coordinate_angle(s, u0, v0) + coordinate_angle(s, u1, v0) -
           coordinate_angle(s, u1, v1) + coordinate_angle(s, u0, v1);
}
