/* Triangulated surfaces: docs/theory/03-euler-characteristic.md. */
#include "mesh.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>

static int allocate(Mesh *m, int nv, int nf)
{
    m->nv = nv;
    m->nf = nf;
    m->p = malloc((size_t)nv * sizeof *m->p);
    m->tri = malloc((size_t)nf * sizeof *m->tri);
    if (!m->p || !m->tri) {
        mesh_free(m);
        return -1;
    }
    return 0;
}

void mesh_free(Mesh *m)
{
    free(m->p);
    free(m->tri);
    m->p = NULL;
    m->tri = NULL;
    m->nv = m->nf = 0;
}

static void set_triangle(Mesh *m, int f, int a, int b, int c)
{
    m->tri[f][0] = a;
    m->tri[f][1] = b;
    m->tri[f][2] = c;
}

/* An edge as one number, the smaller end in the upper half. */
static uint64_t edge_key(int a, int b)
{
    return a < b ? (uint64_t)a << 32 | (uint32_t)b : (uint64_t)b << 32 | (uint32_t)a;
}

static int by_value(const void *a, const void *b)
{
    uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

/* The different edges in increasing order; *boundary counts those of a single triangle. */
static uint64_t *list_edges(const Mesh *m, int *count, int *boundary)
{
    int all = 3 * m->nf, n = 0, single = 0;
    uint64_t *key = malloc(((size_t)all + 1) * sizeof *key);
    if (!key) {
        return NULL;
    }
    for (int i = 0; i < all; i++) {
        key[i] = edge_key(m->tri[i / 3][i % 3], m->tri[i / 3][(i + 1) % 3]);
    }
    qsort(key, (size_t)all, sizeof *key, by_value);
    for (int i = 0, j; i < all; i = j) {
        for (j = i + 1; j < all && key[j] == key[i]; j++) {
        }
        single += j == i + 1;
        key[n++] = key[i];
    }
    *count = n;
    *boundary = single;
    return key;
}

int mesh_refine(Mesh *finer, const Mesh *m)
{
    int edges, boundary;
    uint64_t *key = list_edges(m, &edges, &boundary);
    if (!key || allocate(finer, m->nv + edges, 4 * m->nf) != 0) {
        free(key);
        return -1;
    }
    for (int i = 0; i < m->nv; i++) {
        finer->p[i] = m->p[i];
    }
    for (int e = 0; e < edges; e++) {
        Vec3 a = m->p[key[e] >> 32], b = m->p[key[e] & UINT32_MAX];
        Vec3 mid = {(a.x + b.x) / 2, (a.y + b.y) / 2, (a.z + b.z) / 2};
        finer->p[m->nv + e] = mid;
    }
    for (int f = 0; f < m->nf; f++) {
        const int *t = m->tri[f];
        int mid[3];
        for (int k = 0; k < 3; k++) {
            uint64_t want = edge_key(t[k], t[(k + 1) % 3]);
            const uint64_t *at = bsearch(&want, key, (size_t)edges, sizeof *key, by_value);
            mid[k] = m->nv + (int)(at - key);
        }
        set_triangle(finer, 4 * f, t[0], mid[0], mid[2]);
        set_triangle(finer, 4 * f + 1, mid[0], t[1], mid[1]);
        set_triangle(finer, 4 * f + 2, mid[2], mid[1], t[2]);
        set_triangle(finer, 4 * f + 3, mid[0], mid[1], mid[2]);
    }
    free(key);
    return 0;
}

static void to_unit_sphere(Mesh *m)
{
    for (int i = 0; i < m->nv; i++) {
        Vec3 *p = &m->p[i];
        double r = sqrt(p->x * p->x + p->y * p->y + p->z * p->z);
        p->x /= r;
        p->y /= r;
        p->z /= r;
    }
}

int mesh_sphere(Mesh *m, int level)
{
    /* The corners (0, +-1, +-g) and their cyclic shifts, seen counter-clockwise from outside. */
    static const int face[20][3] = {
        {0, 11, 5}, {0, 5, 1},  {0, 1, 7},   {0, 7, 10}, {0, 10, 11}, {1, 5, 9}, {5, 11, 4},
        {11, 10, 2}, {10, 7, 6}, {7, 1, 8},  {3, 9, 4},  {3, 4, 2},   {3, 2, 6}, {3, 6, 8},
        {3, 8, 9},  {4, 9, 5},  {2, 4, 11},  {6, 2, 10}, {8, 6, 7},   {9, 8, 1}};
    const double g = (1 + sqrt(5.0)) / 2;
    const Vec3 corner[12] = {{-1, g, 0}, {1, g, 0}, {-1, -g, 0}, {1, -g, 0}, {0, -1, g}, {0, 1, g},
                             {0, -1, -g}, {0, 1, -g}, {g, 0, -1}, {g, 0, 1}, {-g, 0, -1}, {-g, 0, 1}};
    if (level < 0 || allocate(m, 12, 20) != 0) {
        return -1;
    }
    for (int i = 0; i < 12; i++) {
        m->p[i] = corner[i];
    }
    for (int f = 0; f < 20; f++) {
        set_triangle(m, f, face[f][0], face[f][1], face[f][2]);
    }
    to_unit_sphere(m);
    for (int k = 0; k < level; k++) {
        Mesh finer;
        int failed = mesh_refine(&finer, m);
        mesh_free(m);
        if (failed) {
            return -1;
        }
        *m = finer;
        to_unit_sphere(m);
    }
    return 0;
}

int mesh_grid(Mesh *m, const Surface *s, double u0, double u1, int nu, int close_u, double v0,
              double v1, int nv, int close_v)
{
    int cols = close_u ? nu : nu + 1, rows = close_v ? nv : nv + 1;
    if (nu < (close_u ? 3 : 1) || nv < (close_v ? 3 : 1) ||
        allocate(m, cols * rows, 2 * nu * nv) != 0) {
        return -1;
    }
    for (int j = 0; j < rows; j++) {
        for (int i = 0; i < cols; i++) {
            m->p[j * cols + i] =
                surface_point(s, u0 + (u1 - u0) * i / nu, v0 + (v1 - v0) * j / nv);
        }
    }
    for (int j = 0; j < nv; j++) {
        for (int i = 0; i < nu; i++) {
            int right = (i + 1) % cols, up = (j + 1) % rows, f = 2 * (j * nu + i);
            set_triangle(m, f, j * cols + i, j * cols + right, up * cols + right);
            set_triangle(m, f + 1, j * cols + i, up * cols + right, up * cols + i);
        }
    }
    return 0;
}

int mesh_join(Mesh *m, const Mesh *a, int fa, const Mesh *b, int fb)
{
    if (fa < 0 || fa >= a->nf || fb < 0 || fb >= b->nf ||
        allocate(m, a->nv + b->nv, a->nf + b->nf - 2) != 0) {
        return -1;
    }
    int f = 0;
    for (int i = 0; i < m->nv; i++) {
        m->p[i] = i < a->nv ? a->p[i] : b->p[i - a->nv];
    }
    for (int i = 0; i < a->nf; i++) {
        if (i != fa) {
            set_triangle(m, f++, a->tri[i][0], a->tri[i][1], a->tri[i][2]);
        }
    }
    for (int i = 0; i < b->nf; i++) {
        int t[3];
        for (int k = 0; k < 3; k++) {
            /* The corners of fb become those of fa, in the opposite sense so that both sides keep
             * their orientation. The points of fb stay in the list without a triangle. */
            t[k] = b->tri[i][k] + a->nv;
            for (int c = 0; c < 3; c++) {
                if (b->tri[i][k] == b->tri[fb][c]) {
                    t[k] = a->tri[fa][(3 - c) % 3];
                }
            }
        }
        if (i != fb) {
            set_triangle(m, f++, t[0], t[1], t[2]);
        }
    }
    return 0;
}

MeshCounts mesh_counts(const Mesh *m)
{
    MeshCounts c = {-1, -1, -1, -1};
    int edges, boundary, used = 0;
    uint64_t *key = list_edges(m, &edges, &boundary);
    char *seen = calloc((size_t)m->nv + 1, 1);
    if (key && seen) {
        for (int i = 0; i < 3 * m->nf; i++) {
            int v = m->tri[i / 3][i % 3];
            used += !seen[v];
            seen[v] = 1;
        }
        c = (MeshCounts){used, edges, m->nf, boundary};
    }
    free(key);
    free(seen);
    return c;
}
