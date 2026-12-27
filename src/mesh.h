/* Triangulated surfaces and their Euler characteristic.
 * Theory: docs/theory/03-euler-characteristic.md. */
#ifndef MESH_H
#define MESH_H

#include "surface.h"

/* nv points and nf triangles, each given by the indices of its corners. */
typedef struct {
    int nv, nf;
    Vec3 *p;
    int (*tri)[3];
} Mesh;

/* The vertices in use, the different edges, the triangles and the edges with one triangle only. */
typedef struct {
    int vertices, edges, faces, boundary;
} MeshCounts;

/* The functions that make a mesh return 0, or -1 when memory runs out or an argument is bad; the
 * mesh is then empty. Release it with mesh_free. */

/* The icosahedron refined level times, with every vertex on the unit sphere. */
int mesh_sphere(Mesh *m, int level);

/* The rectangle [u0, u1] x [v0, v1] of a surface cut into nu x nv cells of two triangles; close_u
 * and close_v glue the opposite sides (then at least 3 cells are needed in that direction). */
int mesh_grid(Mesh *m, const Surface *s, double u0, double u1, int nu, int close_u, double v0,
              double v1, int nv, int close_v);

/* Every triangle of the mesh cut into four at the midpoints of its edges. */
int mesh_refine(Mesh *finer, const Mesh *m);

/* The connected sum: a without its triangle fa and b without its triangle fb, glued at the edges. */
int mesh_join(Mesh *m, const Mesh *a, int fa, const Mesh *b, int fb);

/* Counts vertices, edges, faces and boundary edges; all are -1 when memory runs out. */
MeshCounts mesh_counts(const Mesh *m);

/* Releases the memory of the mesh. */
void mesh_free(Mesh *m);

#endif
