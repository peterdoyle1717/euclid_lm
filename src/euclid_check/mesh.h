/* mesh.h — shared triangle-mesh representation for euclid_check.
 *
 * Vertices and faces use 1-indexed slot 1..NV; slot 0 is reserved
 * (unused) so existing formulas from undented/check_all carry over
 * without index shifting. */
#ifndef EUCLID_CHECK_MESH_H
#define EUCLID_CHECK_MESH_H

/* Maximum vertex degree handled by per-vertex neighbor storage.
 * 6-net vertices have small bounded degree; 16 is comfortable. */
#define EUCLID_CHECK_MAXRING 16

typedef struct Mesh {
    int     nv;          /* number of vertices */
    int     nf;          /* number of faces */
    double *vx;          /* size nv+1, 1-indexed */
    double *vy;
    double *vz;
    int    *fa;          /* size nf, faces hold 1-indexed vertex ids */
    int    *fb;
    int    *fc;
    int    *em;          /* (nv+1)*(nv+1) flat directed-face map.
                            em[u*(nv+1)+v] = w iff (u,v,w) is a face. */
    int    *nbr;         /* (nv+1)*EUCLID_CHECK_MAXRING.
                            nbr[v*MAXRING + i] = ith neighbor of v. */
    int    *nnbr;        /* size nv+1, degree of each vertex */
} Mesh;

Mesh *mesh_new(int nv, int nf);
void  mesh_free(Mesh *m);

/* Fill em/nbr/nnbr from already-populated face arrays (fa/fb/fc).
 * Caller must have set m->nv, m->nf, and the face arrays. */
void mesh_build_adjacency(Mesh *m);

/* em[u][v] accessor: returns w such that (u,v,w) is a face, or 0
 * if no such face. */
static inline int mesh_em(const Mesh *m, int u, int v) {
    return m->em[u * (m->nv + 1) + v];
}

/* Walk the cyclic neighbor ring of v via EM, writing up to max_ring
 * neighbors into ring[]. Returns the number of ring entries written
 * (0 if v has no neighbors, may be less than full degree if the ring
 * does not close — caller should treat short rings the same as the
 * old code did). */
int mesh_cyclic_nbrs(const Mesh *m, int v, int *ring, int max_ring);

#endif /* EUCLID_CHECK_MESH_H */
