/* mesh.c — implementation of shared triangle-mesh representation. */
#include "mesh.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void *xcalloc(size_t n, size_t sz) {
    void *p = calloc(n, sz);
    if (!p) {
        fprintf(stderr, "out of memory\n");
        exit(1);
    }
    return p;
}

Mesh *mesh_new(int nv, int nf) {
    Mesh *m = xcalloc(1, sizeof(*m));
    m->nv   = nv;
    m->nf   = nf;
    m->vx   = xcalloc((size_t)nv + 1, sizeof(double));
    m->vy   = xcalloc((size_t)nv + 1, sizeof(double));
    m->vz   = xcalloc((size_t)nv + 1, sizeof(double));
    m->fa   = xcalloc((size_t)nf, sizeof(int));
    m->fb   = xcalloc((size_t)nf, sizeof(int));
    m->fc   = xcalloc((size_t)nf, sizeof(int));
    m->em   = xcalloc((size_t)(nv + 1) * (size_t)(nv + 1), sizeof(int));
    m->nbr  = xcalloc((size_t)(nv + 1) * (size_t)EUCLID_CHECK_MAXRING, sizeof(int));
    m->nnbr = xcalloc((size_t)nv + 1, sizeof(int));
    return m;
}

void mesh_free(Mesh *m) {
    if (!m) return;
    free(m->vx); free(m->vy); free(m->vz);
    free(m->fa); free(m->fb); free(m->fc);
    free(m->em); free(m->nbr); free(m->nnbr);
    free(m);
}

static void nbr_add(Mesh *m, int u, int w) {
    int *row = &m->nbr[u * EUCLID_CHECK_MAXRING];
    for (int i = 0; i < m->nnbr[u]; i++) {
        if (row[i] == w) return;
    }
    if (m->nnbr[u] >= EUCLID_CHECK_MAXRING) {
        fprintf(stderr,
                "mesh_build_adjacency: vertex %d degree exceeds MAXRING=%d\n",
                u, EUCLID_CHECK_MAXRING);
        exit(1);
    }
    row[m->nnbr[u]++] = w;
}

void mesh_build_adjacency(Mesh *m) {
    /* mesh_new already zero-initialized em, nbr, nnbr via calloc. */
    int stride = m->nv + 1;
    for (int i = 0; i < m->nf; i++) {
        int a = m->fa[i], b = m->fb[i], c = m->fc[i];
        m->em[a * stride + b] = c;
        m->em[b * stride + c] = a;
        m->em[c * stride + a] = b;
        nbr_add(m, a, b); nbr_add(m, b, a);
        nbr_add(m, b, c); nbr_add(m, c, b);
        nbr_add(m, a, c); nbr_add(m, c, a);
    }
}

int mesh_cyclic_nbrs(const Mesh *m, int v, int *ring, int max_ring) {
    if (m->nnbr[v] == 0) return 0;
    int *row = &m->nbr[v * EUCLID_CHECK_MAXRING];
    int start = row[0];
    if (max_ring < 1) return 0;
    ring[0] = start;
    int k = 1, cur = start;
    for (;;) {
        int nxt = mesh_em(m, v, cur);
        if (nxt == start || nxt == 0) break;
        if (k >= max_ring) break;
        ring[k++] = nxt;
        cur = nxt;
    }
    return k;
}
