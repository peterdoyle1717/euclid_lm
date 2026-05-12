/* embed_fast.c — formula extracted from
 * undented/undented/src/check_all.c (calc_embed + seg_tri). */
#include "embed_fast.h"

#include <math.h>

static void cross3(const double a[3], const double b[3], double out[3]) {
    out[0] = a[1] * b[2] - a[2] * b[1];
    out[1] = a[2] * b[0] - a[0] * b[2];
    out[2] = a[0] * b[1] - a[1] * b[0];
}

static double dot3(const double a[3], const double b[3]) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

static void sub3(const double a[3], const double b[3], double out[3]) {
    out[0] = a[0] - b[0];
    out[1] = a[1] - b[1];
    out[2] = a[2] - b[2];
}

/* Does segment P0→P1 intersect triangle V0,V1,V2? */
static int seg_tri(const double P0[3], const double P1[3],
                   const double V0[3], const double V1[3], const double V2[3]) {
    double dir[3], e1[3], e2[3], h[3], s[3], q[3];
    sub3(P1, P0, dir);
    sub3(V1, V0, e1);
    sub3(V2, V0, e2);
    cross3(dir, e2, h);
    double a = dot3(e1, h);
    if (fabs(a) < 1e-15) return 0;
    double f = 1.0 / a;
    sub3(P0, V0, s);
    double u = f * dot3(s, h);
    if (u < 0.0 || u > 1.0) return 0;
    cross3(s, e1, q);
    double v = f * dot3(dir, q);
    if (v < 0.0 || u + v > 1.0) return 0;
    double t = f * dot3(e2, q);
    return (t > 1e-10 && t < 1.0 - 1e-10);
}

static int shares_vertex(const Mesh *m, int f1, int f2) {
    int a1 = m->fa[f1], b1 = m->fb[f1], c1 = m->fc[f1];
    int a2 = m->fa[f2], b2 = m->fb[f2], c2 = m->fc[f2];
    return a1 == a2 || a1 == b2 || a1 == c2 ||
           b1 == a2 || b1 == b2 || b1 == c2 ||
           c1 == a2 || c1 == b2 || c1 == c2;
}

int check_embed_fast(const Mesh *m) {
    for (int i = 0; i < m->nf; i++) {
        double A[3] = {m->vx[m->fa[i]], m->vy[m->fa[i]], m->vz[m->fa[i]]};
        double B[3] = {m->vx[m->fb[i]], m->vy[m->fb[i]], m->vz[m->fb[i]]};
        double C[3] = {m->vx[m->fc[i]], m->vy[m->fc[i]], m->vz[m->fc[i]]};
        for (int j = i + 1; j < m->nf; j++) {
            if (shares_vertex(m, i, j)) continue;
            double D[3] = {m->vx[m->fa[j]], m->vy[m->fa[j]], m->vz[m->fa[j]]};
            double E[3] = {m->vx[m->fb[j]], m->vy[m->fb[j]], m->vz[m->fb[j]]};
            double F[3] = {m->vx[m->fc[j]], m->vy[m->fc[j]], m->vz[m->fc[j]]};
            if (seg_tri(A, B, D, E, F) || seg_tri(B, C, D, E, F) ||
                seg_tri(A, C, D, E, F) || seg_tri(D, E, A, B, C) ||
                seg_tri(E, F, A, B, C) || seg_tri(D, F, A, B, C)) {
                return 0;
            }
        }
    }
    return 1;
}
