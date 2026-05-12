/* length.c — formula extracted from
 * undented/undented/src/{length_check,check_all}.c. */
#include "length.h"

#include <math.h>

static double edge_len(const Mesh *m, int a, int b) {
    double dx = m->vx[a] - m->vx[b];
    double dy = m->vy[a] - m->vy[b];
    double dz = m->vz[a] - m->vz[b];
    return sqrt(dx * dx + dy * dy + dz * dz);
}

double check_length(const Mesh *m) {
    double maxdev = 0;
    for (int i = 0; i < m->nf; i++) {
        int a = m->fa[i], b = m->fb[i], c = m->fc[i];
        double d;
        d = fabs(edge_len(m, a, b) - 1.0); if (d > maxdev) maxdev = d;
        d = fabs(edge_len(m, b, c) - 1.0); if (d > maxdev) maxdev = d;
        d = fabs(edge_len(m, a, c) - 1.0); if (d > maxdev) maxdev = d;
    }
    return maxdev;
}
