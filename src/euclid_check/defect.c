/* defect.c — formula extracted from
 * undented/undented/src/{check_all,defect_check}.c.
 *
 * The 2π constant matches check_all.c (uses M_PI from <math.h>);
 * defect_check.c uses a hard-coded literal that is bitwise-close
 * but not identical. We follow check_all to keep TSV column values
 * consistent with the historical front end. */
#include "defect.h"

#include <math.h>
#include <stdlib.h>
#include <stdio.h>

static double corner_angle(double ax, double ay, double az,
                           double bx, double by, double bz,
                           double cx, double cy, double cz) {
    /* angle at A in triangle ABC */
    double ux = bx - ax, uy = by - ay, uz = bz - az;
    double vx = cx - ax, vy = cy - ay, vz = cz - az;
    double nu = sqrt(ux * ux + uy * uy + uz * uz);
    double nv = sqrt(vx * vx + vy * vy + vz * vz);
    double d = (ux * vx + uy * vy + uz * vz) / (nu * nv);
    if (d > 1.0)  d = 1.0;
    if (d < -1.0) d = -1.0;
    return acos(d);
}

double check_defect(const Mesh *m) {
    double *anglesum = calloc((size_t)m->nv + 1, sizeof(double));
    if (!anglesum) {
        fprintf(stderr, "out of memory\n");
        exit(1);
    }

    for (int i = 0; i < m->nf; i++) {
        int a = m->fa[i], b = m->fb[i], c = m->fc[i];
        double ax = m->vx[a], ay = m->vy[a], az = m->vz[a];
        double bx = m->vx[b], by = m->vy[b], bz = m->vz[b];
        double cx = m->vx[c], cy = m->vy[c], cz = m->vz[c];
        anglesum[a] += corner_angle(ax, ay, az, bx, by, bz, cx, cy, cz);
        anglesum[b] += corner_angle(bx, by, bz, ax, ay, az, cx, cy, cz);
        anglesum[c] += corner_angle(cx, cy, cz, ax, ay, az, bx, by, bz);
    }

    double best = 1e30;
    for (int v = 1; v <= m->nv; v++) {
        double def = 2.0 * M_PI - anglesum[v];
        if (def < best) best = def;
    }

    free(anglesum);
    return best;
}
