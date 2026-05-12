/* dent.c — formula extracted from
 * undented/undented/src/{dent_check,check_all}.c. */
#include "dent.h"

#include <math.h>

double check_dent(const Mesh *m) {
    double min_turn = 1e30;
    int ring[EUCLID_CHECK_MAXRING];

    for (int v = 1; v <= m->nv; v++) {
        int k = mesh_cyclic_nbrs(m, v, ring, EUCLID_CHECK_MAXRING);
        if (k < 3) continue;

        double dirs[EUCLID_CHECK_MAXRING][3];
        for (int i = 0; i < k; i++) {
            int nb = ring[i];
            double dx = m->vx[nb] - m->vx[v];
            double dy = m->vy[nb] - m->vy[v];
            double dz = m->vz[nb] - m->vz[v];
            double len = sqrt(dx * dx + dy * dy + dz * dz);
            if (len < 1e-15) len = 1e-15;
            dirs[i][0] = dx / len;
            dirs[i][1] = dy / len;
            dirs[i][2] = dz / len;
        }

        double turn = 0;
        for (int i = 0; i < k; i++) {
            double *A = dirs[(i - 1 + k) % k];
            double *B = dirs[i];
            double *C = dirs[(i + 1) % k];
            double bc0 = A[1] * C[2] - A[2] * C[1];
            double bc1 = A[2] * C[0] - A[0] * C[2];
            double bc2 = A[0] * C[1] - A[1] * C[0];
            double num = B[0] * bc0 + B[1] * bc1 + B[2] * bc2;
            double den = (A[0] * B[0] + A[1] * B[1] + A[2] * B[2])
                       * (B[0] * C[0] + B[1] * C[1] + B[2] * C[2])
                       - (A[0] * C[0] + A[1] * C[1] + A[2] * C[2]);
            turn += atan2(num, den);
        }

        if (turn < min_turn) min_turn = turn;
    }
    return min_turn;
}
