/* defect.h — minimum angular defect 2π − Σ(face angles at v) over all v. */
#ifndef EUCLID_CHECK_DEFECT_H
#define EUCLID_CHECK_DEFECT_H

#include "mesh.h"

double check_defect(const Mesh *m);

#endif /* EUCLID_CHECK_DEFECT_H */
