/* dent.h — minimum link turning over all vertices.
 *
 * Link turning at vertex v: sum of signed spherical exterior angles
 * of the link polygon (neighbors of v on the unit sphere centered at
 * v). Positive ⇒ undented at v. The reported dent index is the min
 * over all vertices. */
#ifndef EUCLID_CHECK_DENT_H
#define EUCLID_CHECK_DENT_H

#include "mesh.h"

double check_dent(const Mesh *m);

#endif /* EUCLID_CHECK_DENT_H */
