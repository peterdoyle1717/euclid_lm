/* embed_fast.h — fast (non-certified) self-intersection check.
 *
 * Returns 1 iff no pair of non-adjacent triangles intersects (per the
 * Möller–Trumbore segment-vs-triangle test in check_all.c). 0 means
 * a self-intersection was detected.
 *
 * This is a numerical heuristic, not a CGAL-certified verdict. Use
 * Stage B (CGAL embed_check) when certified embeddedness is required. */
#ifndef EUCLID_CHECK_EMBED_FAST_H
#define EUCLID_CHECK_EMBED_FAST_H

#include "mesh.h"

int check_embed_fast(const Mesh *m);

#endif /* EUCLID_CHECK_EMBED_FAST_H */
