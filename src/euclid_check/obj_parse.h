/* obj_parse.h — read a triangle-mesh OBJ from a FILE* into a Mesh. */
#ifndef EUCLID_CHECK_OBJ_PARSE_H
#define EUCLID_CHECK_OBJ_PARSE_H

#include <stdio.h>
#include "mesh.h"

/* Parse an OBJ stream and return a fully-built Mesh (adjacency
 * already populated) or NULL on failure (no vertices, no faces, or
 * a malformed face line).
 *
 * Accepted lines:
 *   v x y z                 (1-indexed vertex)
 *   f i j k                 (triangle face, 1-indexed)
 *   f i/t j/t k/t           (texture index ignored)
 *   f i/t/n j/t/n k/t/n     (texture and normal indices ignored)
 *   f i//n j//n k//n        (normal-only form)
 * Any other line (comments, vn, vt, g, o, ...) is skipped.
 *
 * Negative face indices ("-1" for "last vertex") are not supported.
 * Non-triangle f lines cause failure (NULL return).
 */
Mesh *obj_parse_fp(FILE *fp);

#endif /* EUCLID_CHECK_OBJ_PARSE_H */
