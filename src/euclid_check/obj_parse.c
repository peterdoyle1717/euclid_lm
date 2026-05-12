/* obj_parse.c — OBJ stream → Mesh, with realloc-grow buffers. */
#include "obj_parse.h"

#include <ctype.h>
#include <errno.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    double x, y, z;
} Vert;

typedef struct {
    int a, b, c;
} Face;

typedef struct {
    Vert  *data;
    size_t n, cap;
} VertBuf;

typedef struct {
    Face  *data;
    size_t n, cap;
} FaceBuf;

static void *xrealloc(void *p, size_t n) {
    void *q = realloc(p, n);
    if (!q) {
        fprintf(stderr, "out of memory\n");
        exit(1);
    }
    return q;
}

static void vbuf_push(VertBuf *b, Vert v) {
    if (b->n == b->cap) {
        b->cap = b->cap ? 2 * b->cap : 64;
        b->data = xrealloc(b->data, b->cap * sizeof(*b->data));
    }
    b->data[b->n++] = v;
}

static void fbuf_push(FaceBuf *b, Face f) {
    if (b->n == b->cap) {
        b->cap = b->cap ? 2 * b->cap : 64;
        b->data = xrealloc(b->data, b->cap * sizeof(*b->data));
    }
    b->data[b->n++] = f;
}

/* Parse a single face token (anything up to whitespace/newline) and
 * return the leading positive integer (the vertex index). Returns 0
 * on failure (0 is invalid since OBJ is 1-indexed). */
static int parse_face_index(const char *tok) {
    while (*tok && isspace((unsigned char)*tok)) tok++;
    if (!*tok) return 0;
    char *end = NULL;
    errno = 0;
    long v = strtol(tok, &end, 10);
    if (errno || end == tok || v <= 0 || v > 2000000000L) return 0;
    return (int)v;
}

Mesh *obj_parse_fp(FILE *fp) {
    VertBuf vb = {0};
    FaceBuf fb = {0};

    char line[8192];
    int parse_failed = 0;
    while (fgets(line, sizeof(line), fp)) {
        const char *p = line;
        while (*p && isspace((unsigned char)*p)) p++;
        if (*p == '\0' || *p == '#') continue;

        if (p[0] == 'v' && (p[1] == ' ' || p[1] == '\t')) {
            Vert v = {0, 0, 0};
            if (sscanf(p + 1, "%lf %lf %lf", &v.x, &v.y, &v.z) == 3) {
                vbuf_push(&vb, v);
            }
            continue;
        }

        if (p[0] == 'f' && (p[1] == ' ' || p[1] == '\t')) {
            int idx[3] = {0, 0, 0};
            int count  = 0;
            const char *q = p + 1;
            while (*q && count <= 3) {
                while (*q && isspace((unsigned char)*q)) q++;
                if (!*q || *q == '\n' || *q == '\r') break;
                const char *start = q;
                while (*q && !isspace((unsigned char)*q)) q++;
                if (count >= 3) { count = 4; break; }
                /* parse_face_index reads up to first non-digit (e.g. '/');
                 * any vt/vn after the slash is ignored. */
                int vi = parse_face_index(start);
                if (vi == 0) { parse_failed = 1; goto done; }
                idx[count++] = vi;
            }
            if (count != 3) { parse_failed = 1; goto done; }
            Face f = {idx[0], idx[1], idx[2]};
            fbuf_push(&fb, f);
            continue;
        }
        /* anything else (vt, vn, g, o, ...): silently ignore. */
    }

done:
    if (parse_failed || vb.n == 0 || fb.n == 0) {
        free(vb.data); free(fb.data);
        return NULL;
    }

    /* Validate face indices fit into the parsed vertex range. */
    int nv = (int)vb.n;
    for (size_t i = 0; i < fb.n; i++) {
        if (fb.data[i].a < 1 || fb.data[i].a > nv ||
            fb.data[i].b < 1 || fb.data[i].b > nv ||
            fb.data[i].c < 1 || fb.data[i].c > nv) {
            free(vb.data); free(fb.data);
            return NULL;
        }
    }

    Mesh *m = mesh_new(nv, (int)fb.n);
    for (int v = 1; v <= nv; v++) {
        m->vx[v] = vb.data[v - 1].x;
        m->vy[v] = vb.data[v - 1].y;
        m->vz[v] = vb.data[v - 1].z;
    }
    for (int i = 0; i < (int)fb.n; i++) {
        m->fa[i] = fb.data[i].a;
        m->fb[i] = fb.data[i].b;
        m->fc[i] = fb.data[i].c;
    }
    free(vb.data); free(fb.data);

    mesh_build_adjacency(m);
    return m;
}
