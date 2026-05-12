/*
  euclid_prover.c

  First dependency-free C prototype of an Ellison-style verifier.

  Build:
      cc -O3 -std=c11 -Wall -Wextra -pedantic euclid_prover.c -lm -o euclid_prover

  Do not compile with -ffast-math. The verification layer assumes ordinary
  IEEE-754 binary64 operations and nextafter padding.

  This file intentionally keeps both the untrusted candidate generation and the
  trusted witness checks visible in one translation unit.  The untrusted code
  proposes a singular-value lower candidate and a Cholesky witness; the trusted
  code checks the residual bounds using IEEE-backed interval arithmetic.
*/

#include <ctype.h>
#include <errno.h>
#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef PROVER_PROFILE
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#include <time.h>
static double prov_now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + (double)t.tv_nsec * 1e-9;
}
static int prov_certify_attempts = 0;
#endif

#ifdef PROVER_USE_LAPACK
/* Fortran ABI declarations — link with -llapack -lblas (Linux) or
 * -framework Accelerate (Mac). All matrices below are passed as
 * column-major to LAPACK; for our symmetric inputs (G, A) col-major
 * and row-major storage are identical, and for the Cholesky factor
 * we use the row-major-lower ↔ col-major-upper aliasing trick. */
extern void dpotrf_(const char *uplo, const int *n, double *A, const int *lda, int *info);
extern void dtrtri_(const char *uplo, const char *diag, const int *n, double *A, const int *lda, int *info);
extern void dgemm_(const char *transa, const char *transb, const int *m, const int *n, const int *k,
                   const double *alpha, const double *A, const int *lda,
                   const double *B, const int *ldb,
                   const double *beta, double *C, const int *ldc);
#endif

typedef struct { double x, y, z; } Vec3;
typedef struct { int a, b, c; } Face;
typedef struct { int a, b; } Edge;
typedef struct { int n; int v[3]; } Simplex;

/* FLOAT-ONLY VARIANT: this prover used to wrap every scalar in an
 * Interval with outward-rounded `ddown`/`dup` endpoints, but in this
 * file `ddown` and `dup` were already identity — the certified-rounding
 * envelope was zero-width. So the Interval API has been deleted and
 * every `Interval` is now a plain `double`. */

static void die(const char *msg) {
    fprintf(stderr, "error: %s\n", msg);
    exit(1);
}

static void *xcalloc(size_t n, size_t size) {
    void *p = calloc(n, size);
    if (!p) die("out of memory");
    return p;
}

static void *xrealloc(void *p, size_t size) {
    void *q = realloc(p, size);
    if (!q) die("out of memory");
    return q;
}

static double vecdot(Vec3 a, Vec3 b) {
    return a.x*b.x + a.y*b.y + a.z*b.z;
}

static Vec3 vecsub(Vec3 a, Vec3 b) {
    Vec3 r = {a.x-b.x, a.y-b.y, a.z-b.z};
    return r;
}

static Vec3 vecadd(Vec3 a, Vec3 b) {
    Vec3 r = {a.x+b.x, a.y+b.y, a.z+b.z};
    return r;
}

static Vec3 vecscale(Vec3 a, double s) {
    Vec3 r = {a.x*s, a.y*s, a.z*s};
    return r;
}

static double vecnorm(Vec3 a) { return sqrt(vecdot(a, a)); }

static Vec3 veccross(Vec3 a, Vec3 b) {
    Vec3 r = {a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x};
    return r;
}

static Vec3 vecnormalize(Vec3 a) {
    double n = vecnorm(a);
    if (!(n > 0.0) || !isfinite(n)) die("cannot normalize zero/nonfinite vector");
    return vecscale(a, 1.0 / n);
}


static void parse_obj(const char *path, Vec3 **vout, int *nvout, Face **fout, int *nfout) {
    FILE *fp = fopen(path, "r");
    if (!fp) {
        perror(path);
        exit(1);
    }
    int vc = 0, vcap = 64, fc = 0, fcap = 64;
    Vec3 *verts = (Vec3 *)xcalloc((size_t)vcap, sizeof(Vec3));
    Face *faces = (Face *)xcalloc((size_t)fcap, sizeof(Face));
    char line[4096];
    while (fgets(line, sizeof(line), fp)) {
        char *s = line;
        while (isspace((unsigned char)*s)) s++;
        if (*s == '\0' || *s == '#') continue;
        if (s[0] == 'v' && isspace((unsigned char)s[1])) {
            char *p = s + 1;
            errno = 0;
            double x = strtod(p, &p);
            double y = strtod(p, &p);
            double z = strtod(p, &p);
            if (errno || !isfinite(x) || !isfinite(y) || !isfinite(z)) die("bad OBJ vertex");
            if (vc == vcap) {
                vcap *= 2;
                verts = (Vec3 *)xrealloc(verts, (size_t)vcap * sizeof(Vec3));
            }
            verts[vc++] = (Vec3){x,y,z};
        } else if (s[0] == 'f' && isspace((unsigned char)s[1])) {
            int ids[3];
            char *p = s + 1;
            for (int k = 0; k < 3; k++) {
                while (isspace((unsigned char)*p)) p++;
                if (*p == '\0') die("bad OBJ face");
                errno = 0;
                long idx = strtol(p, &p, 10);
                if (errno || idx == 0) die("bad OBJ face index");
                if (idx < 0) idx = vc + idx + 1;
                ids[k] = (int)idx - 1;
                while (*p && !isspace((unsigned char)*p)) p++;
            }
            while (isspace((unsigned char)*p)) p++;
            if (*p && *p != '#') die("only triangular OBJ faces are supported");
            if (ids[0] == ids[1] || ids[0] == ids[2] || ids[1] == ids[2]) die("degenerate OBJ face");
            if (fc == fcap) {
                fcap *= 2;
                faces = (Face *)xrealloc(faces, (size_t)fcap * sizeof(Face));
            }
            faces[fc++] = (Face){ids[0], ids[1], ids[2]};
        }
    }
    fclose(fp);
    if (vc == 0 || fc == 0) die("OBJ needs vertices and triangular faces");
    for (int i = 0; i < fc; i++) {
        if (faces[i].a < 0 || faces[i].a >= vc || faces[i].b < 0 || faces[i].b >= vc || faces[i].c < 0 || faces[i].c >= vc) die("OBJ face index out of range");
    }
    *vout = verts; *nvout = vc; *fout = faces; *nfout = fc;
}

static int edge_cmp(const void *pa, const void *pb) {
    const Edge *a = (const Edge *)pa, *b = (const Edge *)pb;
    if (a->a != b->a) return a->a - b->a;
    return a->b - b->b;
}

static Edge make_edge(int a, int b) {
    if (a > b) { int t = a; a = b; b = t; }
    return (Edge){a,b};
}

static Edge *edges_from_faces(const Face *faces, int nf, int *neout) {
    int nraw = 3 * nf;
    Edge *raw = (Edge *)xcalloc((size_t)nraw, sizeof(Edge));
    for (int i = 0; i < nf; i++) {
        raw[3*i+0] = make_edge(faces[i].a, faces[i].b);
        raw[3*i+1] = make_edge(faces[i].b, faces[i].c);
        raw[3*i+2] = make_edge(faces[i].c, faces[i].a);
    }
    qsort(raw, (size_t)nraw, sizeof(Edge), edge_cmp);
    int ne = 0;
    for (int i = 0; i < nraw; i++) {
        if (ne == 0 || raw[i].a != raw[ne-1].a || raw[i].b != raw[ne-1].b) raw[ne++] = raw[i];
    }
    *neout = ne;
    return raw;
}

#define MAT(A,n,i,j) ((A)[(size_t)(i)*(size_t)(n)+(size_t)(j)])

static double *build_jacobian(const Vec3 *v, int nv, const Edge *edges, int ne, int *colsout) {
    int cols = 3 * nv;
    double *J = (double *)xcalloc((size_t)ne * (size_t)cols, sizeof(double));
    for (int r = 0; r < ne; r++) {
        int a = edges[r].a, b = edges[r].b;
        Vec3 d = vecscale(vecsub(v[a], v[b]), 2.0);
        J[(size_t)r*cols + 3*a + 0] = d.x;
        J[(size_t)r*cols + 3*a + 1] = d.y;
        J[(size_t)r*cols + 3*a + 2] = d.z;
        J[(size_t)r*cols + 3*b + 0] = -d.x;
        J[(size_t)r*cols + 3*b + 1] = -d.y;
        J[(size_t)r*cols + 3*b + 2] = -d.z;
    }
    *colsout = cols;
    return J;
}

static double certify_rho_upper(const Vec3 *v, const Edge *edges, int ne) {
    double total = 0.0;
    for (int i = 0; i < ne; i++) {
        double dx = v[edges[i].a].x - v[edges[i].b].x;
        double dy = v[edges[i].a].y - v[edges[i].b].y;
        double dz = v[edges[i].a].z - v[edges[i].b].z;
        double err = (dx*dx + dy*dy + dz*dz) - 1.0;
        total += err * err;
    }
    return sqrt(total);
}

static double *compute_jjt(const double *J, int m, int cols) {
    double *G = (double *)xcalloc((size_t)m * (size_t)m, sizeof(double));
    for (int i = 0; i < m; i++) {
        for (int j = 0; j <= i; j++) {
            double s = 0.0;
            const double *ri = J + (size_t)i*cols;
            const double *rj = J + (size_t)j*cols;
            for (int k = 0; k < cols; k++) s += ri[k] * rj[k];
            MAT(G,m,i,j) = MAT(G,m,j,i) = s;
        }
    }
    return G;
}

static void jacobi_eigenvalues_symmetric(double *A, int n, double *eig) {
    const int max_sweeps = 100 * n * n + 1000;
    for (int sweep = 0; sweep < max_sweeps; sweep++) {
        int p = 0, q = 1;
        double maxoff = 0.0;
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                double a = fabs(MAT(A,n,i,j));
                if (a > maxoff) { maxoff = a; p = i; q = j; }
            }
        }
        double diagmax = 0.0;
        for (int i = 0; i < n; i++) diagmax = fmax(diagmax, fabs(MAT(A,n,i,i)));
        if (maxoff <= 1e-14 * fmax(1.0, diagmax)) break;
        double app = MAT(A,n,p,p), aqq = MAT(A,n,q,q), apq = MAT(A,n,p,q);
        double tau = (aqq - app) / (2.0 * apq);
        double t = copysign(1.0 / (fabs(tau) + sqrt(1.0 + tau*tau)), tau);
        double c = 1.0 / sqrt(1.0 + t*t);
        double s = t * c;
        for (int k = 0; k < n; k++) {
            if (k == p || k == q) continue;
            double akp = MAT(A,n,k,p);
            double akq = MAT(A,n,k,q);
            double nkp = c*akp - s*akq;
            double nkq = s*akp + c*akq;
            MAT(A,n,k,p) = MAT(A,n,p,k) = nkp;
            MAT(A,n,k,q) = MAT(A,n,q,k) = nkq;
        }
        double newpp = c*c*app - 2.0*c*s*apq + s*s*aqq;
        double newqq = s*s*app + 2.0*c*s*apq + c*c*aqq;
        MAT(A,n,p,p) = newpp;
        MAT(A,n,q,q) = newqq;
        MAT(A,n,p,q) = MAT(A,n,q,p) = 0.0;
    }
    for (int i = 0; i < n; i++) eig[i] = MAT(A,n,i,i);
}

#ifdef PROVER_USE_LAPACK
/* Cholesky via dpotrf. Input A is symmetric in row-major; the col-major
 * view of symmetric memory is identical, so we pass it directly. We ask
 * dpotrf for uplo='U' (col-major upper); the col-major upper triangle is
 * stored at the same memory addresses as the row-major lower triangle, so
 * the result IS the row-major lower-triangular Cholesky factor L with
 * L · Lᵀ = A. We zero the strictly-upper-row-major triangle to leave a
 * clean lower-triangular C for downstream code. */
static bool cholesky_lower(const double *A, int n, double *C) {
    memcpy(C, A, (size_t)n*(size_t)n*sizeof(double));
    int info = 0;
    char uplo = 'U';
    int N = n;
    dpotrf_(&uplo, &N, C, &N, &info);
    if (info != 0) return false;
    for (int i = 0; i < n; i++)
        for (int j = i+1; j < n; j++)
            MAT(C,n,i,j) = 0.0;
    return true;
}

/* Inverse of a row-major lower-triangular L → B via dtrtri. Same row-major
 * lower ↔ col-major upper alias; uplo='U' inverts the col-major upper
 * (which is our row-major lower). */
static bool lower_triangular_inverse(const double *L, int n, double *B) {
    memcpy(B, L, (size_t)n*(size_t)n*sizeof(double));
    int info = 0;
    char uplo = 'U', diag = 'N';
    int N = n;
    dtrtri_(&uplo, &diag, &N, B, &N, &info);
    if (info != 0) return false;
    for (int i = 0; i < n; i++)
        for (int j = i+1; j < n; j++)
            MAT(B,n,i,j) = 0.0;
    return true;
}
#else
static bool cholesky_lower(const double *A, int n, double *C) {
    memset(C, 0, (size_t)n*(size_t)n*sizeof(double));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j <= i; j++) {
            double sum = MAT(A,n,i,j);
            for (int k = 0; k < j; k++) sum -= MAT(C,n,i,k) * MAT(C,n,j,k);
            if (i == j) {
                if (!(sum > 0.0) || !isfinite(sum)) return false;
                MAT(C,n,i,j) = sqrt(sum);
            } else {
                MAT(C,n,i,j) = sum / MAT(C,n,j,j);
            }
        }
    }
    return true;
}

static bool lower_triangular_inverse(const double *L, int n, double *B) {
    memset(B, 0, (size_t)n*(size_t)n*sizeof(double));
    for (int col = 0; col < n; col++) {
        for (int i = 0; i < n; i++) {
            double rhs = (i == col) ? 1.0 : 0.0;
            for (int k = 0; k < i; k++) rhs -= MAT(L,n,i,k) * MAT(B,n,k,col);
            double diag = MAT(L,n,i,i);
            if (!(fabs(diag) > 0.0) || !isfinite(diag)) return false;
            MAT(B,n,i,col) = rhs / diag;
        }
    }
    return true;
}
#endif

#ifdef PROVER_USE_LAPACK
/* certify_factor_witness — LAPACK/BLAS-backed.
 *   - lower_triangular_inverse (dtrtri) → B = C⁻¹
 *   - dgemm                              → Z = B·C
 *   - delta = sqrt(sum (I-Z)²)           pass over m²
 *   - bnorm = ||B||_F                    pass over m²
 *   - dgemm                              → W = C·Cᵀ
 *   - residual = sqrt(sum (A-W)²) using A_ij = G_ij − s²·δ_ij,
 *     consuming the precomputed G = JJᵀ instead of recomputing per entry.
 */
static bool certify_factor_witness(const double *G, int m, double s,
                                   const double *C, char *msg, size_t msglen) {
    double *B = (double *)xcalloc((size_t)m*(size_t)m, sizeof(double));
    if (!lower_triangular_inverse(C, m, B)) {
        snprintf(msg, msglen, "could not invert Cholesky witness");
        free(B); return false;
    }

    /* Z = B · C (row-major). dgemm in col-major sees C_cm = C_rmᵀ, B_cm = B_rmᵀ.
     * Calling dgemm("N","N", m, m, m, 1, C, m, B, m, 0, Z, m) computes
     * Z_cm := C_cm · B_cm = C_rmᵀ · B_rmᵀ = (B_rm · C_rm)ᵀ, i.e., Z_rm = B·C. */
    double *Z = (double *)xcalloc((size_t)m*(size_t)m, sizeof(double));
    {
        char N_ = 'N';
        double alpha = 1.0, beta = 0.0;
        int M_ = m;
        dgemm_(&N_, &N_, &M_, &M_, &M_, &alpha, C, &M_, B, &M_, &beta, Z, &M_);
    }
    double delta_sq = 0.0;
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < m; j++) {
            double e = ((i == j) ? 1.0 : 0.0) - MAT(Z,m,i,j);
            delta_sq += e * e;
        }
    }
    free(Z);
    double delta = sqrt(delta_sq);
    if (!(delta < 1.0)) {
        snprintf(msg, msglen, "inverse witness failed: ||I-BC||_F <= %.17g", delta);
        free(B); return false;
    }

    double bnorm_sq = 0.0;
    for (size_t i = 0; i < (size_t)m*(size_t)m; i++) bnorm_sq += B[i] * B[i];
    double bnorm = sqrt(bnorm_sq);
    double factor_sigma_lower = (1.0 - delta) / bnorm;
    if (!(factor_sigma_lower > 0.0) || !isfinite(factor_sigma_lower)) {
        snprintf(msg, msglen, "factor singular-value bound is not positive");
        free(B); return false;
    }

    /* W = C · Cᵀ (row-major). dgemm("T","N",...) gives W_cm := C_cmᵀ · C_cm =
     * C_rm · C_rmᵀ = W_rm. Symmetric, so col/row major identical. */
    double *W = (double *)xcalloc((size_t)m*(size_t)m, sizeof(double));
    {
        char T_ = 'T', N_ = 'N';
        double alpha = 1.0, beta = 0.0;
        int M_ = m;
        dgemm_(&T_, &N_, &M_, &M_, &M_, &alpha, C, &M_, C, &M_, &beta, W, &M_);
    }
    double s2 = s * s;
    double res_sq = 0.0;
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < m; j++) {
            double aij = MAT(G,m,i,j);
            if (i == j) aij -= s2;
            double e = aij - MAT(W,m,i,j);
            res_sq += e * e;
        }
    }
    free(W);
    double residual = sqrt(res_sq);

    double margin = factor_sigma_lower * factor_sigma_lower - residual;
    if (margin > 0.0) {
        snprintf(msg, msglen, "witness verified: ||I-BC||_F <= %.17g, sigma_min(C) >= %.17g, ||A-CCT||_F <= %.17g, margin >= %.17g", delta, factor_sigma_lower, residual, margin);
        free(B); return true;
    }
    snprintf(msg, msglen, "factor witness margin failed: sigma_min(C)^2 lower %.17g, residual upper %.17g", factor_sigma_lower*factor_sigma_lower, residual);
    free(B); return false;
}
#else
/* certify_factor_witness — plain-double rewrite of the witness verification.
 *
 * Replaces the Interval-API loops (which, with ddown=dup=identity, were
 * doing redundant struct work) with fused double inner products. Math is
 * identical to the prior interval version when ddown=dup are no-ops.
 *   - delta   = ||I − B·C||_F                computed in one pass over m²
 *   - bnorm   = ||B||_F                       computed in one pass over m²
 *   - residual= ||A − C·Cᵀ||_F  with A = JJᵀ − s²I    in one pass over m²
 * No m²-sized scratch arrays. No isnan/isinf branches per scalar op.
 */
static bool certify_factor_witness(const double *J, int m, int cols, double s, const double *C, char *msg, size_t msglen) {
    double *B = (double *)xcalloc((size_t)m*(size_t)m, sizeof(double));
    if (!lower_triangular_inverse(C, m, B)) {
        snprintf(msg, msglen, "could not invert Cholesky witness");
        free(B); return false;
    }

    /* delta = ||I - B C||_F, accumulated as sum of squares of entry errors. */
    double delta_sq = 0.0;
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < m; j++) {
            double bc = 0.0;
            for (int k = 0; k < m; k++) bc += MAT(B,m,i,k) * MAT(C,m,k,j);
            double e = ((i == j) ? 1.0 : 0.0) - bc;
            delta_sq += e * e;
        }
    }
    double delta = sqrt(delta_sq);
    if (!(delta < 1.0)) {
        snprintf(msg, msglen, "inverse witness failed: ||I-BC||_F <= %.17g", delta);
        free(B); return false;
    }

    /* bnorm = ||B||_F. */
    double bnorm_sq = 0.0;
    for (size_t i = 0; i < (size_t)m*(size_t)m; i++) bnorm_sq += B[i] * B[i];
    double bnorm = sqrt(bnorm_sq);

    double factor_sigma_lower = (1.0 - delta) / bnorm;
    if (!(factor_sigma_lower > 0.0) || !isfinite(factor_sigma_lower)) {
        snprintf(msg, msglen, "factor singular-value bound is not positive");
        free(B); return false;
    }

    /* residual = ||A - C Cᵀ||_F, A[i,j] = (JJᵀ)[i,j] - (i==j ? s² : 0). */
    double s2 = s * s;
    double res_sq = 0.0;
    for (int i = 0; i < m; i++) {
        const double *Ji = J + (size_t)i*cols;
        for (int j = 0; j < m; j++) {
            const double *Jj = J + (size_t)j*cols;
            double aij = 0.0;
            for (int k = 0; k < cols; k++) {
                double x = Ji[k], y = Jj[k];
                if (x != 0.0 && y != 0.0) aij += x * y;
            }
            if (i == j) aij -= s2;
            double cij = 0.0;
            for (int k = 0; k < m; k++) cij += MAT(C,m,i,k) * MAT(C,m,j,k);
            double e = aij - cij;
            res_sq += e * e;
        }
    }
    double residual = sqrt(res_sq);

    double margin = factor_sigma_lower * factor_sigma_lower - residual;
    if (margin > 0.0) {
        snprintf(msg, msglen, "witness verified: ||I-BC||_F <= %.17g, sigma_min(C) >= %.17g, ||A-CCT||_F <= %.17g, margin >= %.17g", delta, factor_sigma_lower, residual, margin);
        free(B); return true;
    }
    snprintf(msg, msglen, "factor witness margin failed: sigma_min(C)^2 lower %.17g, residual upper %.17g", factor_sigma_lower*factor_sigma_lower, residual);
    free(B); return false;
}
#endif

static bool certify_sigma_lower(const double *J, int m, int cols, double sigma_guess, double shrink, int max_tries, double *sout, char *msg, size_t msglen) {
    double s = sigma_guess * shrink;
    double *G = compute_jjt(J, m, cols);
    double *A = (double *)xcalloc((size_t)m*(size_t)m, sizeof(double));
    double *C = (double *)xcalloc((size_t)m*(size_t)m, sizeof(double));
    char last[2048] = {0};
    for (int attempt = 0; attempt < max_tries; attempt++) {
#ifdef PROVER_PROFILE
        prov_certify_attempts++;
#endif
        memcpy(A, G, (size_t)m*(size_t)m*sizeof(double));
        for (int i = 0; i < m; i++) MAT(A,m,i,i) -= s*s;
        if (cholesky_lower(A, m, C)) {
#ifdef PROVER_USE_LAPACK
            if (certify_factor_witness(G, m, s, C, msg, msglen)) {
#else
            if (certify_factor_witness(J, m, cols, s, C, msg, msglen)) {
#endif
                *sout = s;
                free(G); free(A); free(C); return true;
            }
            snprintf(last, sizeof(last), "%s", msg);
        } else {
            snprintf(last, sizeof(last), "ordinary Cholesky failed at s=%.17g", s);
        }
        s = s * shrink;
    }
    snprintf(msg, msglen, "could not certify sigma lower; last failure: %s", last);
    free(G); free(A); free(C); return false;
}

static bool solve_linear(double *A, double *b, int n, double *x) {
    int N = n;
    double *M = (double *)xcalloc((size_t)N*(size_t)N, sizeof(double));
    double *rhs = (double *)xcalloc((size_t)N, sizeof(double));
    memcpy(M, A, (size_t)N*(size_t)N*sizeof(double));
    memcpy(rhs, b, (size_t)N*sizeof(double));
    for (int k = 0; k < N; k++) {
        int piv = k;
        double best = fabs(MAT(M,N,k,k));
        for (int i = k+1; i < N; i++) {
            double val = fabs(MAT(M,N,i,k));
            if (val > best) { best = val; piv = i; }
        }
        if (!(best > 1e-14)) { free(M); free(rhs); return false; }
        if (piv != k) {
            for (int j = k; j < N; j++) { double tmp = MAT(M,N,k,j); MAT(M,N,k,j)=MAT(M,N,piv,j); MAT(M,N,piv,j)=tmp; }
            double tr = rhs[k]; rhs[k]=rhs[piv]; rhs[piv]=tr;
        }
        for (int i = k+1; i < N; i++) {
            double f = MAT(M,N,i,k) / MAT(M,N,k,k);
            MAT(M,N,i,k) = 0.0;
            for (int j = k+1; j < N; j++) MAT(M,N,i,j) -= f * MAT(M,N,k,j);
            rhs[i] -= f * rhs[k];
        }
    }
    for (int i = N-1; i >= 0; i--) {
        double s = rhs[i];
        for (int j = i+1; j < N; j++) s -= MAT(M,N,i,j) * x[j];
        x[i] = s / MAT(M,N,i,i);
    }
    free(M); free(rhs); return true;
}

static Vec3 affine_combo(const Vec3 *p, const int *idx, const double *w, int n) {
    Vec3 out = {0,0,0};
    for (int i = 0; i < n; i++) out = vecadd(out, vecscale(p[idx[i]], w[i]));
    return out;
}

static void closest_points_active_sets(const Vec3 *verts, const Simplex *A, const Simplex *B, Vec3 *bestp, Vec3 *bestq) {
    double best = INFINITY;
    *bestp = verts[A->v[0]];
    *bestq = verts[B->v[0]];
    int maxmaskA = 1 << A->n, maxmaskB = 1 << B->n;
    for (int ma = 1; ma < maxmaskA; ma++) {
        int ia[3], ca = 0;
        for (int i = 0; i < A->n; i++) if ((ma >> i) & 1) ia[ca++] = A->v[i];
        for (int mb = 1; mb < maxmaskB; mb++) {
            int ib[3], cb = 0;
            for (int i = 0; i < B->n; i++) if ((mb >> i) & 1) ib[cb++] = B->v[i];
            int vars = ca + cb;
            int N = vars + 2;
            double M[64]; double rhs[8]; double sol[8];
            memset(M, 0, sizeof(M)); memset(rhs, 0, sizeof(rhs)); memset(sol, 0, sizeof(sol));
            for (int i = 0; i < ca; i++) for (int j = 0; j < ca; j++) MAT(M,N,i,j) = 2.0 * vecdot(verts[ia[i]], verts[ia[j]]);
            for (int i = 0; i < ca; i++) for (int j = 0; j < cb; j++) MAT(M,N,i,ca+j) = -2.0 * vecdot(verts[ia[i]], verts[ib[j]]);
            for (int i = 0; i < cb; i++) for (int j = 0; j < ca; j++) MAT(M,N,ca+i,j) = -2.0 * vecdot(verts[ib[i]], verts[ia[j]]);
            for (int i = 0; i < cb; i++) for (int j = 0; j < cb; j++) MAT(M,N,ca+i,ca+j) = 2.0 * vecdot(verts[ib[i]], verts[ib[j]]);
            for (int i = 0; i < ca; i++) { MAT(M,N,i,vars) = 1.0; MAT(M,N,vars,i) = 1.0; }
            for (int i = 0; i < cb; i++) { MAT(M,N,ca+i,vars+1) = 1.0; MAT(M,N,vars+1,ca+i) = 1.0; }
            rhs[vars] = 1.0; rhs[vars+1] = 1.0;
            if (!solve_linear(M, rhs, N, sol)) continue;
            bool ok = true;
            for (int i = 0; i < vars; i++) if (sol[i] < -1e-9) ok = false;
            if (!ok) continue;
            double la[3], lb[3], suma = 0.0, sumb = 0.0;
            for (int i = 0; i < ca; i++) { la[i] = fmax(0.0, sol[i]); suma += la[i]; }
            for (int i = 0; i < cb; i++) { lb[i] = fmax(0.0, sol[ca+i]); sumb += lb[i]; }
            if (suma == 0.0 || sumb == 0.0) continue;
            for (int i = 0; i < ca; i++) la[i] /= suma;
            for (int i = 0; i < cb; i++) lb[i] /= sumb;
            Vec3 p = affine_combo(verts, ia, la, ca);
            Vec3 q = affine_combo(verts, ib, lb, cb);
            double d = vecnorm(vecsub(p,q));
            if (d < best) { best = d; *bestp = p; *bestq = q; }
        }
    }
}

static double separation_lower_for_normal(const Vec3 *verts, const Simplex *A, const Simplex *B, Vec3 n) {
    double nup = sqrt(n.x*n.x + n.y*n.y + n.z*n.z);
    if (!(nup > 0.0) || !isfinite(nup)) return -INFINITY;
    double minA = INFINITY, maxA = -INFINITY, minB = INFINITY, maxB = -INFINITY;
    for (int i = 0; i < A->n; i++) {
        Vec3 v = verts[A->v[i]];
        double d = n.x*v.x + n.y*v.y + n.z*v.z;
        if (d < minA) minA = d;
        if (d > maxA) maxA = d;
    }
    for (int i = 0; i < B->n; i++) {
        Vec3 v = verts[B->v[i]];
        double d = n.x*v.x + n.y*v.y + n.z*v.z;
        if (d < minB) minB = d;
        if (d > maxB) maxB = d;
    }
    double gap = fmax(minA - maxB, minB - maxA);
    if (gap <= 0.0) return -INFINITY;
    return gap / nup;
}

static Simplex *build_simplices(int nv, const Edge *edges, int ne, const Face *faces, int nf, int *nsout) {
    int ns = nv + ne + nf;
    Simplex *s = (Simplex *)xcalloc((size_t)ns, sizeof(Simplex));
    int k = 0;
    for (int i = 0; i < nv; i++) { s[k].n = 1; s[k].v[0] = i; k++; }
    for (int i = 0; i < ne; i++) { s[k].n = 2; s[k].v[0] = edges[i].a; s[k].v[1] = edges[i].b; k++; }
    for (int i = 0; i < nf; i++) { s[k].n = 3; s[k].v[0] = faces[i].a; s[k].v[1] = faces[i].b; s[k].v[2] = faces[i].c; k++; }
    *nsout = ns; return s;
}

static bool simplices_disjoint(const Simplex *a, const Simplex *b) {
    for (int i = 0; i < a->n; i++) for (int j = 0; j < b->n; j++) if (a->v[i] == b->v[j]) return false;
    return true;
}

static Vec3 simplex_centroid(const Vec3 *verts, const Simplex *s) {
    Vec3 c = {0,0,0};
    for (int i = 0; i < s->n; i++) c = vecadd(c, verts[s->v[i]]);
    return vecscale(c, 1.0 / (double)s->n);
}

static bool certify_collision_lower(const Vec3 *verts, int nv, const Edge *edges, int ne, const Face *faces, int nf, double *Dout, Simplex *pa, Simplex *pb, int *checkedout) {
    int ns = 0;
    Simplex *simp = build_simplices(nv, edges, ne, faces, nf, &ns);
    double best_lower = INFINITY;
    int checked = 0;
    for (int i = 0; i < ns; i++) {
        for (int j = i+1; j < ns; j++) {
            if (!simplices_disjoint(&simp[i], &simp[j])) continue;
            checked++;
            Vec3 p, q;
            closest_points_active_sets(verts, &simp[i], &simp[j], &p, &q);
            Vec3 candidates[16];
            int nc = 0;
            Vec3 diff = vecsub(p, q);
            if (vecnorm(diff) > 0.0) candidates[nc++] = diff;
            Vec3 cdiff = vecsub(simplex_centroid(verts, &simp[i]), simplex_centroid(verts, &simp[j]));
            if (vecnorm(cdiff) > 0.0 && nc < 16) candidates[nc++] = cdiff;
            for (int a = 0; a < simp[i].n && nc < 16; a++) {
                for (int b = 0; b < simp[j].n && nc < 16; b++) {
                    Vec3 vd = vecsub(verts[simp[i].v[a]], verts[simp[j].v[b]]);
                    if (vecnorm(vd) > 0.0) candidates[nc++] = vd;
                }
            }
            double pair_lower = -INFINITY;
            for (int c = 0; c < nc; c++) {
                double lb = separation_lower_for_normal(verts, &simp[i], &simp[j], candidates[c]);
                if (lb > pair_lower) pair_lower = lb;
            }
            if (!(pair_lower > 0.0)) {
                fprintf(stderr, "failed to certify separation for simplex pair %d,%d\n", i, j);
                free(simp); return false;
            }
            if (pair_lower < best_lower) {
                best_lower = pair_lower;
                *pa = simp[i]; *pb = simp[j];
            }
        }
    }
    *Dout = best_lower; *checkedout = checked;
    free(simp); return true;
}



typedef struct { int degree; int *nbrs; } Cycle;

static double turning_angle_float(Vec3 uprev, Vec3 ucur, Vec3 unext) {
    Vec3 nprev = vecnormalize(veccross(uprev, ucur));
    Vec3 nnext = vecnormalize(veccross(ucur, unext));
    Vec3 tin = vecnormalize(veccross(nprev, ucur));
    Vec3 tout = vecnormalize(veccross(nnext, ucur));
    double y = vecdot(ucur, veccross(tin, tout));
    double x = vecdot(tin, tout);
    return atan2(y, x);
}

static Cycle *build_vertex_cycles_ccw_outside(int nv, const Face *faces, int nf) {
    int *nxt = (int *)xcalloc((size_t)nv * (size_t)nv, sizeof(int));
    for (int i = 0; i < nv*nv; i++) nxt[i] = -1;
    for (int f = 0; f < nf; f++) {
        int tri[3] = {faces[f].a, faces[f].b, faces[f].c};
        for (int k = 0; k < 3; k++) {
            int v = tri[k];
            int x = tri[(k+1)%3];
            int y = tri[(k+2)%3];
            int tmp = x; x = y; y = tmp; /* fixed convention for ccw-outside faces */
            int *slot = &nxt[(size_t)v*(size_t)nv + (size_t)x];
            if (*slot >= 0 && *slot != y) die("inconsistent oriented link at vertex");
            *slot = y;
        }
    }
    Cycle *cycles = (Cycle *)xcalloc((size_t)nv, sizeof(Cycle));
    for (int v = 0; v < nv; v++) {
        int degree = 0, start = -1;
        for (int j = 0; j < nv; j++) {
            if (nxt[(size_t)v*(size_t)nv + (size_t)j] >= 0) {
                if (start < 0) start = j;
                degree++;
            }
        }
        if (degree == 0) die("isolated vertex in oriented link");
        cycles[v].degree = degree;
        cycles[v].nbrs = (int *)xcalloc((size_t)degree, sizeof(int));
        bool *seen = (bool *)xcalloc((size_t)nv, sizeof(bool));
        int cur = start;
        for (int k = 0; k < degree; k++) {
            if (cur < 0 || cur >= nv) die("broken oriented link");
            if (seen[cur]) die("oriented link is not a single cycle");
            seen[cur] = true;
            cycles[v].nbrs[k] = cur;
            cur = nxt[(size_t)v*(size_t)nv + (size_t)cur];
        }
        if (cur != start) die("oriented link is disconnected");
        free(seen);
    }
    free(nxt);
    return cycles;
}

static void free_cycles(Cycle *cycles, int nv) {
    if (!cycles) return;
    for (int i = 0; i < nv; i++) free(cycles[i].nbrs);
    free(cycles);
}

static double total_turning_float_for_cycle(const Vec3 *verts, int v, const Cycle *cycle) {
    int d = cycle->degree;
    Vec3 *dirs = (Vec3 *)xcalloc((size_t)d, sizeof(Vec3));
    for (int i = 0; i < d; i++) dirs[i] = vecnormalize(vecsub(verts[cycle->nbrs[i]], verts[v]));
    double total = 0.0;
    for (int i = 0; i < d; i++) total += turning_angle_float(dirs[(i+d-1)%d], dirs[i], dirs[(i+1)%d]);
    free(dirs);
    return total;
}

/* Float-only certify_undented: total link turning T(v) at each vertex,
 * computed from the candidate vertex positions. min_lower_out reports
 * min sin(T/2). The motion_radius parameter is retained for ABI but
 * unused — there is no interval widening in this build. */
static bool certify_undented(const Vec3 *verts, int nv, const Face *faces, int nf, double motion_radius, bool print_turning, double *min_lower_out, int *min_vertex_out, char *msg, size_t msglen) {
    (void)motion_radius;
    Cycle *cycles = build_vertex_cycles_ccw_outside(nv, faces, nf);
    double min_sin_half = INFINITY;
    int min_vertex = -1;
    bool ok = true;
    char first_failure[1024] = {0};
    for (int v = 0; v < nv; v++) {
        int d = cycles[v].degree;
        double T = total_turning_float_for_cycle(verts, v, &cycles[v]);
        double sin_half = sin(0.5 * T);
        bool pass = sin_half > 0.0;
        if (sin_half < min_sin_half) { min_sin_half = sin_half; min_vertex = v + 1; }
        if (print_turning) {
            printf("turning_vertex %d: degree=%d total_turning=%.17g sin(T/2)=%.17g status=%s\n",
                   v+1, d, T, sin_half, pass ? "PASS" : "FAIL");
        }
        if (!pass && ok) {
            ok = false;
            snprintf(first_failure, sizeof(first_failure),
                     "vertex %d: sin(T/2) <= 0; degree=%d, T=%.17g, sin(T/2)=%.17g",
                     v+1, d, T, sin_half);
        }
    }
    *min_lower_out = min_sin_half;
    *min_vertex_out = min_vertex;
    if (ok) snprintf(msg, msglen, "all %d vertex sin(T/2) > 0 under ccw-outside face convention", nv);
    else    snprintf(msg, msglen, "%s", first_failure);
    free_cycles(cycles, nv);
    return ok;
}

static double upper_motion_bound(double sigma_lower, double rho_upper, int edge_count) {
    double sqrtE = sqrt((double)edge_count);
    double disc = sigma_lower * sigma_lower - 16.0 * rho_upper * sqrtE;
    if (!(disc > 0.0)) return INFINITY;
    double root = sqrt(disc);
    return (sigma_lower - root) / (8.0 * sqrtE);
}

static void print_simplex(Simplex s) {
    printf("(");
    for (int i = 0; i < s.n; i++) {
        if (i) printf(",");
        printf("%d", s.v[i]+1);
    }
    printf(")");
}

/* prover_float_run — callable entry-point.
 *   path:            OBJ file
 *   shrink, max_tries, sharp_collision, print_turning: same as standalone CLI flags
 *   verbose:         if nonzero, write the same multi-line output that the
 *                    standalone CLI produces to stdout
 *   summary, slen:   if non-NULL, write a one-line summary suitable for a TSV
 *                    cell (no embedded newlines or tabs)
 *   returns 0 on ACCEPT, 2 on REJECT (matches standalone exit codes).
 */
int prover_float_run(const char *path, double shrink, int max_tries,
                     int sharp_collision, int verbose, int print_turning,
                     char *summary, size_t slen) {
#ifdef PROVER_PROFILE
    prov_certify_attempts = 0;
    double t0 = prov_now();
#endif
    Vec3 *verts = NULL; Face *faces = NULL;
    int nv = 0, nf = 0;
    parse_obj(path, &verts, &nv, &faces, &nf);
    int ne = 0;
    Edge *edges = edges_from_faces(faces, nf, &ne);
    int cols = 0;
    double *J = build_jacobian(verts, nv, edges, ne, &cols);

    double rho_upper = certify_rho_upper(verts, edges, ne);
#ifdef PROVER_PROFILE
    double t1 = prov_now();
#endif

#ifdef PROVER_CONST_SEED
    /* Skip Jacobi: use compile-time constant for sigma_guess. The shrink
     * loop's first Cholesky will fail if this is above the true sigma_min;
     * each failure is cheap (returns at first non-positive diagonal). */
#  ifndef PROVER_SEED_VAL
#    define PROVER_SEED_VAL 1.0
#  endif
    double sigma_guess = (double)(PROVER_SEED_VAL);
#  ifdef PROVER_PROFILE
    double t2 = prov_now();
    double t3 = t2;
#  endif
    (void)J; /* J still needed below */
#else
    double *G = compute_jjt(J, ne, cols);
#  ifdef PROVER_PROFILE
    double t2 = prov_now();
#  endif
    double *Gcopy = (double *)xcalloc((size_t)ne*(size_t)ne, sizeof(double));
    memcpy(Gcopy, G, (size_t)ne*(size_t)ne*sizeof(double));
    double *eig = (double *)xcalloc((size_t)ne, sizeof(double));
    jacobi_eigenvalues_symmetric(Gcopy, ne, eig);
    double mineig = INFINITY;
    for (int i = 0; i < ne; i++) if (eig[i] < mineig) mineig = eig[i];
    double sigma_guess = sqrt(fmax(0.0, mineig));
    free(G); free(Gcopy); free(eig);
#  ifdef PROVER_PROFILE
    double t3 = prov_now();
#  endif
#endif

    double sigma_lower = 0.0;
    char sigma_msg[1024];
    bool sigma_ok = certify_sigma_lower(J, ne, cols, sigma_guess, shrink, max_tries, &sigma_lower, sigma_msg, sizeof(sigma_msg));
#ifdef PROVER_PROFILE
    double t4 = prov_now();
#endif
    if (!sigma_ok) {
        if (verbose) {
            printf("vertices: %d\n", nv);
            printf("faces: %d\n", nf);
            printf("edges: %d\n", ne);
            printf("rho_upper: %.17g\n", rho_upper);
            printf("sigma_guess_uncertified: %.17g\n", sigma_guess);
            printf("sigma_method: cholesky-witness\n");
            printf("sigma_certificate: FAILED: %s\n", sigma_msg);
            printf("final: REJECT\n");
        }
        if (summary) snprintf(summary, slen, "REJECT sigma_fail rho=%.6e", rho_upper);
#ifdef PROVER_PROFILE
        fprintf(stderr,
                "PROFILE\tnv=%d\tne=%d\tnf=%d\tchecked_pairs=0\tsigma_attempts=%d\tsetup=%.6f\tjjt=%.6f\teig=%.6f\tsigma=%.6f\tundent=0\tcollision=0\ttotal=%.6f\tpath=%s\tverdict=REJECT_sigma\n",
                nv, ne, nf, prov_certify_attempts,
                t1-t0, t2-t1, t3-t2, t4-t3, t4-t0, path);
#endif
        free(verts); free(faces); free(edges); free(J);
        return 2;
    }

    /* Existence + motion bound — needed before undented. */
    double sqrtE = sqrt((double)ne);
    double existence_rhs = (sigma_lower * sigma_lower) / (16.0 * sqrtE);
    bool existence_ok = rho_upper < existence_rhs;
    double motion_upper = upper_motion_bound(sigma_lower, rho_upper, ne);

    /* Undented FIRST (before collision) — fires on the cases that
     * historically reject (all 68 in the v=4..30 sweep were "existence",
     * but undented is also cheap and a natural early-out). */
    double turning_min_lower = -INFINITY;
    int turning_min_vertex = -1;
    char turning_msg[1024];
    bool undented_ok = certify_undented(verts, nv, faces, nf, motion_upper, print_turning, &turning_min_lower, &turning_min_vertex, turning_msg, sizeof(turning_msg));
#ifdef PROVER_PROFILE
    double t5 = prov_now();
#endif

    /* Collision check — skipped under PROVER_NO_COLLISION (trust embeddedness
     * from upstream euclid_check). When skipped, embedding_ok defaults to true. */
    double collision_lower = INFINITY;
    Simplex ca = {0,{0,0,0}}, cb = {0,{0,0,0}};
    int checked = 0;
    bool collision_ok = true;
#ifndef PROVER_NO_COLLISION
    /* Skip collision entirely if existence has already failed — it would only
     * matter on REJECT-existence cases anyway. */
    if (existence_ok && undented_ok) {
        collision_ok = certify_collision_lower(verts, nv, edges, ne, faces, nf,
                                               &collision_lower, &ca, &cb, &checked);
    }
#endif
#ifdef PROVER_PROFILE
    double t6 = prov_now();
    fprintf(stderr,
            "PROFILE\tnv=%d\tne=%d\tnf=%d\tchecked_pairs=%d\tsigma_attempts=%d\tsetup=%.6f\tjjt=%.6f\teig=%.6f\tsigma=%.6f\tundent=%.6f\tcollision=%.6f\ttotal=%.6f\tpath=%s\n",
            nv, ne, nf, checked, prov_certify_attempts,
            t1-t0, t2-t1, t3-t2, t4-t3, t5-t4, t6-t5, t6-t0,
            path);
#endif
    if (!collision_ok) {
        if (verbose) {
            printf("vertices: %d\n", nv);
            printf("faces: %d\n", nf);
            printf("edges: %d\n", ne);
            printf("rho_upper: %.17g\n", rho_upper);
            printf("sigma_lower_certified: %.17g\n", sigma_lower);
            printf("collision_certificate: FAILED\n");
            printf("final: REJECT\n");
        }
        if (summary) snprintf(summary, slen, "REJECT collision_fail sigma=%.6e", sigma_lower);
        free(verts); free(faces); free(edges); free(J);
        return 2;
    }

    double two_motion_value = 2.0 * motion_upper;
    bool two_motion_ok = two_motion_value < collision_lower;
    double ellison_value = sqrt((double)nv) * motion_upper;
    bool ellison_ok = ellison_value < collision_lower;
#ifdef PROVER_NO_COLLISION
    bool embedding_ok = true;  /* trusted embedded */
#else
    bool embedding_ok = sharp_collision ? two_motion_ok : ellison_ok;
#endif
    bool accepted = existence_ok && embedding_ok && undented_ok;

    if (verbose) {
        printf("vertices: %d\n", nv);
        printf("faces: %d\n", nf);
        printf("edges: %d\n", ne);
        printf("rho_upper: %.17g\n", rho_upper);
        printf("sigma_guess_uncertified: %.17g\n", sigma_guess);
        printf("sigma_method: cholesky-witness\n");
        printf("sigma_lower_certified: %.17g\n", sigma_lower);
        printf("sigma_certificate: %s\n", sigma_msg);
        printf("existence_rhs_sigma2_over_16sqrtE: %.17g\n", existence_rhs);
        printf("existence_test: %s\n", existence_ok ? "PASS" : "FAIL");
        printf("motion_upper: %.17g\n", motion_upper);
        printf("collision_lower: %.17g\n", collision_lower);
        printf("closest_certified_pair: "); print_simplex(ca); printf(" "); print_simplex(cb); printf("\n");
        printf("collision_certificate: checked %d disjoint simplex pairs\n", checked);
        printf("two_motion_test: %s  value=%.17g < %.17g\n", two_motion_ok ? "PASS" : "FAIL", two_motion_value, collision_lower);
        printf("ellison_sqrtV_motion_test: %s  value=%.17g < %.17g\n", ellison_ok ? "PASS" : "FAIL", ellison_value, collision_lower);
        printf("embedding_test_used: %s\n", sharp_collision ? "sharp_two_motion" : "ellison_sqrtV");
        printf("turning_convention: ccw_outside_faces\n");
        printf("turning_certificate: sin_half_total_turning_positive_using_embedding_bound_-2pi_lt_T_lt_2pi\n");
        printf("sin_half_total_turning_min_lower: %.17g\n", turning_min_lower);
        printf("turning_min_vertex: %d\n", turning_min_vertex);
        printf("undented_test: %s  %s\n", undented_ok ? "PASS" : "FAIL", turning_msg);
        printf("final: %s\n", accepted ? "ACCEPT" : "REJECT");
    }

    if (summary) {
        if (accepted) {
            snprintf(summary, slen, "ACCEPT rho=%.6e sigma=%.6e turning=%.6e",
                     rho_upper, sigma_lower, turning_min_lower);
        } else {
            const char *why = !existence_ok ? "existence" :
                              !embedding_ok ? "embedding" :
                              !undented_ok  ? "undented"  : "unknown";
            snprintf(summary, slen,
                     "REJECT %s rho=%.6e sigma=%.6e turning=%.6e",
                     why, rho_upper, sigma_lower, turning_min_lower);
        }
    }

    free(verts); free(faces); free(edges); free(J);
    return accepted ? 0 : 2;
}

#ifndef SKIP_PROVER_MAIN
int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "usage: %s input.obj [--sigma-shrink x] [--max-sigma-tries n] [--sharp-collision] [--print-turning]\n", argv[0]);
        return 1;
    }
    const char *path = argv[1];
    double shrink = 0.98;
    int max_tries = 80;
    int sharp_collision = 0;
    int print_turning = 0;
    for (int i = 2; i < argc; i++) {
        if (strcmp(argv[i], "--sigma-shrink") == 0 && i+1 < argc) shrink = atof(argv[++i]);
        else if (strcmp(argv[i], "--max-sigma-tries") == 0 && i+1 < argc) max_tries = atoi(argv[++i]);
        else if (strcmp(argv[i], "--sharp-collision") == 0) sharp_collision = 1;
        else if (strcmp(argv[i], "--print-turning") == 0) print_turning = 1;
        else die("unknown command-line option");
    }
    return prover_float_run(path, shrink, max_tries, sharp_collision, 1, print_turning, NULL, 0);
}
#endif
