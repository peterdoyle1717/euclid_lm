/* oneshot_c.c — chunked CLERS → check → float-prove batch.
 *
 * One process per chunk (NOT per CLERS). Per case:
 *   1. decode CLERS                       (lifted from clers/src/clers.c)
 *   2. md5(netcode_str)                   (lifted from ideal/src/lm_march_c.c)
 *   3. load saved bends from --bends-dir  (lifted from euclid_realize.c)
 *   4. realize → V_OUT                    (lifted from euclid_realize.c)
 *   5. write OBJ to /tmp/oneshot/work/<chunkid>/<i>.obj
 *   6. check (length/dent/embed/defect/sep) via euclid_check headers
 *   7. float prover via prover_float_run() (refactored entry-point)
 *   8. emit one TSV row; OBJ kept only on REJECT.
 *
 * Throwaway experiment. Naming-collision-resolution-by-prefix only.
 */

#define _GNU_SOURCE
#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <unistd.h>

#include "euclid_check/mesh.h"
#include "euclid_check/obj_parse.h"
#include "euclid_check/length.h"
#include "euclid_check/dent.h"
#include "euclid_check/defect.h"
#include "euclid_check/embed_fast.h"

extern int prover_float_run(const char *path, double shrink, int max_tries,
                            int sharp_collision, int verbose, int print_turning,
                            char *summary, size_t slen);

/* in-memory LM-solve wrapper exposed by lm_march_c.c when compiled with
 * -DLM_MARCH_LIBONLY. Returns 0 on solver completion (status_out reflects
 * SOLVER_TOL or other), -1 on early reject. */
extern int oneshot_lm_solve(const char *netcode_str,
                            double *bend_out, int bend_cap,
                            int *NV_out, int *NE_out,
                            double *alpha_rad_out,
                            char *status_out, size_t status_len);

#ifndef MAXV
#define MAXV 200
#endif
#define MAXF    (2*MAXV + 4)
#define MAXE    (3*MAXV - 6)
#define MAXRING 16
#define MAXLINE (30 * MAXF + 4)
#define MAXCODE (4*MAXV + 8)
#define STKDEP  (MAXF * 2 + 4)
#define MAXDQ   (MAXV*2+8)

/* ============================================================
 *   md5 (lifted from lm_march_c.c)
 * ============================================================ */
static void md5_to_hex(const unsigned char *in, size_t len, char hex[33]) {
    unsigned int K[64] = {
        0xd76aa478,0xe8c7b756,0x242070db,0xc1bdceee,0xf57c0faf,0x4787c62a,
        0xa8304613,0xfd469501,0x698098d8,0x8b44f7af,0xffff5bb1,0x895cd7be,
        0x6b901122,0xfd987193,0xa679438e,0x49b40821,0xf61e2562,0xc040b340,
        0x265e5a51,0xe9b6c7aa,0xd62f105d,0x02441453,0xd8a1e681,0xe7d3fbc8,
        0x21e1cde6,0xc33707d6,0xf4d50d87,0x455a14ed,0xa9e3e905,0xfcefa3f8,
        0x676f02d9,0x8d2a4c8a,0xfffa3942,0x8771f681,0x6d9d6122,0xfde5380c,
        0xa4beea44,0x4bdecfa9,0xf6bb4b60,0xbebfbc70,0x289b7ec6,0xeaa127fa,
        0xd4ef3085,0x04881d05,0xd9d4d039,0xe6db99e5,0x1fa27cf8,0xc4ac5665,
        0xf4292244,0x432aff97,0xab9423a7,0xfc93a039,0x655b59c3,0x8f0ccc92,
        0xffeff47d,0x85845dd1,0x6fa87e4f,0xfe2ce6e0,0xa3014314,0x4e0811a1,
        0xf7537e82,0xbd3af235,0x2ad7d2bb,0xeb86d391
    };
    unsigned int s[64] = {
        7,12,17,22, 7,12,17,22, 7,12,17,22, 7,12,17,22,
        5, 9,14,20, 5, 9,14,20, 5, 9,14,20, 5, 9,14,20,
        4,11,16,23, 4,11,16,23, 4,11,16,23, 4,11,16,23,
        6,10,15,21, 6,10,15,21, 6,10,15,21, 6,10,15,21
    };
    unsigned int a0=0x67452301, b0=0xefcdab89, c0=0x98badcfe, d0=0x10325476;
    size_t orig = len;
    size_t newlen = ((len + 8) / 64 + 1) * 64;
    unsigned char *msg = (unsigned char *)calloc(newlen, 1);
    if (!msg) { hex[0] = '\0'; return; }
    memcpy(msg, in, len);
    msg[len] = 0x80;
    unsigned long long bits = (unsigned long long)orig * 8ULL;
    for (int i = 0; i < 8; i++) msg[newlen - 8 + i] = (unsigned char)(bits >> (8*i));
    for (size_t off = 0; off < newlen; off += 64) {
        unsigned int M[16];
        for (int i = 0; i < 16; i++) {
            M[i] = (unsigned int)msg[off + i*4]
                 | ((unsigned int)msg[off + i*4 + 1] << 8)
                 | ((unsigned int)msg[off + i*4 + 2] << 16)
                 | ((unsigned int)msg[off + i*4 + 3] << 24);
        }
        unsigned int A=a0, B=b0, C=c0, D=d0;
        for (int i = 0; i < 64; i++) {
            unsigned int F, g;
            if (i < 16) { F = (B & C) | (~B & D); g = i; }
            else if (i < 32) { F = (D & B) | (~D & C); g = (5*i + 1) % 16; }
            else if (i < 48) { F = B ^ C ^ D; g = (3*i + 5) % 16; }
            else { F = C ^ (B | ~D); g = (7*i) % 16; }
            unsigned int temp = D;
            D = C; C = B;
            unsigned int sum = A + F + K[i] + M[g];
            B = B + ((sum << s[i]) | (sum >> (32 - s[i])));
            A = temp;
        }
        a0 += A; b0 += B; c0 += C; d0 += D;
    }
    free(msg);
    unsigned char dig[16];
    for (int i = 0; i < 4; i++) {
        dig[i]    = (unsigned char)(a0 >> (8*i));
        dig[i+4]  = (unsigned char)(b0 >> (8*i));
        dig[i+8]  = (unsigned char)(c0 >> (8*i));
        dig[i+12] = (unsigned char)(d0 >> (8*i));
    }
    static const char *hexd = "0123456789abcdef";
    for (int i = 0; i < 16; i++) {
        hex[2*i]   = hexd[dig[i] >> 4];
        hex[2*i+1] = hexd[dig[i] & 0xf];
    }
    hex[32] = '\0';
}

/* ============================================================
 *   CLERS decoder (lifted from clers/src/clers.c, prefixed cl_)
 * ============================================================ */

typedef struct { int a, b, c; } Face;  /* shared */

static int   cl_NV, cl_NF;
static Face  cl_F[MAXF];

static int cl_UF[MAXV*2+4];
static int cl_uf_find(int x) {
    while (cl_UF[x]!=x) { cl_UF[x]=cl_UF[cl_UF[x]]; x=cl_UF[x]; }
    return x;
}
static void cl_uf_link(int x, int y) {
    x=cl_uf_find(x); y=cl_uf_find(y);
    if (x!=y) cl_UF[x]=y;
}

typedef struct { int data[MAXDQ]; int h, t; } cl_Deque;
static void cl_dq_init(cl_Deque *d)              { d->h=d->t=MAXDQ/2; }
static void cl_dq_push_front(cl_Deque *d, int v) { d->data[--d->h]=v; }
static void cl_dq_push_back(cl_Deque *d, int v)  { d->data[d->t++]=v; }
static int  cl_dq_pop_back(cl_Deque *d)          { return d->data[--d->t]; }

typedef struct { char tile; int a,b,c,phase; } cl_Frame;
static cl_Frame cl_FSTK[MAXCODE];
static cl_Deque cl_DSTK[MAXV];
static Face     cl_DTRIS[MAXF];

#define CL_TAKE(var) do { \
    if (ptr >= n) { \
        fprintf(stderr, "clers decode: recipe truncated at position %d\n", ptr); \
        return 0; \
    } \
    var = code[ptr++]; \
} while (0)

static int cl_decode(const char *code) {
    int n = (int)strlen(code);
    if (!n) return 0;

    int maxv = n + 4;
    if (maxv > MAXV*2+4) {
        fprintf(stderr, "clers decode: code too long for MAXV=%d\n", MAXV);
        return 0;
    }
    for (int i=0; i<=maxv; i++) cl_UF[i]=i;

    int ptr=0, V=2, ntris=0, nstk=0, ndq=0;
    char tile;
    CL_TAKE(tile);
    V++;
    cl_FSTK[nstk++] = (cl_Frame){tile, 1, 2, V, 0};

    while (nstk > 0) {
        cl_Frame *f = &cl_FSTK[nstk-1];
        char t=f->tile; int a=f->a, b=f->b, c=f->c, ph=f->phase;

        if (t=='E') {
            nstk--;
            cl_dq_init(&cl_DSTK[ndq]);
            cl_dq_push_back(&cl_DSTK[ndq],a);
            cl_dq_push_back(&cl_DSTK[ndq],c);
            cl_dq_push_back(&cl_DSTK[ndq],b);
            ndq++;
            cl_DTRIS[ntris++]=(Face){a,b,c};
        } else if (t=='A') {
            if (!ph) { f->phase=1; char nt; CL_TAKE(nt); V++;
                       cl_FSTK[nstk++]=(cl_Frame){nt,c,b,V,0}; }
            else { nstk--; cl_dq_push_front(&cl_DSTK[ndq-1],a);
                   cl_DTRIS[ntris++]=(Face){a,b,c}; }
        } else if (t=='B') {
            if (!ph) { f->phase=1; char nt; CL_TAKE(nt); V++;
                       cl_FSTK[nstk++]=(cl_Frame){nt,a,c,V,0}; }
            else { nstk--; cl_dq_push_back(&cl_DSTK[ndq-1],b);
                   cl_DTRIS[ntris++]=(Face){a,b,c}; }
        } else if (t=='C') {
            if (!ph) { f->phase=1; char nt; CL_TAKE(nt); V++;
                       cl_FSTK[nstk++]=(cl_Frame){nt,a,c,V,0}; }
            else { nstk--; cl_Deque *d=&cl_DSTK[ndq-1];
                   cl_dq_pop_back(d); int dd=cl_dq_pop_back(d);
                   cl_dq_push_back(d,b); cl_uf_link(dd,b);
                   cl_DTRIS[ntris++]=(Face){a,b,c}; }
        } else if (t=='D') {
            if (ph==0)    { f->phase=1; char nt; CL_TAKE(nt); V++;
                            cl_FSTK[nstk++]=(cl_Frame){nt,a,c,V,0}; }
            else if (ph==1){ f->phase=2; char nt; CL_TAKE(nt); V++;
                            cl_FSTK[nstk++]=(cl_Frame){nt,c,b,V,0}; }
            else { nstk--; cl_Deque *dq2=&cl_DSTK[--ndq]; cl_Deque *dq=&cl_DSTK[ndq-1];
                   cl_dq_pop_back(dq);
                   for (int i=dq2->h; i<dq2->t; i++) cl_dq_push_back(dq,dq2->data[i]);
                   cl_DTRIS[ntris++]=(Face){a,b,c}; }
        } else {
            fprintf(stderr, "clers decode: invalid character '%c' at position %d\n", t, ptr-1);
            return 0;
        }
    }

    if (ptr != n)  { fprintf(stderr, "clers decode: %d trailing chars\n", n - ptr); return 0; }
    if (ndq != 1)  { fprintf(stderr, "clers decode: %d subtrees on stack\n", ndq); return 0; }

    static int lbl[MAXV*2+4];
    int maxv2 = n + 4;
    memset(lbl, 0, (size_t)(maxv2+1)*sizeof(int));
    int k=0;
    for (int i=ntris-1; i>=0; i--) {
        int a=cl_uf_find(cl_DTRIS[i].a), b=cl_uf_find(cl_DTRIS[i].b), c=cl_uf_find(cl_DTRIS[i].c);
        if (!lbl[a]) lbl[a]=++k;
        if (!lbl[b]) lbl[b]=++k;
        if (!lbl[c]) lbl[c]=++k;
        cl_F[ntris-1-i]=(Face){lbl[a],lbl[b],lbl[c]};
    }
    cl_NF=ntris; cl_NV=k;
    return ntris;
}

static int format_netcode_str(char *out, size_t outlen) {
    size_t off = 0;
    for (int i = 0; i < cl_NF; i++) {
        int n = snprintf(out + off, outlen - off, "%s%d,%d,%d",
                         i ? ";" : "", cl_F[i].a, cl_F[i].b, cl_F[i].c);
        if (n < 0 || (size_t)n >= outlen - off) return -1;
        off += (size_t)n;
    }
    return (int)off;
}

/* ============================================================
 *   Realize (lifted from euclid_realize/src/euclid_realize.c)
 * ============================================================ */

static int  NV, NF;
static Face FACES[MAXF];

typedef struct { int nbr; int third; int face_idx; int edge_idx; } OutEdge;
static OutEdge V_EDGE[MAXV+1][MAXRING+1];
static int     V_EDGE_LEN[MAXV+1];

static inline OutEdge *find_out(int u, int v) {
    int n = V_EDGE_LEN[u];
    for (int i = 0; i < n; i++) if (V_EDGE[u][i].nbr == v) return &V_EDGE[u][i];
    return NULL;
}
static inline int em_f(int u, int v)     { OutEdge *o = find_out(u, v); return o ? o->face_idx : 0;  }
static inline int edge_idx(int u, int v) { OutEdge *o = find_out(u, v); return o ? o->edge_idx : -1; }

static int  DEG[MAXV+1];
static int  RZ_NBR[MAXV+1][MAXRING];
static int  NNBR[MAXV+1];

static int  NE;
static int  EDGE_A[MAXE], EDGE_B[MAXE];

static int  FLOWER[MAXV+1][MAXRING];
static int  FLOWER_LEN[MAXV+1];

static int  BASE_VS[3];
static int  FLOWER_E[MAXV+1][MAXRING];

static double V_OUT[MAXV+1][3];
static int    V_PLACED[MAXV+1];

static double BENDS[MAXE];

static int parse_facelist(const char *line) {
    NF = 0; NV = 0;
    const char *p = line;
    while (*p) {
        int a, b, c;
        if (sscanf(p, "%d,%d,%d", &a, &b, &c) != 3) break;
        if (NF >= MAXF || a > MAXV || b > MAXV || c > MAXV) {
            if (a > NV) NV = a;
            if (b > NV) NV = b;
            if (c > NV) NV = c;
            return -1;
        }
        FACES[NF++] = (Face){a, b, c};
        if (a > NV) NV = a;
        if (b > NV) NV = b;
        if (c > NV) NV = c;
        while (*p && *p != ';') p++;
        if (*p == ';') p++;
    }
    return NF;
}

static int rz_nbr_add(int u, int w) {
    for (int i = 0; i < NNBR[u]; i++) if (RZ_NBR[u][i] == w) return 0;
    if (NNBR[u] >= MAXRING) {
        fprintf(stderr, "ERROR: vertex %d degree exceeds MAXRING=%d\n", u, MAXRING);
        return -1;
    }
    RZ_NBR[u][NNBR[u]++] = w;
    return 0;
}

static int rz_build(void) {
    memset(DEG,        0, (size_t)(NV+2)*sizeof(int));
    memset(NNBR,       0, (size_t)(NV+2)*sizeof(int));
    memset(V_EDGE_LEN, 0, (size_t)(NV+2)*sizeof(int));
    NE = 0;
    for (int i = 0; i < NF; i++) {
        int a=FACES[i].a, b=FACES[i].b, c=FACES[i].c;
        if (V_EDGE_LEN[a] > MAXRING || V_EDGE_LEN[b] > MAXRING || V_EDGE_LEN[c] > MAXRING) {
            fprintf(stderr, "ERROR: vertex degree exceeds MAXRING=%d\n", MAXRING);
            return -1;
        }
        V_EDGE[a][V_EDGE_LEN[a]++] = (OutEdge){b, c, i, -1};
        V_EDGE[b][V_EDGE_LEN[b]++] = (OutEdge){c, a, i, -1};
        V_EDGE[c][V_EDGE_LEN[c]++] = (OutEdge){a, b, i, -1};
        DEG[a]++; DEG[b]++; DEG[c]++;
        if (rz_nbr_add(a,b) || rz_nbr_add(b,a) ||
            rz_nbr_add(b,c) || rz_nbr_add(c,b) ||
            rz_nbr_add(a,c) || rz_nbr_add(c,a)) return -1;
    }
    /* Build EDGE_A/EDGE_B in FACE-ORDER (matches lm_march_c.c's canonical
     * ordering produced by build_topology + add_edge_or_lookup). Vertex-order
     * traversal would produce a different permutation and the bends array
     * returned by oneshot_lm_solve would map to the wrong edges. */
    for (int fi = 0; fi < NF; fi++) {
        int verts[3] = {FACES[fi].a, FACES[fi].b, FACES[fi].c};
        for (int k = 0; k < 3; k++) {
            int u = verts[k], w = verts[(k+1)%3];
            int a = u < w ? u : w;
            int b = u < w ? w : u;
            OutEdge *ab = find_out(a, b);
            if (!ab || ab->edge_idx >= 0) continue;
            EDGE_A[NE] = a; EDGE_B[NE] = b;
            ab->edge_idx = NE;
            OutEdge *ba = find_out(b, a);
            if (ba) ba->edge_idx = NE;
            NE++;
        }
    }
    for (int v = 1; v <= NV; v++) {
        int start = -1;
        for (int i = 0; i < NF; i++) {
            if (FACES[i].a==v || FACES[i].b==v || FACES[i].c==v) { start = i; break; }
        }
        if (start < 0) { FLOWER_LEN[v] = 0; continue; }
        int cur = start, k = 0;
        for (;;) {
            if (k >= MAXRING) {
                fprintf(stderr, "ERROR: vertex %d flower exceeds MAXRING=%d\n", v, MAXRING);
                return -1;
            }
            FLOWER[v][k++] = cur;
            int a=FACES[cur].a, b=FACES[cur].b, c=FACES[cur].c;
            int third;
            if      (v==a) third = c;
            else if (v==b) third = a;
            else           third = b;
            int nxt = em_f(v, third);
            if (nxt == start) break;
            cur = nxt;
        }
        FLOWER_LEN[v] = k;
    }
    return 0;
}

static int setup_base(void) {
    BASE_VS[0] = FACES[0].a;
    BASE_VS[1] = FACES[0].b;
    BASE_VS[2] = FACES[0].c;
    for (int k = 0; k < 3; k++) {
        int u = BASE_VS[k], v = BASE_VS[(k+1)%3];
        if (edge_idx(u, v) < 0) {
            fprintf(stderr, "ERROR: base edge (%d,%d) missing\n", u, v);
            return -1;
        }
    }
    for (int v = 1; v <= NV; v++) {
        int k = FLOWER_LEN[v];
        for (int t = 0; t < k; t++) {
            int fi = FLOWER[v][t];
            int a=FACES[fi].a, b=FACES[fi].b, c=FACES[fi].c;
            int third;
            if      (v==a) third = c;
            else if (v==b) third = a;
            else           third = b;
            int e = edge_idx(v, third);
            if (e < 0) {
                fprintf(stderr, "ERROR: flower edge (%d,%d) missing\n", v, third);
                return -1;
            }
            FLOWER_E[v][t] = e;
        }
    }
    return 0;
}

typedef double M3[3][3];

static inline void matmul(const M3 A, const M3 B, M3 C) {
    M3 T;
    for (int i=0;i<3;i++)
        for (int j=0;j<3;j++) {
            double s=0;
            for (int k=0;k<3;k++) s += A[i][k]*B[k][j];
            T[i][j] = s;
        }
    memcpy(C, T, sizeof(M3));
}
static inline void mat_eye(M3 A) {
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) A[i][j] = (i==j);
}

static inline void movemat(double alpha, double beta, M3 M) {
    double ca=cos(alpha), sa=sin(alpha);
    double cb=cos(beta),  sb=sin(beta);
    M[0][0] = ca;  M[0][1] = -sa*cb; M[0][2] = -sa*sb;
    M[1][0] = sa;  M[1][1] = ca*cb;  M[1][2] = ca*sb;
    M[2][0] = 0.0; M[2][1] = -sb;    M[2][2] = cb;
}

static int complete_base_bends(double alpha, double bend[]) {
    M3 Yalpha;
    {
        double ca=cos(alpha), sa=sin(alpha);
        Yalpha[0][0]= ca; Yalpha[0][1]=-sa; Yalpha[0][2]=0;
        Yalpha[1][0]= sa; Yalpha[1][1]= ca; Yalpha[1][2]=0;
        Yalpha[2][0]=  0; Yalpha[2][1]=  0; Yalpha[2][2]=1;
    }
    double recovered_A[3];
    for (int bi = 0; bi < 3; bi++) {
        int v = BASE_VS[bi];
        int k = FLOWER_LEN[v];
        if (k < 3) {
            fprintf(stderr, "ERROR: base vertex %d flower %d < 3\n", v, k);
            return -1;
        }
        M3 K; mat_eye(K);
        for (int t = 1; t < k - 1; t++) {
            int e = FLOWER_E[v][t];
            M3 step;
            movemat(alpha, bend[e], step);
            matmul(K, step, K);
        }
        M3 X; matmul(K, Yalpha, X);
        recovered_A[bi] = atan2(-X[0][2],  X[0][1]);
    }
    for (int bi = 0; bi < 3; bi++) {
        int v_next = BASE_VS[(bi + 1) % 3];
        int e = edge_idx(BASE_VS[bi], v_next);
        if (e < 0) return -1;
        bend[e] = recovered_A[bi];
    }
    return 0;
}

static void vsub(const double a[3], const double b[3], double r[3]) {
    r[0]=a[0]-b[0]; r[1]=a[1]-b[1]; r[2]=a[2]-b[2];
}
static void vadd(const double a[3], const double b[3], double r[3]) {
    r[0]=a[0]+b[0]; r[1]=a[1]+b[1]; r[2]=a[2]+b[2];
}
static void vscale(double s, const double a[3], double r[3]) {
    r[0]=s*a[0]; r[1]=s*a[1]; r[2]=s*a[2];
}
static double vnorm(const double a[3]) {
    return sqrt(a[0]*a[0]+a[1]*a[1]+a[2]*a[2]);
}
static void vcross(const double a[3], const double b[3], double r[3]) {
    double x = a[1]*b[2] - a[2]*b[1];
    double y = a[2]*b[0] - a[0]*b[2];
    double z = a[0]*b[1] - a[1]*b[0];
    r[0]=x; r[1]=y; r[2]=z;
}

static void place_third(int a, int b, int p, double theta, int c_out) {
    double m[3], e_hat[3], p_perp[3], u_hat[3], v_hat[3], c_perp[3];
    double tmp[3], tmp2[3];
    vadd(V_OUT[a], V_OUT[b], m); vscale(0.5, m, m);
    vsub(V_OUT[b], V_OUT[a], e_hat);
    vsub(V_OUT[p], m, p_perp);
    double pn = vnorm(p_perp);
    vscale(1.0/pn, p_perp, u_hat);
    vcross(u_hat, e_hat, v_hat);
    double vn = vnorm(v_hat);
    vscale(1.0/vn, v_hat, v_hat);
    double ct = cos(theta), st = sin(theta);
    vscale(-ct, u_hat, tmp);
    vscale( st, v_hat, tmp2);
    vadd(tmp, tmp2, c_perp);
    vscale(sqrt(3.0)/2.0, c_perp, tmp);
    vadd(m, tmp, V_OUT[c_out]);
}

static int reconstruct(const double bend[]) {
    memset(V_PLACED, 0, (size_t)(NV+2)*sizeof(int));
    int b0=BASE_VS[0], b1=BASE_VS[1], b2=BASE_VS[2];
    V_OUT[b0][0]=0; V_OUT[b0][1]=0; V_OUT[b0][2]= 0.5; V_PLACED[b0]=1;
    V_OUT[b1][0]=0; V_OUT[b1][1]=0; V_OUT[b1][2]=-0.5; V_PLACED[b1]=1;
    V_OUT[b2][0]=sqrt(3.0)/2.0; V_OUT[b2][1]=0; V_OUT[b2][2]=0; V_PLACED[b2]=1;
    int base_idx = -1;
    for (int i = 0; i < NF; i++) {
        if ((FACES[i].a==b0 || FACES[i].a==b1 || FACES[i].a==b2) &&
            (FACES[i].b==b0 || FACES[i].b==b1 || FACES[i].b==b2) &&
            (FACES[i].c==b0 || FACES[i].c==b1 || FACES[i].c==b2)) {
            base_idx = i; break;
        }
    }
    if (base_idx < 0) return -1;

    static int q[MAXF], placed[MAXF];
    memset(placed, 0, (size_t)NF*sizeof(int));
    placed[base_idx] = 1;
    int qh = 0, qt = 0;
    q[qt++] = base_idx;
    while (qh < qt) {
        int fi = q[qh++];
        int fa=FACES[fi].a, fb=FACES[fi].b, fc=FACES[fi].c;
        int verts[3] = {fa, fb, fc};
        for (int i = 0; i < 3; i++) {
            int a = verts[i], b = verts[(i+1)%3];
            int other_fi = em_f(b, a);
            if (other_fi == fi || placed[other_fi]) continue;
            int oa=FACES[other_fi].a, ob=FACES[other_fi].b, oc=FACES[other_fi].c;
            int c = (oa!=a && oa!=b) ? oa : ((ob!=a && ob!=b) ? ob : oc);
            int p = (fa!=a && fa!=b) ? fa : ((fb!=a && fb!=b) ? fb : fc);
            int e = edge_idx(a, b);
            if (e < 0) return -1;
            place_third(a, b, p, bend[e], c);
            V_PLACED[c] = 1;
            placed[other_fi] = 1;
            q[qt++] = other_fi;
        }
    }
    for (int v = 1; v <= NV; v++) if (!V_PLACED[v]) return -1;
    return 0;
}

static void write_obj(FILE *fh) {
    for (int v = 1; v <= NV; v++) {
        fprintf(fh, "v %.17g %.17g %.17g\n",
                V_OUT[v][0], V_OUT[v][1], V_OUT[v][2]);
    }
    for (int i = 0; i < NF; i++) {
        fprintf(fh, "f %d %d %d\n", FACES[i].a, FACES[i].b, FACES[i].c);
    }
}

static char *slurp(const char *path) {
    FILE *fp = fopen(path, "r");
    if (!fp) return NULL;
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return NULL; }
    long n = ftell(fp);
    if (n < 0) { fclose(fp); return NULL; }
    rewind(fp);
    char *buf = malloc((size_t)n + 1);
    if (!buf) { fclose(fp); return NULL; }
    size_t got = fread(buf, 1, (size_t)n, fp);
    buf[got] = '\0';
    fclose(fp);
    return buf;
}

static int parse_bends_file(const char *path, double *alpha_out) {
    char *buf = slurp(path);
    if (!buf) return -1;
    int rc = -1;
    int header_nv = -1, header_ne = -1;
    double alpha_deg = 0.0;
    int seen_header = 0, seen_dims = 0, seen_faces = 0, seen_bends_marker = 0;
    int bends_read = 0;

    char *line; char *saveptr = NULL;
    for (line = strtok_r(buf, "\n", &saveptr); line; line = strtok_r(NULL, "\n", &saveptr)) {
        size_t L = strlen(line);
        while (L > 0 && (line[L-1] == '\r' || line[L-1] == ' ')) line[--L] = '\0';
        if (L == 0) continue;

        if (!seen_header) {
            if (strcmp(line, "puffup-bends 1") != 0) goto done;
            seen_header = 1; continue;
        }
        if (!seen_dims) {
            if (sscanf(line, "NV %d NE %d alpha_deg %lf", &header_nv, &header_ne, &alpha_deg) != 3) goto done;
            seen_dims = 1; continue;
        }
        if (!seen_faces) {
            if (strncmp(line, "faces ", 6) != 0) goto done;
            int n = parse_facelist(line + 6);
            if (n <= 0) goto done;
            if (rz_build() < 0) goto done;
            if (setup_base() < 0) goto done;
            if (NV != header_nv || NE != header_ne) goto done;
            seen_faces = 1; continue;
        }
        if (!seen_bends_marker) {
            if (strcmp(line, "bends") != 0) goto done;
            seen_bends_marker = 1; continue;
        }
        int a, b; double v;
        if (sscanf(line, "%d %d %lf", &a, &b, &v) != 3) goto done;
        if (bends_read >= NE) goto done;
        if (a != EDGE_A[bends_read] || b != EDGE_B[bends_read]) goto done;
        BENDS[bends_read++] = v;
    }
    if (!seen_header || !seen_dims || !seen_faces || !seen_bends_marker) goto done;
    if (bends_read != NE) goto done;
    *alpha_out = alpha_deg * M_PI / 180.0;
    rc = 0;
done:
    free(buf);
    return rc;
}

/* ============================================================
 *   helpers
 * ============================================================ */

static int file_exists(const char *path) {
    struct stat st;
    return stat(path, &st) == 0;
}

static int mkdir_p(const char *path) {
    char tmp[4096];
    snprintf(tmp, sizeof(tmp), "%s", path);
    size_t len = strlen(tmp);
    if (len > 0 && tmp[len-1] == '/') tmp[len-1] = '\0';
    for (char *p = tmp + 1; *p; p++) {
        if (*p == '/') {
            *p = '\0';
            if (mkdir(tmp, 0755) != 0 && errno != EEXIST) return -1;
            *p = '/';
        }
    }
    if (mkdir(tmp, 0755) != 0 && errno != EEXIST) return -1;
    return 0;
}

/* sanitize CLERS string for filesystem use (CLERS uses A-E only — already safe) */
static void sanitize_for_path(const char *in, char *out, size_t outlen) {
    size_t i = 0;
    for (; in[i] && i < outlen - 1; i++) {
        char c = in[i];
        if ((c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9')) out[i] = c;
        else out[i] = '_';
    }
    out[i] = '\0';
}

/* ============================================================
 *   per-case pipeline
 * ============================================================ */

#define COL_DASH "-"

static void emit_tsv(FILE *out,
                     int v, const char *clers,
                     const char *solve_status, const char *check_status,
                     const char *proof_status,
                     const char *length_s, const char *dent_s,
                     const char *embed_s, const char *defect_s,
                     const char *obj_path,
                     const char *failure_reason) {
    fprintf(out, "%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n",
            v, clers,
            solve_status, check_status, proof_status,
            COL_DASH,        /* final_residual: not available with saved-bends path */
            length_s, dent_s, embed_s, defect_s,
            obj_path ? obj_path : COL_DASH,
            failure_reason ? failure_reason : COL_DASH);
    fflush(out);
}

static void process_one(FILE *tsv,
                        const char *clers,
                        const char *work_dir,
                        const char *fail_dir,
                        const char *objs_out_root,
                        int idx_in_chunk) {
    /* 1. CLERS decode (for v label and netcode formatting). */
    if (cl_decode(clers) <= 0) {
        emit_tsv(tsv, 0, clers, "DECODE_FAIL", COL_DASH, COL_DASH,
                 COL_DASH, COL_DASH, COL_DASH, COL_DASH, NULL, "decode failed");
        return;
    }
    int v = cl_NV;

    /* 2. format netcode_str (canonical face list, used as input to lm). */
    static char netcode[MAXLINE];
    if (format_netcode_str(netcode, sizeof(netcode)) < 0) {
        emit_tsv(tsv, v, clers, "NETCODE_FMT_FAIL", COL_DASH, COL_DASH,
                 COL_DASH, COL_DASH, COL_DASH, COL_DASH, NULL, "netcode buffer overflow");
        return;
    }

    /* 3. solve LM in-memory — bends written into the realize BENDS array. */
    int nv_lm = 0, ne_lm = 0;
    double alpha_rad = 0.0;
    char lm_status[64] = {0};
    int rc_lm = oneshot_lm_solve(netcode, BENDS, MAXE,
                                 &nv_lm, &ne_lm, &alpha_rad,
                                 lm_status, sizeof(lm_status));
    if (rc_lm < 0) {
        emit_tsv(tsv, v, clers, lm_status[0] ? lm_status : "LM_FAIL",
                 COL_DASH, COL_DASH,
                 COL_DASH, COL_DASH, COL_DASH, COL_DASH, NULL, "lm early reject");
        return;
    }
    if (strcmp(lm_status, "SOLVER_TOL") != 0) {
        emit_tsv(tsv, v, clers, lm_status, COL_DASH, COL_DASH,
                 COL_DASH, COL_DASH, COL_DASH, COL_DASH, NULL, "lm not at SOLVER_TOL");
        return;
    }

    /* 4. parse netcode into oneshot's own FACES + topology, so realize
     *    has its own canonical edge ordering. lm_march and oneshot must
     *    agree on this ordering — verified against NV/NE returned by
     *    oneshot_lm_solve. */
    int nf_parsed = parse_facelist(netcode);
    if (nf_parsed <= 0 || rz_build() < 0 || setup_base() < 0) {
        emit_tsv(tsv, v, clers, "TOPOLOGY_FAIL", COL_DASH, COL_DASH,
                 COL_DASH, COL_DASH, COL_DASH, COL_DASH, NULL, "topology");
        return;
    }
    if (NV != nv_lm || NE != ne_lm) {
        char reason[128];
        snprintf(reason, sizeof(reason), "NV=%d/lm%d NE=%d/lm%d", NV, nv_lm, NE, ne_lm);
        emit_tsv(tsv, v, clers, "TOPOLOGY_MISMATCH", COL_DASH, COL_DASH,
                 COL_DASH, COL_DASH, COL_DASH, COL_DASH, NULL, reason);
        return;
    }

    if (complete_base_bends(alpha_rad, BENDS) != 0 ||
        reconstruct(BENDS) != 0) {
        emit_tsv(tsv, v, clers, "REALIZE_FAIL", COL_DASH, COL_DASH,
                 COL_DASH, COL_DASH, COL_DASH, COL_DASH, NULL, "realize failed");
        return;
    }

    /* OBJ-export-only mode: write OBJ to objs_out_root/v<V>/<CLERS>.obj
     * and skip the check + prover stages entirely. Used for generating an
     * official LM-sparse-solver OBJ archive that downstream rigorous
     * provers can consume. The output dir is bucketed by v so that no one
     * directory holds the v=50 ~1.4M files. */
    if (objs_out_root) {
        char clers_safe[256];
        sanitize_for_path(clers, clers_safe, sizeof(clers_safe));
        char vdir[4096], objp[4096];
        snprintf(vdir, sizeof(vdir), "%s/v%d", objs_out_root, v);
        if (mkdir_p(vdir) != 0) {
            emit_tsv(tsv, v, clers, "OK", "OBJ_DIR_FAIL", COL_DASH,
                     COL_DASH, COL_DASH, COL_DASH, COL_DASH, NULL, vdir);
            return;
        }
        snprintf(objp, sizeof(objp), "%s/%s.obj", vdir, clers_safe);
        FILE *fhx = fopen(objp, "w");
        if (!fhx) {
            emit_tsv(tsv, v, clers, "OK", "OBJ_WRITE_FAIL", COL_DASH,
                     COL_DASH, COL_DASH, COL_DASH, COL_DASH, NULL, objp);
            return;
        }
        write_obj(fhx);
        fclose(fhx);
        emit_tsv(tsv, v, clers, "OK", COL_DASH, COL_DASH,
                 COL_DASH, COL_DASH, COL_DASH, COL_DASH, objp, "obj saved");
        return;
    }

    /* 5. write OBJ */
    char obj_path[4096];
    snprintf(obj_path, sizeof(obj_path), "%s/%06d.obj", work_dir, idx_in_chunk);
    FILE *fh = fopen(obj_path, "w");
    if (!fh) {
        emit_tsv(tsv, v, clers, "OK", "OBJ_WRITE_FAIL", COL_DASH,
                 COL_DASH, COL_DASH, COL_DASH, COL_DASH, NULL, obj_path);
        return;
    }
    write_obj(fh);
    fclose(fh);

    /* 6. check */
    FILE *fp = fopen(obj_path, "r");
    if (!fp) {
        emit_tsv(tsv, v, clers, "OK", "OBJ_REOPEN_FAIL", COL_DASH,
                 COL_DASH, COL_DASH, COL_DASH, COL_DASH, NULL, obj_path);
        return;
    }
    Mesh *m = obj_parse_fp(fp);
    fclose(fp);
    if (!m) {
        emit_tsv(tsv, v, clers, "OK", "OBJ_PARSE_FAIL", COL_DASH,
                 COL_DASH, COL_DASH, COL_DASH, COL_DASH, NULL, obj_path);
        unlink(obj_path);
        return;
    }
    double length = check_length(m);
    double dent   = check_dent(m);
    int    embed  = check_embed_fast(m);
    double defect = check_defect(m);
    /* sep is computed but not in the user-spec column list — drop it */
    mesh_free(m);

    char length_s[64], dent_s[64], embed_s[16], defect_s[64];
    snprintf(length_s, sizeof(length_s), "%.6e", length);
    snprintf(dent_s,   sizeof(dent_s),   "%.6e", dent);
    snprintf(embed_s,  sizeof(embed_s),  "%d", embed);
    snprintf(defect_s, sizeof(defect_s), "%.6e", defect);

    /* 7. float prover */
    char prover_summary[256];
    int rc = prover_float_run(obj_path, 0.98, 80, /*sharp*/0, /*verbose*/0,
                              /*print_turning*/0, prover_summary, sizeof(prover_summary));
    const char *proof_status = (rc == 0) ? "ACCEPT" : "REJECT";

    /* 8. on REJECT: move OBJ to fail_dir; on ACCEPT: delete */
    char saved_obj_path[4096] = {0};
    const char *kept_obj_for_tsv = NULL;
    if (rc != 0) {
        char clers_safe[256];
        sanitize_for_path(clers, clers_safe, sizeof(clers_safe));
        snprintf(saved_obj_path, sizeof(saved_obj_path),
                 "%s/v%d_%s.obj", fail_dir, v, clers_safe);
        if (rename(obj_path, saved_obj_path) != 0) {
            /* leave the temp OBJ in work_dir; record failure in TSV */
            snprintf(saved_obj_path, sizeof(saved_obj_path), "%s", obj_path);
        }
        kept_obj_for_tsv = saved_obj_path;
    } else {
        unlink(obj_path);
    }

    emit_tsv(tsv, v, clers, "OK", "OK", proof_status,
             length_s, dent_s, embed_s, defect_s,
             kept_obj_for_tsv, prover_summary);
}

/* ============================================================
 *   main: chunk driver
 * ============================================================ */

static void usage(FILE *fh) {
    fprintf(fh,
        "usage: euclid_oneshot --input-list FILE --out-dir DIR [--chunk-id NAME]\n"
        "                      [--objs-out-root DIR]\n"
        "  --input-list FILE      one CLERS string per line\n"
        "  --out-dir DIR          root output dir (work/, fail_objs/, parts/ created under it)\n"
        "  --chunk-id NAME        identifier for this chunk (default: basename of input-list)\n"
        "  --objs-out-root DIR    if set, write each realized OBJ to DIR/v<V>/<CLERS>.obj\n"
        "                         and SKIP check + prover. Used to populate an official\n"
        "                         LM-sparse-solver OBJ archive for downstream rigorous proving.\n"
        "  LM solve happens in-process; no bends files written.\n");
}

int main(int argc, char **argv) {
    const char *input_list = NULL;
    const char *out_dir = NULL;
    const char *chunk_id = NULL;
    const char *objs_out_root = NULL;

    for (int i = 1; i < argc; i++) {
        if      (strcmp(argv[i], "--input-list") == 0 && i+1 < argc) input_list = argv[++i];
        else if (strcmp(argv[i], "--out-dir")    == 0 && i+1 < argc) out_dir = argv[++i];
        else if (strcmp(argv[i], "--chunk-id")   == 0 && i+1 < argc) chunk_id = argv[++i];
        else if (strcmp(argv[i], "--objs-out-root") == 0 && i+1 < argc) objs_out_root = argv[++i];
        else if (strcmp(argv[i], "--bends-dir")  == 0 && i+1 < argc) (void)argv[++i];  /* legacy: accepted, ignored */
        else if (strcmp(argv[i], "--help") == 0 || strcmp(argv[i], "-h") == 0) {
            usage(stdout); return 0;
        }
        else { fprintf(stderr, "unknown arg: %s\n", argv[i]); usage(stderr); return 2; }
    }
    if (!input_list || !out_dir) { usage(stderr); return 2; }

    /* derive chunk_id from input-list basename if not given */
    char chunk_id_buf[256];
    if (!chunk_id) {
        const char *base = strrchr(input_list, '/');
        base = base ? base + 1 : input_list;
        snprintf(chunk_id_buf, sizeof(chunk_id_buf), "%s", base);
        char *dot = strrchr(chunk_id_buf, '.');
        if (dot) *dot = '\0';
        chunk_id = chunk_id_buf;
    }

    /* set up output dirs */
    char work_dir[4096], fail_dir[4096], parts_dir[4096], tsv_path[4096];
    snprintf(work_dir,  sizeof(work_dir),  "%s/work/%s", out_dir, chunk_id);
    snprintf(fail_dir,  sizeof(fail_dir),  "%s/fail_objs", out_dir);
    snprintf(parts_dir, sizeof(parts_dir), "%s/parts", out_dir);
    snprintf(tsv_path,  sizeof(tsv_path),  "%s/parts/%s.tsv", out_dir, chunk_id);

    if (mkdir_p(work_dir) != 0)  { perror(work_dir); return 1; }
    if (mkdir_p(fail_dir) != 0)  { perror(fail_dir); return 1; }
    if (mkdir_p(parts_dir) != 0) { perror(parts_dir); return 1; }

    FILE *in = fopen(input_list, "r");
    if (!in) { perror(input_list); return 1; }
    FILE *tsv = fopen(tsv_path, "w");
    if (!tsv) { perror(tsv_path); fclose(in); return 1; }

    /* TSV header */
    fprintf(tsv, "v\tclers\tsolve_status\tcheck_status\tproof_status\tfinal_residual\t"
                 "length\tdent\tembed\tdefect\tobj_path\tfailure_reason\n");

    char line[8192];
    int idx = 0;
    while (fgets(line, sizeof(line), in)) {
        size_t L = strlen(line);
        while (L > 0 && (line[L-1] == '\n' || line[L-1] == '\r' || line[L-1] == ' ' || line[L-1] == '\t')) line[--L] = '\0';
        if (L == 0) continue;
        process_one(tsv, line, work_dir, fail_dir, objs_out_root, idx);
        idx++;
    }

    fclose(tsv);
    fclose(in);

    /* clean up empty work_dir if all OBJs deleted */
    rmdir(work_dir);

    return 0;
}
