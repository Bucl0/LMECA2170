#include "student_triangulation.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>


//#define REFINE_LOG //to delete, for debugging purposes only, to be able to see the refinement process in the terminal


#define HILBERT_ORDER 16u   // fixed depth: 2^16 x 2^16 grid -> 32-bit key
int g_unsorted_insertion = 0;   // REPORT (Task 2): 1 = identity insertion order (benchmark only)

// Documentation can be found in student_triangulation.h

#define CHEW_QUAL_MIN_R   0.5   // quality bound only applies if R > this * h (below: refining would only densify)

// ============================= Half-edge queries ============================
static void tri_reserve(mesh_st * m) {
    if (m->nelems < m->cap) return;
    m->cap = m->cap ? 2 * m->cap : 1024;
    m->elems    = realloc(m->elems,    3 * (size_t)m->cap * sizeof(uint32_t));
    m->opposite = realloc(m->opposite, 3 * (size_t)m->cap * sizeof(int32_t));
}

uint32_t tri_add(mesh_st * m, uint32_t a, uint32_t b, uint32_t c) {
    // Keep the ghost vertex in slot 2 via a cyclic permutation (orientation preserved)
    if      (a == HE_GHOST) { uint32_t s = a; a = b; b = c; c = s; }
    else if (b == HE_GHOST) { uint32_t s = c; c = b; b = a; a = s; }

    uint32_t t;
    if (m->free_head) {                       // reuse a dead slot first (cache-hot, no growth)
        t = m->free_head - 1;
        m->free_head = m->elems[3*t + 1];
        m->ndead--;
    } else {
        tri_reserve(m);
        t = m->nelems++;
    }
    m->elems[3*t] = a; m->elems[3*t+1] = b; m->elems[3*t+2] = c;
    m->opposite[3*t] = m->opposite[3*t+1] = m->opposite[3*t+2] = -1;
    return t;
}

void tri_remove(mesh_st * m, uint32_t t) {
    m->elems[3*t]   = HE_DEAD;
    m->elems[3*t+1] = m->free_head;           // chain the free list through the dead slot
    m->free_head    = t + 1;
    m->ndead++;
}

int32_t he_find(mesh_st const * m, uint32_t t, uint32_t a, uint32_t b) {
    for (int k = 0; k < 3; k++)
        if (m->elems[3*t+k] == a && m->elems[3*t+(k+1)%3] == b) return 3*t + k;
    return -1;
}

uint32_t he_compact(mesh_st * m, uint8_t const * del) {
    uint32_t n = 0, ns = m->nelems;
    uint32_t * map = malloc(ns * sizeof(uint32_t));
    for (uint32_t t = 0; t < ns; t++)
        map[t] = (tri_is_dead(m, t) || (del && del[t])) ? HE_GHOST : n++;
    for (uint32_t t = 0; t < ns; t++) {       // in place: map[t] <= t, so we never overwrite unread data
        if (map[t] == HE_GHOST) continue;
        uint32_t nt = map[t];
        uint32_t v[3] = { m->elems[3*t], m->elems[3*t+1], m->elems[3*t+2] };
        for (int k = 0; k < 3; k++) {
            int32_t o = m->opposite[3*t+k];   // twin in a removed triangle becomes a boundary edge
            m->opposite[3*nt+k] = (o < 0 || map[o/3] == HE_GHOST) ? -1 : (int32_t)(3*map[o/3] + o%3);
            m->elems[3*nt+k] = v[k];
        }
    }
    free(map);
    m->nelems = n; m->ndead = 0; m->free_head = 0;
    return n;
}


// ============================= Hilbert ============================
// Hilbert key of integer cell (x,y) in [0, 2^HILBERT_ORDER)^2 (iterative xy -> d)
static uint32_t hilbert_key(uint32_t x, uint32_t y) {
    const uint32_t n = 1u << HILBERT_ORDER;
    uint32_t d = 0;
    for (uint32_t s = n >> 1; s > 0; s >>= 1) {
        uint32_t rx = (x & s) > 0, ry = (y & s) > 0;
        d += s * s * ((3 * rx) ^ ry);
        if (!ry) {                                   // rotate/flip the quadrant
            if (rx) { x = n - 1 - x; y = n - 1 - y; }
            uint32_t t = x; x = y; y = t;
        }
    }
    return d;
}

static int cmp_u64(const void * a, const void * b) {
    uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

// Returns a malloc'd permutation: order[k] = index of the k-th point to insert.
uint32_t * hilbert_order(double const * nodes, uint32_t n) {
    if (g_unsorted_insertion) {
        uint32_t * id = malloc((size_t)n * sizeof(uint32_t));
        for (uint32_t i = 0; i < n; i++) id[i] = i;
        return id;
    }

    // ... rest unchanged
    double xmin = nodes[0], xmax = nodes[0], ymin = nodes[1], ymax = nodes[1];
    for (uint32_t i = 1; i < n; i++) {
        double x = nodes[2*i], y = nodes[2*i+1];
        if (x < xmin) xmin = x; 
        if (x > xmax) xmax = x;
        if (y < ymin) ymin = y; 
        if (y > ymax) ymax = y;
    }
    double ext = fmax(xmax - xmin, ymax - ymin);
    double scale = ext > 0 ? ((1u << HILBERT_ORDER) - 1) / ext : 0.0;  // same scale on x and y

    uint64_t * kv = malloc((size_t)n * sizeof(uint64_t));
    for (uint32_t i = 0; i < n; i++) {
        uint32_t cx = (uint32_t)((nodes[2*i]   - xmin) * scale);
        uint32_t cy = (uint32_t)((nodes[2*i+1] - ymin) * scale);
        kv[i] = ((uint64_t)hilbert_key(cx, cy) << 32) | i;           // key in high bits, id in low bits
    }
    qsort(kv, n, sizeof(uint64_t), cmp_u64);

    uint32_t * order = malloc((size_t)n * sizeof(uint32_t));
    for (uint32_t i = 0; i < n; i++) order[i] = (uint32_t)kv[i];     // keep only the id
    free(kv);
    return order;
}

extern double orient2d(double *, double *, double *);
extern double incircle(double *, double *, double *, double *);
extern void   exactinit(void);

#define XY(m,i) ((m)->nodes + 2*(size_t)(i))
#define PUSH(a,n,cap,v) do { if ((n)==(cap)) { (cap) = (cap) ? 2*(cap) : 64; \
    (a) = realloc((a), (cap)*sizeof(*(a))); } (a)[(n)++] = (v); } while (0)

static uint64_t walk_steps = 0;   // REPORT (Task 2): triangles crossed by all walks; compare Hilbert vs identity order
static uint32_t rng_state = 2463534242u;
uint64_t mesh_walk_steps(void) { return walk_steps; }
void     mesh_walk_reset(void) { walk_steps = 0; }
static inline uint32_t rng(void) { uint32_t x = rng_state; x ^= x<<13; x ^= x>>17; x ^= x<<5; return rng_state = x; }

// Stochastic visibility walk (remembering: never re-tests the edge we came through)
// If the walk would cross a protected edge (opposite < 0), it stops and writes the half-edge in *blk (else *blk is left untouched).
static uint32_t walk(mesh_st const * m, uint32_t t, double * p, int32_t * blk) {
    uint32_t from = UINT32_MAX;
    for (;;) {
        uint32_t const * v = m->elems + 3*t;
        if (v[2] == HE_GHOST) {                                   // exterior half-plane of edge (v0,v1)
            if (orient2d(XY(m,v[0]), XY(m,v[1]), p) > 0) return t;
            from = t; t = tri_neighbor(m, t, 0); walk_steps++; continue;
        }
        uint32_t r = rng() % 3; int32_t next = -1;                // random starting edge
        for (uint32_t i = 0; i < 3 && next < 0; i++) {
            uint32_t k = (r + i) % 3; int32_t nb = tri_neighbor(m, t, k);
            if (nb >= 0 && (uint32_t)nb == from) continue;
            if (orient2d(XY(m,v[k]), XY(m,v[(k+1)%3]), p) < 0) {
                if (nb < 0) { *blk = 3*t + k; return t; }         // protected edge in the way
                next = nb;
            }
        }
        if (next < 0) return t;                                   // p inside (or on) t
        from = t; t = next; walk_steps++;
    }
}

// Is p strictly inside the circumcircle of t? Ghost triangles use the half-plane rule.
static int in_circle(mesh_st const * m, uint32_t t, double * p) {
    uint32_t const * v = m->elems + 3*t;
    if (v[2] != HE_GHOST) return incircle(XY(m,v[0]), XY(m,v[1]), XY(m,v[2]), p) > 0;
    double * a = XY(m,v[0]), * b = XY(m,v[1]), o = orient2d(a, b, p);
    if (o != 0) return o > 0;
    // p on the hull line: only "inside" the ghost if strictly inside segment ab
    // (otherwise the fan would contain a zero-area finite triangle (a,b,p))
    return (p[0]-a[0])*(p[0]-b[0]) + (p[1]-a[1])*(p[1]-b[1]) < 0;
}



typedef struct { uint32_t a, b, tri, he; int32_t twin; } bedge_t;   // cavity boundary edge

typedef enum { INS_OK = 0, INS_DUP, INS_OUTSIDE, INS_ENCROACH, INS_REJECT } ins_status_et;

// Scratch buffers shared by every insertion (Bowyer-Watson and Chew refinement).
typedef struct {
    uint32_t nmax;      // upper bound on node ids; slot nmax of tri_of is the ghost vertex
    int      validate;  // 1: protected-boundary checks (refinement), 0: plain Bowyer-Watson (ghosts)
    uint32_t last;      // walk start hint: set it before calling insert_point; updated after each insertion
    uint32_t stamp, mcap, ncav, ccap, nb, bcap;
    uint32_t * mark, * cav, * tri_of;
    bedge_t  * bd;      // after INS_OK: bd[0..nb).tri = created triangles (HE_DEAD for the skipped edge)
    int32_t    enc;     // after INS_OUTSIDE/INS_ENCROACH: protected half-edge to split (-1: none)
        uint32_t tv[3];     // vertices of the triangle that contained p (field interpolation after the commit)
} ins_ctx_t;

static void ins_init(ins_ctx_t * c, uint32_t nmax, int validate) {
    *c = (ins_ctx_t){ .nmax = nmax, .validate = validate };
    c->tri_of = malloc(((size_t)nmax + 1) * sizeof(uint32_t));
}
static void ins_free(ins_ctx_t * c) { free(c->mark); free(c->cav); free(c->bd); free(c->tri_of); }

#define VI(c,v) ((v) == HE_GHOST ? (c)->nmax : (v))

// Insert node p (coordinates already in m->nodes), starting the walk at c->last.
//  skip_he >= 0: p splits the protected edge skip_he: no walk, edge skipped in the fan.
//  Nothing is modified unless INS_OK is returned (validate, then commit).
static ins_status_et insert_point(mesh_st * m, ins_ctx_t * c, uint32_t p, int32_t skip_he) {
    double * pp = XY(m, p);
    uint32_t T;
    if (skip_he >= 0) T = he_tri(skip_he);
    else {
        int32_t blk = -1;
        T = walk(m, c->last, pp, &blk);
        if (blk >= 0) { c->enc = blk; return INS_OUTSIDE; }      // beyond a protected edge
        if (!tri_is_ghost(m, T)) {                                // duplicate point: skip
            uint32_t const * v = m->elems + 3*T;
            for (int k = 0; k < 3; k++) if (XY(m,v[k])[0] == pp[0] && XY(m,v[k])[1] == pp[1]) return INS_DUP;
        }
    }
    memcpy(c->tv, m->elems + 3*T, sizeof c->tv);   // saved now: the slot is overwritten by tri_remove

    // Cavity (BFS). mark[t] = 2*stamp: in cavity, 2*stamp+1: tested and rejected. Protected edges are never crossed.
    if (c->mcap < m->cap) { c->mark = realloc(c->mark, m->cap * sizeof(*c->mark));
                            memset(c->mark + c->mcap, 0, (m->cap - c->mcap) * sizeof(*c->mark)); c->mcap = m->cap; }
    uint32_t in = 2 * (++c->stamp);
    c->ncav = 0; PUSH(c->cav, c->ncav, c->ccap, T); c->mark[T] = in;
    for (uint32_t q = 0; q < c->ncav; q++)
        for (int e = 0; e < 3; e++) {
            int32_t u = tri_neighbor(m, c->cav[q], e);
            if (u < 0 || c->mark[u] >= in) continue;
            c->mark[u] = in + !in_circle(m, u, pp);
            if (c->mark[u] == in) PUSH(c->cav, c->ncav, c->ccap, (uint32_t)u);
        }

    // Boundary = half-edges whose twin is outside the cavity or absent (protected). Recorded BEFORE deleting.
    c->nb = 0;
    for (uint32_t q = 0; q < c->ncav; q++)
        for (uint32_t he = 3*c->cav[q]; he < 3*c->cav[q] + 3; he++) {
            int32_t o = m->opposite[he];
            if (o < 0 || c->mark[o/3] != in)
                PUSH(c->bd, c->nb, c->bcap, ((bedge_t){ he_org(m,he), he_dst(m,he), 0, he, o }));
        }

    // Validation (refinement only): encroachment first, then visibility of every boundary edge from p.
    if (c->validate)
        for (uint32_t j = 0; j < c->nb; j++) {
            bedge_t * e = &c->bd[j];
            if ((int32_t)e->he == skip_he) continue;
            double * a = XY(m,e->a), * b = XY(m,e->b);
            int prot = e->twin < 0;
            if (prot && (pp[0]-a[0])*(pp[0]-b[0]) + (pp[1]-a[1])*(pp[1]-b[1]) < 0)
                { c->enc = e->he; return INS_ENCROACH; }          // p inside the diametral circle
            if (orient2d(a, b, pp) <= 0)                          // cavity not star-shaped from p
                { c->enc = prot ? (int32_t)e->he : -1; return prot ? INS_OUTSIDE : INS_REJECT; }
        }

    // ---- Commit ----
    uint32_t skip_a = skip_he >= 0 ? he_org(m, skip_he) : 0;     // read before the slot is overwritten
    for (uint32_t q = 0; q < c->ncav; q++) tri_remove(m, c->cav[q]);
    if (skip_he >= 0) c->tri_of[VI(c, skip_a)] = HE_DEAD;        // no fan triangle starts at the skipped edge

    // Fan: one triangle (a,b,p) per boundary edge, glued to the outside neighbour (or -1 if protected)...
    for (uint32_t j = 0; j < c->nb; j++) {
        bedge_t * e = &c->bd[j];
        if ((int32_t)e->he == skip_he) { e->tri = HE_DEAD; continue; }
        uint32_t t = tri_add(m, e->a, e->b, p);
        he_link(m, he_find(m, t, e->a, e->b), e->twin);
        e->tri = t; c->tri_of[VI(c, e->a)] = t;                   // indexed by origin vertex
        if (!tri_is_ghost(m, t)) c->last = t;
    }
    // ...and to its fan neighbours: edge b->p of (a,b,p) <-> edge p->b of the triangle whose origin is b.
    // Missing partner (split edge): the new edges a->p and p->b stay at -1, i.e. become protected.
    for (uint32_t j = 0; j < c->nb; j++) {
        bedge_t * e = &c->bd[j];
        if (e->tri == HE_DEAD) continue;
        uint32_t u = c->tri_of[VI(c, e->b)];
        if (u == HE_DEAD) continue;
        he_link(m, he_find(m, e->tri, e->b, p), he_find(m, u, p, e->b));
    }
    return INS_OK;
}

void mesh_triangulate(mesh_st * m) {
    static int init = 0; if (!init) { exactinit(); init = 1; }
    m->nelems = 0; m->ndead = 0; m->free_head = 0;               // reuse memory, restart empty
    uint32_t n = m->nnodes;
    if (n < 3) return;
    uint32_t * order = hilbert_order(m->nodes, n);

    // ---- Bootstrap: unchanged ----
    uint32_t ia = order[0], ib, ic, k = 1;
    while (k < n && XY(m,order[k])[0] == XY(m,ia)[0] && XY(m,order[k])[1] == XY(m,ia)[1]) k++;
    if (k < n) { ib = order[k++]; while (k < n && orient2d(XY(m,ia), XY(m,ib), XY(m,order[k])) == 0) k++; }
    if (k >= n) { free(order); return; }
    ic = order[k];
    if (orient2d(XY(m,ia), XY(m,ib), XY(m,ic)) < 0) { uint32_t s = ib; ib = ic; ic = s; }

    uint32_t f  = tri_add(m, ia, ib, ic);
    uint32_t g0 = tri_add(m, ib, ia, HE_GHOST), g1 = tri_add(m, ic, ib, HE_GHOST), g2 = tri_add(m, ia, ic, HE_GHOST);
    he_link(m, 3*f,   3*g0); he_link(m, 3*f+1, 3*g1); he_link(m, 3*f+2, 3*g2);
    he_link(m, 3*g0+1, 3*g2+2); he_link(m, 3*g0+2, 3*g1+1); he_link(m, 3*g1+2, 3*g2+1);

    // ---- Incremental insertion: duplicates (INS_DUP) leave the node unreferenced ----
    ins_ctx_t c; ins_init(&c, n, 0); c.last = f;
    for (uint32_t i = 0; i < n; i++) {
        uint32_t p = order[i];
        if (p != ia && p != ib && p != ic) insert_point(m, &c, p, -1);
    }

    // ---- Discard ghosts ----
    uint8_t * del = malloc(m->nelems);
    for (uint32_t t = 0; t < m->nelems; t++) del[t] = !tri_is_dead(m, t) && tri_is_ghost(m, t);
    he_compact(m, del);
    free(del); free(order); ins_free(&c);
}

boundary_st mesh_get_boundary(mesh_st const * mesh) {
    uint32_t cnt = 0, e = 0;
    for (uint32_t he = 0; he < 3*mesh->nelems; he++)
        cnt += !tri_is_dead(mesh, he/3) && mesh->opposite[he] < 0;
    uint32_t * edges = malloc(2 * (size_t)cnt * sizeof(uint32_t));
    for (uint32_t he = 0; he < 3*mesh->nelems; he++)
        if (!tri_is_dead(mesh, he/3) && mesh->opposite[he] < 0) {
            edges[2*e] = he_org(mesh, he); edges[2*e+1] = he_dst(mesh, he); e++;
        }
    return (boundary_st){ .nodes = mesh->nodes, .edges = edges,
                          .nnodes = mesh->nnodes, .nedges = cnt };
}

uint32_t mesh_delete_elements(mesh_st* mesh, uint8_t const * to_delete){
    return he_compact(mesh, to_delete);
}

uint32_t mesh_alpha_shape(mesh_st* mesh, double const* alpha_i, double alpha, alpha_rule_et rule) {
    uint8_t* del = malloc(mesh->nelems);
    if (!del) return mesh->nelems;
    double const* X = mesh->nodes;
    for (uint32_t t = 0; t < mesh->nelems; t++) {
        if (tri_is_dead(mesh, t) || tri_is_ghost(mesh, t)) { del[t] = 1; continue; }
        uint32_t const* v = tri_vertices(mesh, t);
        double ax = X[2*v[0]], ay = X[2*v[0]+1];
        double bx = X[2*v[1]], by = X[2*v[1]+1];
        double cx = X[2*v[2]], cy = X[2*v[2]+1];
        // R = |ab||bc||ca| / (2|cross|)  <=>  la2*lb2*lc2 <= 4 a^2 cross^2  (no sqrt, no division)
        double cross = (bx-ax)*(cy-ay) - (by-ay)*(cx-ax);   // = 2*area
        double l2 = ((bx-ax)*(bx-ax) + (by-ay)*(by-ay))
                  * ((cx-bx)*(cx-bx) + (cy-by)*(cy-by))
                  * ((ax-cx)*(ax-cx) + (ay-cy)*(ay-cy));
        double a = alpha;
        if (alpha_i) {
            double x = alpha_i[v[0]], y = alpha_i[v[1]], z = alpha_i[v[2]];
            a = rule == ALPHA_MIN ? fmin(fmin(x, y), z)
              : rule == ALPHA_MAX ? fmax(fmax(x, y), z)
              : (x + y + z) / 3.0;
        }
        del[t] = !(l2 <= 4.0 * a * a * cross * cross);       // flat triangle (cross=0) => R=inf => deleted
    }
    uint32_t n = mesh_delete_elements(mesh, del);
    free(del);
    return n;
}



// ============================= Chew refinement ============================
#define CHEW_RHO          1.42   // bad if R/lmin > rho (rho = 1 <=> min angle 30 deg)
#define CHEW_ADD_FACTOR   2     // max_add  = factor * nnodes   (point-count limit)
#define CHEW_ITER_FACTOR  10    // max_iter = factor * max_add  (iteration limit)
#define CHEW_SPLIT_FACTOR 0.1   // a protected edge is split only if |e| > factor * h_e
#define CHEW_LOG_EVERY    100   // with -DREFINE_LOG: log (n_added, n_bad, min_angle) every N insertions

// Circumradius and shortest edge of a finite triangle; 0 if degenerate.
static int tri_rl(mesh_st const * m, uint32_t t, double * R, double * lmin) {
    uint32_t const * v = tri_vertices(m, t);
    double * a = XY(m,v[0]), * b = XY(m,v[1]), * c = XY(m,v[2]);
    double cross = (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0]);
    double la = (b[0]-a[0])*(b[0]-a[0]) + (b[1]-a[1])*(b[1]-a[1]);
    double lb = (c[0]-b[0])*(c[0]-b[0]) + (c[1]-b[1])*(c[1]-b[1]);
    double lc = (a[0]-c[0])*(a[0]-c[0]) + (a[1]-c[1])*(a[1]-c[1]);
    if (cross == 0) return 0;
    *R = sqrt(la*lb*lc) / (2*fabs(cross));
    *lmin = sqrt(fmin(fmin(la, lb), lc));
    return 1;
}

// Bad = poor shape (R/lmin) or too big for the target size (R > mean nodal h).
static int tri_bad(mesh_st const * m, uint32_t t) {
    double R, l; if (!tri_rl(m, t, &R, &l)) return 0;
    uint32_t const * v = tri_vertices(m, t);
    double h = (m->size_field[v[0]] + m->size_field[v[1]] + m->size_field[v[2]]) / 3.0;
    // REPORT (Task 6): deviation from the statement's literal "bad if R/lmin > rho": a skinny triangle already
    // smaller than the target size is left alone, since inserting its circumcenter creates points denser than h.
    return R > h || (R > CHEW_RHO * l && R > CHEW_QUAL_MIN_R * h);
}

void mesh_quality(mesh_st const * m, uint32_t * nbad, double * min_angle_deg) {
    *nbad = 0; 
    *min_angle_deg = 90.0;
    for (uint32_t t = 0; t < m->nelems; t++) {
        double R, l; if (tri_is_dead(m, t) || !tri_rl(m, t, &R, &l)) continue;
        *nbad += tri_bad(m, t);
        double ang = asin(fmin(1.0, l / (2*R))) * 57.29577951308232;   // sin(theta_min) = lmin / 2R
        if (ang < *min_angle_deg) *min_angle_deg = ang;
    }
}

#ifdef REFINE_LOG
  #define REFINE_LOG_ON 1
  static void log_quality(mesh_st const * mm, uint32_t k) {
      uint32_t nb; double ang; mesh_quality(mm, &nb, &ang);
      fprintf(stderr, "%u,%u,%.3f\n", k, nb, ang);        // REPORT (Task 6): n_added, n_bad, min angle
  }
#else
  #define REFINE_LOG_ON 0
  #define log_quality(mm, k) ((void)0)
#endif

static void circumcenter(double * a, double * b, double * c, double * o) {
    double bx = b[0]-a[0], by = b[1]-a[1], cx = c[0]-a[0], cy = c[1]-a[1];
    double d = 2*(bx*cy - by*cx), b2 = bx*bx + by*by, c2 = cx*cx + cy*cy;
    o[0] = a[0] + (cy*b2 - by*c2) / d;
    o[1] = a[1] + (bx*c2 - cx*b2) / d;
}

// f[nf*p+k] = sum_i w[i] * f[nf*v[i]+k]   (node-major layout)
static void blend(double * f, uint32_t nf, uint32_t p, uint32_t const v[3], double const w[3]) {
    for (uint32_t k = 0; k < nf; k++)
        f[nf*p+k] = w[0]*f[nf*v[0]+k] + w[1]*f[nf*v[1]+k] + w[2]*f[nf*v[2]+k];
}

// Taille par défaut si l'appelant n'en fournit pas: longueur moyenne des arêtes incidentes à chaque nœud.
static void default_sizes(mesh_st const * m, double * h) {
    uint32_t * cnt = calloc(m->nnodes, sizeof *cnt);
    memset(h, 0, m->nnodes * sizeof *h);
    for (uint32_t t = 0; t < m->nelems; t++) {
        if (tri_is_dead(m, t)) continue;
        uint32_t const * v = tri_vertices(m, t);
        for (int k = 0; k < 3; k++) {
            uint32_t a = v[k], b = v[(k+1)%3];
            double l = hypot(XY(m,a)[0] - XY(m,b)[0], XY(m,a)[1] - XY(m,b)[1]);
            h[a] += l; h[b] += l; cnt[a]++; cnt[b]++;
        }
    }
    for (uint32_t i = 0; i < m->nnodes; i++) if (cnt[i]) h[i] /= cnt[i];
    free(cnt);
}

uint32_t mesh_adapt(mesh_st * m, double ** fields, uint32_t const nfields) {
    if (m->nelems == 0) return 0;
    uint32_t n0 = m->nnodes, max_add = CHEW_ADD_FACTOR * n0, nmax = n0 + max_add;
    double * pf = (fields != NULL && nfields > 0) ? *fields : NULL;

    // One realloc for the whole run (no realloc inside the loop); trimmed at the end.
    m->nodes      = realloc(m->nodes,      2 * (size_t)nmax * sizeof(double));
    m->size_field = realloc(m->size_field,     (size_t)nmax * sizeof(double));
    if (pf) { pf = realloc(pf, (size_t)nfields * nmax * sizeof(double)); *fields = pf; }

    ins_ctx_t c; 
    ins_init(&c, nmax, 1);
    uint32_t * stk = NULL, ns = 0, scap = 0;
    uint32_t nadd = 0, nsplit = 0, nrej = 0, iter = 0, max_iter = CHEW_ITER_FACTOR * max_add;
    for (uint32_t t = 0; t < m->nelems; t++)
        if (!tri_is_dead(m, t)) { PUSH(stk, ns, scap, t); c.last = t; }

    // Accept the insertion just committed: new node, and its fan triangles become candidates.
    #define ACCEPT() do { m->nnodes++; nadd++;                                                       \
        for (uint32_t j = 0; j < c.nb; j++) if (c.bd[j].tri != HE_DEAD) PUSH(stk, ns, scap, c.bd[j].tri); \
        if (REFINE_LOG_ON && nadd % CHEW_LOG_EVERY == 0) log_quality(m, nadd); } while (0)

    while (ns && nadd < max_add && iter < max_iter) {
        iter++;
        uint32_t t = stk[--ns];
        if (tri_is_dead(m, t) || !tri_bad(m, t)) continue;       // lazy validation (recycled ids are harmless)

        uint32_t p = m->nnodes;
        uint32_t const * v = tri_vertices(m, t);
        circumcenter(XY(m,v[0]), XY(m,v[1]), XY(m,v[2]), XY(m,p));
        c.last = t;
        ins_status_et st = insert_point(m, &c, p, -1);

        if (st == INS_OK) {                                      // c inside the domain, no encroachment
            double w[3], * a = XY(m,c.tv[0]), * b = XY(m,c.tv[1]), * d = XY(m,c.tv[2]), * q = XY(m,p);
            double det = (b[0]-a[0])*(d[1]-a[1]) - (b[1]-a[1])*(d[0]-a[0]);
            w[0] = ((b[0]-q[0])*(d[1]-q[1]) - (b[1]-q[1])*(d[0]-q[0])) / det;   // barycentric in the old triangle
            w[1] = ((d[0]-q[0])*(a[1]-q[1]) - (d[1]-q[1])*(a[0]-q[0])) / det;
            w[2] = 1 - w[0] - w[1];
            blend(m->size_field, 1, p, c.tv, w);
            if (pf) blend(pf, nfields, p, c.tv, w);
            ACCEPT();
        } else if (c.enc >= 0 && (st == INS_OUTSIDE || st == INS_ENCROACH)) {
            // c is beyond / encroaches a protected edge: split that edge at its midpoint instead (if still too long)
            int32_t he = c.enc; 
            uint32_t e[3] = { he_org(m, he), he_dst(m, he), he_org(m, he) };
            double * A = XY(m,e[0]), * B = XY(m,e[1]), h = 0.5 * (m->size_field[e[0]] + m->size_field[e[1]]);
            double l2 = (B[0]-A[0])*(B[0]-A[0]) + (B[1]-A[1])*(B[1]-A[1]);
            if (l2 > CHEW_SPLIT_FACTOR*CHEW_SPLIT_FACTOR*h*h) {
                XY(m,p)[0] = 0.5*(A[0]+B[0]); XY(m,p)[1] = 0.5*(A[1]+B[1]);
                if (insert_point(m, &c, p, he) == INS_OK) {
                    double w[3] = { 0.5, 0.5, 0.0 };
                    blend(m->size_field, 1, p, e, w);
                    if (pf) blend(pf, nfields, p, e, w);
                    ACCEPT(); nsplit++;
                    PUSH(stk, ns, scap, t);                      // retry t now that its blocking edge is split
                } else nrej++;
            } else nrej++;                                       // edge already at target size: t stays unresolved
        } else nrej++;                                           // INS_DUP / INS_REJECT: t stays unresolved
    }

    he_compact(m, NULL);                                         // squeeze out dead slots: contiguous elems/opposite
    int own_h = (m->size_field == NULL);   // l'appelant n'a pas fourni de champ de taille
    m->nodes      = realloc(m->nodes,      2 * (size_t)m->nnodes * sizeof(double));
    m->size_field = realloc(m->size_field,     (size_t)m->nnodes * sizeof(double));
    if (own_h) default_sizes(m, m->size_field);
    if (pf) { pf = realloc(pf, (size_t)nfields * m->nnodes * sizeof(double)); *fields = pf; }

    #ifdef REFINE_LOG    // REPORT (Task 6): stop reason, counters, exact number of unresolved bad triangles
    { uint32_t nb; double ang; mesh_quality(m, &nb, &ang);
      fprintf(stderr, "# refine: stop=%s added=%u splits=%u rejected=%u iter=%u unresolved_bad=%u min_angle=%.2f\n",
              !ns ? "converged" : nadd >= max_add ? "point_limit" : "iter_limit", nadd, nsplit, nrej, iter, nb, ang); }
    #endif
    ins_free(&c); free(stk);
    return nadd;
}

// Coarsen the mesh by removing nodes that are too close to each other (factor * h_i).
uint32_t mesh_coarsen(mesh_st * m, double * f, uint32_t nf, double factor) {
    uint32_t n = m->nnodes; if (n < 2) return 0;
    double * X = m->nodes, xmin = X[0], xmax = X[0], ymin = X[1], ymax = X[1], hmax = 0;
    for (uint32_t i = 0; i < n; i++) {
        xmin = fmin(xmin, X[2*i]); xmax = fmax(xmax, X[2*i]);
        ymin = fmin(ymin, X[2*i+1]); ymax = fmax(ymax, X[2*i+1]); hmax = fmax(hmax, m->size_field[i]);
    }
    double cs = fmax(factor * hmax, fmax(xmax - xmin, ymax - ymin) / 1024);   // cell >= max search radius; <= 1024^2 cells
    int nx = (int)((xmax - xmin) / cs) + 1, ny = (int)((ymax - ymin) / cs) + 1;
    int32_t * head = malloc((size_t)nx * ny * sizeof *head), * nxt = malloc(n * sizeof *nxt);
    uint32_t * map = malloc(n * sizeof *map), k = 0;
    memset(head, 0xff, (size_t)nx * ny * sizeof *head);                      // all -1
    for (uint32_t i = 0; i < n; i++) {
        int cx = (int)((X[2*i] - xmin) / cs), cy = (int)((X[2*i+1] - ymin) / cs), drop = 0;
        for (int y = cy > 0 ? cy-1 : 0; y <= cy+1 && y < ny && !drop; y++)
            for (int x = cx > 0 ? cx-1 : 0; x <= cx+1 && x < nx && !drop; x++)
                for (int32_t j = head[y*nx + x]; j >= 0 && !drop; j = nxt[j]) {
                    double r = factor * 0.5 * (m->size_field[i] + m->size_field[j]);
                    drop = (X[2*i]-X[2*j])*(X[2*i]-X[2*j]) + (X[2*i+1]-X[2*j+1])*(X[2*i+1]-X[2*j+1]) < r*r;
                }
        if (drop) { map[i] = HE_GHOST; continue; }
        nxt[i] = head[cy*nx + cx]; head[cy*nx + cx] = (int32_t)i; map[i] = k++;   // map[i] <= i: in-place compaction
    }
    for (uint32_t i = 0; i < n; i++) {
        if (map[i] == HE_GHOST) continue;
        uint32_t o = map[i];
        X[2*o] = X[2*i]; X[2*o+1] = X[2*i+1]; m->size_field[o] = m->size_field[i];
        if (f) for (uint32_t q = 0; q < nf; q++) f[nf*o+q] = f[nf*i+q];
    }
    free(head); free(nxt); free(map);
    m->nnodes = k; m->nelems = 0; m->ndead = 0; m->free_head = 0;           // elems refer to old ids: invalid now
    return n - k;
}
