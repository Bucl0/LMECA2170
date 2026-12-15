#include "student_triangulation.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static int fails = 0;
#define CHECK(c) do { if (!(c)) { printf("  FAIL line %d: %s\n", __LINE__, #c); fails++; } } while (0)

/* ---------- helpers ---------- */
typedef struct { uint32_t v[3]; } tkey;                      // triangle identified by its sorted vertices
static int cmp_u(const void* a, const void* b) { uint32_t x = *(uint32_t*)a, y = *(uint32_t*)b; return (x > y) - (x < y); }
static int cmp_key(const void* a, const void* b) { return memcmp(a, b, sizeof(tkey)); }
static tkey* keys(mesh_st const* m) {
    tkey* k = malloc(m->nelems * sizeof *k + 1);
    for (uint32_t t = 0; t < m->nelems; t++) { memcpy(k[t].v, tri_vertices(m, t), 12); qsort(k[t].v, 3, 4, cmp_u); }
    qsort(k, m->nelems, sizeof *k, cmp_key);
    return k;
}
static mesh_st build(double const* p, uint32_t n) {
    mesh_st m = {0};
    m.nodes = malloc(2 * n * sizeof(double)); memcpy(m.nodes, p, 2 * n * sizeof(double)); m.nnodes = n;
    mesh_triangulate(&m);
    return m;
}
static void destroy(mesh_st* m) { free(m->nodes); free(m->elems); free(m->opposite); free(m->size_field); }
static double rnd(void) { static uint64_t s = 12345; s = s * 6364136223846793005ULL + 1442695040888963407ULL; return (s >> 11) * (1.0 / 9007199254740992.0); }

// Independent oracle: circumradius from the circumcenter (the code under test uses a sqrt-free formula)
static double radius(double const* p, uint32_t const* v) {
    double ax = p[2*v[0]], ay = p[2*v[0]+1];
    double bx = p[2*v[1]] - ax, by = p[2*v[1]+1] - ay, cx = p[2*v[2]] - ax, cy = p[2*v[2]+1] - ay;
    double d = 2 * (bx*cy - by*cx), B = bx*bx + by*by, C = cx*cx + cy*cy;
    return hypot((cy*B - by*C) / d, (bx*C - cx*B) / d);
}
static double area2(double const* p, uint32_t const* v) {
    return (p[2*v[1]] - p[2*v[0]]) * (p[2*v[2]+1] - p[2*v[0]+1]) - (p[2*v[1]+1] - p[2*v[0]+1]) * (p[2*v[2]] - p[2*v[0]]);
}
static double thr(double const* ai, double alpha, alpha_rule_et r, uint32_t const* v) {
    if (!ai) return alpha;
    double x = ai[v[0]], y = ai[v[1]], z = ai[v[2]];
    return r == ALPHA_MIN ? fmin(fmin(x, y), z) : r == ALPHA_MAX ? fmax(fmax(x, y), z) : (x + y + z) / 3.0;
}

// Half-edge consistency of a (filtered) mesh. Returns the number of boundary half-edges.
static uint32_t check_mesh(mesh_st const* m) {
    uint32_t nb = 0;
    for (uint32_t t = 0; t < m->nelems; t++) {
        CHECK(!tri_is_dead(m, t) && !tri_is_ghost(m, t));
        uint32_t const* v = tri_vertices(m, t);
        if (v[0] >= m->nnodes || v[1] >= m->nnodes || v[2] >= m->nnodes) { CHECK(0); continue; }
        CHECK(area2(m->nodes, v) > 0);                                   // CCW, non degenerate
        for (uint32_t he = 3*t; he < 3*t + 3; he++) {
            int32_t o = he_twin(m, he);
            if (o < 0) { nb++; continue; }
            if ((uint32_t)o >= 3 * m->nelems) { CHECK(0); continue; }    // stale index to a removed slot
            CHECK(he_twin(m, o) == (int32_t)he);                         // symmetry
            CHECK(he_org(m, he) == he_dst(m, o) && he_dst(m, he) == he_org(m, o));
        }
    }
    return nb;
}
// Euler characteristic V - E + F, counting only vertices used by a triangle
static int euler(mesh_st const* m, uint32_t nb) {
    uint8_t* used = calloc(m->nnodes, 1); int V = 0;
    for (uint32_t i = 0; i < 3 * m->nelems; i++) used[m->elems[i]] = 1;
    for (uint32_t i = 0; i < m->nnodes; i++) V += used[i];
    free(used);
    return V - (int)((3 * m->nelems + nb) / 2) + (int)m->nelems;
}

/* Full verification of mesh_alpha_shape against the oracle. Returns the kept count. */
static uint32_t verify(double const* p, uint32_t n, double const* ai, double alpha, alpha_rule_et r, uint32_t* nb, int* chi) {
    mesh_st m = build(p, n);
    uint32_t nt = m.nelems, lo = 0, hi = 0;
    tkey* dt = keys(&m);
    for (uint32_t t = 0; t < nt; t++) {                                  // tolerance band for R == alpha ties
        double R = radius(p, tri_vertices(&m, t)), T = thr(ai, alpha, r, tri_vertices(&m, t));
        lo += R <= T * (1 - 1e-9); hi += R <= T * (1 + 1e-9);
    }
    uint32_t ret = mesh_alpha_shape(&m, ai, alpha, r);
    CHECK(ret == m.nelems);
    CHECK(m.nnodes == n);                                                // nodes are never removed
    CHECK(lo <= m.nelems && m.nelems <= hi);                             // exact kept count
    uint32_t b = check_mesh(&m);
    if (nb) *nb = b;
    if (chi) *chi = euler(&m, b);
    for (uint32_t t = 0; t < m.nelems; t++) {                            // every survivor is a DT triangle that satisfies the criterion
        uint32_t const* v = tri_vertices(&m, t);
        CHECK(radius(m.nodes, v) <= thr(ai, alpha, r, v) * (1 + 1e-9));
    }
    tkey* kp = keys(&m);
    for (uint32_t t = 0; t < m.nelems; t++) {
        CHECK(bsearch(&kp[t], dt, nt, sizeof *dt, cmp_key) != NULL);
        if (t) CHECK(cmp_key(&kp[t-1], &kp[t]) != 0);                    // no duplicated triangle
    }
    uint32_t kept = m.nelems;
    free(dt); free(kp); destroy(&m);
    return kept;
}

/* ---------- tests ---------- */
static void test_known(void) {
    printf("known geometries\n");
    double sq[] = {0,0, 1,0, 1,1, 0,1};                                  // 2 triangles, R = sqrt(2)/2 = 0.7071
    uint32_t nb;
    CHECK(verify(sq, 4, NULL, 0.70, ALPHA_AVG, NULL, NULL) == 0);
    CHECK(verify(sq, 4, NULL, 0.71, ALPHA_AVG, &nb, NULL) == 2 && nb == 4);
    double eq[] = {0,0, 1,0, 0.5,0.8660254037844386};                    // equilateral, R = 1/sqrt(3) = 0.57735
    CHECK(verify(eq, 3, NULL, 0.5773, ALPHA_AVG, NULL, NULL) == 0);
    CHECK(verify(eq, 3, NULL, 0.5774, ALPHA_AVG, &nb, NULL) == 1 && nb == 3);
}

static void test_grid_hole(void) {
    printf("grid with a square hole (exact expected values)\n");
    double p[800]; uint32_t n = 0;
    for (int j = 0; j < 20; j++) for (int i = 0; i < 20; i++)
        if (!(i >= 7 && i <= 12 && j >= 7 && j <= 12)) { p[2*n] = i; p[2*n+1] = j; n++; }
        // alpha = 0.8: only half-cells (R = 0.707) survive: 312 full cells (361 - 49 touching the hole) = 624 triangles,
    // plus the 4 corner triangles of the hole (3 of the 4 corners of a cell present, R = 0.707) => 628
    uint32_t nb; int chi;
    CHECK(verify(p, n, NULL, 0.8, ALPHA_AVG, &nb, &chi) == 628);
    CHECK(nb == 76 + 24);                                                // outer 4*19, hole 4*7 - 4 (each corner triangle merges 2 edges into 1)
    CHECK(chi == 0);                                                     // one hole => V - E + F = 0
    // alpha -> infinity: convex hull, hole filled
    CHECK(verify(p, n, NULL, 1e9, ALPHA_AVG, &nb, &chi) > 624);
    CHECK(nb == 76 && chi == 1);
}

static void test_global_sweep(void) {
    printf("global alpha sweep on a random cloud\n");
    enum { N = 2000 };
    static double p[2*N];
    for (int i = 0; i < 2*N; i++) p[i] = rnd();
    mesh_st dt = build(p, N); uint32_t ndt = dt.nelems; destroy(&dt);
    double al[] = {1e-9, 0.01, 0.02, 0.03, 0.05, 0.1, 0.3, 1e9};
    uint32_t prev = 0, nb; int chi;
    for (int k = 0; k < 8; k++) {
        uint32_t c = verify(p, N, NULL, al[k], ALPHA_AVG, &nb, &chi);
        CHECK(c >= prev); prev = c;                                      // monotone in alpha
        if (k == 0) CHECK(c == 0);                                       // below every circumradius
        if (k == 7) CHECK(c == ndt && chi == 1);                         // = DT(S), simply connected
    }
}

static void test_local_rules(void) {
    printf("nodal size field: avg / min / max\n");
    enum { N = 2000 };
    static double p[2*N], ai[N];
    for (int i = 0; i < N; i++) { double u = rnd(); p[2*i] = u*u; p[2*i+1] = rnd(); ai[i] = 0.01 + 0.1 * p[2*i]; }  // dense near x=0
    uint32_t c[3];
    for (int r = 0; r < 3; r++) c[r] = verify(p, N, ai, 0, (alpha_rule_et)r, NULL, NULL);
    CHECK(c[ALPHA_MIN] <= c[ALPHA_AVG] && c[ALPHA_AVG] <= c[ALPHA_MAX]); // thr_min <= thr_avg <= thr_max per triangle
    CHECK(c[ALPHA_MIN] < c[ALPHA_MAX]);                                  // the field really discriminates
    static double ci[N];
    for (int i = 0; i < N; i++) ci[i] = 0.03;                            // constant field == global alpha, for every rule
    uint32_t g = verify(p, N, NULL, 0.03, ALPHA_AVG, NULL, NULL);
    for (int r = 0; r < 3; r++) CHECK(verify(p, N, ci, 0, (alpha_rule_et)r, NULL, NULL) == g);
}

static void test_robustness(void) {
    printf("idempotence, empty result\n");
    enum { N = 500 };
    static double p[2*N];
    for (int i = 0; i < 2*N; i++) p[i] = rnd();
    mesh_st m = build(p, N);
    uint32_t a = mesh_alpha_shape(&m, NULL, 0.08, ALPHA_AVG);
    uint32_t b = mesh_alpha_shape(&m, NULL, 0.08, ALPHA_AVG);            // second pass removes nothing
    CHECK(a == b); check_mesh(&m);
    CHECK(mesh_alpha_shape(&m, NULL, 1e-9, ALPHA_AVG) == 0);             // everything removed
    CHECK(mesh_alpha_shape(&m, NULL, 1e-9, ALPHA_AVG) == 0);             // filtering an empty mesh must not crash
    destroy(&m);
}

int main(void) {
    test_known(); test_grid_hole(); test_global_sweep(); test_local_rules(); test_robustness();
    printf(fails ? "\n%d FAILED CHECK(S)\n" : "\nALL TESTS PASSED\n", fails);
    return fails != 0;
}