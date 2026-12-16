// Tests for student_spatial_search (quadtree AND Hilbert-packed tree).
// Build (adapt paths):
//   gcc -O1 -g -fsanitize=address,undefined -Iinclude tests/test_spatial_search.c \
//       src/student_spatial_search.c src/student_triangulation.c src/predicates.c -lm -o test_spatial
// Run:  ./test_spatial            (correctness)    ./test_spatial --bench   (+ scaling table, Task 8)
#include "student_spatial_search.h"
#include "student_triangulation.h"
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <time.h>

static int nfail = 0, nchk = 0;
#define CHECK(c) do { nchk++; if (!(c)) { if (++nfail <= 30) printf("FAIL %s:%d  %s\n", __FILE__, __LINE__, #c); } } while (0)
#define NEAR(a, b, tol) CHECK(fabs((a) - (b)) <= (tol))

static uint64_t rs = 88172645463325252ull;                        // xorshift64, deterministic
static double rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (rs >> 11) * (1.0 / 9007199254740992.0); }

typedef void (*build_fn)(quadtree_st*);
static const struct { char const* name; build_fn build; } STRUCTS[2] = { {"quadtree", quadtree_build}, {"hilbert", quadtree_build_hilbert} };

static quadtree_st* make(build_fn f, double const* nodes, uint32_t nn, uint32_t const* edges, uint32_t ne, uint32_t bucket, uint32_t depth) {
    quadtree_st* q = quadtree_new(bucket, depth);
    quadtree_set_edges(q, nodes, edges, nn, ne);
    f(q);
    return q;
}
static void kill(quadtree_st* q) { quadtree_destroy(q); free(q); }

static intersection_st hit(quadtree_st const* q, double x0, double y0, double x1, double y1) {
    double n[4] = {x0, y0, x1, y1};
    return quadtree_find_intersecting_edge(q, n, 0, 1);
}

// ------------------------- Reference (brute-force) implementations -------------------------
static double ref_dist(double const* P, double const* a, double const* b, double* c) {
    double ex = b[0]-a[0], ey = b[1]-a[1], l2 = ex*ex + ey*ey;
    double t = l2 > 0 ? ((P[0]-a[0])*ex + (P[1]-a[1])*ey) / l2 : 0;
    t = fmin(fmax(t, 0), 1);
    c[0] = a[0] + t*ex; c[1] = a[1] + t*ey;
    return hypot(P[0]-c[0], P[1]-c[1]);
}
static double cr(double ax, double ay, double bx, double by) { return ax*by - ay*bx; }
// Same policy as the library (closed segments, collinear -> first touch, zero displacement -> none), written
// independently: the random tests check traversal/pruning; the primitive itself is covered by hand-computed cases.
static int ref_hit(double const* p, double const* d, double const* a, double const* b, double* t) {
    double dd = d[0]*d[0] + d[1]*d[1];
    if (dd == 0) return 0;
    double e[2] = {b[0]-a[0], b[1]-a[1]}, w[2] = {a[0]-p[0], a[1]-p[1]};
    double den = cr(d[0], d[1], e[0], e[1]);
    if (fabs(den) > 1e-14 * sqrt(dd * (e[0]*e[0] + e[1]*e[1]))) {
        double tt = cr(w[0], w[1], e[0], e[1]) / den, u = cr(w[0], w[1], d[0], d[1]) / den;
        if (tt < 0 || tt > 1 || u < -1e-12 || u > 1 + 1e-12) return 0;
        *t = tt; return 1;
    }
    if (fabs(cr(w[0], w[1], d[0], d[1])) > 1e-12 * sqrt(dd) * (hypot(w[0], w[1]) + hypot(e[0], e[1]))) return 0;
    double ta = (w[0]*d[0] + w[1]*d[1]) / dd, tb = ((b[0]-p[0])*d[0] + (b[1]-p[1])*d[1]) / dd;
    double lo = fmin(ta, tb), hi = fmax(ta, tb);
    if (hi < 0 || lo > 1) return 0;
    *t = fmax(lo, 0); return 1;
}

// ------------------------------------ 1. Bounding boxes ------------------------------------
static int box_hit(bbox_st const* b, double x0, double y0, double x1, double y1) {
    double n[4] = {x0, y0, x1, y1};
    return bbox_intersect_edge(b, n, 0, 1);
}
static void test_bbox(void) {
    double n[] = {0,0, 2,1, 1,3, -1,-1};
    bbox_st b = edge_get_bbox(n, 1, 0), b2 = edge_get_bbox(n, 0, 1);
    NEAR(b.min[0], 0, 0); NEAR(b.min[1], 0, 0); NEAR(b.max[0], 2, 0); NEAR(b.max[1], 1, 0);
    CHECK(memcmp(&b, &b2, sizeof b) == 0);                         // independent of edge orientation

    bbox_st m = bbox_merge(bbox_empty(), b);                       // empty box is the neutral element
    CHECK(memcmp(&m, &b, sizeof b) == 0);
    bbox_st e = bbox_empty(); bbox_add_edge(&e, n, 2, 3);
    NEAR(e.min[0], -1, 0); NEAR(e.min[1], -1, 0); NEAR(e.max[0], 1, 0); NEAR(e.max[1], 3, 0);
    m = bbox_merge(b, e);
    NEAR(m.min[0], -1, 0); NEAR(m.max[0], 2, 0); NEAR(m.min[1], -1, 0); NEAR(m.max[1], 3, 0);

    double in[2] = {1, 0.5}, edge[2] = {2, 1}, out[2] = {2.0001, 0.5};   // boundary is inside (closed box)
    CHECK(bbox_contains_node(&b, in)); CHECK(bbox_contains_node(&b, edge)); CHECK(!bbox_contains_node(&b, out));

    bbox_st u = {{0, 0}, {1, 1}};
    CHECK(box_hit(&u, -1, .5, 2, .5));      // crossing
    CHECK(box_hit(&u, .2, .2, .8, .8));     // fully inside
    CHECK(!box_hit(&u, 2, 2, 3, 3));        // far away
    CHECK(!box_hit(&u, -1, 0, -1, 1));      // parallel, outside
    CHECK(box_hit(&u, 1, 1, 2, 2));         // touches a corner only
    CHECK(box_hit(&u, 0, 1, 1, 1));         // lies on the boundary
    CHECK(!box_hit(&u, .6, 1.5, 1.5, .6));  // diagonal passing beside the corner
    CHECK(box_hit(&u, .5, .5, .5, .5));     // degenerate segment inside
    CHECK(!box_hit(&u, 3, .5, 3, .5));      // degenerate segment outside
}

// ---------------------------- 2. Hand-computed cases (both structures) ----------------------------
static void test_single_edge(void) {
    double nd[] = {0,0, 1,0}; uint32_t ed[] = {0, 1};
    static const struct { double x0, y0, x1, y1; int hit; double t; } H[] = {
        {.5,-1,.5,1,1,.5},   {2,-1,2,1,0,0},      {1,-1,1,1,1,.5},     {0,-1,0,1,1,.5},      // cross / miss / endpoint contacts
        {.5,1,.5,0,1,1},     {.5,0,.5,1,1,0},     {.5,1,.5,.001,0,0},                          // end on wall / start on wall / stop short
        {-1,0,.5,0,1,2./3},  {.5,0,2,0,1,0},      {-1,0,0,0,1,1},      {1,0,2,0,1,0},         // collinear overlap / inside / touch
        {2,0,3,0,0,0},       {-2,0,-1,0,0,0},     {0,1,1,1,0,0},                               // collinear disjoint / parallel offset
        {.5,.5,.5,.5,0,0},   {.5,0,.5,0,0,0} };                                                // zero displacement
    static const struct { double px, py, d, cx, cy; } N[] = {
        {.5,1,1,.5,0}, {-1,0,1,0,0}, {2,1,M_SQRT2,1,0}, {.5,0,0,.5,0}, {.3,-2,2,.3,0} };
    for (int s = 0; s < 2; s++) {
        quadtree_st* q = make(STRUCTS[s].build, nd, 2, ed, 1, 1, 8);
        for (unsigned i = 0; i < sizeof H / sizeof *H; i++) {
            intersection_st r = hit(q, H[i].x0, H[i].y0, H[i].x1, H[i].y1);
            CHECK(r.intersects == H[i].hit);
            if (r.intersects && H[i].hit) { NEAR(r.t, H[i].t, 1e-12); CHECK(r.intersection_edge_id == 0); }
        }
        for (unsigned i = 0; i < sizeof N / sizeof *N; i++) {
            neirest_edge_st r = quadtree_find_closest_edge(q, N[i].px, N[i].py);
            CHECK(r.neirest_edge_id == 0); NEAR(r.distance, N[i].d, 1e-12);
            NEAR(r.p[0], N[i].cx, 1e-12); NEAR(r.p[1], N[i].cy, 1e-12);
        }
        kill(q);
    }
}

static void test_tank(void) {                                    // unit square: the PFEM dam-break situation
    double nd[] = {0,0, 1,0, 1,1, 0,1}; uint32_t ed[] = {0,1, 1,2, 2,3, 3,0};
    static const struct { double x1, y1; int hit; } H[] = {      // from (.5,.5)
        {.5,1.5,1}, {.5,-.5,1}, {1.5,.5,1}, {-.5,.5,1}, {1.5,1.5,1} /* corner */, {.75,.75,0}, {.9,.1,0} };
    for (int s = 0; s < 2; s++) {
        quadtree_st* q = make(STRUCTS[s].build, nd, 4, ed, 4, 1, 8);   // bucket 1: forces subdivision
        for (unsigned i = 0; i < sizeof H / sizeof *H; i++) {
            intersection_st r = hit(q, .5, .5, H[i].x1, H[i].y1);
            CHECK(r.intersects == H[i].hit);
            if (H[i].hit) { NEAR(r.t, 0.5, 1e-12); CHECK(r.intersection_edge_id < 4); }
        }
        neirest_edge_st r = quadtree_find_closest_edge(q, .25, .5);
        CHECK(r.neirest_edge_id == 3); NEAR(r.distance, .25, 1e-12); NEAR(r.p[0], 0, 1e-12); NEAR(r.p[1], .5, 1e-12);
        r = quadtree_find_closest_edge(q, .5, .9);
        CHECK(r.neirest_edge_id == 2); NEAR(r.distance, .1, 1e-12);
        kill(q);
    }
}

static void test_degenerate(void) {
    double z[] = {.5,.5, .5,.5}; uint32_t ez[] = {0, 1};          // zero-length edge = a point obstacle
    double e0[2] = {0, 0};
    for (int s = 0; s < 2; s++) {
        quadtree_st* q = make(STRUCTS[s].build, z, 2, ez, 1, 1, 8);
        intersection_st r = hit(q, 0, 0, 1, 1);
        CHECK(r.intersects); NEAR(r.t, .5, 1e-12);
        CHECK(!hit(q, 0, 0, 1, .9).intersects);
        neirest_edge_st nr = quadtree_find_closest_edge(q, .5, 1);
        NEAR(nr.distance, .5, 1e-12);
        kill(q);

        quadtree_st* em = make(STRUCTS[s].build, e0, 1, NULL, 0, 4, 8);      // no edges at all
        CHECK(!hit(em, 0, 0, 1, 1).intersects);
        CHECK(quadtree_find_closest_edge(em, .3, .3).neirest_edge_id == UINT32_MAX);
        kill(em);
    }
}

static void test_rebuild(void) {                                  // same quadtree_st reused with other edges
    double a[] = {0,0, 1,0}, b[] = {0,5, 1,5}; uint32_t ed[] = {0, 1};
    for (int s = 0; s < 2; s++) {
        quadtree_st* q = make(STRUCTS[s].build, a, 2, ed, 1, 4, 8);
        NEAR(quadtree_find_closest_edge(q, 0, 1).distance, 1, 1e-12);
        quadtree_set_edges(q, b, ed, 2, 1); STRUCTS[s].build(q);
        NEAR(quadtree_find_closest_edge(q, 0, 1).distance, 4, 1e-12);
        CHECK(!hit(q, 0, 0, 1, 1).intersects); CHECK(hit(q, 0, 4, 0, 6).intersects);
        kill(q);                                                  // ASAN: no leak / double free
    }
}

// ----------------------------- 3. Structural invariants + randomized -----------------------------
typedef struct { double* nodes; uint32_t* edges; uint32_t nn, ne; } wall_t;
static char const* KIND[] = {"short random", "long random", "tank+plate", "axis lattice", "duplicates x20", "tiny cluster"};

static wall_t gen(int kind) {
    wall_t w = {0};
    if (kind == 0 || kind == 1 || kind == 4) {
        uint32_t base = kind == 1 ? 100 : 300, rep = kind == 4 ? 20 : 1;
        w.ne = base * rep; w.nn = 2 * w.ne;
        w.nodes = malloc(2 * w.nn * sizeof(double)); w.edges = malloc(2 * w.ne * sizeof(uint32_t));
        for (uint32_t i = 0; i < base; i++) {
            double a[2] = {rnd(), rnd()}, b[2] = {kind == 1 ? rnd() : a[0] + (rnd()-.5)*.1, kind == 1 ? rnd() : a[1] + (rnd()-.5)*.1};
            for (uint32_t r = 0; r < rep; r++) {
                uint32_t k = i * rep + r;
                memcpy(w.nodes + 4*k, a, sizeof a); memcpy(w.nodes + 4*k + 2, b, sizeof b);
                w.edges[2*k] = 2*k; w.edges[2*k+1] = 2*k + 1;
            }
        }
    } else if (kind == 2) {                                       // closed rectangle (400 edges) + inclined plate (50)
        uint32_t m = 100; w.nn = 4*m + 51; w.ne = 4*m + 50;
        w.nodes = malloc(2 * w.nn * sizeof(double)); w.edges = malloc(2 * w.ne * sizeof(uint32_t));
        for (uint32_t j = 0; j < m; j++) {
            double s = (double)j / m;
            double P[4][2] = {{s,0}, {1,s}, {1-s,1}, {0,1-s}};
            for (int k = 0; k < 4; k++) memcpy(w.nodes + 2*(k*m + j), P[k], sizeof P[k]);
        }
        for (uint32_t i = 0; i < 4*m; i++) { w.edges[2*i] = i; w.edges[2*i+1] = (i+1) % (4*m); }
        for (uint32_t j = 0; j <= 50; j++) { w.nodes[2*(4*m+j)] = .2 + .4*j/50; w.nodes[2*(4*m+j)+1] = .3 + .2*j/50; }
        for (uint32_t j = 0; j < 50; j++) { w.edges[2*(4*m+j)] = 4*m + j; w.edges[2*(4*m+j)+1] = 4*m + j + 1; }
    } else if (kind == 3) {                                       // 9x9 lattice, step 1/8: many collinear/touching cases
        w.nn = 81; w.ne = 144;
        w.nodes = malloc(2 * w.nn * sizeof(double)); w.edges = malloc(2 * w.ne * sizeof(uint32_t));
        for (int j = 0; j < 9; j++) for (int i = 0; i < 9; i++) { w.nodes[2*(j*9+i)] = i/8.; w.nodes[2*(j*9+i)+1] = j/8.; }
        uint32_t k = 0;
        for (int j = 0; j < 9; j++) for (int i = 0; i < 8; i++) { w.edges[2*k] = j*9+i; w.edges[2*k+1] = j*9+i+1; k++; }
        for (int j = 0; j < 8; j++) for (int i = 0; i < 9; i++) { w.edges[2*k] = j*9+i; w.edges[2*k+1] = (j+1)*9+i; k++; }
    } else {                                                      // 50 edges inside a 1e-9 box + one long edge
        w.ne = 51; w.nn = 102;
        w.nodes = malloc(2 * w.nn * sizeof(double)); w.edges = malloc(2 * w.ne * sizeof(uint32_t));
        for (uint32_t i = 0; i < 50; i++) {
            double a[2] = {.5 + (rnd()-.5)*1e-9, .5 + (rnd()-.5)*1e-9};
            w.nodes[4*i] = a[0]; w.nodes[4*i+1] = a[1]; w.nodes[4*i+2] = a[0] + (rnd()-.5)*1e-10; w.nodes[4*i+3] = a[1] + (rnd()-.5)*1e-10;
        }
        double L[4] = {0, .2, 1, .8}; memcpy(w.nodes + 200, L, sizeof L);
        for (uint32_t i = 0; i < 51; i++) { w.edges[2*i] = 2*i; w.edges[2*i+1] = 2*i + 1; }
    }
    return w;
}
static void wall_free(wall_t* w) { free(w->nodes); free(w->edges); }

static uint32_t* g_cnt; static int g_hil;
static void walk(quadtree_st const* q, uint32_t ni, uint32_t depth) {
    qnode_st const* n = &q->qnodes[ni];
    if (qnode_is_leaf(n)) {
        for (uint32_t i = 0; i < n->nobjects; i++) {
            uint32_t e = n->objects[i];
            CHECK(e < q->nedges); if (e >= q->nedges) continue;
            g_cnt[e]++;
            CHECK(bbox_intersect_edge(&n->bbox, q->nodes, q->edges[2*e], q->edges[2*e+1]));   // edge really in its leaf
        }
        return;
    }
    CHECK(n->objects == NULL);
    for (int k = 0; k < 4; k++) {
        uint32_t c = n->children[k];
        CHECK(c > 0 && c < q->nqnodes); if (c == 0 || c >= q->nqnodes) continue;
        bbox_st const* cb = &q->qnodes[c].bbox;
        CHECK(cb->min[0] >= n->bbox.min[0] && cb->min[1] >= n->bbox.min[1] && cb->max[0] <= n->bbox.max[0] && cb->max[1] <= n->bbox.max[1]);
        walk(q, c, depth + 1);
    }
}
static void check_structure(quadtree_st const* q, int hilbert) {
    g_cnt = calloc(q->nedges + 1, sizeof *g_cnt); g_hil = hilbert;
    walk(q, 0, 0);
    for (uint32_t e = 0; e < q->nedges; e++) CHECK(hilbert ? g_cnt[e] == 1 : g_cnt[e] >= 1);   // stored once / at least once
    free(g_cnt);
}

static void pick(double* p, wall_t const* w, double snap) {
    double r = rnd();
    if (r < .15) { uint32_t i = (uint32_t)(rnd() * w->nn) % w->nn; p[0] = w->nodes[2*i]; p[1] = w->nodes[2*i+1]; }   // on a wall node
    else if (snap > 0 && r < .55) { p[0] = snap * floor(rnd() * (1/snap + 1)); p[1] = snap * floor(rnd() * (1/snap + 1)); }
    else if (r > .97) { p[0] = 20*rnd() - 10; p[1] = 20*rnd() - 10; }                                                 // far away
    else { p[0] = -.5 + 2*rnd(); p[1] = -.5 + 2*rnd(); }
}

static void check_random(wall_t const* w, build_fn f, uint32_t bucket, uint32_t depth, double snap, int nq) {
    quadtree_st* q = make(f, w->nodes, w->nn, w->edges, w->ne, bucket, depth);
    check_structure(q, f == quadtree_build_hilbert);
    for (int i = 0; i < nq; i++) {
        double P[2], Q[2], c[2];
        pick(P, w, snap);
        // ---- nearest edge
        neirest_edge_st r = quadtree_find_closest_edge(q, P[0], P[1]);
        double best = DBL_MAX;
        for (uint32_t e = 0; e < w->ne; e++) best = fmin(best, ref_dist(P, w->nodes + 2*w->edges[2*e], w->nodes + 2*w->edges[2*e+1], c));
        NEAR(r.distance, best, 1e-12 * (1 + best));
        CHECK(r.neirest_edge_id < w->ne);
        if (r.neirest_edge_id < w->ne) {                          // id and closest point coherent with the distance (ties allowed)
            double d = ref_dist(P, w->nodes + 2*w->edges[2*r.neirest_edge_id], w->nodes + 2*w->edges[2*r.neirest_edge_id+1], c);
            NEAR(d, r.distance, 1e-12 * (1 + d));
            NEAR(hypot(r.p[0]-P[0], r.p[1]-P[1]), r.distance, 1e-12 * (1 + d));
        }
        // ---- first intersection of a displacement
        double u = rnd();
        if (u < .3) pick(Q, w, snap);
        else if (snap > 0 && u < .6) { Q[0] = P[0]; Q[1] = P[1]; Q[rnd() < .5] = snap * floor(rnd() * (1/snap + 1)); }   // axis-aligned
        else { double s = rnd() < .5 ? .05 : .6; Q[0] = P[0] + (rnd()-.5)*s; Q[1] = P[1] + (rnd()-.5)*s; }
        double qn[4] = {P[0], P[1], Q[0], Q[1]}, d[2] = {Q[0]-P[0], Q[1]-P[1]}, bt = 2, t;
        int bh = 0;
        for (uint32_t e = 0; e < w->ne; e++)
            if (ref_hit(P, d, w->nodes + 2*w->edges[2*e], w->nodes + 2*w->edges[2*e+1], &t) && t < bt) { bt = t; bh = 1; }
        intersection_st h = quadtree_find_intersecting_edge(q, qn, 0, 1);
        CHECK(h.intersects == bh);
        if (h.intersects && bh) {
            NEAR(h.t, bt, 1e-9);
            CHECK(h.intersection_edge_id < w->ne);
            if (h.intersection_edge_id < w->ne)                    // the reported edge is really hit at that t (ties allowed)
                CHECK(ref_hit(P, d, w->nodes + 2*w->edges[2*h.intersection_edge_id], w->nodes + 2*w->edges[2*h.intersection_edge_id+1], &t) && fabs(t - h.t) < 1e-9);
        }
    }
    kill(q);
}

static void test_random_all(void) {
    static const uint32_t BD[3][2] = { {1, 32}, {4, 8}, {16, 3} };            // (bucket, max_depth): deep / medium / forced overflow
    for (int k = 0; k < 6; k++) {
        wall_t w = gen(k);
        for (int s = 0; s < 2; s++)
            for (int p = 0; p < 3; p++) {
                int before = nfail;
                check_random(&w, STRUCTS[s].build, BD[p][0], BD[p][1], k == 3 ? 1./8 : 0, 1500);
                if (nfail != before) printf("  ^ in: %s, %s, bucket=%u depth=%u\n", KIND[k], STRUCTS[s].name, BD[p][0], BD[p][1]);
            }
        wall_free(&w);
    }
}

// ------------------------------ 4. Scaling (Task 8): --bench ------------------------------
static double now(void) { return (double)clock() / CLOCKS_PER_SEC; }
static void bench(void) {
    printf("\n%8s %-9s %10s %13s %13s\n", "edges", "struct", "build[ms]", "nearest[us]", "segment[us]");
    uint32_t sizes[] = {1000, 10000, 100000}; int nq = 20000;
    for (int si = 0; si < 3; si++) {
        uint32_t n = sizes[si];
        double* nd = malloc(2 * n * sizeof(double)); uint32_t* ed = malloc(2 * n * sizeof(uint32_t));
        for (uint32_t i = 0; i < n; i++) {                                            // circular wall (curved boundary)
            nd[2*i] = .5 + .4*cos(2*M_PI*i/n); nd[2*i+1] = .5 + .4*sin(2*M_PI*i/n);
            ed[2*i] = i; ed[2*i+1] = (i+1) % n;
        }
        for (int s = 0; s < 3; s++) {
            double t0 = now(); quadtree_st* q = NULL; double sink = 0;
            if (s < 2) q = make(STRUCTS[s].build, nd, n, ed, n, 8, 32);
            double t1 = now();
            int m = s == 2 ? (n <= 10000 ? 500 : 0) : nq;                             // brute force only on small walls
            for (int i = 0; i < m; i++) {
                double P[2] = {rnd(), rnd()}, c[2];
                if (s < 2) sink += quadtree_find_closest_edge(q, P[0], P[1]).distance;
                else { double b = DBL_MAX; for (uint32_t e = 0; e < n; e++) b = fmin(b, ref_dist(P, nd + 2*ed[2*e], nd + 2*ed[2*e+1], c)); sink += b; }
            }
            double t2 = now();
            for (int i = 0; i < m; i++) {
                double P[2] = {rnd(), rnd()}, d[2] = {(rnd()-.5)*.04, (rnd()-.5)*.04}, t;
                if (s < 2) { double qn[4] = {P[0], P[1], P[0]+d[0], P[1]+d[1]}; sink += quadtree_find_intersecting_edge(q, qn, 0, 1).intersects; }
                else for (uint32_t e = 0; e < n; e++) sink += ref_hit(P, d, nd + 2*ed[2*e], nd + 2*ed[2*e+1], &t);
            }
            double t3 = now();
            printf("%8u %-9s %10.2f %13.3f %13.3f%s\n", n, s < 2 ? STRUCTS[s].name : "brute", s < 2 ? 1e3*(t1-t0) : 0.,
                   m ? 1e6*(t2-t1)/m : 0., m ? 1e6*(t3-t2)/m : 0., sink < 0 ? "!" : "");
            if (q) kill(q);
        }
        free(nd); free(ed);
    }
}

int main(int argc, char** argv) {
    test_bbox();
    test_single_edge();
    test_tank();
    test_degenerate();
    test_rebuild();
    test_random_all();
    printf("%d checks, %d failures\n", nchk, nfail);
    if (argc > 1 && !strcmp(argv[1], "--bench")) bench();
    return nfail ? 1 : 0;
}