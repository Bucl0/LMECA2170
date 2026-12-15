// White-box tests for Tasks 1-3 (half-edge structure, Hilbert order, Bowyer-Watson)
#include "../src/student_triangulation.c"
#include <stdio.h>
#include <time.h>

#define PI 3.14159265358979323846
static int g_quiet = 0;
#define CHECK(c, ...) do { if (!(c)) { printf("    FAIL line %d: ", __LINE__); printf(__VA_ARGS__); \
                           printf("\n"); return 0; } } while (0)

// ------------------------------ generators ------------------------------
static uint64_t ts = 88172645463325252ull;
static double rnd(void) { ts ^= ts << 13; ts ^= ts >> 7; ts ^= ts << 17; return (double)(ts >> 11) / 9007199254740992.0; }
static double gauss(void) { double u = rnd(), v = rnd(); if (u < 1e-300) u = 1e-300; return sqrt(-2*log(u)) * cos(2*PI*v); }
static double * new_pts(uint32_t n) { return malloc(2 * (size_t)(n ? n : 1) * sizeof(double)); }

static double * gen_uniform(uint32_t n, double s, double off) {
    double * p = new_pts(n); for (uint32_t i = 0; i < 2*n; i++) p[i] = off + s * rnd(); return p; }
static double * gen_int(uint32_t n, uint32_t range) {          // tiny integer lattice: duplicates, collinear, cocircular
    double * p = new_pts(n); for (uint32_t i = 0; i < 2*n; i++) p[i] = floor(rnd() * range); return p; }
static double * gen_grid(uint32_t nx, uint32_t ny) {
    double * p = new_pts(nx*ny); for (uint32_t i = 0; i < nx; i++) for (uint32_t j = 0; j < ny; j++) { p[2*(i*ny+j)] = i; p[2*(i*ny+j)+1] = j; } return p; }
static double * gen_circle(uint32_t n) {
    double * p = new_pts(n); for (uint32_t i = 0; i < n; i++) { p[2*i] = cos(2*PI*i/n); p[2*i+1] = sin(2*PI*i/n); } return p; }
static double * gen_parabola(uint32_t n) {                      // all points on the hull
    double * p = new_pts(n); for (uint32_t i = 0; i < n; i++) { double x = -1 + 2.0*i/(n-1); p[2*i] = x; p[2*i+1] = x*x; } return p; }
static double * gen_clusters(uint32_t n) {                      // very different densities and scales
    double * p = new_pts(n);
    for (uint32_t i = 0; i < n; i++) { int c = i & 1; p[2*i] = (c ? 10 : 0) + (c ? 1e-2 : 1e-3) * gauss(); p[2*i+1] = (c ? 3 : 0) + (c ? 1e-2 : 1e-3) * gauss(); }
    return p; }
static double * gen_line(uint32_t n, double dx, double dy, int add_off_point) {
    double * p = new_pts(n); for (uint32_t i = 0; i < n; i++) { p[2*i] = i*dx; p[2*i+1] = i*dy; }
    if (add_off_point) { p[2*(n-1)] = n/2 + 0.5; p[2*(n-1)+1] = 1; } return p; }
static double * gen_dups(uint32_t nb, uint32_t rep) {           // each point repeated, then shuffled
    uint32_t n = nb*rep; double * b = gen_uniform(nb, 1, 0), * p = new_pts(n);
    for (uint32_t i = 0; i < n; i++) { p[2*i] = b[2*(i%nb)]; p[2*i+1] = b[2*(i%nb)+1]; }
    for (uint32_t i = n-1; i > 0; i--) { uint32_t j = (uint32_t)(rnd()*(i+1)); double x = p[2*i], y = p[2*i+1];
        p[2*i] = p[2*j]; p[2*i+1] = p[2*j+1]; p[2*j] = x; p[2*j+1] = y; }
    free(b); return p; }

// ------------------------------ reference helpers ------------------------------
static double const * g_pts;
static int cmp_pt(const void * a, const void * b) {
    uint32_t i = *(const uint32_t *)a, j = *(const uint32_t *)b;
    if (g_pts[2*i] != g_pts[2*j]) return g_pts[2*i] < g_pts[2*j] ? -1 : 1;
    if (g_pts[2*i+1] != g_pts[2*j+1]) return g_pts[2*i+1] < g_pts[2*j+1] ? -1 : 1;
    return 0; }
static uint32_t count_distinct(double * p, uint32_t n) {
    if (!n) return 0;
    uint32_t * id = malloc(n * sizeof(uint32_t)), d = 1;
    for (uint32_t i = 0; i < n; i++) id[i] = i;
    g_pts = p; qsort(id, n, sizeof(uint32_t), cmp_pt);
    for (uint32_t i = 1; i < n; i++) d += cmp_pt(&id[i-1], &id[i]) != 0;
    free(id); return d; }
static int all_collinear(double * p, uint32_t n, uint32_t nd) {  // no 2D triangulation expected
    if (nd < 3) return 1;
    uint32_t j = 1; while (p[2*j] == p[0] && p[2*j+1] == p[1]) j++;
    for (uint32_t k = 0; k < n; k++) if (orient2d(p, p + 2*j, p + 2*k) != 0) return 0;
    return 1; }

// ------------------------------ invariants ------------------------------
// Local structure: valid ids, symmetric twins with reversed endpoints, CCW triangles, no dead slots.
static int check_structure(mesh_st const * m) {
    uint32_t nt = m->nelems;
    CHECK(m->ndead == 0 && m->free_head == 0, "dead slots remain after compaction");
    for (uint32_t t = 0; t < nt; t++) {
        uint32_t const * v = m->elems + 3*t;
        for (int k = 0; k < 3; k++) {
            uint32_t he = 3*t + k; int32_t o = m->opposite[he];
            CHECK(v[k] < m->nnodes, "tri %u: vertex id %u out of range (ghost left?)", t, v[k]);
            if (o < 0) continue;
            CHECK((uint32_t)o < 3*nt, "tri %u: twin %d out of range", t, o);
            CHECK(m->opposite[o] == (int32_t)he, "he %u: twin not symmetric", he);
            CHECK(he_org(m, o) == he_dst(m, he) && he_dst(m, o) == he_org(m, he), "he %u: twin endpoints not reversed", he);
            CHECK((uint32_t)o / 3 != t, "tri %u glued to itself", t);
        }
        CHECK(orient2d(XY(m,v[0]), XY(m,v[1]), XY(m,v[2])) > 0, "tri %u is not strictly CCW", t);
    }
    return 1; }

// Global properties of DT(S): every distinct point used, Euler, convex hull, (locally / globally) Delaunay.
static int check_global(mesh_st const * m, uint32_t nd, int brute) {
    uint32_t nt = m->nelems, nb = 0, nv = 0;
    uint8_t * used = calloc(m->nnodes, 1); uint32_t * vs = malloc(m->nnodes * sizeof(uint32_t));
    for (uint32_t he = 0; he < 3*nt; he++) { used[m->elems[he]] = 1; nb += m->opposite[he] < 0; }
    for (uint32_t i = 0; i < m->nnodes; i++) if (used[i]) vs[nv++] = i;
    CHECK(nv == nd, "%u vertices used but %u distinct points", nv, nd);
    CHECK((int64_t)nt == 2*(int64_t)nv - 2 - (int64_t)nb, "Euler: nt=%u, nv=%u, nb=%u (expected nt=2nv-2-nb)", nt, nv, nb);
    for (uint32_t he = 0; he < 3*nt; he++) {
        if (m->opposite[he] < 0)                                  // boundary edge: all points on its left or on it
            for (uint32_t q = 0; q < nv; q++)
                CHECK(orient2d(XY(m,he_org(m,he)), XY(m,he_dst(m,he)), XY(m,vs[q])) >= 0, "boundary he %u is not a hull edge", he);
        else if ((int32_t)he < m->opposite[he]) {                 // each interior edge once: local Delaunay test
            uint32_t const * v = m->elems + 3*(he/3); uint32_t o = m->opposite[he];
            uint32_t d = m->elems[3*(o/3) + (o%3 + 2) % 3];
            CHECK(incircle(XY(m,v[0]), XY(m,v[1]), XY(m,v[2]), XY(m,d)) <= 0, "edge of he %u is not locally Delaunay", he);
        }
    }
    if (brute)                                                    // empty-circumcircle property against all points
        for (uint32_t t = 0; t < nt; t++) for (uint32_t q = 0; q < nv; q++) {
            uint32_t const * v = m->elems + 3*t;
            CHECK(incircle(XY(m,v[0]), XY(m,v[1]), XY(m,v[2]), XY(m,vs[q])) <= 0, "point %u inside circumcircle of tri %u", vs[q], t);
        }
    free(used); free(vs); return 1; }

// ------------------------------ end-to-end case ------------------------------
static int run_case(const char * name, double * pts, uint32_t n, int brute) {
    mesh_st m = {0}; m.nodes = pts; m.nnodes = n;
    uint32_t nd = count_distinct(pts, n); int empty = all_collinear(pts, n, nd);
    walk_steps = 0; clock_t c0 = clock();
    mesh_triangulate(&m);
    double ms = 1e3 * (clock() - c0) / CLOCKS_PER_SEC, ws = n ? (double)walk_steps / n : 0;
    int ok = empty ? (m.nelems == 0) : (check_structure(&m) && check_global(&m, nd, brute));
    if (empty && m.nelems) printf("    FAIL: degenerate input must give 0 triangles, got %u\n", m.nelems);
    if (ok) {                                                     // same input again: memory reuse path
        uint32_t nt = m.nelems; mesh_triangulate(&m);
        ok = m.nelems == nt && (empty || (check_structure(&m) && check_global(&m, nd, 0)));
        if (!ok) printf("    FAIL on re-triangulation with reused memory (nt %u -> %u)\n", nt, m.nelems);
    }
    if (!ok || !g_quiet)
        printf("%s %-26s n=%-7u nt=%-7u %8.1f ms  walk/pt=%.1f\n", ok ? "PASS" : "FAIL", name, n, m.nelems, ms, ws);
    free(m.elems); free(m.opposite); return ok; }

// ------------------------------ unit tests ------------------------------
static int unit_halfedge(void) {
    mesh_st m = {0};
    // Example of the statement: t0=(0,1,2), t1=(0,2,3), only half-edges 2 and 3 are twins
    uint32_t t0 = tri_add(&m, 0, 1, 2), t1 = tri_add(&m, 0, 2, 3);
    he_link(&m, he_find(&m, t0, 2, 0), he_find(&m, t1, 0, 2));
    int32_t exp[6] = {-1, -1, 3, 2, -1, -1};
    for (int i = 0; i < 6; i++) CHECK(m.opposite[i] == exp[i], "opposite[%d]=%d, expected %d", i, m.opposite[i], exp[i]);
    CHECK(he_next(2) == 0 && he_next(0) == 1 && he_next(5) == 3, "he_next");
    CHECK(he_prev(0) == 2 && he_prev(4) == 3 && he_prev(5) == 4 && he_tri(5) == 1, "he_prev / he_tri");
    CHECK(he_org(&m,3) == 0 && he_dst(&m,3) == 2 && he_twin(&m,2) == 3, "org/dst/twin");
    int32_t nb[3], tt[2]; tri_neighbors(&m, 0, nb);
    CHECK(nb[0] == -1 && nb[1] == -1 && nb[2] == 1 && tri_neighbor(&m, 1, 0) == 0, "tri_neighbors");
    he_triangles(&m, 2, tt); CHECK(tt[0] == 0 && tt[1] == 1, "he_triangles interior");
    he_triangles(&m, 0, tt); CHECK(tt[0] == 0 && tt[1] == -1, "he_triangles boundary");
    CHECK(tri_vertices(&m, 1)[0] == 0 && tri_vertices(&m, 1)[1] == 2 && tri_vertices(&m, 1)[2] == 3, "tri_vertices");
    CHECK(he_find(&m, t0, 1, 0) == -1 && he_find(&m, t0, 1, 2) == 1, "he_find");

    // Ghost normalisation: ghost always in slot 2, cyclic permutation (same orientation)
    uint32_t g1 = tri_add(&m, HE_GHOST, 5, 6), g2 = tri_add(&m, 5, HE_GHOST, 6), g3 = tri_add(&m, 5, 6, HE_GHOST);
    CHECK(m.elems[3*g1] == 5 && m.elems[3*g1+1] == 6 && m.elems[3*g1+2] == HE_GHOST, "ghost rotation (G,5,6)");
    CHECK(m.elems[3*g2] == 6 && m.elems[3*g2+1] == 5 && m.elems[3*g2+2] == HE_GHOST, "ghost rotation (5,G,6)");
    CHECK(tri_is_ghost(&m, g1) && tri_is_ghost(&m, g2) && tri_is_ghost(&m, g3) && !tri_is_ghost(&m, t0), "tri_is_ghost");

    // Free list: slots are reused (LIFO), nelems does not grow, new triangles start without twins
    uint32_t ne = m.nelems;
    tri_remove(&m, t1); tri_remove(&m, g1);
    CHECK(tri_is_dead(&m, t1) && tri_is_dead(&m, g1) && m.ndead == 2, "tri_remove");
    uint32_t r1 = tri_add(&m, 7, 8, 9), r2 = tri_add(&m, 7, 9, 10);
    CHECK(r1 == g1 && r2 == t1 && m.ndead == 0 && m.nelems == ne, "free list reuse (got %u,%u)", r1, r2);
    CHECK(m.opposite[3*r1] == -1 && m.opposite[3*r1+2] == -1 && m.elems[3*r1+1] == 8, "recycled slot not reset");

    // Growth: realloc must keep contents
    for (uint32_t i = 0; i < 5000; i++) tri_add(&m, i, i+1, i+2);
    CHECK(m.cap >= m.nelems && m.elems[3*(m.nelems-1)] == 4999 && m.elems[3*t0+1] == 1, "growth lost data");
    free(m.elems); free(m.opposite); return 1; }

static int unit_delete_and_boundary(void) {
    uint32_t n = 300; double * p = gen_uniform(n, 1, 0);
    mesh_st m = {0}; m.nodes = p; m.nnodes = n; mesh_triangulate(&m);
    uint32_t nt = m.nelems;
    uint32_t * el = malloc(3*nt*4), * map = malloc(nt*4), kept = 0; int32_t * op = malloc(3*nt*4); uint8_t * del = malloc(nt);
    memcpy(el, m.elems, 3*nt*4); memcpy(op, m.opposite, 3*nt*4);
    for (uint32_t t = 0; t < nt; t++) { del[t] = rnd() < 0.3; map[t] = del[t] ? UINT32_MAX : kept++; }
    uint32_t r = mesh_delete_elements(&m, del);
    CHECK(r == kept && m.nelems == kept, "returned %u, nelems %u, expected %u", r, m.nelems, kept);
    CHECK(check_structure(&m), "structure after deletion");
    for (uint32_t t = 0; t < nt; t++) if (!del[t])                // order preserved, twins remapped, removed neighbours -> -1
        for (int k = 0; k < 3; k++) {
            int32_t o = op[3*t+k], e = (o < 0 || del[o/3]) ? -1 : (int32_t)(3*map[o/3] + o%3);
            CHECK(m.elems[3*map[t]+k] == el[3*t+k] && m.opposite[3*map[t]+k] == e, "tri %u edge %d wrongly remapped", t, k);
        }
    boundary_st b = mesh_get_boundary(&m); uint32_t c = 0;
    for (uint32_t he = 0; he < 3*m.nelems; he++) if (m.opposite[he] < 0) {
        CHECK(c < b.nedges && b.edges[2*c] == he_org(&m,he) && b.edges[2*c+1] == he_dst(&m,he), "boundary edge %u mismatch", c); c++; }
    CHECK(c == b.nedges, "boundary has %u edges, expected %u", b.nedges, c);
    free(b.edges);
    memset(del, 1, m.nelems);                                      // delete everything
    CHECK(mesh_delete_elements(&m, del) == 0 && m.nelems == 0, "delete all");
    free(el); free(op); free(map); free(del); free(m.elems); free(m.opposite); free(p); return 1; }

#ifndef UNSORTED_INSERTION
static int is_perm(uint32_t const * o, uint32_t n) {
    uint8_t * s = calloc(n, 1); int ok = 1;
    for (uint32_t i = 0; i < n; i++) { if (o[i] >= n || s[o[i]]) { ok = 0; break; } s[o[i]] = 1; }
    free(s); return ok; }
static double tour(double const * p, uint32_t const * o, uint32_t n) {
    double s = 0; for (uint32_t i = 1; i < n; i++) s += hypot(p[2*o[i]] - p[2*o[i-1]], p[2*o[i]+1] - p[2*o[i-1]+1]); return s; }

static int unit_hilbert(void) {
    uint32_t n = 10000; double * p = gen_uniform(n, 1, 0);
    uint32_t * o = hilbert_order(p, n), * id = malloc(n * 4);
    CHECK(is_perm(o, n), "hilbert_order is not a permutation");
    for (uint32_t i = 0; i < n; i++) id[i] = i;
    double h = tour(p, o, n), u = tour(p, id, n);
    CHECK(h < 0.1 * u, "poor locality: Hilbert tour %g vs unsorted %g", h, u);
    free(o); for (uint32_t i = 0; i < 2*n; i++) p[i] = 0.5;       // zero extent must not divide by zero
    o = hilbert_order(p, n); CHECK(is_perm(o, n), "degenerate extent: not a permutation");
    CHECK(hilbert_key(0, 0) == 0 && hilbert_key(65535, 0) == 0xFFFFFFFFu, "curve must start at (0,0) and end at (n-1,0)");
    free(o); free(id); free(p); return 1; }
#endif

#define TEST(f) do { int ok_ = f; printf("%s %s\n", ok_ ? "PASS" : "FAIL", #f); fails += !ok_; } while (0)
#define CASE(name, gen, n, brute) do { double * p_ = gen; fails += !run_case(name, p_, n, brute); free(p_); } while (0)

int main(void) {
    int fails = 0;
    TEST(unit_halfedge()); TEST(unit_delete_and_boundary());
#ifndef UNSORTED_INSERTION
    TEST(unit_hilbert());
#endif
    // --- tiny / degenerate inputs
    double e[6] = {0,0, 1,0, 0,1}, cw[6] = {0,0, 0,1, 1,0}, sq[8] = {0,0, 1,0, 1,1, 0,1};
    fails += !run_case("n=0", e, 0, 1);  fails += !run_case("n=1", e, 1, 1);  fails += !run_case("n=2", e, 2, 1);
    fails += !run_case("triangle CCW", e, 3, 1); fails += !run_case("triangle CW", cw, 3, 1);
    fails += !run_case("square (cocircular)", sq, 4, 1);
    CASE("collinear horizontal", gen_line(100, 1, 0, 0), 100, 1);
    CASE("collinear diagonal", gen_line(100, 1, 2, 0), 100, 1);
    CASE("collinear + 1 point (fan)", gen_line(100, 1, 0, 1), 100, 1);
    CASE("all points identical", gen_uniform(50, 0, 3.0), 50, 1);
    // --- degenerate but valid: cocircular, collinear hull vertices, duplicates, extreme scales
    CASE("grid 30x30", gen_grid(30, 30), 900, 1);
    CASE("grid 200x200", gen_grid(200, 200), 40000, 0);
    CASE("circle 500", gen_circle(500), 500, 1);
    CASE("parabola 1000 (hull=n)", gen_parabola(1000), 1000, 1);
    CASE("duplicates x3", gen_dups(500, 3), 1500, 1);
    CASE("large offset 1e8", gen_uniform(2000, 1e-3, 1e8), 2000, 1);
    CASE("tiny scale 1e-6", gen_uniform(2000, 1e-6, 0), 2000, 1);
    CASE("two clusters", gen_clusters(20000), 20000, 0);
    // --- random uniform, growing sizes
    CASE("uniform", gen_uniform(4, 1, 0), 4, 1);    CASE("uniform", gen_uniform(5, 1, 0), 5, 1);
    CASE("uniform", gen_uniform(10, 1, 0), 10, 1);  CASE("uniform", gen_uniform(100, 1, 0), 100, 1);
    CASE("uniform", gen_uniform(1000, 1, 0), 1000, 1);
    CASE("uniform", gen_uniform(50000, 1, 0), 50000, 0);
    CASE("uniform", gen_uniform(300000, 1, 0), 300000, 0);

    // --- fuzz: tiny integer lattices (maximum degeneracy), checked by brute force
    int ff = 0; g_quiet = 1;
    for (int it = 0; it < 3000 && ff < 5; it++) {
        uint32_t n = 3 + (uint32_t)(rnd() * 40), range = 2 + (uint32_t)(rnd() * 7);
        double * p = gen_int(n, range);
        if (!run_case("fuzz", p, n, 1)) { printf("    ^ fuzz iteration %d (n=%u, range=%u)\n", it, n, range); ff++; }
        free(p);
    }
    g_quiet = 0; printf("%s fuzz 3000 integer-lattice clouds\n", ff ? "FAIL" : "PASS"); fails += ff > 0;

    // --- reuse of one mesh object with different inputs (smaller, then degenerate)
    { mesh_st m = {0}; double * a = gen_uniform(1000, 1, 0), * b = gen_uniform(50, 1, 0), * c = gen_line(30, 1, 1, 0);
      m.nodes = a; m.nnodes = 1000; mesh_triangulate(&m); int ok = check_structure(&m) && check_global(&m, 1000, 0);
      m.nodes = b; m.nnodes = 50;   mesh_triangulate(&m); ok = ok && check_structure(&m) && check_global(&m, 50, 1);
      m.nodes = c; m.nnodes = 30;   mesh_triangulate(&m); ok = ok && m.nelems == 0;
      printf("%s mesh object reused across inputs\n", ok ? "PASS" : "FAIL"); fails += !ok;
      free(m.elems); free(m.opposite); free(a); free(b); free(c); }

    printf("\n%d failure(s)\n", fails); return fails != 0;
}