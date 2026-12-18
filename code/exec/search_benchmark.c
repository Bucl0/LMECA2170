#include <float.h>
// Task 8: validation against exhaustive scan + scaling of query cost.
// Usage: ./3_3_search_benchmark > results/task8.csv   (validation summary on stderr)
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include "student_spatial_search.h"

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
static double urand(void) { return rand() / (RAND_MAX + 1.0); }

// ---- independent brute-force references (deliberately NOT sharing code with the quadtree) ----
static double bf_dist(double const* X, uint32_t const* E, uint32_t ne, double px, double py) {
    double best = DBL_MAX;
    for (uint32_t e = 0; e < ne; e++) {
        double const *a = X + 2*E[2*e], *b = X + 2*E[2*e+1];
        double ex = b[0]-a[0], ey = b[1]-a[1], l2 = ex*ex + ey*ey;
        double t = l2 > 0 ? ((px-a[0])*ex + (py-a[1])*ey) / l2 : 0; t = fmin(1, fmax(0, t));
        best = fmin(best, hypot(px - a[0] - t*ex, py - a[1] - t*ey));
    }
    return best;
}
static double bf_hit(double const* X, uint32_t const* E, uint32_t ne, double const* p, double const* d) {
    double tmin = 2;                                    // generic position: proper crossings only
    for (uint32_t e = 0; e < ne; e++) {
        double const *a = X + 2*E[2*e], *b = X + 2*E[2*e+1];
        double ex = b[0]-a[0], ey = b[1]-a[1], den = d[0]*ey - d[1]*ex;
        if (den == 0) continue;
        double t = ((a[0]-p[0])*ey - (a[1]-p[1])*ex) / den, u = ((a[0]-p[0])*d[1] - (a[1]-p[1])*d[0]) / den;
        if (t >= 0 && t <= 1 && u >= 0 && u <= 1 && t < tmin) tmin = t;
    }
    return tmin;
}

int main(void) {
    srand(1);
    uint32_t sizes[] = {100, 300, 1000, 3000, 10000, 30000, 100000};
    const uint32_t M = 20000;                           // queries ("particles") per measurement
    int bad = 0;
    printf("nedges,t_quadtree_us,t_hilbert_us,t_brute_us,ix_quadtree_us,ix_hilbert_us,ix_brute_us\n");
    for (int s = 0; s < 7; s++) {
        uint32_t ne = sizes[s], nn = 2 * ne;
        double len = 2.0 / sqrt((double)ne);            // wall segment length ~ mean spacing
        double* X = malloc(2 * nn * sizeof *X); uint32_t* E = malloc(2 * ne * sizeof *E);
        for (uint32_t e = 0; e < ne; e++) {
            double x = urand(), y = urand(), a = 6.2831853 * urand();
            X[4*e] = x; X[4*e+1] = y; X[4*e+2] = x + len*cos(a); X[4*e+3] = y + len*sin(a);
            E[2*e] = 2*e; E[2*e+1] = 2*e+1;
        }
        double* q = malloc(4 * M * sizeof *q);          // query point + displacement (|d| ~ len)
        for (uint32_t i = 0; i < M; i++) { q[4*i] = urand(); q[4*i+1] = urand();
            double a = 6.2831853 * urand(); q[4*i+2] = len*cos(a); q[4*i+3] = len*sin(a); }
        quadtree_st* qt[2];
        for (int k = 0; k < 2; k++) { qt[k] = quadtree_new(8, 20); quadtree_set_edges(qt[k], X, E, nn, ne);
                                      k ? quadtree_build_hilbert(qt[k]) : quadtree_build(qt[k]); }
        double tn[3] = {0}, ti[3] = {0}, t0; uint32_t nchk = ne > 30000 ? 500 : M;   // brute force: subsample for big N
        for (int k = 0; k < 2; k++) {
            t0 = now(); double acc = 0;
            for (uint32_t i = 0; i < M; i++) acc += quadtree_find_closest_edge(qt[k], q[4*i], q[4*i+1]).distance;
            tn[k] = (now() - t0) / M * 1e6;
            t0 = now();
            for (uint32_t i = 0; i < M; i++) {          // intersection query through a 2-node scratch array
                double P[4] = {q[4*i], q[4*i+1], q[4*i]+q[4*i+2], q[4*i+1]+q[4*i+3]};
                acc += quadtree_find_intersecting_edge(qt[k], P, 0, 1).t;
            }
            ti[k] = (now() - t0) / M * 1e6;
            // ---- validation on nchk queries ----
            for (uint32_t i = 0; i < nchk; i++) {
                double dref = bf_dist(X, E, ne, q[4*i], q[4*i+1]);
                neirest_edge_st r = quadtree_find_closest_edge(qt[k], q[4*i], q[4*i+1]);
                if (fabs(r.distance - dref) > 1e-12) { bad++; fprintf(stderr, "NN mismatch N=%u tree=%d\n", ne, k); }
                double P[4] = {q[4*i], q[4*i+1], q[4*i]+q[4*i+2], q[4*i+1]+q[4*i+3]}, d[2] = {q[4*i+2], q[4*i+3]};
                double tref = bf_hit(X, E, ne, P, d);
                intersection_st h = quadtree_find_intersecting_edge(qt[k], P, 0, 1);
                if (h.intersects != (tref <= 1) || (h.intersects && fabs(h.t - tref) > 1e-9)) { bad++; fprintf(stderr, "IX mismatch N=%u tree=%d\n", ne, k); }
            }
            if (acc < 0) puts("");                      // keep the optimizer honest
        }
        t0 = now(); double acc = 0; uint32_t nb = 200;
        for (uint32_t i = 0; i < nb; i++) acc += bf_dist(X, E, ne, q[4*i], q[4*i+1]);
        tn[2] = (now() - t0) / nb * 1e6;
        t0 = now();
        for (uint32_t i = 0; i < nb; i++) { double P[2] = {q[4*i], q[4*i+1]}, d[2] = {q[4*i+2], q[4*i+3]}; acc += bf_hit(X, E, ne, P, d); }
        ti[2] = (now() - t0) / nb * 1e6;
        printf("%u,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f\n", ne, tn[0], tn[1], tn[2], ti[0], ti[1], ti[2]);
        if (acc < 0) puts("");
        for (int k = 0; k < 2; k++) { quadtree_destroy(qt[k]); free(qt[k]); }
        free(X); free(E); free(q);
    }
    fprintf(stderr, bad ? "VALIDATION FAILED: %d mismatches\n" : "VALIDATION OK: all queries match the exhaustive scan\n", bad);
    return bad != 0;
}