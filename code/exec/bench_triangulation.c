// Usage: bench_triangulation <uniform|disk|line> <n> [reps]
// Prints: dist,n,best_time_seconds,nelems
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "student_triangulation.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void gen_uniform(uint32_t n, double *p) {
    for (uint32_t i = 0; i < n; ++i) {
        p[2*i] = (double)rand() / RAND_MAX;
        p[2*i+1] = (double)rand() / RAND_MAX;
    }
}
static void gen_disk(uint32_t n, double *p) {
    double phi = (1.0 + sqrt(5.0)) / 2.0;
    for (uint32_t i = 0; i < n; ++i) {
        double th = i * 2.0 * M_PI * (1.0 - 1.0/phi), r = sqrt((i + 0.5) / n);
        p[2*i] = r * cos(th);  p[2*i+1] = r * sin(th);
    }
}
static void gen_line(uint32_t n, double *p, double eps) {   // n-1 points on a line + 1 point eps above
    for (uint32_t i = 0; i + 1 < n; ++i) { p[2*i] = i; p[2*i+1] = 0.0; }
    p[2*(n-1)] = 0.0;  p[2*(n-1)+1] = eps;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: %s <uniform|disk|line> <n> [reps]\n", argv[0]); return 1; }
    const char *dist = argv[1];
    uint32_t n = (uint32_t)strtoull(argv[2], NULL, 10);
    int reps = argc > 3 ? atoi(argv[3]) : 1;
    srand(42);

    double *nodes = malloc(2 * (size_t)n * sizeof *nodes);
    if (!nodes) return 2;
    if      (!strcmp(dist, "uniform")) gen_uniform(n, nodes);
    else if (!strcmp(dist, "disk"))    gen_disk(n, nodes);
    else if (!strcmp(dist, "line"))    gen_line(n, nodes, 1e-8);
    else { fprintf(stderr, "unknown dist\n"); return 1; }

    mesh_st mesh = { .nodes = nodes, .nnodes = n };
    double best = 1e300;
    for (int r = 0; r < reps; ++r) {          // best of reps (first call also pays exactinit + allocation)
        struct timespec t0, t1;
        timespec_get(&t0, TIME_UTC);
        mesh_triangulate(&mesh);
        timespec_get(&t1, TIME_UTC);
        double t = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) * 1e-9;
        if (t < best) best = t;
    }
    printf("%s,%u,%.6f,%u\n", dist, n, best, mesh.nelems);
    free(mesh.elems); free(mesh.opposite); free(nodes);
    return 0;
}