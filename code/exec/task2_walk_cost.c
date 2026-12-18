// Task 2: walking cost, Hilbert vs unsorted insertion. Output: CSV on stdout.
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "student_triangulation.h"
#include <sys/stat.h> 

static double run(uint32_t n, double const * pts, int unsorted, double * steps_per_pt) {
    mesh_st m = {0};
    m.nnodes = n;
    m.nodes  = malloc(2 * (size_t)n * sizeof(double));
    for (uint32_t i = 0; i < 2*n; i++) m.nodes[i] = pts[i];
    g_unsorted_insertion = unsorted;
    mesh_walk_reset();
    clock_t t0 = clock();
    mesh_triangulate(&m);
    double dt = (double)(clock() - t0) / CLOCKS_PER_SEC;
    *steps_per_pt = (double)mesh_walk_steps() / n;
    free(m.nodes); free(m.elems); free(m.opposite);
    return dt;
}

// usage: ./task2_walk_cost [output_dir]   (default: ../results, i.e. code/results when run from code/build)
int main(int argc, char ** argv) {
    char const * dir = argc > 1 ? argv[1] : "../results";
    mkdir(dir, 0755);                                   // ok if it already exists
    char path[512]; snprintf(path, sizeof path, "%s/walk.csv", dir);
    FILE * f = fopen(path, "w");
    if (!f) { perror(path); return 1; }

    srand(1);
    fprintf(f, "n,steps_hilbert,steps_unsorted,time_hilbert,time_unsorted\n");
    // Warning 10 000 000 takes very long for unsorted (but is quite fast for hilbert)
    for (uint32_t n = 100; n <= 1000000; n *= 10) {
        double * p = malloc(2 * (size_t)n * sizeof(double));
        for (uint32_t i = 0; i < 2*n; i++) p[i] = rand() / (double)RAND_MAX;
        double sh, su;
        double th = run(n, p, 0, &sh), tu = run(n, p, 1, &su);
        fprintf(f, "%u,%.3f,%.3f,%.4f,%.4f\n", n, sh, su, th, tu);
        fflush(f);
        free(p);
    }
    fclose(f);
    printf("written: %s\n", path);
    return 0;
}