// Comparaison alpha shape: base / Chew AVANT alpha / Chew APRES alpha.
// Usage: task_compare [points.txt ("x y" par ligne)] [alpha=0.1] [name=letterC] [hfactor=1] [nmax=500]
// Sortie: out_<name>_{base,before,after}.txt (1 triangle/ligne: x0 y0 x1 y1 x2 y2) et stats_<name>.csv
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "student_triangulation.h"

#define RHO 1.42   // = CHEW_RHO de student_triangulation.c (mauvais si R/lmin > RHO)

// Nuage de points de secours: une lettre "C" (anneau ouvert vers la droite)
static double * letter_c(uint32_t n) {
    double * P = malloc(2 * (size_t)n * sizeof *P); srand(1);
    for (uint32_t k = 0; k < n;) {
        double x = 2.0*rand()/RAND_MAX - 1, y = 2.0*rand()/RAND_MAX - 1, r = hypot(x, y);
        if (r > 0.6 && r < 1 && fabs(atan2(y, x)) > 0.7) { P[2*k] = x; P[2*k+1] = y; k++; }
    }
    return P;
}

// Maillage de Delaunay + champ de taille h_i = hf * longueur moyenne des aretes incidentes au noeud i,
// calculee UNIQUEMENT sur les triangles R <= alpha (sinon les longues aretes qui traversent le creux du C gonflent h).
static mesh_st make(double const * P, uint32_t n, double hf, double alpha) {
    mesh_st m = {0};
    m.nodes = malloc(2 * (size_t)n * sizeof(double)); memcpy(m.nodes, P, 2 * (size_t)n * sizeof(double));
    m.nnodes = n;
    mesh_triangulate(&m);
    m.size_field = calloc(n, sizeof(double));
    uint32_t * cnt = calloc(n, sizeof *cnt), ne = 0; double sum = 0;
    for (uint32_t t = 0; t < m.nelems; t++) {
        uint32_t const * v = tri_vertices(&m, t); double l[3]; double const * X = m.nodes;
        for (int k = 0; k < 3; k++) { uint32_t a = v[k], b = v[(k+1)%3]; l[k] = hypot(X[2*a]-X[2*b], X[2*a+1]-X[2*b+1]); }
        double cr = fabs((X[2*v[1]]-X[2*v[0]])*(X[2*v[2]+1]-X[2*v[0]+1]) - (X[2*v[1]+1]-X[2*v[0]+1])*(X[2*v[2]]-X[2*v[0]]));
        if (cr == 0 || l[0]*l[1]*l[2] / (2*cr) > alpha) continue;      // triangle hors alpha shape: ignore
        for (int k = 0; k < 3; k++) {
            uint32_t a = v[k], b = v[(k+1)%3];
            m.size_field[a] += l[k]; m.size_field[b] += l[k]; cnt[a]++; cnt[b]++; sum += l[k]; ne++;
        }
    }
    double g = ne ? sum / ne : 1.0;                                    // moyenne globale pour les noeuds sans triangle R <= alpha
    for (uint32_t i = 0; i < n; i++) m.size_field[i] = hf * (cnt[i] ? m.size_field[i] / cnt[i] : g);
    free(cnt);
    return m;
}

// Statistiques: nb triangles, angle min (deg), nb de triangles avec R/lmin > RHO, nb "bad" au sens de mesh_quality
static void report(mesh_st const * m, char const * tag, uint32_t nadd, FILE * csv) {
    uint32_t nt = 0, fail = 0, nbad; double amin = 90, dummy;
    for (uint32_t t = 0; t < m->nelems; t++) {
        if (tri_is_dead(m, t)) continue;
        nt++;
        uint32_t const * v = tri_vertices(m, t);
        double const * a = m->nodes + 2*v[0], * b = m->nodes + 2*v[1], * c = m->nodes + 2*v[2];
        double cr = fabs((b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0]));
        double la = hypot(b[0]-a[0], b[1]-a[1]), lb = hypot(c[0]-b[0], c[1]-b[1]), lc = hypot(a[0]-c[0], a[1]-c[1]);
        if (cr == 0) { fail++; amin = 0; continue; }            // triangle plat: angle 0, R infini
        double R = la*lb*lc / (2*cr), l = fmin(fmin(la, lb), lc);
        fail += R / l > RHO;
        double ang = asin(fmin(1.0, l / (2*R))) * 180 / M_PI;   // sin(theta_min) = lmin / 2R
        if (ang < amin) amin = ang;
    }
    mesh_quality(m, &nbad, &dummy);
    printf("%-8s tri=%6u  angle_min=%6.2f  fail_rho=%6u (%.1f%%)  bad(rho|taille)=%6u  noeuds_ajoutes=%u\n",
           tag, nt, amin, fail, nt ? 100.0*fail/nt : 0.0, nbad, nadd);
    fprintf(csv, "%s,%u,%.4f,%u,%u,%u\n", tag, nt, amin, fail, nbad, nadd);
}

static void dump(mesh_st const * m, char const * fn) {
    FILE * f = fopen(fn, "w");
    for (uint32_t t = 0; t < m->nelems; t++) {
        if (tri_is_dead(m, t)) continue;
        uint32_t const * v = tri_vertices(m, t);
        for (int k = 0; k < 3; k++) fprintf(f, "%.9g %.9g%c", m->nodes[2*v[k]], m->nodes[2*v[k]+1], k < 2 ? ' ' : '\n');
    }
    fclose(f);
}

static void done(mesh_st * m) { free(m->nodes); free(m->size_field); free(m->elems); free(m->opposite); }

int main(int argc, char ** argv) {
    char const * name = argc > 3 ? argv[3] : "letterC";
    double alpha = argc > 2 ? atof(argv[2]) : 0.1, hf = argc > 4 ? atof(argv[4]) : 1.0;
    uint32_t n = 0; double * P = NULL;
    if (argc > 1 && strcmp(argv[1], "-")) {
        FILE * f = fopen(argv[1], "r"); if (!f) { perror(argv[1]); return 1; }
        uint32_t cap = 0; double x, y;
        while (fscanf(f, "%lf %lf", &x, &y) == 2) {
            if (n == cap) { cap = cap ? 2*cap : 1024; P = realloc(P, 2 * (size_t)cap * sizeof *P); }
            P[2*n] = x; P[2*n+1] = y; n++;
        }
        fclose(f);
        uint32_t nmax = argc > 5 ? (uint32_t)atoi(argv[5]) : 500;   // sous-echantillonnage regulier
        if (n > nmax) { uint32_t k = 0; for (uint32_t i = 0; i < nmax; i++) { uint32_t j = (uint32_t)((uint64_t)i * n / nmax); P[2*k] = P[2*j]; P[2*k+1] = P[2*j+1]; k++; } n = nmax; }
    } else { n = argc > 5 ? (uint32_t)atoi(argv[5]) : 500; P = letter_c(n); }

    char fn[256]; snprintf(fn, sizeof fn, "stats_%s.csv", name);
    FILE * csv = fopen(fn, "w"); fprintf(csv, "case,ntri,min_angle,fail_rho,bad,added\n");
    printf("%u points, alpha=%g\n", n, alpha);

    // (1) base: Delaunay seul, SANS alpha shape
    mesh_st A = make(P, n, hf, alpha);
    report(&A, "base", 0, csv); snprintf(fn, sizeof fn, "out_%s_base.txt", name); dump(&A, fn);

    // (2) Chew AVANT: Delaunay -> raffinement -> alpha shape
    mesh_st B = make(P, n, hf, alpha);
    uint32_t addB = mesh_adapt(&B, NULL, 0);
    mesh_alpha_shape(&B, NULL, alpha, ALPHA_AVG);
    report(&B, "before", addB, csv); snprintf(fn, sizeof fn, "out_%s_before.txt", name); dump(&B, fn);

    // (3) Chew APRES: Delaunay -> alpha shape -> raffinement (le bord de l'alpha shape est protege)
    mesh_st C = make(P, n, hf, alpha);
    mesh_alpha_shape(&C, NULL, alpha, ALPHA_AVG);
    uint32_t addC = mesh_adapt(&C, NULL, 0);
    report(&C, "after", addC, csv); snprintf(fn, sizeof fn, "out_%s_after.txt", name); dump(&C, fn);

    fclose(csv); done(&A); done(&B); done(&C); free(P);
    return 0;
}
