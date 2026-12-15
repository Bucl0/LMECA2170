// Suite de tests du raffinement de Chew. Build: voir commande dans la conversation.
#include "../src/student_triangulation.c"   // boîte blanche: accès aux fonctions static
#include <stdio.h>

#define PI  3.14159265358979323846
#define TOL 1e-9
static int nfail, nwarn, quiet;
#define CHECK(c, ...) do { if (!(c)) { nfail++; printf("  FAIL l.%d: ", __LINE__); printf(__VA_ARGS__); puts(""); } } while (0)
#define WARN(c, ...)  do { if (!(c)) { nwarn++; printf("  warn l.%d: ", __LINE__); printf(__VA_ARGS__); puts(""); } } while (0)

// ------------------------------ générateurs de points ------------------------------
static double rnd(void) { return rand() / (double)RAND_MAX; }

static double * pts_square(uint32_t side, uint32_t ni, uint32_t * n) {     // bord régulier + intérieur aléatoire
    double * p = malloc(2 * (4*side + ni) * sizeof *p); uint32_t k = 0;
    for (uint32_t i = 0; i < side; i++) { double s = i / (double)side;
        p[k++] = s; p[k++] = 0; p[k++] = 1; p[k++] = s; p[k++] = 1-s; p[k++] = 1; p[k++] = 0; p[k++] = 1-s; }
    for (uint32_t i = 0; i < ni; i++) { p[k++] = 0.02 + 0.96*rnd(); p[k++] = 0.02 + 0.96*rnd(); }
    *n = k / 2; return p;
}
static double * pts_lattice(uint32_t nx, uint32_t * n) {                   // (nx+1)^2 points, pas 1/nx
    double * p = malloc(2 * (nx+1) * (nx+1) * sizeof *p); uint32_t k = 0;
    for (uint32_t j = 0; j <= nx; j++) for (uint32_t i = 0; i <= nx; i++) { p[k++] = i/(double)nx; p[k++] = j/(double)nx; }
    *n = k / 2; return p;
}
static double * pts_annulus(uint32_t * n, uint32_t * nin) {                // 6 couronnes r=1..2, pas ~0.2
    double * p = malloc(2 * 400 * sizeof *p); uint32_t k = 0;
    for (int r = 0; r < 6; r++) {
        double rad = 1 + 0.2*r; uint32_t m = (uint32_t)(2*PI*rad/0.2 + 0.5); if (!r) *nin = m;
        for (uint32_t j = 0; j < m; j++) { double th = 2*PI*(j + 0.5*(r&1))/m; p[k++] = rad*cos(th); p[k++] = rad*sin(th); }
    }
    *n = k / 2; return p;
}

// ------------------------------ maillage de test ------------------------------
static mesh_st mk(double const * xy, uint32_t n, double h) {   // +16 places: tests boîte blanche sans realloc
    mesh_st m = {0}; m.nnodes = n;
    m.nodes = malloc((n + 16) * 2 * sizeof(double)); memcpy(m.nodes, xy, 2*n*sizeof(double));
    m.size_field = malloc((n + 16) * sizeof(double));
    for (uint32_t i = 0; i < n; i++) m.size_field[i] = h;
    return m;
}
static void rm(mesh_st * m) { free(m->nodes); free(m->size_field); free(m->elems); free(m->opposite); }
static void domain(mesh_st * m, double alpha) { mesh_triangulate(m); mesh_alpha_shape(m, NULL, alpha, ALPHA_MIN); }

// ------------------------------ invariants du maillage ------------------------------
typedef struct { double area, perim; uint32_t nb; int chi; } stats_t;

// Vérifie: pas de mort/fantôme, indices valides, CCW, symétrie des twins. Renvoie aire, périmètre, nb d'arêtes de bord
// et la caractéristique d'Euler chi = V - E + F (disque: 1, anneau: 0; invariante par insertion et par split).
static stats_t check_mesh(mesh_st const * m, char const * tag) {
    stats_t s = {0}; uint32_t F = m->nelems, nv = 0;
    uint8_t * used = calloc(m->nnodes + 1, 1);
    for (uint32_t t = 0; t < F; t++) {
        CHECK(!tri_is_dead(m, t) && !tri_is_ghost(m, t), "%s: triangle %u mort ou fantôme", tag, t);
        uint32_t const * v = tri_vertices(m, t); int ok = 1;
        for (int k = 0; k < 3; k++) if (v[k] >= m->nnodes) ok = 0;
        CHECK(ok, "%s: triangle %u sommet hors bornes", tag, t);
        if (!ok) continue;
        for (int k = 0; k < 3; k++) used[v[k]] = 1;
        double o = orient2d(XY(m,v[0]), XY(m,v[1]), XY(m,v[2]));
        CHECK(o > 0, "%s: triangle %u non CCW (orient=%g)", tag, t, o);
        s.area += 0.5 * o;
        for (uint32_t he = 3*t; he < 3*t + 3; he++) {
            int32_t tw = m->opposite[he];
            if (tw < 0) { s.nb++; s.perim += hypot(XY(m,he_org(m,he))[0] - XY(m,he_dst(m,he))[0],
                                                   XY(m,he_org(m,he))[1] - XY(m,he_dst(m,he))[1]); continue; }
            CHECK((uint32_t)tw < 3*F && m->opposite[tw] == (int32_t)he &&
                  he_org(m,he) == he_dst(m,tw) && he_dst(m,he) == he_org(m,tw), "%s: twin invalide he=%u", tag, he);
        }
    }
    for (uint32_t i = 0; i < m->nnodes; i++) nv += used[i];
    s.chi = (int)nv - (int)((3*F + s.nb) / 2) + (int)F;
    free(used); return s;
}

// ------------------------------ fidélité du bord ------------------------------
typedef struct { uint32_t ne, * id; double * seg; } bsnap_t;   // bord initial: indices + coordonnées des segments

static bsnap_t snap(mesh_st const * m) {
    boundary_st b = mesh_get_boundary(m);
    bsnap_t s = { b.nedges, b.edges, malloc(4 * (b.nedges + 1) * sizeof(double)) };
    for (uint32_t e = 0; e < b.nedges; e++) {
        memcpy(s.seg + 4*e,     XY(m, b.edges[2*e]),   2*sizeof(double));
        memcpy(s.seg + 4*e + 2, XY(m, b.edges[2*e+1]), 2*sizeof(double));
    }
    return s;
}
static double dist_seg(double const * p, double const * s) {
    double dx = s[2]-s[0], dy = s[3]-s[1], l2 = dx*dx + dy*dy;
    double u = l2 > 0 ? ((p[0]-s[0])*dx + (p[1]-s[1])*dy) / l2 : 0; u = u < 0 ? 0 : u > 1 ? 1 : u;
    return hypot(p[0]-s[0]-u*dx, p[1]-s[1]-u*dy);
}
// (1) aucun sommet du bord initial n'est perdu; (2) tout sommet du bord actuel est sur un segment du bord initial
static void check_boundary(mesh_st const * m, bsnap_t const * s, char const * tag) {
    uint8_t * isb = calloc(m->nnodes + 1, 1);
    for (uint32_t he = 0; he < 3*m->nelems; he++) if (m->opposite[he] < 0) isb[he_org(m,he)] = isb[he_dst(m,he)] = 1;
    for (uint32_t e = 0; e < 2*s->ne; e++) CHECK(isb[s->id[e]], "%s: sommet de bord %u perdu", tag, s->id[e]);
    for (uint32_t he = 0; he < 3*m->nelems; he++) {
        if (m->opposite[he] >= 0) continue;
        double dmin = 1e300;
        for (uint32_t e = 0; e < s->ne; e++) dmin = fmin(dmin, dist_seg(XY(m, he_org(m,he)), s->seg + 4*e));
        CHECK(dmin < TOL, "%s: sommet de bord %u à %g du bord initial", tag, he_org(m,he), dmin);
    }
    free(isb);
}

// Raffine puis vérifie les propriétés communes à tout domaine: aire, périmètre, Euler (trous), bord, invariants.
static uint32_t refine_and_check(mesh_st * m, char const * tag) {
    stats_t s0 = check_mesh(m, tag); bsnap_t b = snap(m);
    uint32_t bad0, bad1; double a0, a1;
    mesh_quality(m, &bad0, &a0);
    uint32_t nadd = mesh_adapt(m, NULL, 0);
    stats_t s1 = check_mesh(m, tag);
    CHECK(fabs(s1.area  - s0.area)  < TOL * fmax(1, s0.area),  "%s: aire %.12g -> %.12g", tag, s0.area, s1.area);
    CHECK(fabs(s1.perim - s0.perim) < TOL * fmax(1, s0.perim), "%s: périmètre %.12g -> %.12g", tag, s0.perim, s1.perim);
    CHECK(s1.chi == s0.chi, "%s: Euler %d -> %d (trou ou composante créé/perdu)", tag, s0.chi, s1.chi);
    check_boundary(m, &b, tag);
    mesh_quality(m, &bad1, &a1);
    if (!quiet) printf("  %-9s +%u pts | %u tri | mauvais %u -> %u | angle min %.1f -> %.1f\n",
                       tag, nadd, m->nelems, bad0, bad1, a0, a1);
    free(b.id); free(b.seg);
    return nadd;
}

// ================================ tests ================================
static void test_empty(void) {
    puts("[empty] maillage vide");
    mesh_st m = {0};
    CHECK(mesh_adapt(&m, NULL, 0) == 0, "mesh_adapt sur maillage vide doit renvoyer 0");
}

static void test_nochange(void) {
    puts("[nochange] maillage déjà bon: rien ne bouge");
    uint32_t n; double * xy = pts_lattice(6, &n);
    mesh_st m = mk(xy, n, 10.0); domain(&m, 1e9);
    uint32_t F = m.nelems; size_t sz = 3 * F * sizeof(uint32_t);
    uint32_t * e0 = memcpy(malloc(sz), m.elems, sz);
    CHECK(F == 72, "réseau 6x6: %u triangles (attendu 72)", F);
    CHECK(mesh_adapt(&m, NULL, 0) == 0 && m.nnodes == n && m.nelems == F && !memcmp(e0, m.elems, sz),
          "le maillage a changé alors qu'aucun triangle n'est mauvais");
    free(e0); free(xy); rm(&m);
}

static void test_policy(void) {   // boîte blanche: statuts de insert_point, atomicité du rejet, split de segment
    puts("[policy] statuts de insert_point + split de segment");
    uint32_t n; double * xy = pts_lattice(4, &n);                          // pas 0.25
    mesh_st m = mk(xy, n, 1.0); domain(&m, 1e9);
    ins_ctx_t c; ins_init(&c, n + 16, 1); c.last = 0;
    double a0 = check_mesh(&m, "policy").area;
    struct { double x, y; ins_status_et st; } cs[] = {
        { 2.0,   0.5,  INS_OUTSIDE   },    // hors du domaine: la marche est bloquée par un segment protégé
        { 0.375, 0.05, INS_ENCROACH  },    // dans le cercle diamétral de (0.25,0)-(0.5,0)
        { 0.55,  0.52, INS_OK        } };  // intérieur, loin du bord
    for (int i = 0; i < 3; i++) {
        uint32_t F = m.nelems; size_t se = 3*F*sizeof(uint32_t), so = 3*F*sizeof(int32_t);
        uint32_t * e0 = memcpy(malloc(se), m.elems, se); int32_t * o0 = memcpy(malloc(so), m.opposite, so);
        XY(&m, m.nnodes)[0] = cs[i].x; XY(&m, m.nnodes)[1] = cs[i].y;
        ins_status_et st = insert_point(&m, &c, m.nnodes, -1);
        CHECK(st == cs[i].st, "cas %d: statut %d (attendu %d)", i, st, cs[i].st);
        if (cs[i].st != INS_OK) {
            CHECK(c.enc >= 0 && m.opposite[c.enc] < 0, "cas %d: arête à couper absente ou non protégée", i);
            CHECK(m.nelems == F && !memcmp(e0, m.elems, se) && !memcmp(o0, m.opposite, so),
                  "cas %d: maillage modifié malgré le rejet", i);
        } else { m.nnodes++; he_compact(&m, NULL); c.last = 0; }
        free(e0); free(o0);
    }
    stats_t s0 = check_mesh(&m, "policy/ok");
    CHECK(fabs(s0.area - a0) < TOL, "aire modifiée par l'insertion");

    int32_t he = -1; for (uint32_t h = 0; h < 3*m.nelems && he < 0; h++) if (m.opposite[h] < 0) he = h;
    uint32_t a = he_org(&m, he), b = he_dst(&m, he), mid = m.nnodes;      // split du milieu d'une arête protégée
    for (int d = 0; d < 2; d++) XY(&m, mid)[d] = 0.5 * (XY(&m, a)[d] + XY(&m, b)[d]);
    CHECK(insert_point(&m, &c, mid, he) == INS_OK, "split refusé");
    m.nnodes++; he_compact(&m, NULL);
    stats_t s1 = check_mesh(&m, "policy/split");
    CHECK(s1.nb == s0.nb + 1, "arêtes de bord %u -> %u (attendu +1)", s0.nb, s1.nb);
    CHECK(fabs(s1.area - s0.area) < TOL && fabs(s1.perim - s0.perim) < TOL, "géométrie du bord modifiée par le split");
    int found = 0;
    for (uint32_t h = 0; h < 3*m.nelems; h++)
        found += m.opposite[h] < 0 && ((he_org(&m,h) == a && he_dst(&m,h) == mid) || (he_org(&m,h) == mid && he_dst(&m,h) == b));
    CHECK(found == 2, "les deux moitiés a-m et m-b doivent être des arêtes de bord (trouvé %d)", found);
    ins_free(&c); free(xy); rm(&m);
}

static void test_square(void) {
    puts("[square] domaine convexe");
    srand(1); uint32_t n; double * xy = pts_square(10, 60, &n);
    mesh_st m = mk(xy, n, 0.08); domain(&m, 1e9);
    uint32_t nadd = refine_and_check(&m, "square");
    CHECK(nadd > 0, "aucun point ajouté");
    CHECK(m.nnodes == n + nadd, "nnodes=%u (attendu %u)", m.nnodes, n + nadd);
    for (uint32_t i = n; i < m.nnodes; i++)
        CHECK(XY(&m,i)[0] >= -TOL && XY(&m,i)[0] <= 1+TOL && XY(&m,i)[1] >= -TOL && XY(&m,i)[1] <= 1+TOL, "nœud %u hors du carré", i);
    free(xy); rm(&m);
}

static void test_annulus(void) {
    puts("[annulus] préservation du trou");
    uint32_t n, nin; double * xy = pts_annulus(&n, &nin);
    mesh_st m = mk(xy, n, 0.1); domain(&m, 0.5);
    if (check_mesh(&m, "annulus").chi != 0) {
        WARN(0, "précondition: l'alpha shape n'est pas un anneau, test ignoré (ajuster alpha)"); free(xy); rm(&m); return;
    }
    refine_and_check(&m, "annulus");                      // Euler inchangé (chi=0) <=> trou conservé
    double rlo = cos(PI / nin) - TOL;                     // le trou est le polygone inscrit des nin points de la couronne r=1
    for (uint32_t i = n; i < m.nnodes; i++) {
        double r = hypot(XY(&m,i)[0], XY(&m,i)[1]);
        CHECK(r >= rlo && r <= 2 + TOL, "nœud ajouté %u à r=%g (trou ou extérieur)", i, r);
    }
    for (uint32_t t = 0; t < m.nelems; t++) {             // aucun triangle ne recouvre le trou
        uint32_t const * v = tri_vertices(&m, t); double cx = 0, cy = 0;
        for (int k = 0; k < 3; k++) { cx += XY(&m,v[k])[0] / 3; cy += XY(&m,v[k])[1] / 3; }
        CHECK(hypot(cx, cy) >= rlo, "triangle %u dans le trou (r_centre=%g)", t, hypot(cx, cy));
    }
    free(xy); rm(&m);
}

static void test_fields(void) {
    puts("[fields] interpolation exacte de champs linéaires + realloc");
    srand(2); uint32_t n; double * xy = pts_square(8, 40, &n);
    mesh_st m = mk(xy, n, 0);
    #define F0(x,y) (3*(x) - 2*(y) + 1)
    #define F1(x,y) ((x) + (y))
    #define HH(x)   (0.06 + 0.04*(x))
    double * f = malloc(2 * (size_t)n * sizeof *f);
    for (uint32_t i = 0; i < n; i++) {
        double x = xy[2*i], y = xy[2*i+1];
        f[2*i] = F0(x,y); f[2*i+1] = F1(x,y); m.size_field[i] = HH(x);   // layout nœud-major: f[nfields*i+k]
    }
    domain(&m, 1e9);
    uint32_t nadd = mesh_adapt(&m, &f, 2);                // f peut être réalloué: on relit le pointeur modifié
    CHECK(nadd > 0 && m.nnodes == n + nadd, "nadd=%u nnodes=%u", nadd, m.nnodes);
    for (uint32_t i = 0; i < m.nnodes; i++) {
        double x = XY(&m,i)[0], y = XY(&m,i)[1];
        CHECK(fabs(f[2*i] - F0(x,y)) < TOL && fabs(f[2*i+1] - F1(x,y)) < TOL && fabs(m.size_field[i] - HH(x)) < TOL,
              "nœud %u: champ ou size_field mal interpolé", i);
    }
    free(f); free(xy); rm(&m);
}

static void test_limits(void) {
    puts("[limits] limite de points (h minuscule)");
    srand(3); uint32_t n; double * xy = pts_square(5, 30, &n);
    mesh_st m = mk(xy, n, 1e-4); domain(&m, 1e9);
    uint32_t nadd = refine_and_check(&m, "limits");       // le maillage doit rester valide même à la limite
    CHECK(nadd <= CHEW_ADD_FACTOR * n, "limite dépassée: %u > %u", nadd, CHEW_ADD_FACTOR * n);
    WARN(nadd == CHEW_ADD_FACTOR * n, "limite non atteinte (arrêt par itérations/rejets): %u/%u", nadd, CHEW_ADD_FACTOR * n);
    free(xy); rm(&m);
}

static void test_fuzz(void) {   // alpha shapes aléatoires: trous, goulots, sommets de pincement
    puts("[fuzz] 40 nuages aléatoires");
    quiet = 1; uint32_t tot = 0, ntest = 0;
    for (int seed = 1; seed <= 40; seed++) {
        srand(seed); uint32_t n = 150; double * xy = malloc(2 * n * sizeof *xy);
        for (uint32_t i = 0; i < 2*n; i++) xy[i] = rnd();
        mesh_st m = mk(xy, n, 0.05); domain(&m, 0.12);
        if (m.nelems) { char tag[32]; snprintf(tag, sizeof tag, "fuzz#%d", seed); tot += refine_and_check(&m, tag); ntest++; }
        free(xy); rm(&m);
    }
    quiet = 0; printf("  %u maillages raffinés, %u points ajoutés au total\n", ntest, tot);
}

int main(void) {
    test_empty(); test_nochange(); test_policy(); test_square();
    test_annulus(); test_fields(); test_limits(); test_fuzz();
    printf("\n%d échec(s), %d avertissement(s)\n", nfail, nwarn);
    return nfail != 0;
}