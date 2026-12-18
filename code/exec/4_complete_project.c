#include <GLFW/glfw3.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <sys/stat.h>   // mkdir (POSIX; on Windows use <direct.h> and _mkdir)

#include "project_solver.h"
#include "student_triangulation.h"
#include "project_display.h"


/* This is a very simple skeleton for your final project. 
 *
 * To make it easier for you to test things you can add different command line options. 
 */

void print_usage(char const * program) {
    printf(
            "USAGE: %s [--help] -T <final time> -dt <time step> -f <max fps> --initial-mesh <file> --initial-boundary <file>\n"
            "\t -T  FLOAT  The total time (higher = more winding)\n"
            "\t -dt FLOAT  The time steps\n"
            "\t -f  FLOAT  The maximum frames per second\n"
            "\t --initial-mesh      STRING  A file containing a mesh\n"
            "\t --initial-boundary  STRING  A file containing the solid boundaries\n"
            "\t --dam-break         FLAG    Dam-break demo\n"
            "\t --terrain           INT     Floor of the dam-break tank: 0 flat, 1 bump, 2 cascade, 3 hills + basin\n",
            program);
}



// Format: "nnodes nelems", then nnodes lines "x y", then nelems lines "a b c" (ignored: the loop re-triangulates).
mesh_st read_mesh_from_file(char const* fname) {
    mesh_st m = {0};
    FILE * f = fopen(fname, "r");
    if (!f) { fprintf(stderr, "[driver] cannot open mesh file %s\n", fname); return m; }
    uint32_t nn, ne;
    if (fscanf(f, "%u %u", &nn, &ne) != 2 || nn == 0) { fprintf(stderr, "[driver] bad header in %s\n", fname); fclose(f); return m; }
    double * x = malloc(2 * (size_t)nn * sizeof *x);
    for (uint32_t i = 0; i < nn; i++)
        if (fscanf(f, "%lf %lf", x + 2*i, x + 2*i + 1) != 2) {
            fprintf(stderr, "[driver] %s: node %u unreadable\n", fname, i); free(x); fclose(f); return m;
        }
    fclose(f);                                              // triangles (if any) are not read
    m.nodes = x; m.nnodes = nn;
    return m;
}

// Format: "nnodes nedges", then nnodes lines "x y", then nedges lines "a b" (0-based node indices).
boundary_st read_boundary_from_file(char const* fname) {
    boundary_st b = {0};
    FILE * f = fopen(fname, "r");
    if (!f) { fprintf(stderr, "[driver] cannot open boundary file %s\n", fname); return b; }
    uint32_t nn, ne;
    if (fscanf(f, "%u %u", &nn, &ne) != 2 || nn == 0 || ne == 0) { fprintf(stderr, "[driver] bad header in %s\n", fname); fclose(f); return b; }
    double * x = malloc(2 * (size_t)nn * sizeof *x);
    uint32_t * e = malloc(2 * (size_t)ne * sizeof *e);
    int ok = 1;
    for (uint32_t i = 0; ok && i < nn; i++) ok = fscanf(f, "%lf %lf", x + 2*i, x + 2*i + 1) == 2;
    for (uint32_t i = 0; ok && i < ne; i++) {
        ok = fscanf(f, "%u %u", e + 2*i, e + 2*i + 1) == 2 && e[2*i] < nn && e[2*i+1] < nn;
    }
    fclose(f);
    if (!ok) { fprintf(stderr, "[driver] %s: invalid content\n", fname); free(x); free(e); return b; }
    b.nodes = x; b.edges = e; b.nnodes = nn; b.nedges = ne;
    return b;
}

#include <float.h>
#include "student_spatial_search.h"

#define BETA      0.5    // CFL: Umax*dt/hmin <= BETA
#define ALPHA_C   1.2    // alpha_i = ALPHA_C * h_i
#define COARSEN_F 0.5    // mesh_coarsen: drop a node closer than COARSEN_F*h to a kept one
#define WALL_TOL  0.5    // fluid-boundary node is WALL if dist to a solid edge < WALL_TOL*h_i
#define WALL_EPS  1e-3   // clearance left to the wall after a collision: WALL_EPS*h_i
#define DT_FLOOR  1e-2   // dt >= DT_FLOOR*dt_max (slivers can make hmin collapse)
#define H_MIN_F   0.5    // h at the boundary      = H_MIN_F * h0
#define H_MAX_F   2.0    // h far from the boundary = H_MAX_F * h0
#define GRAD      0.25   // growth of h per unit distance (<1 => smooth grading)

static uint32_t uf_find(uint32_t * p, uint32_t x) { while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; } return x; }
// REPORT (Task 9, time step): dt solves (Umax + |g| dt) dt = BETA*hmin, i.e. the CFL guideline applied to the
// velocity expected AFTER the step (with Umax = 0 the first step would otherwise jump by ~g dt^2 >> hmin).
// hmin = min triangle altitude = min over triangles of 2*area / longest edge. Clamped to [DT_FLOOR*dt_max, dt_max].
static double choose_dt(mesh_st const * m, double const * uvp, double const * g, double dt_max) {
    double hmin = DBL_MAX, U2 = 0;
    for (uint32_t t = 0; t < m->nelems; t++) {
        uint32_t const * v = tri_vertices(m, t);
        double const * a = m->nodes + 2*v[0], * b = m->nodes + 2*v[1], * c = m->nodes + 2*v[2];
        double cross = fabs((b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0]));
        double l2 = fmax(fmax((b[0]-a[0])*(b[0]-a[0]) + (b[1]-a[1])*(b[1]-a[1]),
                              (c[0]-b[0])*(c[0]-b[0]) + (c[1]-b[1])*(c[1]-b[1])),
                              (a[0]-c[0])*(a[0]-c[0]) + (a[1]-c[1])*(a[1]-c[1]));
        if (l2 > 0) hmin = fmin(hmin, cross / sqrt(l2));
        for (int k = 0; k < 3; k++) U2 = fmax(U2, uvp[3*v[k]]*uvp[3*v[k]] + uvp[3*v[k]+1]*uvp[3*v[k]+1]);
    }
    if (hmin == DBL_MAX) return dt_max;                       // no triangle: only free particles
    double U = sqrt(U2), a = hypot(g[0], g[1]);
    double dt = 2*BETA*hmin / (U + sqrt(U*U + 4*a*BETA*hmin));
    return fmin(dt_max, fmax(dt, DT_FLOOR * dt_max));
}

// REPORT (Task 9, classification): nodes of the fluid-mesh boundary (edges with no opposite) are WALL if the
// nearest solid edge is closer than WALL_TOL*h_i, FREE_SURFACE otherwise; all other nodes are BULK.
// REPORT (Task 9, free particles): the solver needs every node in a triangle, so it only sees the sub-mesh of
// nodes used by a triangle. Nodes in no triangle (droplets, duplicates) are kept as ballistic particles (u += g dt).
// Fields (u,v,p) and sizes travel with the node ids; Steiner points get them from mesh_adapt (barycentric blend).
static int fluid_solve(solver_st * s, mesh_st const * m, quadtree_st const * qt,
                       physical_props_st const * pr, double * uvp, node_type_et * gty) {
    uint32_t n = m->nnodes, ne = m->nelems, nc = 0, nb = 0;
    uint32_t * map = malloc(n * sizeof *map), * id = malloc(n * sizeof *id);   // global -> compact, compact -> global
    uint32_t * ce = malloc(3 * (size_t)ne * sizeof *ce + 1), * cb = malloc(6 * (size_t)ne * sizeof *cb + 1);
    for (uint32_t i = 0; i < n; i++) map[i] = UINT32_MAX;
    for (uint32_t k = 0; k < 3*ne; k++)
        if (m->elems[k] >= n) { fprintf(stderr, "[driver] elems[%u] = %u >= nnodes = %u\n", k, m->elems[k], n);
            free(map); free(id); free(ce); free(cb); return 0; }
    for (uint32_t k = 0; k < 3*ne; k++) map[m->elems[k]] = 0;                  // mark used nodes
    for (uint32_t i = 0; i < n; i++) if (map[i] == 0) { map[i] = nc; id[nc++] = i; }
    double * cx = malloc(2 * (size_t)nc * sizeof *cx + 1), * cu = malloc(3 * (size_t)nc * sizeof *cu + 1);
    node_type_et * ty = malloc(nc * sizeof *ty + 1);
    for (uint32_t k = 0; k < nc; k++) {
        memcpy(cx + 2*k, m->nodes + 2*id[k], 2 * sizeof *cx);
        memcpy(cu + 3*k, uvp + 3*id[k], 3 * sizeof *cu);
        ty[k] = BULK;
    }
    for (uint32_t k = 0; k < 3*ne; k++) ce[k] = map[m->elems[k]];
    for (uint32_t he = 0; he < 3*ne; he++)
        if (m->opposite[he] < 0) { cb[2*nb] = map[he_org(m, he)]; cb[2*nb+1] = map[he_dst(m, he)]; nb++; }

    for (uint32_t j = 0; j < 2*nb; j++) {
        uint32_t v = cb[j];
        if (ty[v] != BULK) continue;
        neirest_edge_st e = quadtree_find_closest_edge(qt, cx[2*v], cx[2*v+1]);
        ty[v] = e.distance < WALL_TOL * m->size_field[id[v]] ? WALL : FREE_SURFACE;
    }
        // A component whose boundary nodes are ALL wall has no free velocity dof: p is defined up to a constant
    // -> singular matrix (the solver only pins p when the WHOLE mesh is closed). Release one wall node per such component.
    uint32_t * uf = malloc(nc * sizeof *uf + 1);
    char * has_free = calloc(nc + 1, 1);
    int any_free = 0;
    for (uint32_t k = 0; k < nc; k++) uf[k] = k;
    for (uint32_t k = 0; k < 3*ne; k += 3) {
        uf[uf_find(uf, ce[k+1])] = uf_find(uf, ce[k]);
        uf[uf_find(uf, ce[k+2])] = uf_find(uf, ce[k]);
    }
    for (uint32_t k = 0; k < nc; k++) if (ty[k] == FREE_SURFACE) { has_free[uf_find(uf, k)] = 1; any_free = 1; }
    if (any_free)
        for (uint32_t k = 0; k < nc; k++) {
            uint32_t r = uf_find(uf, k);
            if (!has_free[r] && ty[k] == WALL) {
                uint32_t sz = 0;
                for (uint32_t j = 0; j < nc; j++) sz += uf_find(uf, j) == r;
                ty[k] = FREE_SURFACE; has_free[r] = 1;
                static int warned = 0;
                if (warned++ < 5) fprintf(stderr, "[driver] all-wall component of %u nodes: one node released\n", sz);
            }
        }   
    free(uf); free(has_free);
    int ok = 1;
    if (nc) {
        ok = solve_navier_stokes(s, cx, nc, ce, ne, ty, cb, nb, pr, cu).success;
        if (ok) for (uint32_t k = 0; k < nc; k++) memcpy(uvp + 3*id[k], cu + 3*k, 3 * sizeof *cu);
    }
    if (ok) for (uint32_t i = 0; i < n; i++)
        if (map[i] == UINT32_MAX) { uvp[3*i] += pr->dt * pr->gravity[0]; uvp[3*i+1] += pr->dt * pr->gravity[1]; }
        
    for (uint32_t i = 0; i < n; i++) gty[i] = BULK;
    for (uint32_t k = 0; k < nc; k++) gty[id[k]] = ty[k];     // exported for advect()
    free(map); free(id); free(ce); free(cb); free(cx); free(cu); free(ty);
    return ok;
}

// REPORT (Task 9, collisions): x += dt*u is tested against the solid edges; on a hit the node is put back on the
// side it came from, at WALL_EPS*h from the wall (never exactly ON it: seg_seg reports t=0 for a node on a wall,
// even if it moves away). The normal velocity is removed (inelastic contact), the tangential one is kept.
// If the corrected path would still cross a wall (corners), the node stays where it is.
static void advect(quadtree_st const * qt, mesh_st * m, double * uvp, double dt, node_type_et * gty) {
    for (uint32_t i = 0; i < m->nnodes; i++) {
        double * x = m->nodes + 2*i, * u = uvp + 3*i;
        if (gty[i] == WALL) {                                   // contact layer: snap to WALL_EPS*h from the wall
            neirest_edge_st e = quadtree_find_closest_edge(qt, x[0], x[1]);
            double nx = x[0] - e.p[0], ny = x[1] - e.p[1], l = hypot(nx, ny);
            if (l > 0) { double s = WALL_EPS * m->size_field[i] / l; x[0] = e.p[0] + nx*s; x[1] = e.p[1] + ny*s; }
            u[0] = u[1] = 0;                                    // the solver already imposed u = v = 0
            continue;
        }
        double seg[4] = { x[0], x[1], x[0] + dt*u[0], x[1] + dt*u[1] };
        intersection_st h = quadtree_find_intersecting_edge(qt, seg, 0, 1);
        if (!h.intersects) { x[0] = seg[2]; x[1] = seg[3]; continue; }
        uint32_t const * e = qt->edges + 2*h.intersection_edge_id;
        double const * a = qt->nodes + 2*e[0], * b = qt->nodes + 2*e[1];
        double l = hypot(b[0]-a[0], b[1]-a[1]), nx = (a[1]-b[1]) / l, ny = (b[0]-a[0]) / l;
        if ((x[0]-a[0])*nx + (x[1]-a[1])*ny < 0) { nx = -nx; ny = -ny; }       // normal towards the start side
        double eps = WALL_EPS * m->size_field[i];
        double s2[4] = { x[0], x[1], x[0] + h.t*(seg[2]-x[0]) + eps*nx, x[1] + h.t*(seg[3]-x[1]) + eps*ny };
        if (!quadtree_find_intersecting_edge(qt, s2, 0, 1).intersects) { x[0] = s2[2]; x[1] = s2[3]; }
        double un = u[0]*nx + u[1]*ny;
        if (un < 0) { u[0] -= un*nx; u[1] -= un*ny; }
    }
}

// REPORT (Task 10, setup): tank [0,TANK_W]x[0,TANK_H] with no lid (same 3-wall topology as the default boundary).
// Column [0,COL_W]x[0,COL_H] against the left wall, sampled on a square lattice of spacing h0.
// The first row/column sits at 0.25*h0 from the walls (< WALL_TOL*h0): the layer touching a wall is
// WALL from step 0 (no-slip, holds the hydrostatic column), and no node is exactly ON a wall (seg_seg gives t=0 there).
#define TANK_W 6.0          // was 4.0: longer tank so the water has room to reach the obstacle
#define TANK_H 3.0
#define COL_W  1.0
#define COL_H  2.0
#define DAM_H0 0.1
#define MAX_PROFILE 128     // was 32: the cosine hills need many points
#define BUMP_H 0.30
// Cosine hill: height H, half-width w, centred on c, sampled with N segments (first and last point at y = 0).
static void add_hill(double (*p)[2], uint32_t * n, double c, double w, double H, int N) {
    for (int k = 0; k <= N; k++) {
        double x = c - w + 2*w*k / N;
        p[*n][0] = x; p[*n][1] = 0.5 * H * (1.0 + cos(M_PI * (x - c) / w)); (*n)++;
    }
}

//   0: flat floor
//   1: one trapezoidal bump
//   2: cascade: platform at 0.6 under the column, three 45-degree steps of 0.2 down to the floor
//   3: tall cosine hill (c=2.4, w=0.8, H=0.55), basin, narrower hill (c=4.4, w=0.6, H=0.35)
static uint32_t terrain_profile(int id, double (*p)[2]) {
    uint32_t n = 0;
    if (id == 2) {
        double const s[][2] = { {0.0,0.6}, {1.4,0.6}, {1.6,0.4}, {2.2,0.4}, {2.4,0.2}, {3.0,0.2}, {3.2,0.0} };
        for (uint32_t k = 0; k < sizeof s / sizeof *s; k++) { p[n][0] = s[k][0]; p[n][1] = s[k][1]; n++; }
    } else {
        p[n][0] = 0.0; p[n][1] = 0.0; n++;
        if (id == 1) {
            p[n][0] = 2.4; p[n][1] = 0.0;    n++;
            p[n][0] = 2.8; p[n][1] = BUMP_H; n++;
            p[n][0] = 3.2; p[n][1] = BUMP_H; n++;
            p[n][0] = 3.6; p[n][1] = 0.0;    n++;
        }
        if (id == 3) {
            add_hill(p, &n, 2.4, 0.8, 0.55, 16);
            add_hill(p, &n, 4.4, 0.6, 0.35, 12);
        }
    }
    p[n][0] = TANK_W; p[n][1] = 0.0; n++;
    return n;
}

static double terrain_height(double (*p)[2], uint32_t n, double x) {
    for (uint32_t i = 0; i + 1 < n; i++)
        if (x <= p[i+1][0]) {
            double dx = p[i+1][0] - p[i][0];
            if (dx <= 0) return p[i][1];
            return p[i][1] + (x - p[i][0]) / dx * (p[i+1][1] - p[i][1]);
        }
    return p[n-1][1];
}

static void dam_break(boundary_st * b, mesh_st * m, double * h0, int terrain) {
    free(b->nodes); free(b->edges);
    double prof[MAX_PROFILE][2];
    uint32_t np = terrain_profile(terrain, prof);

    // Boundary: node 0 = top of left wall, nodes 1..np = floor profile, node np+1 = top of right wall
    b->nnodes = np + 2; b->nedges = np + 1;
    b->nodes = malloc(2 * (size_t)b->nnodes * sizeof(double));
    b->edges = malloc(2 * (size_t)b->nedges * sizeof(uint32_t));
    b->nodes[0] = 0.0; b->nodes[1] = TANK_H;
    for (uint32_t k = 0; k < np; k++) {
        b->nodes[2*(k+1)]   = prof[k][0];
        b->nodes[2*(k+1)+1] = prof[k][1];
    }
    b->nodes[2*(np+1)] = TANK_W; b->nodes[2*(np+1)+1] = TANK_H;
    for (uint32_t e = 0; e < b->nedges; e++) { b->edges[2*e] = e; b->edges[2*e+1] = e + 1; }

    *h0 = DAM_H0;
    uint32_t nx = (uint32_t)(COL_W / *h0), ny = (uint32_t)(COL_H / *h0);
    free(m->nodes);
    m->nodes = malloc(2 * (size_t)nx * ny * sizeof(double));
    uint32_t cnt = 0;
    for (uint32_t j = 0; j < ny; j++) for (uint32_t i = 0; i < nx; i++) {
        double x = (i + 0.25) * *h0, y = (j + 0.25) * *h0;
        if (y <= terrain_height(prof, np, x) + 0.25 * *h0) continue;   // inside / too close to the terrain
        m->nodes[2*cnt] = x; m->nodes[2*cnt+1] = y; cnt++;
    }
    m->nnodes = cnt;
}

// REPORT (Task 10, snapshots): Gmsh .pos, view 1 = triangles coloured by |u|, view 2 = mesh boundary
// (free surface + wall contact). `gmsh snap_*.pos` then Tools > Options > View > Time/Animate, or ParaView.
static void write_pos(char const * fn, mesh_st const * m, double const * uvp) {
    FILE * f = fopen(fn, "w");
    if (!f) { static int warned = 0; if (!warned++) fprintf(stderr, "[driver] cannot write %s\n", fn); return; }
    fputs("View \"speed\" {\n", f);
    for (uint32_t t = 0; t < m->nelems; t++) {
        uint32_t const * v = tri_vertices(m, t);
        double const * x = m->nodes;
        fprintf(f, "ST(%.6g,%.6g,0,%.6g,%.6g,0,%.6g,%.6g,0){%.6g,%.6g,%.6g};\n",
                x[2*v[0]], x[2*v[0]+1], x[2*v[1]], x[2*v[1]+1], x[2*v[2]], x[2*v[2]+1],
                hypot(uvp[3*v[0]], uvp[3*v[0]+1]), hypot(uvp[3*v[1]], uvp[3*v[1]+1]), hypot(uvp[3*v[2]], uvp[3*v[2]+1]));
    }
    fputs("};\nView \"boundary\" {\n", f);
    for (uint32_t he = 0; he < 3*m->nelems; he++)
        if (m->opposite[he] < 0) {
            double const * a = m->nodes + 2*he_org(m, he), * b = m->nodes + 2*he_dst(m, he);
            fprintf(f, "SL(%.6g,%.6g,0,%.6g,%.6g,0){0,0};\n", a[0], a[1], b[0], b[1]);
        }
    fputs("};\n", f); fclose(f);
}

// REPORT (Task 10, wall check): exhaustive O(N*E) test, independent of the quadtree used by advect():
// counts the nodes whose path xprev -> x PROPERLY crosses a solid edge (strict sign change on both segments).
static double orient(double const * a, double const * b, double const * c) {
    return (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0]);
}
static uint32_t count_crossings(quadtree_st const * qt, double const * xprev, mesh_st const * m) {
    uint32_t n = 0;
    for (uint32_t i = 0; i < m->nnodes; i++) {
        double const * p = xprev + 2*i, * q = m->nodes + 2*i;
        for (uint32_t e = 0; e < qt->nedges; e++) {
            double const * a = qt->nodes + 2*qt->edges[2*e], * b = qt->nodes + 2*qt->edges[2*e+1];
            if (orient(p, q, a) * orient(p, q, b) < 0 && orient(a, b, p) * orient(a, b, q) < 0) { n++; break; }
        }
    }
    return n;
}



//for debugging
static double mesh_area(mesh_st const * m) {
    double A = 0;
    for (uint32_t t = 0; t < m->nelems; t++) {
        uint32_t const * v = tri_vertices(m, t);
        double const * a = m->nodes + 2*v[0], * b = m->nodes + 2*v[1], * c = m->nodes + 2*v[2];
        A += 0.5 * fabs((b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0]));
    }
    return A;
}
// REPORT (size field): target h_i = h_min + (h_max-h_min)*tanh(GRAD*d_i/(h_max-h_min)), d_i = distance to the
// boundary of the current fluid mesh. C-infinity, slope GRAD at the boundary, saturates at h_max.
// Relaxed in time: h <- (1-W) h_old + W h_target (h_old is carried by coarsen/adapt), so the alpha-shape
// jitter of the boundary does not make the field jump from one step to the next.
#define SIZE_RELAX 0.3    // W in (0,1]; 1 = no memory

static void update_size_field(mesh_st * m, double h0, int first) {
    uint32_t nb = 0;
    uint32_t * be = malloc(6 * (size_t)m->nelems * sizeof *be + 1);
    for (uint32_t he = 0; he < 3*m->nelems; he++)
        if (m->opposite[he] < 0) { be[2*nb] = he_org(m, he); be[2*nb+1] = he_dst(m, he); nb++; }
    if (nb == 0) { free(be); return; }
    quadtree_st * bq = quadtree_new(8, 16);
    quadtree_set_edges(bq, m->nodes, be, m->nnodes, nb);
    quadtree_build(bq);
    double const hmin = H_MIN_F * h0, hmax = H_MAX_F * h0, w = first ? 1.0 : SIZE_RELAX;
    for (uint32_t i = 0; i < m->nnodes; i++) {
        double d = quadtree_find_closest_edge(bq, m->nodes[2*i], m->nodes[2*i+1]).distance;
        double target = hmin + (hmax - hmin) * tanh(GRAD * d / (hmax - hmin));
        m->size_field[i] = (1.0 - w) * m->size_field[i] + w * target;
    }
    quadtree_destroy(bq); free(bq);
    free(be);
}

// Optional: enforce |grad h| <= g on the mesh edges (Gauss-Seidel passes). Useful once several criteria are combined.
static void limit_gradient(mesh_st * m, double g) {
    for (int pass = 0; pass < 5; pass++) {
        int changed = 0;
        for (uint32_t he = 0; he < 3*m->nelems; he++) {
            uint32_t a = he_org(m, he), b = he_dst(m, he);
            double d = hypot(m->nodes[2*a] - m->nodes[2*b], m->nodes[2*a+1] - m->nodes[2*b+1]);
            if (m->size_field[a] > m->size_field[b] + g*d) { m->size_field[a] = m->size_field[b] + g*d; changed = 1; }
            if (m->size_field[b] > m->size_field[a] + g*d) { m->size_field[b] = m->size_field[a] + g*d; changed = 1; }
        }
        if (!changed) break;
    }
}

int main(int argc, char ** argv) {

    double T = 5.0;  // The final time
    double dt = 0.05;  // A single time step
    double fps = 60.0; // Frame per second
    double dt_out = 0.05;   // time between snapshots
    int dam = 0;
    int terrain = 0;
    double h0_arg = 0.0;

    char const* bnd_file = NULL;
    char const* mesh_file = NULL;

    int cur_arg = 1;
    while (cur_arg < argc) {

        if (strcmp("--help", argv[cur_arg]) == 0) {
            print_usage(argv[0]);
            return EXIT_SUCCESS;
        }

        // There is a value to read 
        if (cur_arg + 1 < argc) {
            if (strcmp("-T", argv[cur_arg]) == 0) {
                T = strtod(argv[cur_arg+1], NULL);
                cur_arg += 2;
                continue;
            }
            if (strcmp("-dt", argv[cur_arg]) == 0) {
                dt = strtod(argv[cur_arg+1], NULL);
                cur_arg += 2;
                continue;
            }
            if (strcmp("-f", argv[cur_arg]) == 0) {
                fps = strtod(argv[cur_arg+1], NULL);
                cur_arg += 2;
                continue;
            }
            if (strcmp("-o", argv[cur_arg]) == 0) { 
                dt_out = strtod(argv[cur_arg+1], NULL); 
                cur_arg += 2; continue; 
            }
            if (strcmp("--terrain", argv[cur_arg]) == 0) {
                terrain = atoi(argv[cur_arg+1]);
                cur_arg += 2; continue;
            }
            if (strcmp("--initial-mesh", argv[cur_arg]) == 0) {
                mesh_file = argv[cur_arg+1];
                cur_arg += 2;
                continue;
            }
            if (strcmp("--initial-boundary", argv[cur_arg]) == 0) {
                bnd_file = argv[cur_arg+1];
                cur_arg += 2;
                continue;
            }
            if (strcmp("--h0", argv[cur_arg]) == 0) { 
                h0_arg = strtod(argv[cur_arg+1], NULL); 
                cur_arg += 2; continue; }
        }

        // Put here the flags (i.e. options without arguments)
        if (strcmp("--dam-break", argv[cur_arg]) == 0) { 
            dam = 1; cur_arg++; continue; 
        }

        print_usage(argv[0]);
        return EXIT_FAILURE;
    }

    boundary_st solid_boundaries = {0};
    mesh_st mesh = {0};

    physical_props_st props = {
        .density = 1000.0,
        .viscosity = 1e-3,
        .gravity = {0.0, -9.81},
        .sigma = 0.072,
        .dt = dt
    };

    if (bnd_file) {
        solid_boundaries = read_boundary_from_file(bnd_file);
        if (!solid_boundaries.nodes) return EXIT_FAILURE;
    } else {
        // Default boundary is a rectangle without the top edge
        //      (-1, 1)                  (1, 1)
        //         |                       |
        //         |                       |
        //      (-1, 0)------------------(1, 0)
        solid_boundaries.nnodes = 4;
        solid_boundaries.nedges = 3;
        solid_boundaries.nodes = malloc(sizeof(double) * 2 * 4);
        solid_boundaries.edges = malloc(sizeof(uint32_t) * 2 * 3);

        solid_boundaries.nodes[2*0 + 0] = -1.0; solid_boundaries.nodes[2*0 + 1] = 1.0; 
        solid_boundaries.nodes[2*1 + 0] = -1.0; solid_boundaries.nodes[2*1 + 1] = 0.0; 
        solid_boundaries.nodes[2*2 + 0] = +1.0; solid_boundaries.nodes[2*2 + 1] = 0.0; 
        solid_boundaries.nodes[2*3 + 0] = +1.0; solid_boundaries.nodes[2*3 + 1] = 1.0; 

        solid_boundaries.edges[2*0 + 0] = 0; solid_boundaries.edges[2*0 + 1] = 1;
        solid_boundaries.edges[2*1 + 0] = 1; solid_boundaries.edges[2*1 + 1] = 2;
        solid_boundaries.edges[2*2 + 0] = 2; solid_boundaries.edges[2*2 + 1] = 3;
    }

    if (mesh_file) {
        mesh = read_mesh_from_file(mesh_file);
        if (!mesh.nodes) return EXIT_FAILURE;
    } else {
        // Default mesh is a disk centered at (0, 0.5)
        uint32_t const default_n = 1000;
        mesh.nodes = malloc(2*sizeof(double)*default_n);
        mesh.nnodes = default_n;

        double const phi = (1.0 + sqrt(5.0))/2.0;
        for (uint32_t i = 0; i < default_n; ++i) {
            double const theta = i * 2.0 * M_PI * (1.0 - 1.0/phi);
            double const r = sqrt((i + 0.5)/(default_n));

            mesh.nodes[2*i] = 0.2 * r * cos(theta);
            mesh.nodes[2*i+1] = 0.5 + 0.2 * r * sin(theta);
        }
    }

    // Target spacing of the initial particles (matches the default disk; set it yourself if you load a mesh)
  
    double h0 = 0.2 * sqrt(M_PI / 1000.0);                 // default disk
    if (h0_arg > 0) h0 = h0_arg;
    else if (mesh_file) fprintf(stderr, "[driver] WARNING: --initial-mesh without --h0, using the default disk spacing %g\n", h0);
    if (dam) dam_break(&solid_boundaries, &mesh, &h0, terrain);   // was: dam_break(&solid_boundaries, &mesh, &h0)
    double const dt_max = dt;
    mesh.size_field = malloc(mesh.nnodes * sizeof(double));
    for (uint32_t i = 0; i < mesh.nnodes; i++) mesh.size_field[i] = h0;
    double* uvp = calloc(3*mesh.nnodes, sizeof(double));

    solver_st* solver = solver_create();
    quadtree_st* qt = quadtree_new(8, 16);                 // fixed walls: built once
    quadtree_set_edges(qt, solid_boundaries.nodes, solid_boundaries.edges, solid_boundaries.nnodes, solid_boundaries.nedges);
    quadtree_build(qt);                                    // or quadtree_build_hilbert(qt): same queries

    double* alpha_i = NULL, t = 0.0;
    double A_prev = 0, d_move = 0, d_remesh = 0;
    double * xprev = NULL, t_out = 0; uint32_t ncross = 0; int nsnap = 0;
    node_type_et * gty = NULL;
    mkdir("snaps", 0755);                                  // ok if it already exists
    for (int step = 0; t < T; step++) {
        if (t >= t_out) {
            char fn[64]; snprintf(fn, sizeof fn, "snaps/snap_%04d.pos", nsnap++);   // no leading "/"
            write_pos(fn, &mesh, uvp); t_out += dt_out;
        }
        mesh_coarsen(&mesh, uvp, 3, COARSEN_F);
        mesh_triangulate(&mesh);
        if (step < 5) fprintf(stderr, "[dbg %d] triangulate: nodes=%u elems=%u\n", step, mesh.nnodes, mesh.nelems);   // <-- NEW
        alpha_i = realloc(alpha_i, mesh.nnodes * sizeof(double));
        for (uint32_t i = 0; i < mesh.nnodes; i++) alpha_i[i] = ALPHA_C * mesh.size_field[i];
        mesh_alpha_shape(&mesh, alpha_i, 0.0, ALPHA_AVG);
        if (step < 5) fprintf(stderr, "[dbg %d] alpha:       nodes=%u elems=%u\n", step, mesh.nnodes, mesh.nelems);   // <-- NEW
        update_size_field(&mesh, h0, step == 0);
        mesh_adapt(&mesh, &uvp, 3);
        if (step == 0) write_pos("snaps/snap_init.pos", &mesh, uvp);   // <-- NEW: true initial state, before the first solve
        if (step < 5) fprintf(stderr, "[dbg %d] adapt:       nodes=%u elems=%u\n", step, mesh.nnodes, mesh.nelems);   // <-- NEW
        
        double A1 = mesh_area(&mesh);
        if (step) d_remesh += A1 - A_prev;       // drift due to coarsen + alpha + Chew
        dt = choose_dt(&mesh, uvp, props.gravity, dt_max);
        props.dt = dt;
        gty = realloc(gty, mesh.nnodes * sizeof *gty);
        if (!fluid_solve(solver, &mesh, qt, &props, uvp, gty)) {
            fprintf(stderr, "solver failed at step %d (t = %g)\n", step, t);
            break;
        }

        xprev = realloc(xprev, 2 * (size_t)mesh.nnodes * sizeof(double));
        memcpy(xprev, mesh.nodes, 2 * (size_t)mesh.nnodes * sizeof(double));
        advect(qt, &mesh, uvp, dt, gty);
        ncross += count_crossings(qt, xprev, &mesh);

        A_prev = mesh_area(&mesh);               // same connectivity, moved nodes
        d_move += A_prev - A1;                   // drift due to solver + advection + collisions
        t += dt;
        if (t >= t_out) {
            char fn[64]; snprintf(fn, sizeof fn, "snaps/snap_%04d.pos", nsnap++);   // was "/snaps/..."
            write_pos(fn, &mesh, uvp); t_out += dt_out;
        }
        if (step % 10 == 0) {
            fprintf(stderr, "step %d t=%.4f dt=%.3g nodes=%u elems=%u\n", step, t, dt, mesh.nnodes, mesh.nelems);
            fprintf(stderr, "  A=%.5f  d_move=%+.2e  d_remesh=%+.2e\n", A_prev, d_move, d_remesh);
        }
        scene_add_nodes(mesh.nodes, mesh.nnodes);
        scene_add_mesh(mesh.nodes, mesh.nnodes, mesh.elems, mesh.nelems, uvp, 3, 2);
        scene_add_edges(solid_boundaries.nodes, solid_boundaries.nnodes, solid_boundaries.edges, solid_boundaries.nedges);
        display();
    }
    fprintf(stderr, "wall crossings over the whole run: %u (%d snapshots)\n", ncross, nsnap);
    free(xprev);
    display_wait();
    free(gty);
    free(mesh.nodes); free(mesh.elems); free(mesh.opposite); free(mesh.size_field);
    free(alpha_i); free(uvp);
    free(solid_boundaries.nodes); free(solid_boundaries.edges);
    quadtree_destroy(qt); free(qt);                        // quadtree_destroy does not free the struct itself
    solver_destroy(solver);
    return EXIT_SUCCESS;
}
