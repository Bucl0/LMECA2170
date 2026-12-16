#include "student_spatial_search.h"
#include <float.h>
#include <stdint.h>
#include <stdlib.h>
#include "student_triangulation.h"
#include <math.h>
#include <string.h>
/* Function documentation is in student_spatial_search.h
 *
 * Some inline functions of interest are defined there
 */


// ================================= BBox ==================================
// Inverted bounding box so that it is extended by everything
bbox_st bbox_empty(void) {
    return (bbox_st){
        .min = {DBL_MAX, DBL_MAX},
        .max = {-DBL_MAX, -DBL_MAX},
    };
}

// ============ BBox ============
int bbox_contains_node(bbox_st const* bb, double const* n) {
    return n[0] >= bb->min[0] && n[0] <= bb->max[0] && n[1] >= bb->min[1] && n[1] <= bb->max[1];
}

// Liang-Barsky clip of the segment p + t*d, t in [0,1], against a closed box.
static int seg_clip(bbox_st const* bb, double const* p, double const* d, double* t0, double* t1) {
    *t0 = 0; *t1 = 1;
    for (int k = 0; k < 2; k++) {
        if (d[k] == 0) { if (p[k] < bb->min[k] || p[k] > bb->max[k]) return 0; continue; }
        double a = (bb->min[k] - p[k]) / d[k], b = (bb->max[k] - p[k]) / d[k];
        if (a > b) { double x = a; a = b; b = x; }
        if (a > *t0) *t0 = a;
        if (b < *t1) *t1 = b;
        if (*t0 > *t1) return 0;
    }
    return 1;
}

int bbox_intersect_edge(bbox_st const* bb, double const* nd, uint32_t s, uint32_t t) {
    double d[2] = {nd[2*t] - nd[2*s], nd[2*t+1] - nd[2*s+1]}, t0, t1;
    return seg_clip(bb, nd + 2*s, d, &t0, &t1);
}

bbox_st edge_get_bbox(double const* nd, uint32_t s, uint32_t t) {
    bbox_st b;
    for (int k = 0; k < 2; k++) {
        double a = nd[2*s+k], c = nd[2*t+k];
        b.min[k] = a < c ? a : c;  b.max[k] = a < c ? c : a;
    }
    return b;
}

bbox_st bbox_merge(bbox_st const a, bbox_st const b) {
    bbox_st r;
    for (int k = 0; k < 2; k++) {
        r.min[k] = a.min[k] < b.min[k] ? a.min[k] : b.min[k];
        r.max[k] = a.max[k] > b.max[k] ? a.max[k] : b.max[k];
    }
    return r;
}

void bbox_add_edge(bbox_st* bb, double const* nd, uint32_t s, uint32_t t) {
    *bb = bbox_merge(*bb, edge_get_bbox(nd, s, t));
}

// ============ Quadtree: memory ============
quadtree_st* quadtree_new(uint32_t bucket_size, uint32_t max_depth) {
    quadtree_st* const qt = calloc(1, sizeof(*qt));
    qt->bucket_size = bucket_size ? bucket_size : 1;
    qt->max_depth = max_depth;
    return qt;
}

static void qt_reset(quadtree_st* qt) {
    for (uint32_t i = 0; i < qt->nqnodes; ++i) free(qt->qnodes[i].objects);
    free(qt->qnodes);
    qt->qnodes = NULL; qt->nqnodes = qt->qcap = 0;
}

void quadtree_destroy(quadtree_st* qt) { qt_reset(qt); }  // nodes/edges stay owned by the caller

// Allocate n zeroed qnodes (leaves with no children); returns index of the first. Indices, not pointers, stay valid.
static uint32_t qt_new_nodes(quadtree_st* qt, uint32_t n) {
    if (qt->nqnodes + n > qt->qcap) {
        qt->qcap = 2 * qt->qcap > qt->nqnodes + n ? 2 * qt->qcap : qt->nqnodes + n + 64;
        qt->qnodes = realloc(qt->qnodes, qt->qcap * sizeof(qnode_st));
    }
    memset(qt->qnodes + qt->nqnodes, 0, n * sizeof(qnode_st));
    qt->nqnodes += n;
    return qt->nqnodes - n;
}

void quadtree_set_edges(quadtree_st* qt, double const* nodes, uint32_t const* edges, uint32_t nnodes, uint32_t nedges) {
    qt->nodes = nodes; qt->edges = edges; qt->nnodes = nnodes; qt->nedges = nedges;
}

// ============ Quadtree: build ============
// Storage rule (report): an edge is stored in EVERY leaf whose cell it intersects (closed cells).
// For this structure qnode.bbox is the square CELL (not the tight bbox); leaves split while
// nobjects > bucket_size and depth < max_depth (max_depth wins, e.g. for duplicate edges).
// A cell is split only if at least one child receives a NON-EMPTY PROPER subset of its edges ("progress").
// Otherwise (duplicates, edges crossing at one point, collinear overlaps) deeper cells could never
// separate them and a segment of length L would create ~L*2^depth cells. max_depth stays a hard cap.
static void build_q(quadtree_st* qt, uint32_t ni, uint32_t depth, uint32_t const* ids, uint32_t n) {
    if (n > qt->bucket_size && depth < qt->max_depth) {
        bbox_st b = qt->qnodes[ni].bbox, cb[4];
        double mx = 0.5 * (b.min[0] + b.max[0]), my = 0.5 * (b.min[1] + b.max[1]);
        uint32_t m[4] = {0}, * lst = malloc(4 * (size_t)n * sizeof(uint32_t));
        int progress = 0;
        for (int k = 0; k < 4; k++) {
            cb[k].min[0] = (k & 1) ? mx : b.min[0];  cb[k].max[0] = (k & 1) ? b.max[0] : mx;
            cb[k].min[1] = (k & 2) ? my : b.min[1];  cb[k].max[1] = (k & 2) ? b.max[1] : my;
            for (uint32_t i = 0; i < n; i++)
                if (bbox_intersect_edge(&cb[k], qt->nodes, qt->edges[2*ids[i]], qt->edges[2*ids[i]+1])) lst[k*n + m[k]++] = ids[i];
            if (m[k] > 0 && m[k] < n) progress = 1;
        }
        if (progress) {
            uint32_t c = qt_new_nodes(qt, 4);                 // may realloc: always use indices afterwards
            for (int k = 0; k < 4; k++) {
                qt->qnodes[ni].children[k] = c + k;
                qt->qnodes[c + k].bbox = cb[k];
                build_q(qt, c + k, depth + 1, lst + (size_t)k*n, m[k]);
            }
            free(lst);
            return;
        }
        free(lst);
    }
    qt->qnodes[ni].objects = malloc((n ? n : 1) * sizeof(uint32_t));   // leaf
    memcpy(qt->qnodes[ni].objects, ids, n * sizeof(uint32_t));
    qt->qnodes[ni].nobjects = n;
}

static uint32_t* all_ids(quadtree_st const* qt) {
    uint32_t* ids = malloc((qt->nedges + 1) * sizeof(uint32_t));
    for (uint32_t i = 0; i < qt->nedges; i++) ids[i] = i;
    return ids;
}

static bbox_st edges_bbox(quadtree_st const* qt) {
    bbox_st b = bbox_empty();
    for (uint32_t i = 0; i < qt->nedges; i++) bbox_add_edge(&b, qt->nodes, qt->edges[2*i], qt->edges[2*i+1]);
    return b;
}

void quadtree_build(quadtree_st* qt) {
    qt_reset(qt);
    qt_new_nodes(qt, 1);
    bbox_st b = edges_bbox(qt);
    if (qt->nedges == 0) { qt->qnodes[0].bbox = bbox_empty(); qt->qnodes[0].objects = malloc(sizeof(uint32_t)); return; }
    double h = 0.5 * fmax(b.max[0] - b.min[0], b.max[1] - b.min[1]) * (1 + 1e-9);   // square root cell
    if (h == 0) h = 1;
    double cx = 0.5 * (b.min[0] + b.max[0]), cy = 0.5 * (b.min[1] + b.max[1]);
    qt->qnodes[0].bbox = (bbox_st){{cx - h, cy - h}, {cx + h, cy + h}};
    uint32_t* ids = all_ids(qt);
    build_q(qt, 0, 0, ids, qt->nedges);
    free(ids);
}

// ============ Hilbert-packed tree ============
// Storage rule (report): each edge is stored ONCE. Edges are sorted by the Hilbert key of their
// midpoint (16 bits/axis on the global bbox); consecutive ranges are split in 4 equal parts
// (n <= bucket_size -> leaf). qnode.bbox is the TIGHT bbox of the subtree (R-tree style).
// Hilbert-packed tree. Storage rule (report): each edge is stored ONCE. Edges are ordered by the Hilbert
// key of their midpoint (hilbert_order from student_triangulation.c, shared with the insertion order),
// then each range of the order is split in 4 equal parts (n <= bucket_size -> leaf).
// qnode.bbox is the TIGHT bbox of the subtree (R-tree style).
static void build_h(quadtree_st* qt, uint32_t ni, uint32_t const* ord, uint32_t lo, uint32_t hi) {
    uint32_t n = hi - lo;
    qnode_st* q = &qt->qnodes[ni];
    q->bbox = bbox_empty();
    if (n <= qt->bucket_size) {
        q->objects = malloc((n ? n : 1) * sizeof(uint32_t));
        q->nobjects = n;
        for (uint32_t i = 0; i < n; i++) {
            q->objects[i] = ord[lo + i];
            bbox_add_edge(&q->bbox, qt->nodes, qt->edges[2*ord[lo+i]], qt->edges[2*ord[lo+i]+1]);
        }
        return;
    }
    uint32_t c = qt_new_nodes(qt, 4);
    for (int k = 0; k < 4; k++) {
        qt->qnodes[ni].children[k] = c + k;
        build_h(qt, c + k, ord, lo + (uint64_t)n * k / 4, lo + (uint64_t)n * (k + 1) / 4);
        qt->qnodes[ni].bbox = bbox_merge(qt->qnodes[ni].bbox, qt->qnodes[c + k].bbox);
    }
}

void quadtree_build_hilbert(quadtree_st* qt) {
    qt_reset(qt);
    qt_new_nodes(qt, 1);
    double* mid = malloc((2 * (size_t)qt->nedges + 2) * sizeof(double));   // edge midpoints
    for (uint32_t i = 0; i < qt->nedges; i++)
        for (int k = 0; k < 2; k++)
            mid[2*i+k] = 0.5 * (qt->nodes[2*qt->edges[2*i]+k] + qt->nodes[2*qt->edges[2*i+1]+k]);
    uint32_t* ord = qt->nedges ? hilbert_order(mid, qt->nedges) : NULL;
    build_h(qt, 0, ord, 0, qt->nedges);
    free(mid); free(ord);
}

// ============ Queries (shared by both structures) ============
static double box_dist2(bbox_st const* b, double x, double y) {
    double dx = fmax(fmax(b->min[0] - x, x - b->max[0]), 0), dy = fmax(fmax(b->min[1] - y, y - b->max[1]), 0);
    return dx*dx + dy*dy;
}

static double pt_seg_dist2(double px, double py, double const* a, double const* b, double* c) {
    double ex = b[0]-a[0], ey = b[1]-a[1], l2 = ex*ex + ey*ey;
    double t = l2 > 0 ? ((px-a[0])*ex + (py-a[1])*ey) / l2 : 0;
    t = t < 0 ? 0 : t > 1 ? 1 : t;
    c[0] = a[0] + t*ex;  c[1] = a[1] + t*ey;
    return (px-c[0])*(px-c[0]) + (py-c[1])*(py-c[1]);
}

// best->distance holds the SQUARED distance during the search.
// Pruning is valid even though an edge may be stored in several cells: the cell containing the
// edge's closest point is at least as close as that point, so it is never pruned wrongly.
static void nn_rec(quadtree_st const* qt, uint32_t ni, double px, double py, neirest_edge_st* best) {
    qnode_st const* q = &qt->qnodes[ni];
    if (qnode_is_leaf(q)) {
        for (uint32_t i = 0; i < q->nobjects; i++) {
            uint32_t e = q->objects[i];
            double c[2], d2 = pt_seg_dist2(px, py, qt->nodes + 2*qt->edges[2*e], qt->nodes + 2*qt->edges[2*e+1], c);
            if (d2 < best->distance) { best->distance = d2; best->neirest_edge_id = e; best->p[0] = c[0]; best->p[1] = c[1]; }
        }
        return;
    }
    uint32_t ord[4]; double d2[4];
    for (int k = 0; k < 4; k++) {                      // insertion sort of the children by distance
        uint32_t ch = q->children[k]; double d = box_dist2(&qt->qnodes[ch].bbox, px, py);
        int j = k; while (j > 0 && d2[j-1] > d) { d2[j] = d2[j-1]; ord[j] = ord[j-1]; j--; }
        d2[j] = d; ord[j] = ch;
    }
    for (int k = 0; k < 4; k++) if (d2[k] < best->distance) nn_rec(qt, ord[k], px, py, best);
}

neirest_edge_st quadtree_find_closest_edge(quadtree_st const* qt, double const px, double const py) {
    neirest_edge_st best = {UINT32_MAX, DBL_MAX, {0, 0}};
    if (qt->nqnodes) nn_rec(qt, 0, px, py, &best);
    if (best.neirest_edge_id != UINT32_MAX) best.distance = sqrt(best.distance);
    return best;
}

// Segment p + t*d (t in [0,1]) against edge [a,b]. Policy: closed segments (endpoint contacts count,
// tolerance 1e-12 on the edge parameter); collinear overlap -> first touched point; zero displacement -> no hit;
// a particle already ON a wall reports t = 0 (caller decides how to back off).
static int seg_seg(double const* p, double const* d, double const* a, double const* b, double* t) {
    double dd = d[0]*d[0] + d[1]*d[1];
    if (dd == 0) return 0;
    double e[2] = {b[0]-a[0], b[1]-a[1]}, w[2] = {a[0]-p[0], a[1]-p[1]};
    double den = d[0]*e[1] - d[1]*e[0], wd = w[0]*d[1] - w[1]*d[0];
    double ee = e[0]*e[0] + e[1]*e[1], ww = w[0]*w[0] + w[1]*w[1];
    if (fabs(den) > 1e-14 * sqrt(dd * ee)) {
        double tt = (w[0]*e[1] - w[1]*e[0]) / den, u = wd / den;
        if (tt < 0 || tt > 1 || u < -1e-12 || u > 1 + 1e-12) return 0;
        *t = tt; return 1;
    }
    if (fabs(wd) > 1e-12 * sqrt(dd) * (sqrt(ww) + sqrt(ee))) return 0;   // parallel, not collinear
    double ta = (w[0]*d[0] + w[1]*d[1]) / dd, tb = ((b[0]-p[0])*d[0] + (b[1]-p[1])*d[1]) / dd;
    double lo = ta < tb ? ta : tb, hi = ta < tb ? tb : ta;
    if (hi < 0 || lo > 1) return 0;
    *t = lo > 0 ? lo : 0; return 1;
}

static void ix_rec(quadtree_st const* qt, uint32_t ni, double const* p, double const* d, intersection_st* best) {
    qnode_st const* q = &qt->qnodes[ni];
    if (qnode_is_leaf(q)) {
        for (uint32_t i = 0; i < q->nobjects; i++) {
            uint32_t e = q->objects[i]; double t;
            if (seg_seg(p, d, qt->nodes + 2*qt->edges[2*e], qt->nodes + 2*qt->edges[2*e+1], &t) && t < best->t) {
                best->intersects = 1; best->intersection_edge_id = e; best->t = t;
            }
        }
        return;
    }
    uint32_t ord[4]; double t0[4]; int m = 0;          // visit crossed children by increasing entry parameter
    for (int k = 0; k < 4; k++) {
        double a, b; uint32_t ch = q->children[k];
        if (!seg_clip(&qt->qnodes[ch].bbox, p, d, &a, &b)) continue;
        int j = m++; while (j > 0 && t0[j-1] > a) { t0[j] = t0[j-1]; ord[j] = ord[j-1]; j--; }
        t0[j] = a; ord[j] = ch;
    }
    for (int k = 0; k < m; k++) if (t0[k] <= best->t) ix_rec(qt, ord[k], p, d, best);
}

intersection_st quadtree_find_intersecting_edge(quadtree_st const* qt, double const* nodes, uint32_t s, uint32_t t) {
    intersection_st best = {0, UINT32_MAX, 2.0};       // t = 2 acts as +infinity during the search
    double p[2] = {nodes[2*s], nodes[2*s+1]}, d[2] = {nodes[2*t] - p[0], nodes[2*t+1] - p[1]};
    double a, b;
    if (qt->nqnodes && seg_clip(&qt->qnodes[0].bbox, p, d, &a, &b)) ix_rec(qt, 0, p, d, &best);
    if (!best.intersects) best.t = 0;
    return best;
}
