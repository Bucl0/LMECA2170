#include "student_triangulation.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define HILBERT_ORDER 16u   // fixed depth: 2^16 x 2^16 grid -> 32-bit key

// Documentation can be found in student_triangulation.h



// ============================= Half-edge queries ============================
static void tri_reserve(mesh_st * m) {
    if (m->nelems < m->cap) return;
    m->cap = m->cap ? 2 * m->cap : 1024;
    m->elems    = realloc(m->elems,    3 * (size_t)m->cap * sizeof(uint32_t));
    m->opposite = realloc(m->opposite, 3 * (size_t)m->cap * sizeof(int32_t));
}

uint32_t tri_add(mesh_st * m, uint32_t a, uint32_t b, uint32_t c) {
    // Keep the ghost vertex in slot 2 via a cyclic permutation (orientation preserved)
    if      (a == HE_GHOST) { uint32_t s = a; a = b; b = c; c = s; }
    else if (b == HE_GHOST) { uint32_t s = c; c = b; b = a; a = s; }

    uint32_t t;
    if (m->free_head) {                       // reuse a dead slot first (cache-hot, no growth)
        t = m->free_head - 1;
        m->free_head = m->elems[3*t + 1];
        m->ndead--;
    } else {
        tri_reserve(m);
        t = m->nelems++;
    }
    m->elems[3*t] = a; m->elems[3*t+1] = b; m->elems[3*t+2] = c;
    m->opposite[3*t] = m->opposite[3*t+1] = m->opposite[3*t+2] = -1;
    return t;
}

void tri_remove(mesh_st * m, uint32_t t) {
    m->elems[3*t]   = HE_DEAD;
    m->elems[3*t+1] = m->free_head;           // chain the free list through the dead slot
    m->free_head    = t + 1;
    m->ndead++;
}

int32_t he_find(mesh_st const * m, uint32_t t, uint32_t a, uint32_t b) {
    for (int k = 0; k < 3; k++)
        if (m->elems[3*t+k] == a && m->elems[3*t+(k+1)%3] == b) return 3*t + k;
    return -1;
}

uint32_t he_compact(mesh_st * m, uint8_t const * del) {
    uint32_t n = 0, ns = m->nelems;
    uint32_t * map = malloc(ns * sizeof(uint32_t));
    for (uint32_t t = 0; t < ns; t++)
        map[t] = (tri_is_dead(m, t) || (del && del[t])) ? HE_GHOST : n++;
    for (uint32_t t = 0; t < ns; t++) {       // in place: map[t] <= t, so we never overwrite unread data
        if (map[t] == HE_GHOST) continue;
        uint32_t nt = map[t];
        uint32_t v[3] = { m->elems[3*t], m->elems[3*t+1], m->elems[3*t+2] };
        for (int k = 0; k < 3; k++) {
            int32_t o = m->opposite[3*t+k];   // twin in a removed triangle becomes a boundary edge
            m->opposite[3*nt+k] = (o < 0 || map[o/3] == HE_GHOST) ? -1 : (int32_t)(3*map[o/3] + o%3);
            m->elems[3*nt+k] = v[k];
        }
    }
    free(map);
    m->nelems = n; m->ndead = 0; m->free_head = 0;
    return n;
}


// ============================= Hilbert ============================
// Hilbert key of integer cell (x,y) in [0, 2^HILBERT_ORDER)^2 (iterative xy -> d)
static uint32_t hilbert_key(uint32_t x, uint32_t y) {
    const uint32_t n = 1u << HILBERT_ORDER;
    uint32_t d = 0;
    for (uint32_t s = n >> 1; s > 0; s >>= 1) {
        uint32_t rx = (x & s) > 0, ry = (y & s) > 0;
        d += s * s * ((3 * rx) ^ ry);
        if (!ry) {                                   // rotate/flip the quadrant
            if (rx) { x = n - 1 - x; y = n - 1 - y; }
            uint32_t t = x; x = y; y = t;
        }
    }
    return d;
}

static int cmp_u64(const void * a, const void * b) {
    uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

// Returns a malloc'd permutation: order[k] = index of the k-th point to insert.
static uint32_t * hilbert_order(double const * nodes, uint32_t n) {
    double xmin = nodes[0], xmax = nodes[0], ymin = nodes[1], ymax = nodes[1];
    for (uint32_t i = 1; i < n; i++) {
        double x = nodes[2*i], y = nodes[2*i+1];
        if (x < xmin) xmin = x; if (x > xmax) xmax = x;
        if (y < ymin) ymin = y; if (y > ymax) ymax = y;
    }
    double ext = fmax(xmax - xmin, ymax - ymin);
    double scale = ext > 0 ? ((1u << HILBERT_ORDER) - 1) / ext : 0.0;  // same scale on x and y

    uint64_t * kv = malloc((size_t)n * sizeof(uint64_t));
    for (uint32_t i = 0; i < n; i++) {
        uint32_t cx = (uint32_t)((nodes[2*i]   - xmin) * scale);
        uint32_t cy = (uint32_t)((nodes[2*i+1] - ymin) * scale);
        kv[i] = ((uint64_t)hilbert_key(cx, cy) << 32) | i;           // key in high bits, id in low bits
    }
    qsort(kv, n, sizeof(uint64_t), cmp_u64);

    uint32_t * order = malloc((size_t)n * sizeof(uint32_t));
    for (uint32_t i = 0; i < n; i++) order[i] = (uint32_t)kv[i];     // keep only the id
    free(kv);
    return order;
}





void mesh_triangulate(mesh_st * mesh) {
    mesh->nelems = 0; mesh->ndead = 0; mesh->free_head = 0;   // reuse memory (elems/opposite/cap), restart empty
    // ... Bowyer-Watson (Task 3), ending with he_compact(mesh, ghost-flag array)
}

boundary_st mesh_get_boundary(mesh_st const * mesh) {
    uint32_t cnt = 0, e = 0;
    for (uint32_t he = 0; he < 3*mesh->nelems; he++)
        cnt += !tri_is_dead(mesh, he/3) && mesh->opposite[he] < 0;
    uint32_t * edges = malloc(2 * (size_t)cnt * sizeof(uint32_t));
    for (uint32_t he = 0; he < 3*mesh->nelems; he++)
        if (!tri_is_dead(mesh, he/3) && mesh->opposite[he] < 0) {
            edges[2*e] = he_org(mesh, he); edges[2*e+1] = he_dst(mesh, he); e++;
        }
    return (boundary_st){ .nodes = mesh->nodes, .edges = edges,
                          .nnodes = mesh->nnodes, .nedges = cnt };
}

uint32_t mesh_delete_elements(mesh_st * mesh, uint8_t const * to_delete) {
    return he_compact(mesh, to_delete);   // twins of removed triangles become -1 automatically
}

uint32_t mesh_delete_elements(mesh_st* mesh, uint8_t const * to_delete){
    // Do the thing...
    return mesh->nelems;
}

uint32_t mesh_adapt(mesh_st* mesh, double** fields, uint32_t const nfields){

    // Helper to access the real data.
    double * nodes = mesh->nodes;
    double * size_field = mesh->size_field;
    uint32_t* elems = mesh->elems;
    double * pfields = (fields != NULL && nfields > 0) ? *fields : NULL;
    uint32_t nnodes = mesh->nnodes;
    uint32_t nelems = mesh->nelems;

    // Do the thing...

    // Do not forget to write the pointer to the double pointer afterward
    // so that the caller can see you've reallocated data
    mesh->nodes = nodes;
    mesh->size_field = size_field;
    mesh->elems = elems;
    mesh->nnodes = nnodes;
    mesh->nelems = nelems;

    if (fields != NULL && nfields > 0) {
        *fields = pfields;
    }
    return 0;
}
