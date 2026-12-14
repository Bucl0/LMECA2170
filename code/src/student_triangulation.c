#include "student_triangulation.h"
#include <stdlib.h>
#include <string.h>

// Documentation can be found in student_triangulation.h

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
