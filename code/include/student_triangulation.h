#ifndef __STUDENT_TRIANGULATION_H__
#define __STUDENT_TRIANGULATION_H__
#define HE_GHOST UINT32_MAX        // symbolic vertex at infinity (never index coordinates with it)
#define HE_DEAD  (UINT32_MAX - 1)  // marks a deleted triangle slot

#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif

// =========================== Structures ============================

// Minimal boundary structure 
typedef struct {
    // You can modify anything you need. e.g. tags for wall contact...
    double * nodes;  // Coordinates of the boundary nodes in row-major. 
                     // NOTE: this can contains nodes that are not in the boundary, 
                     //       as long as the @edges contains only boundary nodes
    uint32_t * edges; // The boundary edges
    uint32_t nnodes; // number of nodes
    uint32_t nedges; // number of edges
} boundary_st;

// Minimal mesh structure
typedef struct {
    double * nodes;
    double * size_field;
    uint32_t * elems;     // 3*nelems vertex ids, CCW. Half-edge 3t+k goes elems[3t+k] -> elems[3t+(k+1)%3]
    int32_t * opposite;   // 3*nelems twin half-edge, or -1 on the boundary
    uint32_t nnodes;
    uint32_t nelems;      // number of triangle SLOTS used (live + dead); = live count after he_compact
    uint32_t cap;         // allocated triangle slots
    uint32_t ndead;       // dead slots waiting in the free list
    uint32_t free_head;   // free list head, stored as slot+1 (0 = empty, so zero-init is valid)
} mesh_st;

// ---------- Half-edge queries (inline, no storage for next/prev/tri) ----------
static inline uint32_t he_tri (uint32_t he) { return he / 3; }
static inline uint32_t he_next(uint32_t he) { return he % 3 == 2 ? he - 2 : he + 1; }
static inline uint32_t he_prev(uint32_t he) { return he % 3 == 0 ? he + 2 : he - 1; }
static inline uint32_t he_org (mesh_st const * m, uint32_t he) { return m->elems[he]; }
static inline uint32_t he_dst (mesh_st const * m, uint32_t he) { return m->elems[he_next(he)]; }
static inline int32_t  he_twin(mesh_st const * m, uint32_t he) { return m->opposite[he]; }

// Link two half-edges as twins (b may be -1 for a boundary edge)
static inline void he_link(mesh_st * m, uint32_t a, int32_t b) {
    m->opposite[a] = b;
    if (b >= 0) m->opposite[b] = (int32_t)a;
}

static inline int tri_is_dead (mesh_st const * m, uint32_t t) { return m->elems[3*t]   == HE_DEAD;  }
static inline int tri_is_ghost(mesh_st const * m, uint32_t t) { return m->elems[3*t+2] == HE_GHOST; }

// Vertices of triangle t, CCW (pointer to 3 consecutive ids)
static inline uint32_t const * tri_vertices(mesh_st const * m, uint32_t t) { return m->elems + 3*t; }

// Neighbour across edge k of t (edge k = half-edge 3t+k, opposite to vertex (k+2)%3), or -1
static inline int32_t tri_neighbor(mesh_st const * m, uint32_t t, int k) {
    int32_t o = m->opposite[3*t + k];
    return o < 0 ? -1 : o / 3;
}
static inline void tri_neighbors(mesh_st const * m, uint32_t t, int32_t n[3]) {
    for (int k = 0; k < 3; k++) n[k] = tri_neighbor(m, t, k);
}
// The two triangles sharing half-edge he: t[0] is its own, t[1] is across (or -1)
static inline void he_triangles(mesh_st const * m, uint32_t he, int32_t t[2]) {
    t[0] = (int32_t)(he / 3);
    t[1] = tri_neighbor(m, he / 3, he % 3);
}

// ---------- Non-inline (in the .c) ----------
uint32_t tri_add (mesh_st * m, uint32_t a, uint32_t b, uint32_t c); // returns slot; ghost rotated to slot 2
void     tri_remove(mesh_st * m, uint32_t t);                        // frees slot, does NOT touch neighbours
int32_t  he_find  (mesh_st const * m, uint32_t t, uint32_t a, uint32_t b); // half-edge a->b of t, or -1
uint32_t he_compact(mesh_st * m, uint8_t const * to_delete);         // squeeze out dead/deleted slots
// Hilbert insertion order of n points (interleaved xy): malloc'd, order[k] = index of the k-th point. Caller frees.
uint32_t * hilbert_order(double const * nodes, uint32_t n);

extern int g_unsorted_insertion;   // benchmark switch: 1 = identity insertion order
uint64_t mesh_walk_steps(void);    // triangles crossed by all walks since the last reset
void     mesh_walk_reset(void);
// ============================= Functions ============================

/* Triangulate the nodes of an existing triangulation. Tries to reuse memory if it exists.
 *
 * @param mesh [in/out]: on input, the mesh object to use. The triangulation will use the mesh.nodes 
 *                       on output, the mesh.elems contains the Delaunay triangulation
 *
 * @return mesh: The mesh constructed from @mesh.nodes
 */
void mesh_triangulate(mesh_st* mesh);

/* Retrieve the boundary of a mesh.
 *
 * @param mesh [in]: the mesh
 *
 * @return bnd: The boundary the input mesh
 */
boundary_st mesh_get_boundary(mesh_st const * mesh);

/* Delete selected elements in the mesh.
 *
 * We encourage you to store the half-edges inside the mesh and to modify them 
 * at the same time as deleting elements. This will make mesh adaptation 
 * a lot easier.
 *
 * @param mesh [in/out]: On input, the mesh from which to delete elements.
 *                       On output, the mesh without the deleted elements. (updated elems/nelems)
 * @param to_delete [in]: The elements to delete in the mesh. 
 *                        If to_delete[i] = 0, the i-th element is kept.
 *                        if to_delete[i] = 1, the i-th element is deleted.
 *                        Size = nelems
 *
 * @return nelems_out: the remaining element in the mesh (i.e. the number of zeros in @to_delete)
 */
uint32_t mesh_delete_elements(mesh_st* mesh, uint8_t const * to_delete);

/* Adapt a mesh according to mesh.size_field (e.g. Chew's algorithm)
 *
 * NOTE: fields is a double pointer (**) because you will need to resize (and thus reallocate)
 *       them. Take a look at "realloc(...)" : https://koor.fr/C/cstdlib/realloc.wp
 *       E.g: *fields = realloc(*fields, nfields*new_size*sizeof(double));
 *
 *       If we gave a single pointer (*), any reallocation would only 
 *       be seen from inside the function and not from the caller. Meaning that 
 *       the caller would get a freed @field afterward without explanation.
 *
 *       If you think about it, the same is true for nodes, elems, and size_field
 *       because they are pointers inside a struct pointer. Hence resizing 
 *
 *
 * @param mesh [in/out]: On input, the initial mesh with its target size field. 
 *                                 mesh.nodes contains the initial nodes 
 *                                 mesh.elements contains the initial elements 
 *                                 mesh.size_field contains the target size field at each node
 *                       On output, the adapted mesh
 *                                 mesh.nodes contains the initial nodes extended by the final nodes
 *                                 mesh.elements contains the elements of the adapted mesh
 *                                 mesh.size_field contains the linearly interpolated size field at each nodes
 * @param fields [in/out]: On input, the scalar fields at each node of the initial mesh
 *                         On output, the interpolated scalar field at each node of the final mesh
 *                         initial size = nfields*nnodes, final size = nfields* (nnodes + nadd)
 * @param nfields [in]: The number of fields to interpolate.
 *
 * @return nadd: The number of added nodes in the mesh
 */
uint32_t mesh_adapt(mesh_st* mesh, double** fields, uint32_t const nfields);

typedef enum { ALPHA_AVG = 0, ALPHA_MIN = 1, ALPHA_MAX = 2 } alpha_rule_et;


/* Alpha-shape filter: delete every triangle whose circumradius exceeds its threshold.
 * @param alpha_i [in]: nodal sizes (nnodes). If NULL, the constant @alpha is used for all triangles.
 * @param alpha   [in]: global alpha (used only if alpha_i == NULL)
 * @param rule    [in]: how to aggregate alpha_i over (i,j,k): average / min / max
 * @return number of remaining elements */
uint32_t mesh_alpha_shape(mesh_st* mesh, double const* alpha_i, double alpha, alpha_rule_et rule);

/* Quality of a finite mesh: number of bad triangles (R/lmin > CHEW_RHO or R > mean nodal size)
 * and minimum angle in degrees. Use it before/after mesh_adapt for Task 7. */
void mesh_quality(mesh_st const * mesh, uint32_t * nbad, double * min_angle_deg);

/* Remove nodes closer than factor*h (mean of the two nodal sizes) to an already kept node.
 * Nodes are scanned in index order, so original particles are kept over later Steiner points.
 * Compacts nodes, size_field and fields (node-major, nfields per node). The element array is NOT
 * updated: call mesh_triangulate afterwards. Returns the number of removed nodes. */
uint32_t mesh_coarsen(mesh_st * mesh, double * fields, uint32_t nfields, double factor);


#ifdef __cplusplus
};
#endif

#endif // __STUDENT_TRIANGULATION_H__
