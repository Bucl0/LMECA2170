/* Tâche alpha-shape : teste mesh_alpha_shape sur 3 nuages non convexes.
 * Sortie : out_<forme>_<k>.txt  (une ligne = un triangle : x1 y1 x2 y2 x3 y3)
 * Compilation : voir Makefile / commande dans la réponse. */
#include "student_triangulation.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#define PI 3.14159265358979323846
static uint32_t s = 12345u;
static double rnd(void){ s ^= s<<13; s ^= s>>17; s ^= s<<5; return s / 4294967296.0; }

typedef struct { double *x; uint32_t n, cap; } cloud_t;
static void add(cloud_t *c, double x, double y){
    if (c->n == c->cap){ c->cap = c->cap ? 2*c->cap : 1024; c->x = realloc(c->x, 2*c->cap*sizeof(double)); }
    c->x[2*c->n] = x; c->x[2*c->n+1] = y; c->n++;
}
static void number_8(cloud_t *c, int n){
    while ((int)c->n < n){
        double x = 2*rnd()-1, y = 2*rnd()-1;

        double r_top = hypot(x, y - 0.45);
        double r_bottom = hypot(x, y + 0.35);

        if ((r_top >= 0.20 && r_top <= 0.35) ||
            (r_bottom >= 0.35 && r_bottom <= 0.55))
            add(c, x, y);
    }
}
/* ---- nuages (densité à peu près uniforme : h ~ 0.05) ---- */
static void annulus(cloud_t *c, int n){            // couronne r in [0.5, 1]
    while ((int)c->n < n){ double x = 2*rnd()-1, y = 2*rnd()-1, r = hypot(x,y);
        if (r >= 0.5 && r <= 1.0) add(c, x, y); } }
static void dumbbell(cloud_t *c, int n){           // 2 disques + pont fin
    while ((int)c->n < n){ double x = 3*rnd()-1.5, y = 2*rnd()-1;
        int a = hypot(x+1,y) <= 0.5, b = hypot(x-1,y) <= 0.5, p = fabs(x) <= 0.6 && fabs(y) <= 0.06;
        if (a||b||p) add(c, x, y); } }
static void letter_C(cloud_t *c, int n){           // lettre C = arc d'anneau (ouverture à droite)
    while ((int)c->n < n){ double x = 2*rnd()-1, y = 2*rnd()-1, r = hypot(x,y), th = atan2(y,x);
        if (r >= 0.6 && r <= 1.0 && fabs(th) > PI/4) add(c, x, y); } }

/* ---- enveloppe convexe (monotone chain) : nombre de sommets ---- */
static double X(double*p,uint32_t i){return p[2*i];}
static double Y(double*p,uint32_t i){return p[2*i+1];}
static double *gp;
static int cmp(const void*a,const void*b){ uint32_t i=*(uint32_t*)a,j=*(uint32_t*)b;
    if (X(gp,i)!=X(gp,j)) return X(gp,i)<X(gp,j)?-1:1; return (Y(gp,i)>Y(gp,j))-(Y(gp,i)<Y(gp,j)); }
static double cr(uint32_t o,uint32_t a,uint32_t b){return (X(gp,a)-X(gp,o))*(Y(gp,b)-Y(gp,o))-(Y(gp,a)-Y(gp,o))*(X(gp,b)-X(gp,o));}
static uint32_t hull_size(double*p,uint32_t n){
    uint32_t *id=malloc(n*4),*h=malloc(2*n*4),k=0; gp=p;
    for(uint32_t i=0;i<n;i++)id[i]=i; qsort(id,n,4,cmp);
    for(uint32_t i=0;i<n;i++){while(k>=2&&cr(h[k-2],h[k-1],id[i])<=0)k--;h[k++]=id[i];}
    for(int i=n-2,t=k+1;i>=0;i--){while(k>=t&&cr(h[k-2],h[k-1],id[i])<=0)k--;h[k++]=id[i];}
    free(id);free(h);return k-1;
}

static void dump(mesh_st*m,const char*name,int k){
    char f[128]; snprintf(f,sizeof f,"out_%s_%d.txt",name,k); FILE*o=fopen(f,"w");
    for(uint32_t t=0;t<m->nelems;t++){ uint32_t const*v=tri_vertices(m,t);
        fprintf(o,"%g %g %g %g %g %g\n",m->nodes[2*v[0]],m->nodes[2*v[0]+1],m->nodes[2*v[1]],m->nodes[2*v[1]+1],m->nodes[2*v[2]],m->nodes[2*v[2]+1]); }
    fclose(o);
}

static void run(const char*name, cloud_t*c, double const*alphas, int na){
    printf("=== %s : %u points ===\n", name, c->n);
    uint32_t hs = hull_size(c->x, c->n);
    for (int k=0;k<na;k++){
        mesh_st m={0}; m.nodes=malloc(2*c->n*sizeof(double)); memcpy(m.nodes,c->x,2*c->n*sizeof(double)); m.nnodes=c->n;
        mesh_triangulate(&m);
        uint32_t ndt=m.nelems;
        uint32_t left=mesh_alpha_shape(&m,NULL,alphas[k],ALPHA_AVG);
        boundary_st b=mesh_get_boundary(&m);
        printf("alpha=%-8g  triangles %5u / %5u  arêtes de bord %5u", alphas[k], left, ndt, b.nedges);
        if (left==ndt) printf("  (DT complète ; sommets de l'enveloppe = %u, arêtes de bord = %u)", hs, b.nedges);
        printf("\n");
        dump(&m,name,k); free(b.edges); free(m.nodes); free(m.elems); free(m.opposite);
    }
}

int main(void){
    double al[] = {0.01,0.05, 0.3, 1};
    int na = sizeof al/sizeof *al;
    cloud_t a={0}, d={0}, l={0}, n={0};
    annulus(&a,2500); dumbbell(&d,2500); letter_C(&l,2500); number_8(&n,2500);
    run("annulus",&a,al,na); run("dumbbell",&d,al,na); run("letterC",&l,al,na); run("number8",&n,al,na);
    return 0;
}
