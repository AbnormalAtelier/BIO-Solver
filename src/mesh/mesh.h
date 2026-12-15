#ifndef MESH_H
#define MESH_H
/* 2D unstructured finite-volume mesh read from a Gmsh .msh.
   Format 2.2 ASCII is read directly; any other format (4.x, binary, ...) is converted to 2.2
   automatically by calling the gmsh executable, so gmsh must be on PATH for those.
   Cells: triangles and quads. Boundary patches come from Gmsh "Physical Curve" names. */

#define MAX_PATCH 64
#define NAME_LEN 64

typedef struct {
    int nNodes, nCells;
    double *px, *py; /* node coordinates */
    int *cellOff;    /* nCells+1 offsets into cellNodes */
    int *cellNodes;  /* node indices, CCW per cell */

    double *cx, *cy, *vol; /* cell centroid and area (unit depth) */

    /* Cell-face entries: cell c owns entries off[c]..off[c+1]-1, one per face. */
    int *off;        /* same as cellOff */
    int *nbr;        /* neighbour cell, -1 on a boundary face */
    int *patch;      /* boundary patch id, -1 on an internal face */
    double *Sx, *Sy; /* outward face area vector (seen from this cell) */
    double *fx, *fy; /* face centroid */

    int nPatches;
    char patchNames[MAX_PATCH][NAME_LEN];
    int patchFaceCount[MAX_PATCH];
} Mesh;

#ifdef __cplusplus
extern "C" {
#endif
void readGmsh(const char *path, Mesh *m); /* converts to 2.2 via gmsh if needed; exits with a message on error */
/* Check the mesh before solving and print a one-line quality summary.
   Exits with a message if a cell has no area, if a face normal points away from the neighbour
   (S.d <= 0, which would give a negative diffusion coefficient), or if a cell's neighbours are
   collinear (the least-squares gradient would divide by zero).
   Warns when the worst non-orthogonality angle is large, because the deferred correction then needs many passes. */
void checkMesh(const Mesh *m);
void freeMesh(Mesh *m);
#ifdef __cplusplus
}
#endif
#endif
