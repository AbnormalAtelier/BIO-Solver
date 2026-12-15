#ifndef VTK_H
#define VTK_H
#include "../mesh/mesh.h"
/* Legacy ASCII VTK unstructured grid, cell data: phi and grad_phi. Opens directly in ParaView. */
void writeVTK(const char *path, const Mesh *m, const double *phi, const double *gx, const double *gy);
/* Same grid for the flow solver, cell data: velocity vector U and pressure p. */
void writeVTKFlow(const char *path, const Mesh *m, const double *u, const double *v, const double *p);
#endif
