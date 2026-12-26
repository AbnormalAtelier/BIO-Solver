#ifndef SIMPLE_H
#define SIMPLE_H
#include "../../io/case.h"
#include "../../mesh/mesh.h"
#ifdef __cplusplus
extern "C" {
#endif
/* SIMPLE solver for steady incompressible flow on the GPU (work in progress).
   bc: velocity and pressure BC per mesh patch, from resolveFlowBCs.
   u, v, p must each hold m->nCells doubles. */
void solveSimpleGPU(const Mesh *m, const Case *c, const FlowBCs *bc, double *u, double *v, double *p);
/* Named implementations; solveSimpleGPU dispatches using Case.momentumForm. */
void solveSimpleExplicitGPU(const Mesh *m, const Case *c, const FlowBCs *bc, double *u, double *v, double *p);
void solveSimpleImplicitGPU(const Mesh *m, const Case *c, const FlowBCs *bc, double *u, double *v, double *p);
#ifdef __cplusplus
}
#endif
#endif
