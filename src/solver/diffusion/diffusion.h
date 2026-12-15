#ifndef DIFFUSION_H
#define DIFFUSION_H
#include "../../io/case.h"
#include "../../mesh/mesh.h"
#ifdef __cplusplus
extern "C" {
#endif
/* Steady diffusion div(gamma grad phi) = source on the GPU.
   Cell-centred FVM, deferred non-orthogonal correction, IC(0)-preconditioned CG.
   phi, gx, gy must each hold m->nCells doubles. */
void solveDiffusionGPU(const Mesh *m, const Case *c, double *phi, double *gx, double *gy);
#ifdef __cplusplus
}
#endif
#endif
