#ifndef CONVECTION_DIFFUSION_H
#define CONVECTION_DIFFUSION_H
#include "../../io/case.h"
#include "../../mesh/mesh.h"
#ifdef __cplusplus
extern "C" {
#endif
/* Steady convection-diffusion div(gamma grad phi) - div(rho u phi) = source on the GPU, uniform velocity (u, v),
   first-order upwind, deferred non-orthogonal diffusion correction, Jacobi-BiCGStab.
   phi, gx, gy must each hold m->nCells doubles. */
void solveConvDiffGPU(const Mesh *m, const Case *c, double *phi, double *gx, double *gy);
#ifdef __cplusplus
}
#endif
#endif
