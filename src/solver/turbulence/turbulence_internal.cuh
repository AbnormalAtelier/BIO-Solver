#ifndef TURBULENCE_INTERNAL_CUH
#define TURBULENCE_INTERNAL_CUH

#include "turbulence.cuh"

struct SaState;

struct Turbulence {
    TurbulenceConfig config;
    int n;
    double *muT; /* owned device array; rho * nuT, not nuT */
    SaState *sa;
};

/* Model-specific setup, update and cleanup. */
/* Allocate fields, wall geometry, CSR and linear solver; initialize nuTilda and muT. */
TurbulenceStatus saCreate(Turbulence *t, const Mesh *mesh, const FlowBCs *bc);
TurbulenceStatus saCorrect(Turbulence *t, const Dev *mesh,
                           const double *u, const double *v, const double *F);
void saDestroy(Turbulence *t);

#endif
