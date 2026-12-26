#include "simple.h"
#include <stdio.h>
#include <stdlib.h>

/* Keep the public entry point independent of the two named GPU implementations. */
void solveSimpleGPU(const Mesh *m, const Case *c, const FlowBCs *bc, double *u, double *v, double *p) {
    switch (c->momentumForm) {
    case MOMENTUM_EXPLICIT:
        solveSimpleExplicitGPU(m, c, bc, u, v, p);
        return;
    case MOMENTUM_IMPLICIT:
        solveSimpleImplicitGPU(m, c, bc, u, v, p);
        return;
    default:
        fprintf(stderr, "error: unknown SIMPLE momentumForm\n");
        exit(1);
    }
}
