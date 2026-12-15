#include "io/case.h"
#include "io/vtk.h"
#include "mesh/mesh.h"
#include "solver/convection_diffusion/convection_diffusion.h"
#include "solver/diffusion/diffusion.h"
#include "solver/simple/simple.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

int main(int argc, char **argv) {
    if (argc != 2) {
        fprintf(stderr, "usage: %s case.txt\n", argv[0]);
        return 2;
    }
    Case c;
    Mesh m;
    readCase(argv[1], &c);
    readGmsh(c.meshFile, &m);
    printf("mesh: %d cells, %d nodes, patches:", m.nCells, m.nNodes);
    for (int p = 0; p < m.nPatches; ++p)
        printf(" %s(%d faces)", m.patchNames[p], m.patchFaceCount[p]);
    printf("\n");
    checkMesh(&m);

    if (c.solver == SOLVER_SIMPLE) {
        FlowBCs bc;
        resolveFlowBCs(&c, &m, &bc);
        static const char *kindName[] = {"", "wall", "inlet", "outlet", "symmetry"};
        for (int p = 0; p < m.nPatches; ++p) {
            printf("  %-10s %-8s ", m.patchNames[p], kindName[bc.kind[p]]);
            if (bc.kind[p] == PATCH_OUTLET)
                printf("dU/dn = (%g, %g), p = %g\n", bc.uVal[p], bc.vVal[p], bc.pVal[p]);
            else if (bc.kind[p] == PATCH_SYMMETRY)
                printf("U.n = 0, no shear, p zeroGradient\n");
            else
                printf("U = (%g, %g), p zeroGradient\n", bc.uVal[p], bc.vVal[p]);
        }
        if (!bc.hasOutlet)
            printf("  no outlet: the pressure level is free and must be pinned in one cell\n");
        double *u = malloc(m.nCells * sizeof(double));
        double *v = malloc(m.nCells * sizeof(double));
        double *p = malloc(m.nCells * sizeof(double));
        solveSimpleGPU(&m, &c, &bc, u, v, p);
        for (int i = 0; i < m.nCells; ++i) /* never write a result that contains NaN or Inf */
            if (!isfinite(u[i]) || !isfinite(v[i]) || !isfinite(p[i])) {
                fprintf(stderr, "error: the solution is not finite (first: cell %d); no output written\n", i);
                return 1;
            }
        writeVTKFlow(c.outFile, &m, u, v, p);
        printf("wrote %s\n", c.outFile);
        free(u);
        free(v);
        free(p);
        freeMesh(&m);
        return 0;
    }

    double *phi = malloc(m.nCells * sizeof(double));
    double *gx = malloc(m.nCells * sizeof(double));
    double *gy = malloc(m.nCells * sizeof(double));
    switch (c.solver) {
    case SOLVER_DIFFUSION:
        solveDiffusionGPU(&m, &c, phi, gx, gy);
        break;
    case SOLVER_CONV_DIFF:
        solveConvDiffGPU(&m, &c, phi, gx, gy);
        break;
    default:
        fprintf(stderr, "error: unknown solver %d\n", c.solver);
        return 1;
    }
    /* never write a result that contains NaN or Inf */
    int bad = 0, firstBad = -1;
    for (int i = 0; i < m.nCells; ++i)
        if (!isfinite(phi[i]) || !isfinite(gx[i]) || !isfinite(gy[i])) {
            if (!bad)
                firstBad = i;
            ++bad;
        }
    if (bad) {
        fprintf(stderr, "error: the solution is not finite in %d of %d cells (first: cell %d); no output written\n",
                bad, m.nCells, firstBad);
        return 1;
    }
    writeVTK(c.outFile, &m, phi, gx, gy);
    printf("wrote %s\n", c.outFile);
    free(phi);
    free(gx);
    free(gy);
    freeMesh(&m);
    return 0;
}
