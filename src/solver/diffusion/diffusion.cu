#include "diffusion.h"
#include "fvm_common.cuh"
#include "linear.h"

// ---- matrix assembly straight into CSR: one thread per cell, no atomics ----
// nbrSlot[face] = CSR position of the off-diagonal for cell-face entry `face`
// (-1 on boundary faces) Row of cell:  aP * phi_cell + sum(-aNb * phi_nbr) =
// rhs
static __global__ void assembleK(Dev m, double gamma, double source, const int *nbrSlot, const int *diagSlot,
                                 double *csrVal, double *b0) {
    int cell = blockIdx.x * blockDim.x + threadIdx.x;
    if (cell >= m.n)
        return;
    double aP = 0;                      // diagonal coefficient
    double rhs = -source * m.vol[cell]; // source term
    for (int face = m.off[cell]; face < m.off[cell + 1]; ++face) {
        double areaSq = m.Sx[face] * m.Sx[face] + m.Sy[face] * m.Sy[face]; // |S|^2
        int nbrCell = m.nbr[face];
        if (nbrCell >= 0) { // interior face
            double dx = m.cx[nbrCell] - m.cx[cell],
                   dy = m.cy[nbrCell] - m.cy[cell];                                  // cell centre -> neighbour centre
            double diffCoeff = gamma * areaSq / (m.Sx[face] * dx + m.Sy[face] * dy); // over-relaxed implicit part
            csrVal[nbrSlot[face]] = -diffCoeff;
            aP += diffCoeff;
        } else {
            int patchId = m.patch[face];
            if (m.bcType[patchId] == BC_FIXED_VALUE) {
                double dx = m.fx[face] - m.cx[cell],
                       dy = m.fy[face] - m.cy[cell]; // cell centre -> face centre
                double diffCoeff = gamma * areaSq / (m.Sx[face] * dx + m.Sy[face] * dy);
                aP += diffCoeff;
                rhs += diffCoeff * m.bcValU[patchId];
            } else { // fixedGradient: flux = gamma*|S|*gradn
                rhs += gamma * sqrt(areaSq) * m.bcValU[patchId];
            }
        }
    }
    csrVal[diagSlot[cell]] = aP;
    b0[cell] = rhs;
}

extern "C" void solveDiffusionGPU(const Mesh *m, const Case *c, double *phi, double *gxh, double *gyh) {
    int bcT[MAX_PATCH];
    double bcV[MAX_PATCH];
    resolveBCsChecked(m, c, bcT, bcV);

    int n = m->nCells;
    Dev d = devCreate(m, bcT, bcV);
    Csr A = csrCreate(m);

    double *val = ALLOC_D(A.nnz), *b0 = ALLOC_D(n), *b = ALLOC_D(n);
    double *x = ALLOC_D(n), *gx = ALLOC_D(n), *gy = ALLOC_D(n);
    assembleK<<<blocks(n), TPB>>>(d, c->gamma, c->source, A.nbrSlot, A.diagSlot, val, b0);
    CK_LAUNCH();

    LinearSolver *L = linearCreate(n, A.nnz, A.rowPtr, A.colInd, val);
    linearFactorize(L);

    solveWithNonOrthCorrection(&d, c, L, linearSolveCG, "PCG", b0, b, x, gx, gy);
    CK(cudaMemcpy(phi, x, n * sizeof(double), cudaMemcpyDeviceToHost));
    CK(cudaMemcpy(gxh, gx, n * sizeof(double), cudaMemcpyDeviceToHost));
    CK(cudaMemcpy(gyh, gy, n * sizeof(double), cudaMemcpyDeviceToHost));

    linearDestroy(L);
    devDestroy(&d);
    csrDestroy(&A);
    const void *toFree[] = {val, b0, b, x, gx, gy};
    for (size_t i = 0; i < sizeof toFree / sizeof toFree[0]; ++i)
        cudaFree((void *)toFree[i]);
}
