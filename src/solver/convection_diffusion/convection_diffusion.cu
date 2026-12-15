#include "convection_diffusion.h"
#include "fvm_common.cuh"
#include "linear.h"

// ---- matrix assembly straight into CSR: one thread per cell, no atomics ----
// nbrSlot[face] = CSR position of the off-diagonal for cell-face entry `face`
// (-1 on boundary faces) Row of cell:  aP * phi_cell + sum(-aNb * phi_nbr) =
// rhs
static __global__ void assembleK(Dev m, double gamma, double source, const int *nbrSlot, const int *diagSlot,
                                 double *csrVal, double *b0, double rho, double u, double v) {
    int cell = blockIdx.x * blockDim.x + threadIdx.x;
    if (cell >= m.n)
        return;
    double aP = 0;                      // diagonal coefficient
    double rhs = -source * m.vol[cell]; // source term
    for (int face = m.off[cell]; face < m.off[cell + 1]; ++face) {
        double aNbr = 0;
        double areaSq = m.Sx[face] * m.Sx[face] + m.Sy[face] * m.Sy[face]; // |S|^2
        int nbrCell = m.nbr[face];
        if (nbrCell >= 0) { // interior face
            // diffusion
            double dx = m.cx[nbrCell] - m.cx[cell],
                   dy = m.cy[nbrCell] - m.cy[cell];                                  // cell centre -> neighbour centre
            double diffCoeff = gamma * areaSq / (m.Sx[face] * dx + m.Sy[face] * dy); // over-relaxed implicit part
            aP += diffCoeff;
            aNbr += diffCoeff;
            // convection first order upwind scheme
            double convCoeff = rho * (u * m.Sx[face] + v * m.Sy[face]);
            if (convCoeff < 0) { // enters the cell because Sx and Sy points outward
                aNbr -= convCoeff;
            } else {
                aP += convCoeff; // outflow: this cell is upwind
            }
            csrVal[nbrSlot[face]] = -aNbr;

        } else {
            int patchId = m.patch[face];
            double convCoeff = rho * (u * m.Sx[face] + v * m.Sy[face]);

            if (m.bcType[patchId] == BC_FIXED_VALUE) { // Dirichlet Boundary Condition
                double dx = m.fx[face] - m.cx[cell],
                       dy = m.fy[face] - m.cy[cell]; // cell centre -> face centre
                double diffCoeff = gamma * areaSq / (m.Sx[face] * dx + m.Sy[face] * dy);
                aP += diffCoeff;
                rhs += diffCoeff * m.bcValU[patchId];
                // inflow: upwind value is the prescribed phi_b
                // outflow: upwind value is phi_P (keeps the row diagonally dominant)
                if (convCoeff < 0)
                    rhs -= convCoeff * m.bcValU[patchId];
                else
                    aP += convCoeff;
            } else { // fixedGradient: flux = gamma*|S|*gradn
                rhs += gamma * sqrt(areaSq) * m.bcValU[patchId];
                // face value extrapolated from the cell: phi_f = phi_P + gradn * dn
                double area = sqrt(areaSq);
                double dn =
                    (m.fx[face] - m.cx[cell]) * m.Sx[face] / area + (m.fy[face] - m.cy[cell]) * m.Sy[face] / area;
                aP += convCoeff;
                rhs -= convCoeff * m.bcValU[patchId] * dn;
            }
        }
    }
    csrVal[diagSlot[cell]] = aP;
    b0[cell] = rhs;
}

extern "C" void solveConvDiffGPU(const Mesh *m, const Case *c, double *phi, double *gxh, double *gyh) {
    int bcT[MAX_PATCH];
    double bcV[MAX_PATCH];
    resolveBCsChecked(m, c, bcT, bcV);

    int n = m->nCells;
    Dev d = devCreate(m, bcT, bcV);
    Csr A = csrCreate(m);

    double *val = ALLOC_D(A.nnz), *b0 = ALLOC_D(n), *b = ALLOC_D(n);
    double *x = ALLOC_D(n), *gx = ALLOC_D(n), *gy = ALLOC_D(n);
    assembleK<<<blocks(n), TPB>>>(d, c->gamma, c->source, A.nbrSlot, A.diagSlot, val, b0, c->rho, c->u, c->v);
    CK_LAUNCH();

    LinearSolver *L = linearCreate(n, A.nnz, A.rowPtr, A.colInd, val);
    /* non-symmetric matrix: BiCGStab + Jacobi, no IC(0) factor needed */

    solveWithNonOrthCorrection(&d, c, L, linearSolveBiCGStab, "BiCGStab", b0, b, x, gx, gy);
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
