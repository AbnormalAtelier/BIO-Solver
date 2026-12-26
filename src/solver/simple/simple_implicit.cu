/* Implicit velocity momentum: history enters the momentum matrix diagonal/RHS. */
#include "amg.h"
#include "fvm_common.cuh"
#include "linear.h"
#include "momentum.h"
#include "simple.h"

/* a scaled residual above this (or one that is not finite) means SIMPLE has diverged: stop instead of iterating on */
constexpr double DIVERGED_RESIDUAL = 1e6;

// ---- matrix assembly straight into CSR: one thread per cell, no atomics ----
// nbrSlot[face] = CSR position of the off-diagonal for cell-face entry `face`
// (-1 on boundary faces) Row of cell:  aP * phi_cell + sum(-aNb * phi_nbr) =
// rhs
// u and v have the same off-diagonals; their diagonals differ only next to a symmetry plane.
static __global__ void assembleMomentum(Dev m, double mu, double rho, double alphaU, double beta,
                                        const double *F, // stored flux per (cell, face)
                                        const double *dpdx, const double *dpdy, const double *uOld, const double *vOld,
                                        const double *stepU, const double *stepV,
                                        const int *nbrSlot, const int *diagSlot, double *csrValU, double *csrValV,
                                        double *aPout, double *bu, double *bv) {
    int cell = blockIdx.x * blockDim.x + threadIdx.x;
    if (cell >= m.n)
        return;
    double aP = 0;                         // diagonal coefficient, the same for u and v
    double symU = 0, symV = 0, symAll = 0; // symmetry faces: extra diagonal of u, of v, and for aPout (see below)

    double rhsU = -dpdx[cell] * m.vol[cell]; // local: this cell's u right-hand side,
                                             // starts with the pressure force
    double rhsV = -dpdy[cell] * m.vol[cell]; // local: this cell's v right-hand side
    for (int face = m.off[cell]; face < m.off[cell + 1]; ++face) {
        double aNbr = 0;
        double areaSq = m.Sx[face] * m.Sx[face] + m.Sy[face] * m.Sy[face]; // |S|^2
        int nbrCell = m.nbr[face];
        double convCoeff = F[face];
        if (nbrCell >= 0) { // interior face
            // diffusion
            double dx = m.cx[nbrCell] - m.cx[cell],
                   dy = m.cy[nbrCell] - m.cy[cell]; // cell centre -> neighbour centre
            double diffCoeff = mu * areaSq / (m.Sx[face] * dx + m.Sy[face] * dy);
            aP += diffCoeff;
            aNbr += diffCoeff;
            // convection first order upwind scheme
            if (convCoeff < 0) { // inflow
                aNbr -= convCoeff;
                aP -= convCoeff;
            }
            csrValU[nbrSlot[face]] = -aNbr;
            csrValV[nbrSlot[face]] = -aNbr;
        } else {
            int patchId = m.patch[face];
            if (m.bcType[patchId] == BC_FIXED_VALUE) { // Dirichlet Boundary Condition
                double dx = m.fx[face] - m.cx[cell], dy = m.fy[face] - m.cy[cell];
                double diffCoeff = mu * areaSq / (m.Sx[face] * dx + m.Sy[face] * dy);
                double uB = m.bcValU[patchId], vB = m.bcValV[patchId];
                aP += diffCoeff;
                rhsU += diffCoeff * uB;
                rhsV += diffCoeff * vB;
                if (convCoeff < 0) { // inlet; on a wall F = 0, so nothing happens
                    aP -= convCoeff;
                    rhsU -= convCoeff * uB;
                    rhsV -= convCoeff * vB;
                }
            } else if (m.bcType[patchId] == BC_SYMMETRY) { // F = 0: viscous flux only
                // An interior face to the mirror image of this cell: centre 2 dn away, velocity
                // u_M = u_P - 2 (u_P . n) n, coefficient Ds = mu |S| / (2 dn). Flux Ds (u_M - u_P) =
                // -2 Ds (u_P . n) n: no velocity through the plane, no shear on it.
                // u: -2 Ds (nx^2 u_P + nx ny v_P), so 2 Ds nx^2 goes on u's diagonal and the v_P part on the rhs
                // (zero for a plane along x or y); the same for v with ny.
                double area = sqrt(areaSq), nx = m.Sx[face] / area, ny = m.Sy[face] / area;
                double dn = (m.fx[face] - m.cx[cell]) * nx + (m.fy[face] - m.cy[cell]) * ny;
                double diffCoeff = mu * area / (2 * dn);
                symU += 2 * diffCoeff * nx * nx;
                symV += 2 * diffCoeff * ny * ny;
                symAll += diffCoeff; // what the full domain has on this cell's diagonal (the mirror face)
                rhsU -= 2 * diffCoeff * nx * ny * vOld[cell];
                rhsV -= 2 * diffCoeff * nx * ny * uOld[cell];
            } else { // fixedGradient: flux = gamma*|S|*gradn
                double gU = m.bcValU[patchId], gV = m.bcValV[patchId];
                double area = sqrt(areaSq);
                // diffusion: flux = mu * |S| * gradn
                rhsU += mu * area * gU;
                rhsV += mu * area * gV;
                // convection: face value extrapolated from the cell,
                // u_f = u_P + gradn * dn
                double dn =
                    (m.fx[face] - m.cx[cell]) * m.Sx[face] / area + (m.fy[face] - m.cy[cell]) * m.Sy[face] / area;
                rhsU -= convCoeff * gU * dn;
                rhsV -= convCoeff * gV * dn;
            }
        }
    }
    /* Implicit momentum: gamma = alphaU (1 - beta), W = previous predictor step.
       (A/gamma) u + offdiag(u) = rhs + (1-gamma)(A/gamma) uOld + beta(A/gamma) W. */
    double gamma = simpleMomentumImplicitAlpha(alphaU, beta);
    double aPU = (aP + symU) / gamma, aPV = (aP + symV) / gamma;
    rhsU += (1 - gamma) * aPU * uOld[cell];
    rhsV += (1 - gamma) * aPV * vOld[cell];
    if (beta > 0) {
        rhsU += simpleMomentumHistorySource(beta, aPU, stepU[cell]);
        rhsV += simpleMomentumHistorySource(beta, aPV, stepV[cell]);
    }
    csrValU[diagSlot[cell]] = aPU;
    csrValV[diagSlot[cell]] = aPV;
    // one aP per cell for d = vol / aP (Rhie-Chow, pressure correction): the diagonal the full domain would have
    // here (the mirror face as an interior face), so that a half domain gives exactly the full domain's answer
    aPout[cell] = (aP + symAll) / gamma;
    bu[cell] = rhsU;
    bv[cell] = rhsV;
}

static __global__ void computeFlux(Dev m, double rho, double alphaU, double beta, const double *u,
                                   const double *v,                        // just solved
                                   const double *uOld, const double *vOld, // velocity before this iteration
                                   const double *p, const double *dpdx, const double *dpdy,
                                   const double *aP, // aPout from the momentum kernel
                                   const double *stepU, const double *stepV, double *stepF,
                                   double *F) {      // in: corrected flux of the last iteration; out: F*
    int cell = blockIdx.x * blockDim.x + threadIdx.x;
    if (cell >= m.n)
        return;
    for (int face = m.off[cell]; face < m.off[cell + 1]; ++face) {
        double areaSq = m.Sx[face] * m.Sx[face] + m.Sy[face] * m.Sy[face]; // |S|^2
        int nbrCell = m.nbr[face];
        if (nbrCell >= 0) { // interior face
            double dx = m.cx[nbrCell] - m.cx[cell],
                   dy = m.cy[nbrCell] - m.cy[cell];   // cell centre -> neighbour centre
            double dP = m.vol[cell] / aP[cell];       // d_P = V_P / a_P
            double dN = m.vol[nbrCell] / aP[nbrCell]; // d_N = V_N / a_N
            double df = 0.5 * (dP + dN);
            double uf = 0.5 * (u[cell] + u[nbrCell]); // face velocity, plain average
            double vf = 0.5 * (v[cell] + v[nbrCell]);
            double gxf = 0.5 * (dpdx[cell] + dpdx[nbrCell]); // averaged cell pressure gradient
            double gyf = 0.5 * (dpdy[cell] + dpdy[nbrCell]);
            /* Rhie-Chow: compact pressure difference minus the averaged gradient, both taken along d and
               scaled by k = |S|^2 / (S . d), the E part of S. For a linear pressure the two cancel on any mesh;
               dotting the averaged gradient with S instead would leave -grad p . T on non-orthogonal faces. */
            double k = areaSq / (m.Sx[face] * dx + m.Sy[face] * dy);
            double rc = df * k * ((p[nbrCell] - p[cell]) - (gxf * dx + gyf * dy));
            /* Match the implicit cell equation at the face: Majumdar uses gamma,
               plus beta times the old face-step / interpolated-cell-step mismatch.
               At a fixed point both step histories vanish and rc/gamma uses the unrelaxed diagonal. */
            double ufOld = 0.5 * (uOld[cell] + uOld[nbrCell]), vfOld = 0.5 * (vOld[cell] + vOld[nbrCell]);
            double gamma = simpleMomentumImplicitAlpha(alphaU, beta), oldFlux = F[face];
            double oldInterpolatedFlux = rho * (ufOld * m.Sx[face] + vfOld * m.Sy[face]);
            double memory;
            if (beta > 0) {
                double su = 0.5 * (stepU[cell] + stepU[nbrCell]);
                double sv = 0.5 * (stepV[cell] + stepV[nbrCell]);
                memory = simpleMomentumFluxMemory(gamma, beta, oldFlux, oldInterpolatedFlux,
                                                  stepF[face], rho * (su * m.Sx[face] + sv * m.Sy[face]));
            } else {
                memory = (1 - alphaU) * (oldFlux - oldInterpolatedFlux); /* preserve the beta=0 path */
            }
            F[face] = rho * (uf * m.Sx[face] + vf * m.Sy[face] - rc) + memory;
            if (beta > 0)
                stepF[face] = F[face] - oldFlux; /* predictor step, before pressure projection */
        } else {
            int patchId = m.patch[face];

            if (m.bcType[patchId] == BC_FIXED_VALUE) { // Dirichlet Boundary Condition
                F[face] = rho * (m.bcValU[patchId] * m.Sx[face] + m.bcValV[patchId] * m.Sy[face]);
            } else if (m.bcType[patchId] == BC_SYMMETRY) { // nothing crosses a symmetry plane
                F[face] = 0;
            } else { // outlet: face velocity extrapolated from the cell
                double area = sqrt(areaSq);
                double dn =
                    (m.fx[face] - m.cx[cell]) * m.Sx[face] / area + (m.fy[face] - m.cy[cell]) * m.Sy[face] / area;
                double uf = u[cell] + m.bcValU[patchId] * dn; // u_P + du/dn * dn
                double vf = v[cell] + m.bcValV[patchId] * dn;
                F[face] = rho * (uf * m.Sx[face] + vf * m.Sy[face]);
            }
        }
    }
}

static __global__ void
assemblePressureCorrection(Dev m, double rho, const double *F, // fluxes from computeFlux (F*)
                           const double *aPu,                  // aPout from assembleMomentum
                           const int *nbrSlot, const int *diagSlot,
                           int pinCell, // -1 if there is an outlet, else the cell to pin (e.g. 0)
                           double *csrVal, double *b) {
    int cell = blockIdx.x * blockDim.x + threadIdx.x;
    if (cell >= m.n)
        return;
    double aP = 0;  // diagonal coefficient
    double rhs = 0; // source term
    for (int face = m.off[cell]; face < m.off[cell + 1]; ++face) {
        rhs -= F[face];
        int nbrCell = m.nbr[face];
        double areaSq = m.Sx[face] * m.Sx[face] + m.Sy[face] * m.Sy[face];
        if (nbrCell >= 0) { // interior face
            double dx = m.cx[nbrCell] - m.cx[cell], dy = m.cy[nbrCell] - m.cy[cell];
            double df = 0.5 * (m.vol[cell] / aPu[cell] + m.vol[nbrCell] / aPu[nbrCell]);
            double coeff = rho * df * areaSq / (m.Sx[face] * dx + m.Sy[face] * dy);
            aP += coeff;
            csrVal[nbrSlot[face]] = -coeff;

        } else {
            int patchId = m.patch[face];
            if (m.bcType[patchId] == BC_FIXED_VALUE) {
                double dx = m.fx[face] - m.cx[cell],
                       dy = m.fy[face] - m.cy[cell]; // cell centre -> face centre
                double coeff = rho * (m.vol[cell] / aPu[cell]) * areaSq / (m.Sx[face] * dx + m.Sy[face] * dy);
                aP += coeff;
            } else { // fixedGradient: flux = gamma*|S|*gradn
            }
        }
    }
    if (cell == pinCell)
        aP *= 1e3;
    csrVal[diagSlot[cell]] = aP;
    b[cell] = rhs;
}

/* Record the solved predictor step, without blending or modifying u/v. Run only
   after computeFlux has consumed the previous cell-step history. */
static __global__ void recordMomentumStep(int n, const double *uOld, const double *vOld,
                                         double *u, double *v, double *stepU, double *stepV) {
    int cell = blockIdx.x * blockDim.x + threadIdx.x;
    if (cell >= n)
        return;
    stepU[cell] = u[cell] - uOld[cell];
    stepV[cell] = v[cell] - vOld[cell];
}

static __global__ void correct(Dev m, double rho, double alphaP, double beta, double *stepP,
                               const double *aPu, // aPout from assembleMomentum
                               const double *pc,  // p' from the CG solve
                               const double *gpcx,
                               const double *gpcy, // grad p' from launchGrad
                               double *F, double *u, double *v, double *p) {
    int cell = blockIdx.x * blockDim.x + threadIdx.x;
    if (cell >= m.n)
        return;
    for (int face = m.off[cell]; face < m.off[cell + 1]; ++face) {
        int nbrCell = m.nbr[face];
        double areaSq = m.Sx[face] * m.Sx[face] + m.Sy[face] * m.Sy[face];
        if (nbrCell >= 0) { // interior face
            double dx = m.cx[nbrCell] - m.cx[cell], dy = m.cy[nbrCell] - m.cy[cell];
            double df = 0.5 * (m.vol[cell] / aPu[cell] + m.vol[nbrCell] / aPu[nbrCell]);
            double coeff = rho * df * areaSq / (m.Sx[face] * dx + m.Sy[face] * dy);
            F[face] += coeff * (pc[cell] - pc[nbrCell]);
        } else {
            int patchId = m.patch[face];
            if (m.bcType[patchId] == BC_FIXED_VALUE) {
                double dx = m.fx[face] - m.cx[cell],
                       dy = m.fy[face] - m.cy[cell]; // cell centre -> face centre
                double coeff = rho * (m.vol[cell] / aPu[cell]) * areaSq / (m.Sx[face] * dx + m.Sy[face] * dy);

                F[face] += coeff * pc[cell];
            } else { // fixedGradient: flux = gamma*|S|*gradn
            }
        }
    }
    double dp = m.vol[cell] / aPu[cell];
    u[cell] -= dp * gpcx[cell];
    v[cell] -= dp * gpcy[cell];
    double increment = alphaP * pc[cell];
    if (beta > 0) {
        increment = simpleMomentumStep(beta, stepP[cell], increment);
        stepP[cell] = increment;
    }
    p[cell] += increment;
}

/* least-squares gradients of u and v: gradK in fvm_common.cu (same weights) for both components at once, with
   the velocity BCs. Wall / inlet: the face value. Outlet: the normal gradient. Symmetry: the face value
   u_P - (u_P . n) n, measured along the normal (needs both components, which is why gradK cannot do it). */
static __global__ void gradVelocity(Dev m, const double *u, const double *v, double *gux, double *guy, double *gvx,
                                    double *gvy) {
    int cell = blockIdx.x * blockDim.x + threadIdx.x;
    if (cell >= m.n)
        return;
    double axx = 0, axy = 0, ayy = 0, bux = 0, buy = 0, bvx = 0, bvy = 0;
    for (int face = m.off[cell]; face < m.off[cell + 1]; ++face) {
        int nbrCell = m.nbr[face];
        double dx, dy, du, dv;
        if (nbrCell >= 0) {
            dx = m.cx[nbrCell] - m.cx[cell];
            dy = m.cy[nbrCell] - m.cy[cell];
            du = u[nbrCell] - u[cell];
            dv = v[nbrCell] - v[cell];
        } else {
            int patchId = m.patch[face];
            if (m.bcType[patchId] == BC_FIXED_VALUE) { // one-sided difference to the face
                dx = m.fx[face] - m.cx[cell];
                dy = m.fy[face] - m.cy[cell];
                du = m.bcValU[patchId] - u[cell];
                dv = m.bcValV[patchId] - v[cell];
            } else { // outlet and symmetry: along the normal, from the cell to the face
                double area = hypot(m.Sx[face], m.Sy[face]);
                double nx = m.Sx[face] / area, ny = m.Sy[face] / area;
                double dn = (m.fx[face] - m.cx[cell]) * nx + (m.fy[face] - m.cy[cell]) * ny;
                dx = nx * dn;
                dy = ny * dn;
                if (m.bcType[patchId] == BC_SYMMETRY) {
                    double un = u[cell] * nx + v[cell] * ny;
                    du = -un * nx;
                    dv = -un * ny;
                } else {
                    du = m.bcValU[patchId] * dn;
                    dv = m.bcValV[patchId] * dn;
                }
            }
        }
        double w = 1.0 / (dx * dx + dy * dy);
        axx += w * dx * dx;
        axy += w * dx * dy;
        ayy += w * dy * dy;
        bux += w * dx * du;
        buy += w * dy * du;
        bvx += w * dx * dv;
        bvy += w * dy * dv;
    }
    double det = axx * ayy - axy * axy;
    gux[cell] = (ayy * bux - axy * buy) / det;
    guy[cell] = (axx * buy - axy * bux) / det;
    gvx[cell] = (ayy * bvx - axy * bvy) / det;
    gvy[cell] = (axx * bvy - axy * bvx) / det;
}

extern "C" void solveSimpleImplicitGPU(const Mesh *m, const Case *c, const FlowBCs *bc,
                                      double *uh, double *vh, double *ph) {
    /* Dev is a struct of pointers: the mesh is uploaded once (dU) and the
       other views share its arrays, only the BC pointers differ. Free the
       extra BC arrays by hand and call devDestroy once, on dU. */
    Dev dU = devCreate(m, bc->velType, bc->uVal); /* velocity: BC type, u values (bcValU) */
    dU.bcValV = UP_D(bc->vVal, m->nPatches);      /* and v values (bcValV) */
    Dev dP = dU;                                  /* p: pressure BC (wall/inlet zero gradient, outlet fixed) */
    dP.bcType = UP_I(bc->pType, m->nPatches);
    dP.bcValU = UP_D(bc->pVal, m->nPatches); /* scalar field: its value in bcValU */
    dP.bcValV = nullptr;
    Dev dC = dU; /* p': same types as p, but the outlet value is 0 */
    dC.bcType = dP.bcType;
    double zeros[MAX_PATCH] = {0};
    dC.bcValU = UP_D(zeros, m->nPatches);

    Csr A = csrCreate(m);
    int pinPressure = !bc->hasOutlet; /* closed domain: pin p' in one cell of
                                         the pressure-correction matrix */
    int pinCell = pinPressure ? 0 : -1;
    int n = m->nCells;
    size_t bytes = n * sizeof(double);

    /* fields (start at 0), per-cell work arrays, per-face fluxes */
    double *u = ALLOC_D(n), *v = ALLOC_D(n), *p = ALLOC_D(n);
    double *uOld = ALLOC_D(n), *vOld = ALLOC_D(n), *pOld = ALLOC_D(n);
    /* Zero initial predictor-step histories: no inertial source on the first iteration. */
    double *stepU = c->momentumBeta > 0 ? ALLOC_D(n) : nullptr;
    double *stepV = c->momentumBeta > 0 ? ALLOC_D(n) : nullptr;
    double *stepP = c->momentumBeta > 0 ? ALLOC_D(n) : nullptr;
    double *dpdx = ALLOC_D(n), *dpdy = ALLOC_D(n), *aPu = ALLOC_D(n);
    double *bu = ALLOC_D(n), *bv = ALLOC_D(n), *bp = ALLOC_D(n);
    double *pc = ALLOC_D(n), *gpcx = ALLOC_D(n), *gpcy = ALLOC_D(n);
    double *gux = ALLOC_D(n), *guy = ALLOC_D(n), *gvx = ALLOC_D(n), *gvy = ALLOC_D(n);
    /* one flux per cell-face entry (not per matrix entry: a mesh can have more boundary faces than cells);
       0 on the first iteration (no aPu yet for Rhie-Chow), afterwards from correct() */
    double *F = ALLOC_D(m->off[n]);
    double *stepF = c->momentumBeta > 0 ? ALLOC_D(m->off[n]) : nullptr;

    /* three solvers on the same sparsity pattern, one per matrix: u and v (their diagonals differ next to a
       symmetry plane) and p'. All three use Jacobi preconditioning */
    double *valU = ALLOC_D(A.nnz), *valV = ALLOC_D(A.nnz), *valP = ALLOC_D(A.nnz);
    LinearSolver *Lu = linearCreate(n, A.nnz, A.rowPtr, A.colInd, valU);
    LinearSolver *Lv = linearCreate(n, A.nnz, A.rowPtr, A.colInd, valV);
    LinearSolver *Lp = linearCreate(n, A.nnz, A.rowPtr, A.colInd, valP);
    /* 'pSolver amg': AmgX (CG + aggregation AMG), otherwise CG with Jacobi */
    AmgSolver *amg = c->pSolver == PSOLVER_AMG ? amgCreate(n, A.nnz, A.rowPtr, A.colInd, c->pTol, c->maxIter) : NULL;

    double du = 0, dv = 0, dp = 0;
    /* scaled residuals: sum |row residual| over the cells, divided by its
       largest value in the first 5 iterations. Momentum: b - A u before the
       solve (at steady state u = uOld, so relaxation drops out). Mass: the
       continuity error of F*, i.e. the pressure-correction rhs. */
    double resU = 0, resV = 0, mass = 0;
    double refU = 0, refV = 0, refM = 0;
    double scU = 1, scV = 1, scM = 1;
    int missedMom = 0, missedP = 0; /* inner solves that stopped short of their tolerance: reported once, at the end */
    long long innerU = 0, innerV = 0, innerP = 0;
    int it;
    for (it = 1; it <= c->outerIter; ++it) {
        CK(cudaMemcpy(uOld, u, bytes, cudaMemcpyDeviceToDevice));
        CK(cudaMemcpy(vOld, v, bytes, cudaMemcpyDeviceToDevice));
        CK(cudaMemcpy(pOld, p, bytes, cudaMemcpyDeviceToDevice));

        /* 1. grad p for the momentum source and Rhie-Chow */
        launchGrad(&dP, p, dpdx, dpdy);

        /* 2-3. momentum: one sparsity pattern and the same off-diagonals for u and v */
        assembleMomentum<<<blocks(n), TPB>>>(dU, c->mu, c->rho, c->alphaU, c->momentumBeta,
                                             F, dpdx, dpdy, uOld, vOld, stepU, stepV, A.nbrSlot,
                                             A.diagSlot, valU, valV, aPu, bu, bv);
        CK_LAUNCH();
        /* non-orthogonal part of the viscous flux, mu T . grad u (zero on orthogonal meshes), from the
           current u and v: deferred to the rhs like the scalar solvers' correction passes, but once per
           outer iteration, which converges it along with everything else */
        gradVelocity<<<blocks(n), TPB>>>(dU, u, v, gux, guy, gvx, gvy);
        CK_LAUNCH();
        launchRhs(&dU, c->mu, bu, gux, guy, bu);
        launchRhs(&dU, c->mu, bv, gvx, gvy, bv);
        /* 'tolerance' is relative to the starting residual (like OpenFOAM's
           relTol): measured against |b| alone, the solve stops doing work
           once the outer residual is below tolerance*|b|, and SIMPLE stalls */
        double r0U = linearResidual(Lu, bu, u, &resU);
        double r0V = linearResidual(Lv, bv, v, &resV);
        double tolU = fmax(c->tol * r0U, 1e-13), tolV = fmax(c->tol * r0V, 1e-13);
        double rel;
        innerU += linearSolveBiCGStab(Lu, bu, u, tolU, c->maxIter, &rel);
        missedMom += !(rel <= tolU);
        innerV += linearSolveBiCGStab(Lv, bv, v, tolV, c->maxIter, &rel);
        missedMom += !(rel <= tolV);
        /* 4. face fluxes F* (Rhie-Chow) */
        computeFlux<<<blocks(n), TPB>>>(dU, c->rho, c->alphaU, c->momentumBeta, u, v, uOld, vOld,
                                        p, dpdx, dpdy, aPu, stepU, stepV, stepF, F);
        CK_LAUNCH();
        if (c->momentumBeta > 0) {
            recordMomentumStep<<<blocks(n), TPB>>>(n, uOld, vOld, u, v, stepU, stepV);
            CK_LAUNCH();
        }

        /* 5. pressure correction: symmetric, CG (Jacobi), p' from 0 */
        assemblePressureCorrection<<<blocks(n), TPB>>>(dC, c->rho, F, aPu, A.nbrSlot, A.diagSlot, pinCell, valP, bp);
        CK_LAUNCH();
        mass = linearSumAbs(Lp, bp); /* bp = -sum F* per cell */
        if (it <= 5) {
            refU = fmax(refU, resU);
            refV = fmax(refV, resV);
            refM = fmax(refM, mass);
        }
        scU = refU > 0 ? resU / refU : 0;
        scV = refV > 0 ? resV / refV : 0;
        scM = refM > 0 ? mass / refM : 0;
        /* written so that NaN fails too */
        if (!(scU < DIVERGED_RESIDUAL && scV < DIVERGED_RESIDUAL && scM < DIVERGED_RESIDUAL)) {
            fprintf(stderr,
                    "error: SIMPLE diverged at iteration %d: residuals u %.3e v %.3e mass %.3e (limit %.0e); "
                    "lower alphaU and alphaP. No result is written\n",
                    it, scU, scV, scM, DIVERGED_RESIDUAL);
            printf("SIMPLE work: outer %d inner_u %lld inner_v %lld inner_p %lld inner_total %lld\n",
                   it, innerU, innerV, innerP, innerU + innerV + innerP);
            exit(1);
        }
        /* Jacobi, not ILU(0): the ILU triangular solves were 80% of the run time (flat plate, 8400 cells) */
        CK(cudaMemset(pc, 0, bytes));
        /* p' starts from 0, so pTol is relative to the starting residual, like OpenFOAM's relTol. It can be
           much looser than the momentum tolerance: the next outer iteration replaces most of p' anyway */
        if (amg)
            innerP += amgSolve(amg, valP, bp, pc, &rel);
        else
            innerP += linearSolveCGJacobi(Lp, bp, pc, c->pTol, c->maxIter, &rel);
        missedP += !(rel <= c->pTol);

        /* 6. correct F, u, v, p */
        launchGrad(&dC, pc, gpcx, gpcy);
        correct<<<blocks(n), TPB>>>(dC, c->rho, c->alphaP, c->momentumBeta, stepP, aPu, pc, gpcx, gpcy, F, u, v, p);
        CK_LAUNCH();

        /* 7. Momentum additionally requires small field changes: its inertial
           source can temporarily cancel a physical defect before a fixed point. */
        du = linearRelDiff(Lu, u, uOld);
        dv = linearRelDiff(Lu, v, vOld);
        dp = linearRelDiff(Lu, p, pOld);
        if (it == 1 || it % 50 == 0)
            printf("SIMPLE iter %5d  res u %.3e  v %.3e  mass %.3e  |  change u %.3e  v %.3e  p %.3e\n", it, scU, scV,
                   scM, du, dv, dp);
        int smallMomentumUpdate = c->momentumBeta == 0 ||
                                  (du < c->outerTol && dv < c->outerTol && dp < c->outerTol);
        if (it > 5 && fmax(scM, fmax(scU, scV)) < c->outerTol && smallMomentumUpdate)
            break;
    }
    if (it > c->outerIter)
        fprintf(stderr,
                "warning: SIMPLE stopped after %d iterations (outerIter): residuals u %.3e v %.3e mass %.3e, "
                "outerTolerance %.1e\n",
                c->outerIter, scU, scV, scM, c->outerTol);
    else
        printf("SIMPLE converged in %d iterations: residuals u %.3e  v %.3e  mass %.3e\n", it, scU, scV, scM);
    int iters = it > c->outerIter ? c->outerIter : it;
    printf("SIMPLE work: outer %d inner_u %lld inner_v %lld inner_p %lld inner_total %lld\n",
           iters, innerU, innerV, innerP, innerU + innerV + innerP);
    if (missedMom || missedP)
        fprintf(stderr,
                "warning: SIMPLE inner solves stopped before reaching 'tolerance' (maxIter %d): %d of %d momentum, "
                "%d of %d pressure; increase maxIter\n",
                c->maxIter, missedMom, 2 * iters, missedP, iters);

    CK(cudaMemcpy(uh, u, bytes, cudaMemcpyDeviceToHost));
    CK(cudaMemcpy(vh, v, bytes, cudaMemcpyDeviceToHost));
    CK(cudaMemcpy(ph, p, bytes, cudaMemcpyDeviceToHost));

    linearDestroy(Lu);
    linearDestroy(Lv);
    linearDestroy(Lp);
    if (amg)
        amgDestroy(amg);
    const void *toFree[] = {u,  v,    p,    uOld, vOld, pOld, dpdx, dpdy, aPu,  bu,   bv,  bp,
                            pc, gpcx, gpcy, gux,  guy,  gvx,  gvy,  F,    valU, valV, valP, stepU, stepV, stepP, stepF};
    for (size_t i = 0; i < sizeof toFree / sizeof toFree[0]; ++i)
        cudaFree((void *)toFree[i]);
    csrDestroy(&A);
    cudaFree((void *)dP.bcType);
    cudaFree((void *)dP.bcValU);
    cudaFree((void *)dC.bcValU);
    devDestroy(&dU); /* also frees dU.bcValV */
}
