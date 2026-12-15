#include "fvm_common.cuh"

// ---- weighted least-squares cell gradient (exact for linear fields) ----
__global__ void gradK(Dev m, const double *phi, double *gx, double *gy) {
    int cell = blockIdx.x * blockDim.x + threadIdx.x;
    if (cell >= m.n)
        return;
    double axx = 0, axy = 0, ayy = 0, bx = 0, by = 0;
    for (int face = m.off[cell]; face < m.off[cell + 1]; ++face) {
        int nbrCell = m.nbr[face];
        double dx, dy, dphi;
        if (nbrCell >= 0) {
            dx = m.cx[nbrCell] - m.cx[cell];
            dy = m.cy[nbrCell] - m.cy[cell];
            dphi = phi[nbrCell] - phi[cell];
        } else {
            int patchId = m.patch[face];
            double area = hypot(m.Sx[face], m.Sy[face]);
            if (m.bcType[patchId] == BC_FIXED_VALUE) { // one-sided difference to the face
                dx = m.fx[face] - m.cx[cell];
                dy = m.fy[face] - m.cy[cell];
                dphi = m.bcValU[patchId] - phi[cell];
            } else { // fixedGradient: constrain n.grad(phi) = g
                double nx = m.Sx[face] / area, ny = m.Sy[face] / area;
                double dn = (m.fx[face] - m.cx[cell]) * nx + (m.fy[face] - m.cy[cell]) * ny;
                dx = nx * dn;
                dy = ny * dn;
                dphi = m.bcValU[patchId] * dn;
            }
        }
        double w = 1.0 / (dx * dx + dy * dy);
        axx += w * dx * dx;
        axy += w * dx * dy;
        ayy += w * dy * dy;
        bx += w * dx * dphi;
        by += w * dy * dphi;
    }
    double det = axx * ayy - axy * axy;
    gx[cell] = (ayy * bx - axy * by) / det;
    gy[cell] = (axx * by - axy * bx) / det;
}

// ---- RHS = b0 + deferred non-orthogonal correction ----
__global__ void rhsK(Dev m, double gamma, const double *b0, const double *gx, const double *gy, double *b) {
    int cell = blockIdx.x * blockDim.x + threadIdx.x;
    if (cell >= m.n)
        return;
    double rhs = b0[cell];
    for (int face = m.off[cell]; face < m.off[cell + 1]; ++face) {
        int nbrCell = m.nbr[face];
        double areaSq = m.Sx[face] * m.Sx[face] + m.Sy[face] * m.Sy[face];
        if (nbrCell < 0) { // fixedValue boundary: correct with the cell gradient
            if (m.bcType[m.patch[face]] == BC_FIXED_VALUE) {
                double bx = m.fx[face] - m.cx[cell], by = m.fy[face] - m.cy[cell];
                double kb = areaSq / (m.Sx[face] * bx + m.Sy[face] * by);
                rhs += gamma * ((m.Sx[face] - kb * bx) * gx[cell] + (m.Sy[face] - kb * by) * gy[cell]);
            }
            continue;
        }
        double dx = m.cx[nbrCell] - m.cx[cell], dy = m.cy[nbrCell] - m.cy[cell];
        double k = areaSq / (m.Sx[face] * dx + m.Sy[face] * dy);
        double Tx = m.Sx[face] - k * dx, Ty = m.Sy[face] - k * dy; // S - E
        double distCell = hypot(m.fx[face] - m.cx[cell], m.fy[face] - m.cy[cell]);
        double distNbr = hypot(m.fx[face] - m.cx[nbrCell], m.fy[face] - m.cy[nbrCell]);
        double wNbr = distCell / (distCell + distNbr);
        double gfx = wNbr * gx[nbrCell] + (1 - wNbr) * gx[cell], gfy = wNbr * gy[nbrCell] + (1 - wNbr) * gy[cell];
        rhs += gamma * (Tx * gfx + Ty * gfy);
    }
    b[cell] = rhs;
}

// ---- host: build the CSR sparsity pattern (columns sorted, diagonal included)
static void buildCSR(const Mesh *m, int **rowPtr, int **colInd, int **nbrSlot, int **diagSlot, int *nnz) {
    int n = m->nCells, nE = m->off[n];
    *rowPtr = (int *)malloc((n + 1) * sizeof(int));
    *colInd = (int *)malloc((nE + n) * sizeof(int)); // upper bound
    *nbrSlot = (int *)malloc(nE * sizeof(int));
    *diagSlot = (int *)malloc(n * sizeof(int));
    int k = 0;
    for (int cell = 0; cell < n; ++cell) {
        (*rowPtr)[cell] = k;
        int start = k;
        (*colInd)[k++] = cell;
        for (int face = m->off[cell]; face < m->off[cell + 1]; ++face)
            if (m->nbr[face] >= 0)
                (*colInd)[k++] = m->nbr[face];
        for (int i = start + 1; i < k; ++i) { // insertion sort, rows have <= 5 entries
            int v = (*colInd)[i], j = i - 1;
            while (j >= start && (*colInd)[j] > v) {
                (*colInd)[j + 1] = (*colInd)[j];
                --j;
            }
            (*colInd)[j + 1] = v;
        }
        for (int i = start; i < k; ++i)
            if ((*colInd)[i] == cell)
                (*diagSlot)[cell] = i;
        for (int face = m->off[cell]; face < m->off[cell + 1]; ++face) {
            (*nbrSlot)[face] = -1;
            if (m->nbr[face] < 0)
                continue;
            for (int i = start; i < k; ++i)
                if ((*colInd)[i] == m->nbr[face])
                    (*nbrSlot)[face] = i;
        }
    }
    (*rowPtr)[n] = k;
    *nnz = k;
}

void resolveBCsChecked(const Mesh *m, const Case *c, int *bcType, double *bcVal) {
    resolveBCs(c, m, bcType, bcVal);
    int anyFixed = 0;
    for (int p = 0; p < m->nPatches; ++p)
        anyFixed |= (bcType[p] == BC_FIXED_VALUE);
    if (!anyFixed) {
        fprintf(stderr, "error: pure Neumann problem is singular: at least one "
                        "patch needs fixedValue\n");
        exit(1);
    }
}

Dev devCreate(const Mesh *m, const int *bcType, const double *bcVal) {
    int n = m->nCells;
    size_t nE = (size_t)m->off[n];
    Dev d;
    d.n = n;
    d.off = UP_I(m->off, n + 1);
    d.nbr = UP_I(m->nbr, nE);
    d.patch = UP_I(m->patch, nE);
    d.Sx = UP_D(m->Sx, nE);
    d.Sy = UP_D(m->Sy, nE);
    d.fx = UP_D(m->fx, nE);
    d.fy = UP_D(m->fy, nE);
    d.cx = UP_D(m->cx, n);
    d.cy = UP_D(m->cy, n);
    d.vol = UP_D(m->vol, n);
    d.bcType = UP_I(bcType, m->nPatches);
    d.bcValU = UP_D(bcVal, m->nPatches);
    d.bcValV = nullptr; /* SIMPLE uploads its own v values */
    return d;
}

void devDestroy(Dev *d) {
    const void *p[] = {d->off, d->nbr, d->patch, d->Sx,     d->Sy,     d->fx,    d->fy,
                       d->cx,  d->cy,  d->vol,   d->bcType, d->bcValU, d->bcValV};
    for (size_t i = 0; i < sizeof p / sizeof p[0]; ++i)
        cudaFree((void *)p[i]);
}

Csr csrCreate(const Mesh *m) {
    int n = m->nCells;
    size_t nE = (size_t)m->off[n];
    int *hRow, *hCol, *hNbrSlot, *hDiag, nnz;
    buildCSR(m, &hRow, &hCol, &hNbrSlot, &hDiag, &nnz);
    Csr a;
    a.nnz = nnz;
    a.rowPtr = UP_I(hRow, n + 1);
    a.colInd = UP_I(hCol, nnz);
    a.nbrSlot = UP_I(hNbrSlot, nE);
    a.diagSlot = UP_I(hDiag, n);
    free(hRow);
    free(hCol);
    free(hNbrSlot);
    free(hDiag);
    return a;
}

void csrDestroy(Csr *a) {
    const void *p[] = {a->rowPtr, a->colInd, a->nbrSlot, a->diagSlot};
    for (size_t i = 0; i < sizeof p / sizeof p[0]; ++i)
        cudaFree((void *)p[i]);
}

void launchGrad(const Dev *d, const double *phi, double *gx, double *gy) {
    gradK<<<blocks(d->n), TPB>>>(*d, phi, gx, gy);
    CK_LAUNCH();
}

void launchRhs(const Dev *d, double gamma, const double *b0, const double *gx, const double *gy, double *b) {
    rhsK<<<blocks(d->n), TPB>>>(*d, gamma, b0, gx, gy, b);
    CK_LAUNCH();
}

void solveWithNonOrthCorrection(const Dev *d, const Case *c, LinearSolver *L, LinearSolveFn solve,
                                const char *solverName, const double *b0, double *b, double *x, double *gx,
                                double *gy) {
    int n = d->n;
    double *xOld = ALLOC_D(n);
    CK(cudaMemcpy(b, b0, n * sizeof(double), cudaMemcpyDeviceToDevice)); /* first pass: orthogonal part only */
    double change = 0;
    int corrections = 0; /* correction passes actually run */
    for (int k = 0; k <= c->nonOrth; ++k) {
        CK(cudaMemcpy(xOld, x, n * sizeof(double), cudaMemcpyDeviceToDevice));
        double rel;
        int it = solve(L, b, x, c->tol, c->maxIter, &rel);
        if (!isfinite(rel)) {
            fprintf(stderr,
                    "error: the linear system is not finite (residual %g) in pass %d; "
                    "check gamma, rho, velocity, source, the boundary values and the mesh\n",
                    rel, k);
            exit(1);
        }
        if (k == 0) {
            printf("  pass %d: %s iterations %d, relative residual %.3e\n", k, solverName, it, rel);
        } else {
            change = linearRelDiff(L, x, xOld);
            corrections = k;
            printf("  pass %d: %s iterations %d, relative residual %.3e, change %.3e\n", k, solverName, it, rel,
                   change);
        }
        warnIfUnconverged(solverName, k, it, rel, c->tol, c->maxIter);
        launchGrad(d, x, gx, gy);
        if (k >= 1 && c->nonOrthTol > 0 && change <= c->nonOrthTol)
            break;          /* correction converged */
        if (k < c->nonOrth) /* the last correction would never be used */
            launchRhs(d, c->gamma, b0, gx, gy, b);
    }
    double limit = c->nonOrthTol > 0 ? c->nonOrthTol : NONORTH_WARN_CHANGE;
    if (corrections > 0 && !(change <= limit))
        fprintf(stderr,
                "warning: non-orthogonal correction not converged after %d passes: the solution still changed by %.3e "
                "(limit %.1e); increase nonOrthCorrectors\n",
                corrections, change, limit);
    CK(cudaDeviceSynchronize());
    cudaFree(xOld);
}
