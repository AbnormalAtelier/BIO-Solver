#include "linear.h"

#include <cublas_v2.h>
#include <cusparse.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define CK(x)                                                                                                          \
    do {                                                                                                               \
        cudaError_t e_ = (x);                                                                                          \
        if (e_ != cudaSuccess) {                                                                                       \
            fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__);                   \
            exit(1);                                                                                                   \
        }                                                                                                              \
    } while (0)
#define CKS(x)                                                                                                         \
    do {                                                                                                               \
        cusparseStatus_t e_ = (x);                                                                                     \
        if (e_ != CUSPARSE_STATUS_SUCCESS) {                                                                           \
            fprintf(stderr, "cuSPARSE error %d at %s:%d\n", (int)e_, __FILE__, __LINE__);                              \
            exit(1);                                                                                                   \
        }                                                                                                              \
    } while (0)
#define CKB(x)                                                                                                         \
    do {                                                                                                               \
        cublasStatus_t e_ = (x);                                                                                       \
        if (e_ != CUBLAS_STATUS_SUCCESS) {                                                                             \
            fprintf(stderr, "cuBLAS error %d at %s:%d\n", (int)e_, __FILE__, __LINE__);                                \
            exit(1);                                                                                                   \
        }                                                                                                              \
    } while (0)

struct LinearSolver {
    int n, nnz;
    const int *rowPtr, *colInd;
    const double *val;
    int *hRow, *hCol, *hDiag, *hPos; /* host copy of the pattern, diagonal positions, work array */
    double *hVal;                    /* host work array for the factorisation */
    double *valLU;                   /* ILU(0) factor on the device: unit-lower L and upper U in A's pattern */
    double *r, *z, *p, *Ap, *tmp;
    cusparseHandle_t sp;
    cublasHandle_t bl;
    cusparseSpMatDescr_t A, L, U;
    cusparseDnVecDescr_t vP, vAp, vR, vTmp, vZ;
    cusparseSpSVDescr_t svL, svU;
    void *bufMV, *bufL, *bufU;
    int factorized;          /* 1 once linearFactorize has run */
    double *dScal;           /* CG scalars kept on the GPU: rz (two slots, used in turn), p.Ap, r.r, status */
    cudaStream_t stream;     /* cuSPARSE, cuBLAS and the CG kernels run here (needed to record a CUDA graph) */
    void *blasWork;          /* cuBLAS workspace, set up front so recording never allocates */
    cudaGraphExec_t cgGraph; /* CG_CHECK Jacobi-CG iterations plus the r.r dot, recorded once */
    double *cgGraphX;        /* the x the graph was recorded with (a graph stores its pointers) */
    /* BiCGStab workspace, allocated on first use */
    double *bR0, *bP, *bV, *bS, *bT, *bPh, *bSh, *invD, *bBest;
    double *bScal; /* BiCGStab scalars on the GPU, see BS_* */
    int bicgReady;
};

static double *dalloc(size_t n) {
    double *d;
    CK(cudaMalloc(&d, n * sizeof(double)));
    CK(cudaMemset(d, 0, n * sizeof(double)));
    return d;
}

LinearSolver *linearCreate(int n, int nnz, const int *rowPtr, const int *colInd, const double *val) {
    LinearSolver *s = (LinearSolver *)calloc(1, sizeof *s);
    s->n = n;
    s->nnz = nnz;
    s->rowPtr = rowPtr;
    s->colInd = colInd;
    s->val = val;
    s->valLU = dalloc(nnz);
    s->r = dalloc(n);
    s->z = dalloc(n);
    s->p = dalloc(n);
    s->Ap = dalloc(n);
    s->tmp = dalloc(n);
    s->dScal = dalloc(5);
    CKS(cusparseCreate(&s->sp));
    CKB(cublasCreate(&s->bl));
    /* a blocking stream: it stays ordered with the default-stream kernels and copies used elsewhere */
    CK(cudaStreamCreate(&s->stream));
    CKS(cusparseSetStream(s->sp, s->stream));
    CKB(cublasSetStream(s->bl, s->stream));
    CK(cudaMalloc(&s->blasWork, 4 << 20));
    CKB(cublasSetWorkspace(s->bl, s->blasWork, 4 << 20));

    /* host copy of the sparsity pattern for the ILU(0) factorisation */
    s->hRow = (int *)malloc((n + 1) * sizeof(int));
    s->hCol = (int *)malloc(nnz * sizeof(int));
    s->hDiag = (int *)malloc(n * sizeof(int));
    s->hPos = (int *)malloc(n * sizeof(int));
    s->hVal = (double *)malloc(nnz * sizeof(double));
    CK(cudaMemcpy(s->hRow, rowPtr, (n + 1) * sizeof(int), cudaMemcpyDeviceToHost));
    CK(cudaMemcpy(s->hCol, colInd, nnz * sizeof(int), cudaMemcpyDeviceToHost));
    for (int i = 0; i < n; ++i) {
        s->hDiag[i] = -1;
        s->hPos[i] = -1;
        for (int k = s->hRow[i]; k < s->hRow[i + 1]; ++k)
            if (s->hCol[k] == i)
                s->hDiag[i] = k;
        if (s->hDiag[i] < 0) {
            fprintf(stderr, "error: linear solver: row %d has no diagonal entry\n", i);
            exit(1);
        }
    }

    CKS(cusparseCreateCsr(&s->A, n, n, nnz, (void *)rowPtr, (void *)colInd, (void *)val, CUSPARSE_INDEX_32I,
                          CUSPARSE_INDEX_32I, CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F));
    /* L and U share the pattern and the values of the ILU factor; each solve reads one triangle */
    CKS(cusparseCreateCsr(&s->L, n, n, nnz, (void *)rowPtr, (void *)colInd, (void *)s->valLU, CUSPARSE_INDEX_32I,
                          CUSPARSE_INDEX_32I, CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F));
    CKS(cusparseCreateCsr(&s->U, n, n, nnz, (void *)rowPtr, (void *)colInd, (void *)s->valLU, CUSPARSE_INDEX_32I,
                          CUSPARSE_INDEX_32I, CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F));
    cusparseFillMode_t lower = CUSPARSE_FILL_MODE_LOWER, upper = CUSPARSE_FILL_MODE_UPPER;
    cusparseDiagType_t unit = CUSPARSE_DIAG_TYPE_UNIT, nonUnit = CUSPARSE_DIAG_TYPE_NON_UNIT;
    CKS(cusparseSpMatSetAttribute(s->L, CUSPARSE_SPMAT_FILL_MODE, &lower, sizeof lower));
    CKS(cusparseSpMatSetAttribute(s->L, CUSPARSE_SPMAT_DIAG_TYPE, &unit, sizeof unit));
    CKS(cusparseSpMatSetAttribute(s->U, CUSPARSE_SPMAT_FILL_MODE, &upper, sizeof upper));
    CKS(cusparseSpMatSetAttribute(s->U, CUSPARSE_SPMAT_DIAG_TYPE, &nonUnit, sizeof nonUnit));

    CKS(cusparseCreateDnVec(&s->vP, n, s->p, CUDA_R_64F));
    CKS(cusparseCreateDnVec(&s->vAp, n, s->Ap, CUDA_R_64F));
    CKS(cusparseCreateDnVec(&s->vR, n, s->r, CUDA_R_64F));
    CKS(cusparseCreateDnVec(&s->vTmp, n, s->tmp, CUDA_R_64F));
    CKS(cusparseCreateDnVec(&s->vZ, n, s->z, CUDA_R_64F));

    const double one = 1.0, zero = 0.0;
    size_t sz;
    CKS(cusparseSpMV_bufferSize(s->sp, CUSPARSE_OPERATION_NON_TRANSPOSE, &one, s->A, s->vP, &zero, s->vAp, CUDA_R_64F,
                                CUSPARSE_SPMV_ALG_DEFAULT, &sz));
    CK(cudaMalloc(&s->bufMV, sz ? sz : 1));

    CKS(cusparseSpSV_createDescr(&s->svL));
    CKS(cusparseSpSV_createDescr(&s->svU));
    CKS(cusparseSpSV_bufferSize(s->sp, CUSPARSE_OPERATION_NON_TRANSPOSE, &one, s->L, s->vR, s->vTmp, CUDA_R_64F,
                                CUSPARSE_SPSV_ALG_DEFAULT, s->svL, &sz));
    CK(cudaMalloc(&s->bufL, sz ? sz : 1));
    CKS(cusparseSpSV_bufferSize(s->sp, CUSPARSE_OPERATION_NON_TRANSPOSE, &one, s->U, s->vTmp, s->vZ, CUDA_R_64F,
                                CUSPARSE_SPSV_ALG_DEFAULT, s->svU, &sz));
    CK(cudaMalloc(&s->bufU, sz ? sz : 1));
    return s;
}

/* ILU(0): A ~ L U with L unit lower and U upper triangular, both restricted to the pattern of A.
   Computed on the host (row by row, O(nnz * row length)); for a symmetric positive definite A it is
   the same preconditioner as incomplete Cholesky. The triangular solves run on the GPU. */
void linearFactorize(LinearSolver *s) {
    int n = s->n;
    const int *row = s->hRow, *col = s->hCol, *diag = s->hDiag;
    int *pos = s->hPos;
    double *v = s->hVal;
    CK(cudaMemcpy(v, s->val, s->nnz * sizeof(double), cudaMemcpyDeviceToHost));
    for (int i = 0; i < n; ++i) {
        for (int k = row[i]; k < row[i + 1]; ++k)
            pos[col[k]] = k;
        for (int k = row[i]; k < diag[i]; ++k) { /* columns j < i, ascending */
            int j = col[k];
            double lij = v[k] / v[diag[j]];
            v[k] = lij;
            for (int kk = diag[j] + 1; kk < row[j + 1]; ++kk) { /* row i -= lij * (upper part of row j) */
                int q = pos[col[kk]];
                if (q >= 0)
                    v[q] -= lij * v[kk];
            }
        }
        for (int k = row[i]; k < row[i + 1]; ++k)
            pos[col[k]] = -1;
        double piv = v[diag[i]];
        if (!isfinite(piv) || piv == 0) {
            fprintf(stderr,
                    "error: ILU(0) factorisation failed: pivot %g in row %d "
                    "(singular matrix, or values that are not finite)\n",
                    piv, i);
            exit(1);
        }
    }
    CK(cudaMemcpy(s->valLU, v, s->nnz * sizeof(double), cudaMemcpyHostToDevice));
    const double one = 1.0; /* the analysis depends on the values: redo it */
    CKS(cusparseDnVecSetValues(s->vR, s->r));
    CKS(cusparseDnVecSetValues(s->vZ, s->z));
    CKS(cusparseSpSV_analysis(s->sp, CUSPARSE_OPERATION_NON_TRANSPOSE, &one, s->L, s->vR, s->vTmp, CUDA_R_64F,
                              CUSPARSE_SPSV_ALG_DEFAULT, s->svL, s->bufL));
    CKS(cusparseSpSV_analysis(s->sp, CUSPARSE_OPERATION_NON_TRANSPOSE, &one, s->U, s->vTmp, s->vZ, CUDA_R_64F,
                              CUSPARSE_SPSV_ALG_DEFAULT, s->svU, s->bufU));
    s->factorized = 1;
}

/* out = (L U)^-1 in   (in and out may be any device vectors except s->tmp) */
static void applyILU(LinearSolver *s, double *in, double *out) {
    const double one = 1.0;
    CKS(cusparseDnVecSetValues(s->vR, in));
    CKS(cusparseDnVecSetValues(s->vZ, out));
    CKS(cusparseSpSV_solve(s->sp, CUSPARSE_OPERATION_NON_TRANSPOSE, &one, s->L, s->vR, s->vTmp, CUDA_R_64F,
                           CUSPARSE_SPSV_ALG_DEFAULT, s->svL));
    CKS(cusparseSpSV_solve(s->sp, CUSPARSE_OPERATION_NON_TRANSPOSE, &one, s->U, s->vTmp, s->vZ, CUDA_R_64F,
                           CUSPARSE_SPSV_ALG_DEFAULT, s->svU));
}
static void precond(LinearSolver *s) { applyILU(s, s->r, s->z); } /* z = M^-1 r */
static void spmv(LinearSolver *s, double *in, double *out) {      /* out = A in */
    const double one = 1.0, zero = 0.0;
    CKS(cusparseDnVecSetValues(s->vP, in));
    CKS(cusparseDnVecSetValues(s->vAp, out));
    CKS(cusparseSpMV(s->sp, CUSPARSE_OPERATION_NON_TRANSPOSE, &one, s->A, s->vP, &zero, s->vAp, CUDA_R_64F,
                     CUSPARSE_SPMV_ALG_DEFAULT, s->bufMV));
}
static double dot(LinearSolver *s, const double *a, const double *b) {
    double h;
    CKB(cublasDdot(s->bl, s->n, a, 1, b, 1, &h));
    return h;
}
static double nrm(LinearSolver *s, const double *a) { return sqrt(dot(s, a, a)); }
/* r = b - A x, computed from scratch (the "true" residual); returns |r| */
static double trueResidual(LinearSolver *s, const double *b, double *x, double *r) {
    const double minus = -1.0, one = 1.0;
    spmv(s, x, r);
    CKB(cublasDscal(s->bl, s->n, &minus, r, 1));
    CKB(cublasDaxpy(s->bl, s->n, &one, b, 1, r, 1));
    return nrm(s, r);
}

/* |a - b| / |a| (device vectors); 0 if a is zero */
double linearRelDiff(LinearSolver *s, const double *a, const double *b) {
    const double minus = -1.0;
    CKB(cublasDcopy(s->bl, s->n, a, 1, s->tmp, 1));
    CKB(cublasDaxpy(s->bl, s->n, &minus, b, 1, s->tmp, 1));
    double an = nrm(s, a);
    return an > 0 ? nrm(s, s->tmp) / an : 0.0;
}

/* Residual r = b - A x with the current matrix values, from scratch. Returns |r| / |b| (L2; |r| if b is
   zero) and, if sumAbs is not null, stores sum |r_i| there. In SIMPLE: the momentum residual before the
   solve, and the starting point for a tolerance relative to it. */
double linearResidual(LinearSolver *s, const double *b, const double *x, double *sumAbs) {
    double rn = trueResidual(s, b, (double *)x, s->tmp);
    if (sumAbs)
        CKB(cublasDasum(s->bl, s->n, s->tmp, 1, sumAbs));
    double bn = nrm(s, b);
    return bn > 0 ? rn / bn : rn;
}

/* sum |a_i| (device vector of length n) */
double linearSumAbs(LinearSolver *s, const double *a) {
    double r;
    CKB(cublasDasum(s->bl, s->n, a, 1, &r));
    return r;
}

/* The residual updated inside a Krylov loop drifts away from b - A x. Both solvers therefore recompute
   the true residual when the loop stops and start another round from it if the tolerance is not met.
   A round that does not at least halve the true residual means the attainable accuracy is reached. */
enum {
    MAX_ROUNDS = 20,
    STALL_WINDOW = 1000
}; /* give up a round after this many iterations without a new best residual */

/* ---- Jacobi preconditioner (CG and BiCGStab): z = r / diag(A) ---- */
__global__ void invDiagK(int n, const int *rowPtr, const int *colInd, const double *val, double *invD) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n)
        return;
    double d = 1.0;
    for (int k = rowPtr[i]; k < rowPtr[i + 1]; ++k)
        if (colInd[k] == i) {
            d = val[k];
            break;
        }
    invD[i] = 1.0 / d;
}
__global__ void scaleK(int n, const double *invD, const double *x, double *y) { /* y = invD .* x */
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n)
        y[i] = invD[i] * x[i];
}

/* BiCGStab workspace (also holds invD, the Jacobi preconditioner), allocated on first use */
/* BiCGStab scalar slots in s->bScal; BS_RR, BS_STATUS and BS_SS are adjacent so the host reads them with one copy */
enum { BS_RHO, BS_RHONEW, BS_ALPHA, BS_OMEGA, BS_R0V, BS_N0, BS_NV, BS_TT, BS_TS, BS_RR, BS_STATUS, BS_SS, BS_COUNT };
static void bicgAlloc(LinearSolver *s) {
    int n = s->n;
    if (!s->bicgReady) {
        s->bR0 = dalloc(n);
        s->bP = dalloc(n);
        s->bV = dalloc(n);
        s->bS = dalloc(n);
        s->bT = dalloc(n);
        s->bPh = dalloc(n);
        s->bSh = dalloc(n);
        s->invD = dalloc(n);
        s->bBest = dalloc(n);
        s->bScal = dalloc(BS_COUNT);
        s->bicgReady = 1;
    }
}

/* ---- BiCGStab with the scalars on the GPU: one host wait per iteration instead of eight ----
   status: 0 running; 1 broke down before the step (rho, omega or r0.v ~ 0: the iteration does not count);
   2 converged on the half step; 3 t.t = 0 after the half step.
   Every block sees the same scalars, so all blocks take the same branch; block 0 writes the shared results,
   and only slots that no block of the same kernel reads (or that it sets only when every block stops anyway). */
__global__ void bicgInit(double *sc) {
    sc[BS_RHO] = sc[BS_ALPHA] = sc[BS_OMEGA] = 1;
    sc[BS_STATUS] = 0;
}
__global__ void bicgUpdateP(int n, double *sc, const double *r, const double *v,
                            double *p) { /* p = r + beta (p - omega v) */
    __shared__ double beta, omega;
    __shared__ int stop;
    if (threadIdx.x == 0) {
        double rhoNew = sc[BS_RHONEW];
        omega = sc[BS_OMEGA];
        stop = sc[BS_STATUS] != 0 || fabs(rhoNew) < 1e-300 || fabs(omega) < 1e-300;
        if (stop && sc[BS_STATUS] == 0 && blockIdx.x == 0)
            sc[BS_STATUS] = 1;
        beta = stop ? 0 : (rhoNew / sc[BS_RHO]) * (sc[BS_ALPHA] / omega);
    }
    __syncthreads();
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n || stop)
        return;
    p[i] = r[i] + beta * (p[i] - omega * v[i]);
}
__global__ void bicgUpdateS(int n, double *sc, const double *r, const double *v, const double *ph, double *sv,
                            double *x) { /* alpha = rhoNew / r0.v; s = r - alpha v; x += alpha ph */
    __shared__ double alpha;
    __shared__ int stop;
    if (threadIdx.x == 0) {
        double r0v = sc[BS_R0V];
        stop = sc[BS_STATUS] != 0 || fabs(r0v) <= 1e-14 * sqrt(sc[BS_N0] * sc[BS_NV]);
        if (stop && sc[BS_STATUS] == 0 && blockIdx.x == 0)
            sc[BS_STATUS] = 1;
        alpha = stop ? 0 : sc[BS_RHONEW] / r0v;
        if (!stop && blockIdx.x == 0)
            sc[BS_ALPHA] = alpha;
    }
    __syncthreads();
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n || stop)
        return;
    sv[i] = r[i] - alpha * v[i];
    x[i] += alpha * ph[i];
}
__global__ void bicgUpdateX(int n, double *sc, double tol2, const double *sh, const double *sv, const double *t,
                            double *x, double *r) { /* omega = t.s / t.t; x += omega sh; r = s - omega t */
    __shared__ double omega;
    __shared__ int stop;
    if (threadIdx.x == 0) {
        int st = (int)sc[BS_STATUS];
        if (st == 0 && sc[BS_SS] <= tol2)
            st = 2; /* converged on the half step: x already has the alpha part */
        else if (st == 0 && sc[BS_TT] == 0)
            st = 3;
        stop = st != 0;
        omega = stop ? 0 : sc[BS_TS] / sc[BS_TT];
        if (blockIdx.x == 0) {
            if (stop)
                sc[BS_STATUS] = st; /* every block computes the same st, so this cannot change any block's branch */
            else {
                sc[BS_OMEGA] = omega; /* omega ~ 0 stops the next iteration in bicgUpdateP */
                sc[BS_RHO] = sc[BS_RHONEW];
            }
        }
    }
    __syncthreads();
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n || stop)
        return;
    x[i] += omega * sh[i];
    r[i] = sv[i] - omega * t[i];
}

/* ---- CG updates with the scalars on the GPU (no host round trip per iteration) ----
   status: 0 running; 1 r.z = 0 (exactly solved); 2 p.Ap <= 0 (not SPD). Once set, the updates do nothing. */
enum { CG_CHECK = 10 }; /* read the residual on the host every this many iterations */
/* One thread per block reads the scalars and divides: FP64 division is slow on GeForce cards (1/64 rate),
   so doing it in every thread would cost more than the memory traffic of the update itself. */
__global__ void cgUpdateXR(int n, const double *rz, const double *pAp, const double *p, const double *Ap, double *x,
                           double *r, double *status) {
    __shared__ double alpha;
    if (threadIdx.x == 0) {
        double rzv = *rz, pap = *pAp;
        alpha = 0;
        if (*status == 0 && rzv != 0 && pap > 0)
            alpha = rzv / pap;
        else if (*status == 0 && blockIdx.x == 0)
            *status = rzv == 0 ? 1 : 2; /* every block sees the same values, so all of them skip the update */
    }
    __syncthreads();
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n || alpha == 0)
        return;
    x[i] += alpha * p[i];
    r[i] -= alpha * Ap[i];
}
__global__ void cgUpdateP(int n, const double *rzOld, const double *rzNew, const double *z, double *p,
                          const double *status) {
    __shared__ double beta;
    __shared__ int stop;
    if (threadIdx.x == 0) {
        stop = *status != 0;
        beta = stop ? 0 : *rzNew / *rzOld;
    }
    __syncthreads();
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n || stop)
        return;
    p[i] = z[i] + beta * p[i];
}

/* preconditioned CG; jacobi = 0: ILU(0) (factorized here if it never was), 1: Jacobi */
static int solveCG(LinearSolver *s, const double *b, double *x, double tol, int maxIter, double *relRes, int jacobi) {
    int n = s->n, nb = (n + 255) / 256;
    if (jacobi) {
        bicgAlloc(s);
        invDiagK<<<nb, 256>>>(n, s->rowPtr, s->colInd, s->val, s->invD); /* the matrix may have been refilled */
        CK(cudaGetLastError());
    } else if (!s->factorized)
        linearFactorize(s);
#define CG_PRECOND()                                                                                                   \
    do {                                                                                                               \
        if (jacobi) {                                                                                                  \
            scaleK<<<nb, 256, 0, s->stream>>>(n, s->invD, s->r, s->z);                                                 \
            CK(cudaGetLastError());                                                                                    \
        } else                                                                                                         \
            precond(s);                                                                                                \
    } while (0)
    double bn = nrm(s, b);
    if (bn == 0)
        bn = 1;
    /* The CG scalars stay on the GPU (cuBLAS device pointer mode, alpha and beta computed inside the update
       kernels), so an iteration never waits for the GPU. The host reads r.r only every CG_CHECK iterations,
       so a solve may run up to CG_CHECK - 1 iterations past the tolerance.
       With Jacobi, those CG_CHECK iterations and the r.r dot are recorded once as a CUDA graph and then
       replayed with a single launch (about 60 kernels otherwise, each costing the host a few us). */
    double *rzSlot[2] = {s->dScal + 0, s->dScal + 1}, *pAp = s->dScal + 2, *rr2 = s->dScal + 3, *status = s->dScal + 4;
    cudaStream_t str = s->stream;
#define CG_STEP(cur)                                                                                                   \
    do {                                                                                                               \
        spmv(s, s->p, s->Ap);                                                                                          \
        CKB(cublasDdot(s->bl, n, s->p, 1, s->Ap, 1, pAp));                                                             \
        cgUpdateXR<<<nb, 256, 0, str>>>(n, rzSlot[cur], pAp, s->p, s->Ap, x, s->r, status); /* x += a p, r -= a Ap */  \
        CK(cudaGetLastError());                                                                                        \
        CG_PRECOND();                                                                                                  \
        CKB(cublasDdot(s->bl, n, s->r, 1, s->z, 1, rzSlot[1 - (cur)]));                                                \
        cgUpdateP<<<nb, 256, 0, str>>>(n, rzSlot[cur], rzSlot[1 - (cur)], s->z, s->p, status); /* p = z + beta p */    \
        CK(cudaGetLastError());                                                                                        \
    } while (0)
    CKB(cublasSetPointerMode(s->bl, CUBLAS_POINTER_MODE_DEVICE));
    if (jacobi && (!s->cgGraph || s->cgGraphX != x)) { /* record: CG_CHECK (even) steps end with rz in slot 0 */
        if (s->cgGraph)
            CK(cudaGraphExecDestroy(s->cgGraph));
        cudaGraph_t g;
        CK(cudaStreamBeginCapture(str, cudaStreamCaptureModeThreadLocal));
        for (int k = 0; k < CG_CHECK; ++k)
            CG_STEP(k % 2);
        CKB(cublasDdot(s->bl, n, s->r, 1, s->r, 1, rr2));
        CK(cudaStreamEndCapture(str, &g));
        CK(cudaGraphInstantiate(&s->cgGraph, g, 0));
        CK(cudaGraphDestroy(g));
        s->cgGraphX = x;
    }
    double res = 0, prev = INFINITY;
    int it = 0;
    for (int round = 0;; ++round) {
        CKB(cublasSetPointerMode(s->bl, CUBLAS_POINTER_MODE_HOST));
        res = trueResidual(s, b, x, s->r) / bn; /* r = b - A x */
        if (res <= tol || it >= maxIter || round >= MAX_ROUNDS)
            break;
        if (round > 0 && res > 0.5 * prev)
            break; /* stagnated */
        prev = res;
        CKS(cusparseDnVecSetValues(s->vP, s->p));
        CKS(cusparseDnVecSetValues(s->vAp, s->Ap));
        CG_PRECOND();
        CKB(cublasDcopy(s->bl, n, s->z, 1, s->p, 1));
        CK(cudaMemsetAsync(status, 0, sizeof(double), str));
        CKB(cublasSetPointerMode(s->bl, CUBLAS_POINTER_MODE_DEVICE));
        int cur = 0; /* rzSlot[cur] holds r.z of the current iteration */
        CKB(cublasDdot(s->bl, n, s->r, 1, s->z, 1, rzSlot[cur]));
        double rr = res, bestRR = res, st = 0;
        int itBest = it;
        while (rr > tol && it < maxIter && it - itBest < STALL_WINDOW) {
            int check;
            if (jacobi && cur == 0 && maxIter - it >= CG_CHECK) {
                CK(cudaGraphLaunch(s->cgGraph, str)); /* CG_CHECK steps and r.r in one launch */
                it += CG_CHECK;
                check = 1;
            } else {
                CG_STEP(cur);
                cur = 1 - cur;
                ++it;
                check = it % CG_CHECK == 0 || it >= maxIter;
                if (check)
                    CKB(cublasDdot(s->bl, n, s->r, 1, s->r, 1, rr2));
            }
            if (check) { /* the only point where the host waits */
                double h[2];
                CK(cudaMemcpy(h, rr2, sizeof h, cudaMemcpyDeviceToHost));
                rr = sqrt(h[0]) / bn;
                st = h[1];
                if (st != 0)
                    break;
                if (rr < 0.999 * bestRR) {
                    bestRR = rr;
                    itBest = it;
                }
            }
        }
        CKB(cublasSetPointerMode(s->bl, CUBLAS_POINTER_MODE_HOST));
        if (st == 2) {
            fprintf(stderr, "warning: CG stopped: p.Ap <= 0, the matrix is not symmetric positive definite\n");
            res = trueResidual(s, b, x, s->r) / bn;
            break;
        }
    }
    CKS(cusparseDnVecSetValues(s->vP, s->p));
    CKS(cusparseDnVecSetValues(s->vAp, s->Ap));
    *relRes = res;
    return it;
#undef CG_STEP
#undef CG_PRECOND
}

int linearSolveCG(LinearSolver *s, const double *b, double *x, double tol, int maxIter, double *relRes) {
    return solveCG(s, b, x, tol, maxIter, relRes, 0);
}
int linearSolveCGJacobi(LinearSolver *s, const double *b, double *x, double tol, int maxIter, double *relRes) {
    return solveCG(s, b, x, tol, maxIter, relRes, 1);
}

/* Solve A x = b; x is the initial guess and the result. Does not need linearFactorize.
   On a breakdown (rho, r0.v or omega vanishes) the iteration restarts from the true residual with a
   fresh shadow vector r0 = r; if it breaks down again immediately, it retries once with r0 = M^-1 r.
   The iterate with the smallest true residual is kept, so a restart can never make the answer worse. */
int linearSolveBiCGStab(LinearSolver *s, const double *b, double *x, double tol, int maxIter, double *relRes) {
    int n = s->n, nb = (n + 255) / 256;
    bicgAlloc(s);
    double *r = s->r, *r0 = s->bR0, *p = s->bP, *v = s->bV, *sv = s->bS, *t = s->bT, *ph = s->bPh, *sh = s->bSh;
    double *sc = s->bScal;
    cudaStream_t str = s->stream;
    invDiagK<<<nb, 256, 0, str>>>(n, s->rowPtr, s->colInd, s->val, s->invD);
    CK(cudaGetLastError()); /* matrix may have been refilled */

    int ilu = s->factorized; /* right preconditioner: ILU(0) if linearFactorize was called, else Jacobi */
#define PRECOND(in, out)                                                                                               \
    do {                                                                                                               \
        if (ilu)                                                                                                       \
            applyILU(s, (in), (out));                                                                                  \
        else {                                                                                                         \
            scaleK<<<nb, 256, 0, str>>>(n, s->invD, (in), (out));                                                      \
            CK(cudaGetLastError());                                                                                    \
        }                                                                                                              \
    } while (0)
#define DDOT(a, b, slot) CKB(cublasDdot(s->bl, n, (a), 1, (b), 1, sc + (slot)))
    double bn = nrm(s, b);
    if (bn == 0)
        bn = 1;
    double tol2 = (tol * bn) * (tol * bn); /* half-step convergence test on |s|^2, done on the GPU */
    double res = 0, prev = INFINITY, best = INFINITY;
    int it = 0, broke = 0, altShadow = 0;
    for (int round = 0;; ++round) {
        res = trueResidual(s, b, x, r) / bn; /* r = b - A x */
        if (!(res <= best)) {                /* the last round made it worse: undo it */
            CKB(cublasDcopy(s->bl, n, s->bBest, 1, x, 1));
            res = best;
            break;
        }
        best = res;
        CKB(cublasDcopy(s->bl, n, x, 1, s->bBest, 1));
        if (res <= tol || it >= maxIter || round >= MAX_ROUNDS)
            break;
        if (round > 0 && !broke && res > 0.5 * prev)
            break; /* stagnated */
        prev = res;
        if (altShadow) {
            scaleK<<<nb, 256, 0, str>>>(n, s->invD, r, r0);
            CK(cudaGetLastError());
        } /* r0 = D^-1 r */
        else
            CKB(cublasDcopy(s->bl, n, r, 1, r0, 1)); /* shadow residual r0 = r */
        CK(cudaMemsetAsync(p, 0, n * sizeof(double), str));
        CK(cudaMemsetAsync(v, 0, n * sizeof(double), str));
        bicgInit<<<1, 1, 0, str>>>(sc);
        CK(cudaGetLastError());
        CKB(cublasSetPointerMode(s->bl, CUBLAS_POINTER_MODE_DEVICE));
        DDOT(r0, r0, BS_N0); /* r0 is fixed for the round */
        double rr = res, bestRR = res;
        int itStart = it, itBest = it;
        broke = 0;
        while (rr > tol && it < maxIter && it - itBest < STALL_WINDOW) {
            DDOT(r0, r, BS_RHONEW);
            bicgUpdateP<<<nb, 256, 0, str>>>(n, sc, r, v, p);
            CK(cudaGetLastError());
            PRECOND(p, ph); /* ph = M^-1 p */
            spmv(s, ph, v); /* v = A ph */
            DDOT(r0, v, BS_R0V);
            DDOT(v, v, BS_NV);
            bicgUpdateS<<<nb, 256, 0, str>>>(n, sc, r, v, ph, sv, x);
            CK(cudaGetLastError());
            DDOT(sv, sv, BS_SS);
            PRECOND(sv, sh); /* sh = M^-1 s */
            spmv(s, sh, t);  /* t = A sh */
            DDOT(t, t, BS_TT);
            DDOT(t, sv, BS_TS);
            bicgUpdateX<<<nb, 256, 0, str>>>(n, sc, tol2, sh, sv, t, x, r);
            CK(cudaGetLastError());
            DDOT(r, r, BS_RR);
            double h[3]; /* rr, status, ss: the only point where the host waits */
            CK(cudaMemcpy(h, sc + BS_RR, sizeof h, cudaMemcpyDeviceToHost));
            int st = (int)h[1];
            if (st == 1) {
                broke = 1;
                break;
            }
            ++it;
            if (st == 2) {
                rr = sqrt(h[2]) / bn;
                break; /* converged on the half step */
            }
            if (st == 3) {
                broke = 1;
                break;
            }
            rr = sqrt(h[0]) / bn;
            if (rr < 0.999 * bestRR) {
                bestRR = rr;
                itBest = it;
            }
        }
        CKB(cublasSetPointerMode(s->bl, CUBLAS_POINTER_MODE_HOST));
        if (broke && it == itStart) { /* no progress at all with this shadow vector */
            if (altShadow)
                break; /* x is unchanged since the round started */
            altShadow = 1;
        } else
            altShadow = 0;
    }
#undef DDOT
#undef PRECOND
    CKS(cusparseDnVecSetValues(s->vP, s->p));
    CKS(cusparseDnVecSetValues(s->vAp, s->Ap)); /* restore for CG */
    *relRes = res;
    return it;
}

void linearDestroy(LinearSolver *s) {
    cusparseDestroySpMat(s->A);
    cusparseDestroySpMat(s->L);
    cusparseDestroySpMat(s->U);
    cusparseDestroyDnVec(s->vP);
    cusparseDestroyDnVec(s->vAp);
    cusparseDestroyDnVec(s->vR);
    cusparseDestroyDnVec(s->vTmp);
    cusparseDestroyDnVec(s->vZ);
    cusparseSpSV_destroyDescr(s->svL);
    cusparseSpSV_destroyDescr(s->svU);
    cusparseDestroy(s->sp);
    cublasDestroy(s->bl);
    cudaFree(s->bufMV);
    cudaFree(s->dScal);
    if (s->cgGraph)
        cudaGraphExecDestroy(s->cgGraph);
    cudaStreamDestroy(s->stream);
    cudaFree(s->blasWork);
    cudaFree(s->bufL);
    cudaFree(s->bufU);
    if (s->bicgReady) {
        cudaFree(s->bR0);
        cudaFree(s->bP);
        cudaFree(s->bV);
        cudaFree(s->bS);
        cudaFree(s->bT);
        cudaFree(s->bPh);
        cudaFree(s->bSh);
        cudaFree(s->invD);
        cudaFree(s->bBest);
        cudaFree(s->bScal);
    }
    cudaFree(s->valLU);
    cudaFree(s->r);
    cudaFree(s->z);
    cudaFree(s->p);
    cudaFree(s->Ap);
    cudaFree(s->tmp);
    free(s->hRow);
    free(s->hCol);
    free(s->hDiag);
    free(s->hPos);
    free(s->hVal);
    free(s);
}
