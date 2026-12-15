#ifndef FVM_COMMON_CUH
#define FVM_COMMON_CUH
/* Pieces shared by every GPU solver: error checking, the device copy of the mesh, the CSR sparsity
   pattern, and the gradient / non-orthogonal-correction kernels. Included from .cu files only. */
#include "../../io/case.h"
#include "../../mesh/mesh.h"
#include "linear.h"

#include <cstdio>
#include <cstdlib>
#include <math.h>

#define CK(x)                                                                                                          \
    do {                                                                                                               \
        cudaError_t e_ = (x);                                                                                          \
        if (e_ != cudaSuccess) {                                                                                       \
            fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__);                   \
            exit(1);                                                                                                   \
        }                                                                                                              \
    } while (0)
/* check a kernel launch (call right after <<<...>>>) */
#define CK_LAUNCH() CK(cudaGetLastError())

constexpr int TPB = 256;
static inline int blocks(int n) { return (n + TPB - 1) / TPB; }

static inline void *uploadBytes(const void *h, size_t bytes) {
    void *d;
    CK(cudaMalloc(&d, bytes));
    CK(cudaMemcpy(d, h, bytes, cudaMemcpyHostToDevice));
    return d;
}
static inline void *allocZero(size_t bytes) {
    void *d;
    CK(cudaMalloc(&d, bytes));
    CK(cudaMemset(d, 0, bytes));
    return d;
}
#define UP_I(v, n) ((const int *)uploadBytes((v), (n) * sizeof(int)))
#define UP_D(v, n) ((const double *)uploadBytes((v), (n) * sizeof(double)))
#define ALLOC_D(n) ((double *)allocZero((n) * sizeof(double)))

/* device views of the mesh plus the boundary conditions of the field being solved */
struct Dev {
    int n;
    const int *off, *nbr, *patch;
    const double *Sx, *Sy, *fx, *fy, *cx, *cy, *vol;
    const int *bcType;
    const double *bcValU; /* per patch: the value (fixedValue) or outward-normal gradient (fixedGradient);
                               phi in the scalar solvers, u in SIMPLE */
    const double *bcValV; /* SIMPLE only: the same for v; nullptr in the scalar solvers */
};

/* CSR sparsity pattern on the device (columns sorted, diagonal included) */
struct Csr {
    int nnz;
    const int *rowPtr, *colInd;
    const int *nbrSlot;  /* nbrSlot[face] = CSR position of the neighbour coefficient (-1 on boundary faces) */
    const int *diagSlot; /* diagSlot[cell] = CSR position of the diagonal */
};

/* Match case-file BCs to mesh patches; exits if no patch is fixedValue (singular problem). */
void resolveBCsChecked(const Mesh *m, const Case *c, int *bcType, double *bcVal);
Dev devCreate(const Mesh *m, const int *bcType, const double *bcVal);
void devDestroy(Dev *d);
Csr csrCreate(const Mesh *m);
void csrDestroy(Csr *a);

/* cell gradient of phi (weighted least squares), and b = b0 + deferred non-orthogonal diffusion correction */
void launchGrad(const Dev *d, const double *phi, double *gx, double *gy);
void launchRhs(const Dev *d, double gamma, const double *b0, const double *gx, const double *gy, double *b);

/* Deferred non-orthogonal correction, shared by the solvers:
     pass 0 solves A x = b0; each later pass solves A x = b0 + correction(grad x of the previous pass).
   Runs c->nonOrth correction passes, or stops earlier once x changes by less than c->nonOrthTol.
   Prints the change of x per pass and warns if the correction has not converged at the end.
   b is workspace; on return x is the solution and gx, gy its gradient. */
typedef int (*LinearSolveFn)(LinearSolver *, const double *b, double *x, double tol, int maxIter, double *relRes);
void solveWithNonOrthCorrection(const Dev *d, const Case *c, LinearSolver *L, LinearSolveFn solve,
                                const char *solverName, const double *b0, double *b, double *x, double *gx, double *gy);

/* without 'nonOrthTolerance', warn when x still changed by more than this in the last correction pass */
#define NONORTH_WARN_CHANGE 1e-3

/* print a warning when a linear solve did not reach the tolerance */
static inline void warnIfUnconverged(const char *solver, int pass, int it, double rel, double tol, int maxIter) {
    if (!(rel <= tol))
        fprintf(stderr,
                "warning: %s pass %d stopped after %d iterations (maxIter %d) with relative residual %.3e > tolerance "
                "%.1e\n",
                solver, pass, it, maxIter, rel, tol);
}
#endif
