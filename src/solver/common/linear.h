#ifndef LINEAR_H
#define LINEAR_H
/* Sparse linear solvers on the GPU: CSR matrix, cuSPARSE SpMV, cuBLAS vector ops.
   linearSolveCG: SPD matrices, ILU(0) preconditioner (the same as incomplete Cholesky for SPD).
   linearSolveCGJacobi: the same with a Jacobi preconditioner (no factorisation).
   Both CG variants check the residual every 10 iterations, so they may stop up to 9 past the tolerance.
   linearSolveBiCGStab: general matrices; ILU(0) if linearFactorize was called, otherwise Jacobi.
   Included from .cu files only. */

typedef struct LinearSolver LinearSolver;

/* rowPtr/colInd (device, columns sorted, diagonal present) are borrowed; val (device) is the
   matrix values, borrowed too and may be refilled between setup calls. */
LinearSolver *linearCreate(int n, int nnz, const int *rowPtr, const int *colInd, const double *val);
/* (Re)compute the ILU(0) factor from the current values in val (on the host; the triangular solves run
   on the GPU). Call again whenever val is refilled. linearSolveCG calls it itself if it never ran. */
void linearFactorize(LinearSolver *s);
/* Solve A x = b (device pointers); x is the initial guess and the result. Returns iterations.
   relRes is the true residual |b - A x| / |b|, recomputed from scratch at the end. */
int linearSolveCG(LinearSolver *s, const double *b, double *x, double tol, int maxIter, double *relRes);
/* CG with a Jacobi preconditioner: about twice the iterations of ILU(0), but each one is a few
   microseconds instead of two triangular solves, which run nearly serially on a structured mesh.
   Needs no linearFactorize; reads the diagonal from val at every call. */
int linearSolveCGJacobi(LinearSolver *s, const double *b, double *x, double tol, int maxIter, double *relRes);
/* Solve A x = b for a general (non-symmetric) A with BiCGStab. Same conventions as linearSolveCG.
   Preconditioner: Jacobi by default (cheap per iteration, usually the faster choice on the GPU);
   ILU(0) if linearFactorize was called (about 3x fewer iterations, but each one is slower). */
int linearSolveBiCGStab(LinearSolver *s, const double *b, double *x, double tol, int maxIter, double *relRes);
/* |a - b| / |a| for two device vectors of length n (0 if a is zero). */
double linearRelDiff(LinearSolver *s, const double *a, const double *b);
/* sum |a_i| for a device vector of length n (e.g. the total mass imbalance in SIMPLE). */
double linearSumAbs(LinearSolver *s, const double *a);
/* r = b - A x with the current matrix values: returns |r| / |b| (L2) and, if sumAbs is not null,
   stores sum |r_i| (e.g. the SIMPLE momentum residual before the solve). */
double linearResidual(LinearSolver *s, const double *b, const double *x, double *sumAbs);
void linearDestroy(LinearSolver *s);
#endif
