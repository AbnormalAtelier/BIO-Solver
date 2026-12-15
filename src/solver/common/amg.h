#ifndef AMG_H
#define AMG_H
/* Algebraic multigrid for symmetric positive definite systems, through NVIDIA AmgX: CG preconditioned by one
   aggregation-AMG V-cycle (the GPU counterpart of OpenFOAM's GAMG). Optional: compiled in only when build.sh
   finds AmgX (./build.sh amgx); otherwise amgAvailable() returns 0 and the other functions stop with an error.
   Included from .cu files only. */

typedef struct AmgSolver AmgSolver;

int amgAvailable(void);
/* rowPtr/colInd (device, the CSR pattern) are uploaded once; the values are given to each solve.
   tol is relative to the starting residual |b - A x0|; maxIter bounds the CG iterations. */
AmgSolver *amgCreate(int n, int nnz, const int *rowPtr, const int *colInd, double tol, int maxIter);
/* Solve A x = b (device pointers; x is the initial guess and the result). val holds the current matrix values:
   the AMG hierarchy is rebuilt from them on every call (the pattern is reused). Returns CG iterations;
   relRes is the final residual relative to the starting one. */
int amgSolve(AmgSolver *a, const double *val, const double *b, double *x, double *relRes);
void amgDestroy(AmgSolver *a);

#endif
