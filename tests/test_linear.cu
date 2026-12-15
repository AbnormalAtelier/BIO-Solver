// Unit tests for src/solver/common/linear.cu (built and run by tests/run_all.sh).
// Every test recomputes the residual on the host, so a solver that reports a small residual
// while the answer is wrong fails here.
#include "../src/solver/common/linear.h"
#include <cmath>
#include <cstdio>
#include <vector>

typedef int (*SolveFn)(LinearSolver *, const double *, double *, double, int, double *);

struct Result {
    int it;
    double reported, host;
};

static Result run(SolveFn solve, const std::vector<int> &row, const std::vector<int> &col,
                  const std::vector<double> &val, const std::vector<double> &b, bool factorize, int maxIter) {
    int n = (int)b.size(), nnz = (int)val.size();
    int *dr, *dc;
    double *dv, *db, *dx;
    cudaMalloc(&dr, (n + 1) * sizeof(int));
    cudaMalloc(&dc, nnz * sizeof(int));
    cudaMalloc(&dv, nnz * sizeof(double));
    cudaMalloc(&db, n * sizeof(double));
    cudaMalloc(&dx, n * sizeof(double));
    cudaMemcpy(dr, row.data(), (n + 1) * sizeof(int), cudaMemcpyHostToDevice);
    cudaMemcpy(dc, col.data(), nnz * sizeof(int), cudaMemcpyHostToDevice);
    cudaMemcpy(dv, val.data(), nnz * sizeof(double), cudaMemcpyHostToDevice);
    cudaMemcpy(db, b.data(), n * sizeof(double), cudaMemcpyHostToDevice);
    cudaMemset(dx, 0, n * sizeof(double));
    LinearSolver *L = linearCreate(n, nnz, dr, dc, dv);
    if (factorize)
        linearFactorize(L);
    Result r;
    r.it = solve(L, db, dx, 1e-12, maxIter, &r.reported);
    std::vector<double> x(n);
    cudaMemcpy(x.data(), dx, n * sizeof(double), cudaMemcpyDeviceToHost);
    double rn = 0, bn = 0;
    for (int i = 0; i < n; ++i) {
        double ax = 0;
        for (int k = row[i]; k < row[i + 1]; ++k)
            ax += val[k] * x[col[k]];
        rn += (b[i] - ax) * (b[i] - ax);
        bn += b[i] * b[i];
    }
    r.host = sqrt(rn / bn);
    linearDestroy(L);
    cudaFree(dr);
    cudaFree(dc);
    cudaFree(dv);
    cudaFree(db);
    cudaFree(dx);
    return r;
}

static int fails = 0;
static void report(const char *name, bool ok, const Result &r) {
    printf("%-20s %s iterations %d, reported residual %.3e, true residual %.3e\n", name, ok ? "PASS" : "FAIL", r.it,
           r.reported, r.host);
    if (!ok)
        ++fails;
}
// the reported residual must agree with the host one
static bool honest(const Result &r) { return fabs(r.reported - r.host) <= 1e-9 + 1e-3 * r.host; }

// 2D five-point matrix on an N x N grid, Dirichlet on all sides: diffusion (F = 0, SPD) or
// diffusion + upwind convection along +x (F > 0, non-symmetric). ILU(0) is not exact for it.
static void grid2d(int N, double F, std::vector<int> &row, std::vector<int> &col, std::vector<double> &val,
                   std::vector<double> &b) {
    int n = N * N;
    double D = 1.0;
    row.assign(n + 1, 0);
    col.clear();
    val.clear();
    b.assign(n, 0.0);
    for (int j = 0; j < N; ++j)
        for (int i = 0; i < N; ++i) {
            int c = j * N + i;
            row[c] = (int)col.size();
            double aP = 0;
            if (j > 0) {
                col.push_back(c - N);
                val.push_back(-D);
                aP += D;
            } else
                aP += 2 * D;
            if (i > 0) {
                col.push_back(c - 1);
                val.push_back(-(D + F));
                aP += D + F;
            } else
                aP += 2 * D + F;
            col.push_back(c);
            size_t di = val.size();
            val.push_back(0);
            if (i < N - 1) {
                col.push_back(c + 1);
                val.push_back(-D);
                aP += D;
            } else
                aP += 2 * D + F;
            if (j < N - 1) {
                col.push_back(c + N);
                val.push_back(-D);
                aP += D;
            } else
                aP += 2 * D;
            val[di] = aP;
            b[c] = 1.0 + 0.5 * sin(0.37 * c); // deterministic, not smooth
        }
    row[n] = (int)col.size();
}

int main() {
    std::vector<int> row, col;
    std::vector<double> val, b;

    grid2d(60, 0.0, row, col, val, b); // symmetric positive definite
    Result r = run(linearSolveCG, row, col, val, b, true, 20000);
    report("cg", r.host <= 1e-11 && honest(r) && r.it > 1, r);
    Result rcj = run(linearSolveCGJacobi, row, col, val, b, false, 20000); // no factorisation needed
    report("cg-jacobi", rcj.host <= 1e-11 && honest(rcj) && rcj.it > r.it, rcj);

    grid2d(60, 3.0, row, col, val, b);                                    // non-symmetric
    Result rj = run(linearSolveBiCGStab, row, col, val, b, false, 20000); // Jacobi
    Result ri = run(linearSolveBiCGStab, row, col, val, b, true, 20000);  // ILU(0)
    report("bicgstab-jacobi", rj.host <= 1e-11 && honest(rj), rj);
    report("bicgstab-ilu", ri.host <= 1e-11 && honest(ri) && 2 * ri.it <= rj.it, ri);

    // Breakdown at the first step: with Jacobi M^-1 = diag(1, 1/2), r.(A M^-1 r) = 0 for this b.
    // The solver must restart with another shadow vector and still solve the system.
    row = {0, 2, 4};
    col = {0, 1, 0, 1};
    val = {1, 6, 0, 2};
    b = {(-3 + sqrt(5.0)) / 2, 1.0};
    r = run(linearSolveBiCGStab, row, col, val, b, false, 100);
    report("bicgstab-breakdown", r.host <= 1e-11 && honest(r), r);

    // Refill the matrix and factorise again on the same solver (what an outer iteration does).
    {
        grid2d(40, 3.0, row, col, val, b);
        int n = (int)b.size(), nnz = (int)val.size();
        int *dr, *dc;
        double *dv, *db, *dx;
        cudaMalloc(&dr, (n + 1) * sizeof(int));
        cudaMalloc(&dc, nnz * sizeof(int));
        cudaMalloc(&dv, nnz * sizeof(double));
        cudaMalloc(&db, n * sizeof(double));
        cudaMalloc(&dx, n * sizeof(double));
        cudaMemcpy(dr, row.data(), (n + 1) * sizeof(int), cudaMemcpyHostToDevice);
        cudaMemcpy(dc, col.data(), nnz * sizeof(int), cudaMemcpyHostToDevice);
        cudaMemcpy(dv, val.data(), nnz * sizeof(double), cudaMemcpyHostToDevice);
        cudaMemcpy(db, b.data(), n * sizeof(double), cudaMemcpyHostToDevice);
        LinearSolver *L = linearCreate(n, nnz, dr, dc, dv);
        linearFactorize(L);
        Result rr;
        cudaMemset(dx, 0, n * sizeof(double));
        int it1 = linearSolveBiCGStab(L, db, dx, 1e-12, 20000, &rr.reported);
        std::vector<int> row2, col2;
        std::vector<double> val2, b2;
        grid2d(40, 0.5, row2, col2, val2, b2); // same pattern, different values
        cudaMemcpy(dv, val2.data(), nnz * sizeof(double), cudaMemcpyHostToDevice);
        linearFactorize(L);
        cudaMemset(dx, 0, n * sizeof(double));
        rr.it = linearSolveBiCGStab(L, db, dx, 1e-12, 20000, &rr.reported);
        std::vector<double> x(n);
        cudaMemcpy(x.data(), dx, n * sizeof(double), cudaMemcpyDeviceToHost);
        double rn = 0, bn = 0;
        for (int i = 0; i < n; ++i) {
            double ax = 0;
            for (int k = row2[i]; k < row2[i + 1]; ++k)
                ax += val2[k] * x[col2[k]];
            rn += (b[i] - ax) * (b[i] - ax);
            bn += b[i] * b[i];
        }
        rr.host = sqrt(rn / bn);
        report("refactorize", rr.host <= 1e-11 && honest(rr) && rr.it <= 3 * it1 + 10, rr);
        linearDestroy(L);
        cudaFree(dr);
        cudaFree(dc);
        cudaFree(dv);
        cudaFree(db);
        cudaFree(dx);
    }

    return fails ? 1 : 0;
}
