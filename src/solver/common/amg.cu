#include "amg.h"

#include <stdio.h>
#include <stdlib.h>

#ifdef USE_AMGX
#include <amgx_c.h>

#define CKA(x)                                                                                                         \
    do {                                                                                                               \
        AMGX_RC e_ = (x);                                                                                              \
        if (e_ != AMGX_RC_OK) {                                                                                        \
            char m_[256];                                                                                              \
            AMGX_get_error_string(e_, m_, sizeof m_);                                                                  \
            fprintf(stderr, "AmgX error at %s:%d: %s\n", __FILE__, __LINE__, m_);                                      \
            exit(1);                                                                                                   \
        }                                                                                                              \
    } while (0)

struct AmgSolver {
    int n, nnz, setUp, calls;
    const int *rowPtr, *colInd;
    AMGX_config_handle cfg;
    AMGX_resources_handle rsrc;
    AMGX_matrix_handle A;
    AMGX_vector_handle b, x;
    AMGX_solver_handle slv;
};

/* Rebuild the hierarchy from the current values only every AMG_REBUILD solves. In SIMPLE the pressure matrix
   changes little between outer iterations, CG stays exact with a slightly outdated preconditioner, and the
   rebuild cost more than the solve itself (flat plate, 8400 cells: 5 ms vs 1.5 ms). Measured: 4.1 -> 4.2 CG
   iterations per solve on the flat plate, 7.7 -> 7.9 on 134k cells. */
enum { AMG_REBUILD = 10 };

static int amgUsers = 0;                /* AMGX_initialize / finalize once for all solvers */
static void quiet(const char *, int) {} /* AmgX prints its version and statistics otherwise */

int amgAvailable(void) { return 1; }

AmgSolver *amgCreate(int n, int nnz, const int *rowPtr, const int *colInd, double tol, int maxIter) {
    if (amgUsers++ == 0) {
        CKA(AMGX_initialize());
        CKA(AMGX_register_print_callback(quiet));
    }
    AmgSolver *a = (AmgSolver *)calloc(1, sizeof *a);
    a->n = n;
    a->nnz = nnz;
    a->rowPtr = rowPtr;
    a->colInd = colInd;
    /* PCG + one V-cycle of aggregation AMG: cells merged in pairs (SIZE_2) level by level, two Jacobi sweeps
       each way, a dense LU on the coarsest level. RELATIVE_INI: stop at tol times the starting residual.
       structure_reuse_levels -1: a rebuild keeps the aggregates and recomputes only the coarse matrices
       (OpenFOAM's GAMG keeps its agglomeration the same way); halved the rebuild time. */
    char cfg[2048];
    snprintf(cfg, sizeof cfg,
             "{\"config_version\": 2, \"solver\": {\"solver\": \"PCG\", \"scope\": \"main\", \"max_iters\": %d,"
             " \"tolerance\": %.17g, \"convergence\": \"RELATIVE_INI\", \"norm\": \"L2\", \"monitor_residual\": 1,"
             " \"store_res_history\": 1, \"print_solve_stats\": 0, \"obtain_timings\": 0,"
             " \"preconditioner\": {\"solver\": \"AMG\", \"scope\": \"amg\", \"algorithm\": \"AGGREGATION\","
             " \"selector\": \"SIZE_2\", \"cycle\": \"V\", \"max_iters\": 1, \"presweeps\": 2, \"postsweeps\": 2,"
             " \"max_levels\": 50, \"structure_reuse_levels\": -1, \"min_coarse_rows\": 32, \"coarse_solver\": "
             "\"DENSE_LU_SOLVER\","
             " \"print_grid_stats\": 0, \"print_solve_stats\": 0, \"monitor_residual\": 0,"
             " \"smoother\": {\"solver\": \"BLOCK_JACOBI\", \"scope\": \"jacobi\", \"relaxation_factor\": 0.8,"
             " \"monitor_residual\": 0, \"print_solve_stats\": 0}}}}",
             maxIter, tol);
    CKA(AMGX_config_create(&a->cfg, cfg));
    CKA(AMGX_resources_create_simple(&a->rsrc, a->cfg));
    CKA(AMGX_matrix_create(&a->A, a->rsrc, AMGX_mode_dDDI));
    CKA(AMGX_vector_create(&a->b, a->rsrc, AMGX_mode_dDDI));
    CKA(AMGX_vector_create(&a->x, a->rsrc, AMGX_mode_dDDI));
    CKA(AMGX_solver_create(&a->slv, a->rsrc, AMGX_mode_dDDI, a->cfg));
    return a;
}

int amgSolve(AmgSolver *a, const double *val, const double *b, double *x, double *relRes) {
    if (!a->setUp) { /* AmgX accepts device pointers and copies from them */
        CKA(AMGX_matrix_upload_all(a->A, a->n, a->nnz, 1, 1, a->rowPtr, a->colInd, val, NULL));
        CKA(AMGX_solver_setup(a->slv, a->A));
        a->setUp = 1;
    } else { /* same pattern, new values: CG uses them at once, the hierarchy every AMG_REBUILD solves */
        CKA(AMGX_matrix_replace_coefficients(a->A, a->n, a->nnz, val, NULL));
        if (++a->calls % AMG_REBUILD == 0)
            CKA(AMGX_solver_resetup(a->slv, a->A));
    }
    CKA(AMGX_vector_upload(a->b, a->n, 1, b));
    CKA(AMGX_vector_upload(a->x, a->n, 1, x));
    CKA(AMGX_solver_solve(a->slv, a->b, a->x));
    CKA(AMGX_vector_download(a->x, x));
    int it;
    double r0, r;
    CKA(AMGX_solver_get_iterations_number(a->slv, &it));
    CKA(AMGX_solver_get_iteration_residual(a->slv, 0, 0, &r0));
    CKA(AMGX_solver_get_iteration_residual(a->slv, it, 0, &r));
    *relRes = r0 > 0 ? r / r0 : 0;
    return it;
}

void amgDestroy(AmgSolver *a) {
    AMGX_solver_destroy(a->slv);
    AMGX_vector_destroy(a->x);
    AMGX_vector_destroy(a->b);
    AMGX_matrix_destroy(a->A);
    AMGX_resources_destroy(a->rsrc);
    AMGX_config_destroy(a->cfg);
    free(a);
    if (--amgUsers == 0)
        AMGX_finalize();
}

#else /* built without AmgX */

int amgAvailable(void) { return 0; }
static void noAmgx(void) {
    fprintf(stderr, "error: this build has no AmgX; run ./build.sh amgx (see README.md)\n");
    exit(1);
}
AmgSolver *amgCreate(int, int, const int *, const int *, double, int) {
    noAmgx();
    return NULL;
}
int amgSolve(AmgSolver *, const double *, const double *, double *, double *) {
    noAmgx();
    return 0;
}
void amgDestroy(AmgSolver *) {}

#endif
