#include "turbulence_internal.cuh"
#include "cuda_common.cuh"
#include <math.h>
#include <stdlib.h>

TurbulenceStatus turbulenceCreate(const Mesh *mesh, const FlowBCs *bc,
                                  const TurbulenceConfig *config, Turbulence **out) {
    if (!out)
        return TURB_INVALID_INPUT;
    *out = nullptr;
    if (!mesh || !config || mesh->nCells <= 0 || !isfinite(config->rho) || config->rho <= 0 ||
        !isfinite(config->mu) || config->mu <= 0 ||
        (config->model != TURB_LAMINAR && config->model != TURB_SPALART_ALLMARAS))
        return TURB_INVALID_INPUT;
    int nCells = mesh->nCells;
    if (config->model == TURB_SPALART_ALLMARAS &&
        (!bc || !isfinite(config->initialNuTilda) || config->initialNuTilda < 0))
        return TURB_INVALID_INPUT;

    Turbulence *t = (Turbulence *)calloc(1, sizeof *t);
    if (!t) {
        fprintf(stderr, "error: out of memory creating turbulence state\n");
        exit(1);
    }
    t->config = *config;
    t->n = nCells;
    CK(cudaMalloc(&t->muT, (size_t)nCells * sizeof(double)));
    CK(cudaMemset(t->muT, 0, (size_t)nCells * sizeof(double)));
    if (config->model == TURB_SPALART_ALLMARAS) {
        TurbulenceStatus status = saCreate(t, mesh, bc);
        if (status != TURB_OK) {
            turbulenceDestroy(t);
            return status;
        }
    }
    *out = t;
    return TURB_OK;
}

TurbulenceStatus turbulenceCorrect(Turbulence *t, const Dev *mesh,
                                   const double *u, const double *v, const double *F) {
    if (!t)
        return TURB_INVALID_INPUT;
    if (t->config.model == TURB_LAMINAR)
        return TURB_OK;
    if (!mesh || !u || !v || !F)
        return TURB_INVALID_INPUT;
    return saCorrect(t, mesh, u, v, F);
}

const double *turbulenceMuT(const Turbulence *t) {
    return t ? t->muT : nullptr;
}

void turbulenceDestroy(Turbulence *t) {
    if (!t)
        return;
    saDestroy(t);
    if (t->muT)
        CK(cudaFree(t->muT));
    free(t);
}
