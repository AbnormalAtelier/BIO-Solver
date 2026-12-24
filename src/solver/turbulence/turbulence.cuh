#ifndef TURBULENCE_CUH
#define TURBULENCE_CUH

#include "../../io/case.h"

/* CUDA-only interface. This scaffold is not yet connected to SIMPLE or case parsing. */
struct Dev;
struct Turbulence;

enum TurbulenceModel {
    TURB_LAMINAR,
    TURB_SPALART_ALLMARAS
};

enum TurbulenceStatus {
    TURB_OK,
    TURB_NOT_IMPLEMENTED,
    TURB_INVALID_INPUT
};

struct TurbulenceConfig {
    TurbulenceModel model;
    double rho; /* density */
    double mu;  /* molecular dynamic viscosity; nu = mu / rho */
    double initialNuTilda; /* prescribed nonnegative initial field, m^2/s; SA only */
};

/* Creates owned state from a checked host mesh. SA needs resolved flow BCs to identify walls.
   Laminar muT is zero. SA setup initializes fields and workspace, but its transport update
   still returns NOT_IMPLEMENTED; successful creation does not mean the model is runnable.
   On failure, *out is null. Mesh and boundary-condition arrays are borrowed during setup only. */
TurbulenceStatus turbulenceCreate(const Mesh *mesh, const FlowBCs *bc,
                                  const TurbulenceConfig *config, Turbulence **out);

/* Borrowed device fields: velocity at cell centres, corrected mass flux per cell-face entry.
   Future SA implementation must also receive its own boundary conditions, not velocity BCs. */
TurbulenceStatus turbulenceCorrect(Turbulence *t, const Dev *mesh,
                                   const double *u, const double *v, const double *F);

/* Borrowed device pointer, valid until turbulenceDestroy; dynamic turbulent viscosity muT. */
const double *turbulenceMuT(const Turbulence *t);
void turbulenceDestroy(Turbulence *t);

#endif
