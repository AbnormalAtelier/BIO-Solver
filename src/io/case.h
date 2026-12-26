#ifndef CASE_H
#define CASE_H
#include "../mesh/mesh.h"

enum { BC_FIXED_VALUE = 0, BC_FIXED_GRADIENT = 1 }; /* zeroGradient = fixedGradient 0 */
enum { BC_SYMMETRY = 2 }; /* SIMPLE velocity only: no normal velocity, no shear (set by a 'symmetry' patch) */
enum SolverType { SOLVER_DIFFUSION = 0, SOLVER_CONV_DIFF = 1, SOLVER_SIMPLE = 2 }; /* case-file keyword 'solver' */
/* Patch kinds of the flow solver ('solver simple'). Each kind sets the BC of velocity and of pressure:
     wall   [u v]   velocity fixed (default 0 0: no slip; non-zero: moving wall), pressure zeroGradient
     inlet  <u> <v> velocity fixed,        pressure zeroGradient
     outlet <p> [dudn dvdn]  velocity fixedGradient along the outward normal (default 0 0: zeroGradient),
                             pressure fixed
     symmetry       no velocity through the face and no shear on it (slip), pressure zeroGradient */
enum { PATCH_SCALAR = 0, PATCH_WALL = 1, PATCH_INLET = 2, PATCH_OUTLET = 3, PATCH_SYMMETRY = 4 };

enum { PSOLVER_CG = 0, PSOLVER_AMG = 1 };
enum { MOMENTUM_EXPLICIT = 0, MOMENTUM_IMPLICIT = 1 };

typedef struct {
    char meshFile[512], outFile[512];
    double gamma, source, tol;
    double rho, u, v; /* convection: density and uniform velocity */
    int solver;       /* SolverType from the 'solver' keyword; default SOLVER_DIFFUSION */
    int maxIter, nonOrth;
    double
        nonOrthTol; /* 'nonOrthTolerance': stop correcting once phi changes less than this (0 = always run all passes) */
    /* 'solver simple' only */
    double mu;             /* dynamic viscosity */
    double alphaU, alphaP; /* under-relaxation of velocity and pressure */
    double momentumBeta;   /* EMA of relaxed updates; 0 preserves ordinary SIMPLE */
    int momentumForm;      /* explicit post-solve (default) or implicit velocity equation */
    int outerIter;         /* maximum number of SIMPLE iterations */
    double outerTol;       /* 'outerTolerance': stop once the scaled residuals are below this */
    int pSolver;           /* 'pSolver cg | amg': pressure-correction solver (PSOLVER_*) */
    double pTol;           /* 'pTolerance': pressure-correction solve, relative to its start (default 0.1) */

    int nBC;
    char bcPatch[MAX_PATCH][NAME_LEN];
    int bcKind[MAX_PATCH];     /* PATCH_SCALAR for the scalar solvers, else PATCH_WALL | INLET | OUTLET | SYMMETRY */
    int bcType[MAX_PATCH];     /* scalar solvers: BC_FIXED_VALUE | BC_FIXED_GRADIENT */
    double bcValue[MAX_PATCH]; /* scalar solvers: value or gradient */
    double bcU[MAX_PATCH], bcV[MAX_PATCH],
        bcP[MAX_PATCH]; /* flow patches: wall/inlet velocity or outlet velocity gradient (bcU, bcV), outlet pressure (bcP) */
} Case;

/* Flow BCs per mesh patch, one (type, value) pair per field, in the same form the scalar kernels use. */
typedef struct {
    int kind[MAX_PATCH];                     /* PATCH_WALL | PATCH_INLET | PATCH_OUTLET | PATCH_SYMMETRY */
    int velType[MAX_PATCH];                  /* BC of both u and v: BC_FIXED_VALUE | BC_FIXED_GRADIENT | BC_SYMMETRY */
    double uVal[MAX_PATCH], vVal[MAX_PATCH]; /* fixedValue: velocity; fixedGradient (outlet): du/dn, dv/dn */
    int pType[MAX_PATCH];
    double pVal[MAX_PATCH];
    int hasOutlet; /* 0: no patch fixes the pressure, so the solver must pin it in one cell */
} FlowBCs;

#ifdef __cplusplus
extern "C" {
#endif
void readCase(const char *path, Case *c); /* exits with a message on error */
/* Match case-file BCs to mesh patches by name; type/value have m->nPatches entries. */
void resolveBCs(const Case *c, const Mesh *m, int *type, double *value);
/* Same for 'solver simple': fills the velocity and pressure BC of every mesh patch. */
void resolveFlowBCs(const Case *c, const Mesh *m, FlowBCs *bc);
#ifdef __cplusplus
}
#endif
#endif
