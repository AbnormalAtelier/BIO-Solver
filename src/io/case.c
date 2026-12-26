#include "case.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void joinDir(char *out, size_t n, const char *casePath, const char *file) {
    if (file[0] == '/') {
        snprintf(out, n, "%s", file);
        return;
    } /* absolute path: use as is */
    const char *slash = strrchr(casePath, '/');
    int dirLen = slash ? (int)(slash - casePath) + 1 : 0;
    snprintf(out, n, "%.*s%s", dirLen, casePath, file);
}

void readCase(const char *path, Case *c) {
    FILE *f = fopen(path, "r");
    if (!f) {
        fprintf(stderr, "error: cannot open case file: %s\n", path);
        exit(1);
    }
    memset(c, 0, sizeof *c);
    c->gamma = 1.0;
    c->rho = 1.0;
    c->tol = 1e-10;
    c->maxIter = 10000;
    c->nonOrth = 2;
    c->alphaU = 0.7;
    c->alphaP = 0.3;
    c->outerIter = 1000;
    c->pTol = 0.1; /* OpenFOAM's usual relTol for p */
    c->outerTol = 1e-6;
    joinDir(c->outFile, sizeof c->outFile, path, "result.vtk");

    char line[512];
    int ln = 0, hasVelocity = 0, hasFlowKey = 0, hasNonOrthKey = 0;
    while (fgets(line, sizeof line, f)) {
        ++ln;
        char *h = strchr(line, '#');
        if (h)
            *h = 0;
        char key[64];
        int used;
        if (sscanf(line, "%63s%n", key, &used) != 1)
            continue;
        const char *rest = line + used;
        char a[512], b[64];
        double v, v2, v3;
#define FAIL(msg)                                                                                                      \
    do {                                                                                                               \
        fprintf(stderr, "error: %s:%d: %s\n", path, ln, msg);                                                          \
        exit(1);                                                                                                       \
    } while (0)
        if (!strcmp(key, "mesh")) {
            if (sscanf(rest, "%511s", a) != 1)
                FAIL("mesh needs a file");
            joinDir(c->meshFile, sizeof c->meshFile, path, a);
        } else if (!strcmp(key, "output")) {
            if (sscanf(rest, "%511s", a) != 1)
                FAIL("output needs a file");
            joinDir(c->outFile, sizeof c->outFile, path, a);
        } else if (!strcmp(key, "gamma")) {
            if (sscanf(rest, "%lf", &c->gamma) != 1)
                FAIL("bad number");
        } else if (!strcmp(key, "rho")) {
            if (sscanf(rest, "%lf", &c->rho) != 1)
                FAIL("bad number");
        } else if (!strcmp(key, "velocity")) {
            if (sscanf(rest, "%lf %lf", &c->u, &c->v) != 2)
                FAIL("velocity <u> <v>");
            hasVelocity = 1;
        } else if (!strcmp(key, "solver")) {
            if (sscanf(rest, "%63s", a) != 1)
                FAIL("solver diffusion | convectionDiffusion | simple");
            if (!strcmp(a, "diffusion"))
                c->solver = SOLVER_DIFFUSION;
            else if (!strcmp(a, "convectionDiffusion"))
                c->solver = SOLVER_CONV_DIFF;
            else if (!strcmp(a, "simple"))
                c->solver = SOLVER_SIMPLE;
            else
                FAIL("unknown solver (diffusion | convectionDiffusion | simple)");
        }
        /* 'solver simple' only */
        else if (!strcmp(key, "mu")) {
            if (sscanf(rest, "%lf", &c->mu) != 1)
                FAIL("bad number");
            hasFlowKey = 1;
        } else if (!strcmp(key, "alphaU")) {
            if (sscanf(rest, "%lf", &c->alphaU) != 1)
                FAIL("bad number");
            hasFlowKey = 1;
        } else if (!strcmp(key, "alphaP")) {
            if (sscanf(rest, "%lf", &c->alphaP) != 1)
                FAIL("bad number");
            hasFlowKey = 1;
        } else if (!strcmp(key, "momentumBeta")) {
            if (sscanf(rest, "%lf", &c->momentumBeta) != 1)
                FAIL("bad number");
            hasFlowKey = 1;
        } else if (!strcmp(key, "momentumForm")) {
            if (sscanf(rest, "%63s", a) != 1)
                FAIL("momentumForm needs explicit or implicit");
            if (!strcmp(a, "explicit"))
                c->momentumForm = MOMENTUM_EXPLICIT;
            else if (!strcmp(a, "implicit"))
                c->momentumForm = MOMENTUM_IMPLICIT;
            else
                FAIL("momentumForm must be explicit or implicit");
            hasFlowKey = 1;
        } else if (!strcmp(key, "outerIter")) {
            if (sscanf(rest, "%d", &c->outerIter) != 1)
                FAIL("bad number");
            hasFlowKey = 1;
        } else if (!strcmp(key, "outerTolerance")) {
            if (sscanf(rest, "%lf", &c->outerTol) != 1)
                FAIL("bad number");
            hasFlowKey = 1;
        } else if (!strcmp(key, "pSolver")) {
            if (sscanf(rest, "%63s", a) != 1)
                FAIL("pSolver needs cg or amg");
            if (!strcmp(a, "cg"))
                c->pSolver = PSOLVER_CG;
            else if (!strcmp(a, "amg"))
                c->pSolver = PSOLVER_AMG;
            else
                FAIL("pSolver must be cg or amg");
            hasFlowKey = 1;
        } else if (!strcmp(key, "pTolerance")) {
            if (sscanf(rest, "%lf", &c->pTol) != 1)
                FAIL("bad number");
            hasFlowKey = 1;
        } else if (!strcmp(key, "source")) {
            if (sscanf(rest, "%lf", &c->source) != 1)
                FAIL("bad number");
        } else if (!strcmp(key, "tolerance")) {
            if (sscanf(rest, "%lf", &c->tol) != 1)
                FAIL("bad number");
        } else if (!strcmp(key, "maxIter")) {
            if (sscanf(rest, "%d", &c->maxIter) != 1)
                FAIL("bad number");
        } else if (!strcmp(key, "nonOrthCorrectors")) {
            if (sscanf(rest, "%d", &c->nonOrth) != 1)
                FAIL("bad number");
            hasNonOrthKey = 1;
        } else if (!strcmp(key, "nonOrthTolerance")) {
            if (sscanf(rest, "%lf", &c->nonOrthTol) != 1)
                FAIL("bad number");
            hasNonOrthKey = 1;
        } else if (!strcmp(key, "patch")) {
            if (c->nBC == MAX_PATCH)
                FAIL("too many patches");
            v = v2 = v3 = 0;
            int n = sscanf(rest, "%63s %63s %lf %lf %lf", a, b, &v, &v2, &v3);
            if (n < 2)
                FAIL("patch <name> <type> [value]");
            int i = c->nBC;
            if (!strcmp(b, "zeroGradient")) {
                c->bcType[i] = BC_FIXED_GRADIENT;
                v = 0;
            } else if (!strcmp(b, "fixedValue") || !strcmp(b, "fixedGradient")) {
                if (n < 3)
                    FAIL("missing value");
                c->bcType[i] = strcmp(b, "fixedValue") ? BC_FIXED_GRADIENT : BC_FIXED_VALUE;
            }
            /* flow patches ('solver simple') */
            else if (!strcmp(b, "wall")) { /* wall [u v]: no numbers = no slip */
                if (n == 3 || n == 5)
                    FAIL("wall takes no numbers (no slip) or two (wall velocity u v)");
                c->bcKind[i] = PATCH_WALL;
                c->bcU[i] = v;
                c->bcV[i] = v2;
            } else if (!strcmp(b, "inlet")) {
                if (n != 4)
                    FAIL("inlet <u> <v>");
                c->bcKind[i] = PATCH_INLET;
                c->bcU[i] = v;
                c->bcV[i] = v2;
            } else if (!strcmp(b, "outlet")) {
                /* outlet <p> [dudn dvdn]: velocity gradient along the outward normal, default 0 0 */
                if (n == 2 || n == 4)
                    FAIL("outlet <p> [dudn dvdn]");
                c->bcKind[i] = PATCH_OUTLET;
                c->bcP[i] = v;
                c->bcU[i] = v2;
                c->bcV[i] = v3;
            } else if (!strcmp(b, "symmetry")) { /* no normal velocity, no shear */
                if (n != 2)
                    FAIL("symmetry takes no numbers");
                c->bcKind[i] = PATCH_SYMMETRY;
            } else
                FAIL("unknown patch type (fixedValue | fixedGradient | zeroGradient | wall | inlet | outlet | "
                     "symmetry)");
            snprintf(c->bcPatch[i], NAME_LEN, "%.63s", a);
            c->bcValue[i] = v;
            c->nBC++;
        } else
            FAIL("unknown keyword");
    }
    fclose(f);
    if (c->solver != SOLVER_CONV_DIFF && hasVelocity) {
        fprintf(stderr,
                "error: %s: 'velocity' given but the solver is 'diffusion' (the default); "
                "add 'solver convectionDiffusion' or remove the velocity line\n",
                path);
        exit(1);
    }
    if (c->solver != SOLVER_SIMPLE && hasFlowKey) {
        fprintf(
            stderr,
            "error: %s: mu, alphaU, alphaP, momentumBeta, momentumForm, outerIter, outerTolerance, pTolerance and pSolver "
            "need 'solver simple'\n",
            path);
        exit(1);
    }
    if (c->solver == SOLVER_SIMPLE && hasNonOrthKey) {
        fprintf(stderr,
                "error: %s: nonOrthCorrectors and nonOrthTolerance do not apply to 'solver simple' (it adds the "
                "non-orthogonal correction once per outer iteration); remove them\n",
                path);
        exit(1);
    }
    /* scalar solvers take fixedValue/fixedGradient/zeroGradient patches, the flow solver wall/inlet/outlet/symmetry */
    for (int i = 0; i < c->nBC; ++i) {
        int flowPatch = c->bcKind[i] != PATCH_SCALAR;
        if (flowPatch != (c->solver == SOLVER_SIMPLE)) {
            fprintf(stderr, "error: %s: patch '%s': %s\n", path, c->bcPatch[i],
                    flowPatch ? "wall, inlet, outlet and symmetry need 'solver simple'"
                              : "'solver simple' takes wall, inlet, outlet or symmetry patches");
            exit(1);
        }
    }
    if (!c->meshFile[0]) {
        fprintf(stderr, "error: case file has no 'mesh' entry\n");
        exit(1);
    }

/* reject values that would only fail later, or silently give a wrong answer */
#define REQUIRE(cond, msg)                                                                                             \
    do {                                                                                                               \
        if (!(cond)) {                                                                                                 \
            fprintf(stderr, "error: %s: %s\n", path, msg);                                                             \
            exit(1);                                                                                                   \
        }                                                                                                              \
    } while (0)
    REQUIRE(isfinite(c->gamma) && c->gamma > 0, "gamma must be a positive number");
    REQUIRE(isfinite(c->rho) && c->rho > 0, "rho must be a positive number");
    REQUIRE(isfinite(c->source), "source must be a finite number");
    REQUIRE(isfinite(c->u) && isfinite(c->v), "velocity must be two finite numbers");
    REQUIRE(isfinite(c->tol) && c->tol > 0, "tolerance must be a positive number");
    REQUIRE(c->maxIter > 0, "maxIter must be at least 1");
    REQUIRE(c->nonOrth >= 0, "nonOrthCorrectors must be 0 or more");
    REQUIRE(isfinite(c->nonOrthTol) && c->nonOrthTol >= 0, "nonOrthTolerance must be 0 or a positive number");
    if (c->solver == SOLVER_SIMPLE) {
        REQUIRE(isfinite(c->mu) && c->mu > 0, "mu must be a positive number ('solver simple' needs a 'mu' line)");
        REQUIRE(c->alphaU > 0 && c->alphaU <= 1, "alphaU must be above 0 and at most 1");
        REQUIRE(c->alphaP > 0 && c->alphaP <= 1, "alphaP must be above 0 and at most 1");
        REQUIRE(c->momentumBeta >= 0 && c->momentumBeta < 1, "momentumBeta must be at least 0 and below 1");
        REQUIRE(c->outerIter > 0, "outerIter must be at least 1");
        REQUIRE(isfinite(c->outerTol) && c->outerTol > 0, "outerTolerance must be a positive number");
        REQUIRE(isfinite(c->pTol) && c->pTol > 0 && c->pTol < 1, "pTolerance must be above 0 and below 1");
    }
    for (int i = 0; i < c->nBC; ++i) {
        if (!isfinite(c->bcValue[i]) || !isfinite(c->bcU[i]) || !isfinite(c->bcV[i]) || !isfinite(c->bcP[i])) {
            fprintf(stderr, "error: %s: patch '%s' has a value that is not a finite number\n", path, c->bcPatch[i]);
            exit(1);
        }
        for (int j = 0; j < i; ++j)
            if (!strcmp(c->bcPatch[i], c->bcPatch[j])) {
                fprintf(stderr, "error: %s: patch '%s' is given twice\n", path, c->bcPatch[i]);
                exit(1);
            }
    }
    if (c->tol < 1e-14)
        fprintf(stderr,
                "warning: %s: tolerance %g is below what double precision can reach; "
                "the linear solver will stop when it stagnates\n",
                path, c->tol);
}

/* case-file index of each mesh patch; exits if a mesh patch has no BC line or a BC line names no mesh patch */
static void matchPatches(const Case *c, const Mesh *m, int *caseIndex) {
    for (int p = 0; p < m->nPatches; ++p) {
        caseIndex[p] = -1;
        for (int i = 0; i < c->nBC; ++i)
            if (!strcmp(c->bcPatch[i], m->patchNames[p]))
                caseIndex[p] = i;
        if (caseIndex[p] < 0) {
            fprintf(stderr, "error: mesh patch '%s' has no BC in the case file\n", m->patchNames[p]);
            exit(1);
        }
    }
    for (int i = 0; i < c->nBC; ++i) {
        int found = 0;
        for (int p = 0; p < m->nPatches; ++p)
            found |= !strcmp(c->bcPatch[i], m->patchNames[p]);
        if (!found) {
            fprintf(stderr, "error: case file BC for unknown patch '%s'\n", c->bcPatch[i]);
            exit(1);
        }
    }
}

void resolveBCs(const Case *c, const Mesh *m, int *type, double *value) {
    int idx[MAX_PATCH];
    matchPatches(c, m, idx);
    for (int p = 0; p < m->nPatches; ++p) {
        type[p] = c->bcType[idx[p]];
        value[p] = c->bcValue[idx[p]];
    }
}

void resolveFlowBCs(const Case *c, const Mesh *m, FlowBCs *bc) {
    int idx[MAX_PATCH];
    matchPatches(c, m, idx);
    memset(bc, 0, sizeof *bc);
    for (int p = 0; p < m->nPatches; ++p) {
        int i = idx[p];
        bc->kind[p] = c->bcKind[i];
        if (c->bcKind[i] == PATCH_OUTLET) { /* velocity fixedGradient (default 0), pressure fixed */
            bc->velType[p] = BC_FIXED_GRADIENT;
            bc->uVal[p] = c->bcU[i];
            bc->vVal[p] = c->bcV[i];
            bc->pType[p] = BC_FIXED_VALUE;
            bc->pVal[p] = c->bcP[i];
            bc->hasOutlet = 1;
        } else if (c->bcKind[i] == PATCH_SYMMETRY) { /* the solver works out u and v from the face normal */
            bc->velType[p] = BC_SYMMETRY;
            bc->pType[p] = BC_FIXED_GRADIENT;
        } else { /* wall or inlet: velocity fixed, pressure zeroGradient */
            bc->velType[p] = BC_FIXED_VALUE;
            bc->uVal[p] = c->bcU[i];
            bc->vVal[p] = c->bcV[i];
            bc->pType[p] = BC_FIXED_GRADIENT;
        }
    }
}
