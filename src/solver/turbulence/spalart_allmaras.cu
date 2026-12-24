#include "fvm_common.cuh"
#include "turbulence_internal.cuh"
#include "wall_distance.h"
#include <stdio.h>

/* SA-noft2: no ft1 trip source and no ft2 terms.
   Setup and coefficient evaluation exist; transport and SIMPLE integration are incomplete. */

/* Model constants and owned SA state. Field pointers below are device arrays.
   The equation update is not yet connected to SIMPLE or validated as a full model. */
static constexpr double C_b1 = 0.1355, C_b2 = 0.622;
static constexpr double sigma = 2.0 / 3.0, kappa = 0.41;
static constexpr double C_v1 = 7.1, C_w2 = 0.3, C_w3 = 2.0;
static constexpr double C_w1 = C_b1 / (kappa * kappa) + (1.0 + C_b2) / sigma;

struct SaState {
    double *nuTilda;
    double *nuTildaOld;
    double *wallDistance;

    /* Coefficients evaluated using the current iterate. */
    double *sTilda;
    double *fw;
    double *gradNuTildaSq;
    double *gradNuX, *gradNuY;
    double *dudx, *dudy, *dvdx, *dvdy;

    double *rhs;
    double *matrixValues;
    Csr pattern;
    LinearSolver *linear;
};

static __host__ __device__ double saFv1(double nt, double nu) {
    double chi = nt / nu;
    if (chi <= C_v1) {
        double q = chi / C_v1;
        double q3 = q * q * q;
        return q3 / (1.0 + q3);
    }
    double q = C_v1 / chi;
    return 1.0 / (1.0 + q * q * q);
}

static __global__ void initializeSA(int n, double initialNuTilda, double initialMuT,
                                    double *nuTilda, double *nuTildaOld, double *muT) {
    int cell = blockIdx.x * blockDim.x + threadIdx.x;
    if (cell >= n)
        return;
    nuTilda[cell] = nuTildaOld[cell] = initialNuTilda;
    muT[cell] = initialMuT;
}
/* One thread per cell. All arrays are device arrays with m.n entries.
   dudy and dvdx are velocity derivatives; gradNuX/Y are derivatives of nuTildaOld.
   Requires nu > 0, wallDistance > 0 and nuTildaOld >= 0 at cell centres (not SA-neg).
   Outputs are kinematic model coefficients; rho is applied later during assembly.
   Use the original SA safeguard sTilda >= 0.3*S and cap r at 10.
   Gradients must be computed with the appropriate velocity and SA boundary conditions. */
static __global__ void computeSACoefficients(Dev m, double nu,
                                             const double *nuTildaOld, const double *wallDistance,
                                             const double *dudy, const double *dvdx,
                                             const double *gradNuX, const double *gradNuY,
                                             double *sTilda, double *fw, double *gradNuTildaSq) {
    int cell = blockIdx.x * blockDim.x + threadIdx.x;
    if (cell >= m.n)
        return;

    double nt = nuTildaOld[cell], d = wallDistance[cell];
    double uy = dudy[cell], vx = dvdx[cell];
    double gx = gradNuX[cell], gy = gradNuY[cell];
    /* Do not hide invalid input behind fmax/fmin; let the caller's finite checks detect it. */
    if (!isfinite(nu) || nu <= 0 || !isfinite(nt) || nt < 0 ||
        !isfinite(d) || d <= 0 || !isfinite(uy) || !isfinite(vx) ||
        !isfinite(gx) || !isfinite(gy)) {
        sTilda[cell] = fw[cell] = gradNuTildaSq[cell] = NAN;
        return;
    }

    double chi = nt / nu;
    /* Evaluate fv1 without cubing a possibly very large chi. */
    double fv1 = saFv1(nt, nu);
    double fv2 = nt >= nu ? 1.0 - 1.0 / (nu / nt + fv1)
                          : 1.0 - chi / (1.0 + chi * fv1);
    double S = fabs(vx - uy);
    double wallRate = (nt / d) / d / (kappa * kappa);
    double modifiedS = fmax(S + wallRate * fv2, 0.3 * S);

    /* nt > 0 with modifiedS == 0 corresponds to the capped r limit.
       nt == 0 has no destruction, so define r == 0 without dividing by zero. */
    double r = nt == 0 ? 0.0 : (modifiedS > 0 ? fmin(wallRate / modifiedS, 10.0) : 10.0);
    double r2 = r * r, r6 = r2 * r2 * r2;
    double g = r + C_w2 * (r6 - r);
    /* Stable equivalent of g * ((1 + Cw3^6)/(g^6 + Cw3^6))^(1/6). */
    double gOverCw3 = g / C_w3;
    double q2 = gOverCw3 * gOverCw3;
    double q6 = q2 * q2 * q2;
    double cw32 = C_w3 * C_w3;
    double cw36 = cw32 * cw32 * cw32;
    sTilda[cell] = modifiedS;
    fw[cell] = g * pow((1.0 + cw36) / (cw36 * (1.0 + q6)), 1.0 / 6.0);
    gradNuTildaSq[cell] = gx * gx + gy * gy;
}

/* One row per cell: aP * nuTilda_P - sum(aNb * nuTilda_N) = rhs.
   m must carry scalar SA BCs: fixedValue or fixedGradient (symmetry means gradient 0).
   F is corrected outward mass flux, so diffusion and sources are multiplied by rho.
   Use conservative upwind convection, lagged face diffusion, explicit production and
   gradient source, and a Picard-linearized destruction sink on the diagonal.
   gradNuX/Y are the old SA gradients for deferred non-orthogonal diffusion.
   Assembly only: no linear solve, field clipping or turbulent-viscosity update here. */
static __global__ void assembleSA(Dev m, double rho, double nu, double alphaNuTilda, const double *F,
                                  const double *nuTildaOld, const double *wallDistance, const double *sTilda,
                                  const double *fw, const double *gradNuTildaSq,
                                  const double *gradNuX, const double *gradNuY, const int *nbrSlot,
                                  const int *diagSlot, double *csrVal, double *rhs) {
    int cell = blockIdx.x * blockDim.x + threadIdx.x;
    if (cell >= m.n)
        return;

    /* Poison incomplete/invalid rows rather than silently using a previous assembly. */
    csrVal[diagSlot[cell]] = rhs[cell] = NAN;
    double nt = nuTildaOld[cell], d = wallDistance[cell], volume = m.vol[cell];
    double st = sTilda[cell], wallFunction = fw[cell], gradSq = gradNuTildaSq[cell];
    double gx = gradNuX[cell], gy = gradNuY[cell];
    if (!isfinite(rho) || rho <= 0 || !isfinite(nu) || nu <= 0 ||
        !isfinite(alphaNuTilda) || alphaNuTilda <= 0 || alphaNuTilda > 1 ||
        !isfinite(nt) || nt < 0 || !isfinite(d) || d <= 0 || !isfinite(volume) || volume <= 0 ||
        !isfinite(st) || st < 0 || !isfinite(wallFunction) || wallFunction < 0 ||
        !isfinite(gradSq) || gradSq < 0 || !isfinite(gx) || !isfinite(gy))
        return;

    /* At convergence the implicit sink is rho*Cw1*fw*(nuTilda/d)^2 * volume. */
    double aP = rho * C_w1 * wallFunction * (nt / d) / d * volume;
    double b = rho * (C_b1 * st * nt + (C_b2 / sigma) * gradSq) * volume;
    for (int face = m.off[cell]; face < m.off[cell + 1]; ++face) {
        int nbrCell = m.nbr[face];
        double flux = F[face], k = m.faceK[face];
        if (!isfinite(flux) || !isfinite(k) || k <= 0)
            return;
        if (nbrCell >= 0) {
            double ntNbr = nuTildaOld[nbrCell];
            double gxNbr = gradNuX[nbrCell], gyNbr = gradNuY[nbrCell];
            if (!isfinite(ntNbr) || ntNbr < 0 || !isfinite(gxNbr) || !isfinite(gyNbr))
                return;
            double distP = hypot(m.fx[face] - m.cx[cell], m.fy[face] - m.cy[cell]);
            double distN = hypot(m.fx[face] - m.cx[nbrCell], m.fy[face] - m.cy[nbrCell]);
            double wNbr = distP / (distP + distN);
            double ntFace = (1.0 - wNbr) * nt + wNbr * ntNbr;
            double gamma = rho * (nu + ntFace) / sigma;
            double diffusion = gamma * k;
            aP += diffusion + fmax(flux, 0.0);
            csrVal[nbrSlot[face]] = -(diffusion + fmax(-flux, 0.0));

            double dx = m.cx[nbrCell] - m.cx[cell], dy = m.cy[nbrCell] - m.cy[cell];
            double tx = m.Sx[face] - k * dx, ty = m.Sy[face] - k * dy;
            double gfx = (1.0 - wNbr) * gx + wNbr * gxNbr;
            double gfy = (1.0 - wNbr) * gy + wNbr * gyNbr;
            b += gamma * (tx * gfx + ty * gfy);
        } else {
            int patchId = m.patch[face];
            double boundary = m.bcValU[patchId];
            if (!isfinite(boundary))
                return;
            if (m.bcType[patchId] == BC_FIXED_VALUE) {
                if (boundary < 0)
                    return; /* SA-noft2, not SA-neg */
                double gamma = rho * (nu + boundary) / sigma;
                double diffusion = gamma * k;
                aP += diffusion + fmax(flux, 0.0);
                b += (diffusion + fmax(-flux, 0.0)) * boundary;
                double dx = m.fx[face] - m.cx[cell], dy = m.fy[face] - m.cy[cell];
                b += gamma * ((m.Sx[face] - k * dx) * gx + (m.Sy[face] - k * dy) * gy);
            } else if (m.bcType[patchId] == BC_FIXED_GRADIENT) {
                double area = hypot(m.Sx[face], m.Sy[face]);
                double dn = area / k;
                double ntFace = nt + boundary * dn;
                if (!isfinite(ntFace) || ntFace < 0)
                    return;
                double gamma = rho * (nu + ntFace) / sigma;
                aP += flux;
                b += (gamma * area - flux * dn) * boundary;
            } else
                return; /* Velocity symmetry and unresolved inletOutlet are not scalar BCs. */
        }
    }
    aP /= alphaNuTilda;
    b += (1.0 - alphaNuTilda) * aP * nt;
    if (!isfinite(aP) || !isfinite(b))
        return;
    csrVal[diagSlot[cell]] = aP;
    rhs[cell] = b;
}

TurbulenceStatus saCreate(Turbulence *t, const Mesh *mesh, const FlowBCs *bc) {
    if (!t || !mesh || !bc || !t->muT || t->sa || t->n != mesh->nCells || t->n <= 0)
        return TURB_INVALID_INPUT;
    double rho = t->config.rho, mu = t->config.mu, initial = t->config.initialNuTilda;
    double nu = mu / rho;
    if (!isfinite(rho) || rho <= 0 || !isfinite(mu) || mu <= 0 ||
        !isfinite(nu) || nu <= 0 || !isfinite(initial) || initial < 0)
        return TURB_INVALID_INPUT;
    double initialMuT = initial * saFv1(initial, nu) * rho;
    if (!isfinite(initialMuT))
        return TURB_INVALID_INPUT;
    double *distance = (double *)malloc((size_t)t->n * sizeof(double));
    if (!distance) {
        fprintf(stderr, "error: out of memory allocating SA wall distances\n");
        exit(1);
    }
    if (!computeWallDistance(mesh, bc, distance)) {
        free(distance);
        return TURB_INVALID_INPUT;
    }
    SaState *sa = (SaState *)calloc(1, sizeof *sa);
    if (!sa) {
        free(distance);
        fprintf(stderr, "error: out of memory creating SA state\n");
        exit(1);
    }
    sa->wallDistance = (double *)UP_D(distance, t->n);
    free(distance);
    t->sa = sa;

    sa->nuTilda = allocZero(t->n);
    sa->nuTildaOld = allocZero(t->n);
    sa->sTilda = allocZero(t->n);
    sa->fw = allocZero(t->n);
    sa->gradNuTildaSq = allocZero(t->n);
    sa->gradNuX = allocZero(t->n);
    sa->gradNuY = allocZero(t->n);
    sa->dudx = allocZero(t->n);
    sa->dudy = allocZero(t->n);
    sa->dvdx = allocZero(t->n);
    sa->dvdy = allocZero(t->n);
    sa->rhs = allocZero(t->n);
    sa->pattern = csrCreate(mesh);
    sa->matrixValues = allocZero(sa->pattern.nnz);
    sa->linear = linearCreate(t->n, sa->pattern.nnz, sa->pattern.rowPtr, sa->pattern.colInd,
                              sa->matrixValues, sa->pattern.diagSlot);
    initializeSA<<<blocks(t->n), TPB>>>(t->n, initial, initialMuT, sa->nuTilda, sa->nuTildaOld, t->muT);
    CK_LAUNCH();
    /* TODO: accept independent SA patch data and construct its BC/gradient device view.
       No coefficient or assembly kernel may run before those BCs and gradients are ready. */
    return TURB_OK;
}

TurbulenceStatus saCorrect(Turbulence *t, const Dev *mesh, const double *u, const double *v, const double *F) {
    (void)t;
    (void)mesh;
    (void)u;
    (void)v;
    (void)F;
    /* Host orchestration, like solveSimpleGPU(). TODO:
       1. Save nuTildaOld and compute velocity / nuTilda gradients.
       2. Evaluate sTilda, fw and |grad nuTilda|^2 for SA-noft2.
       3. Launch assembleSA<<<blocks(t->n), TPB>>>(...) and check CK_LAUNCH().
       4. Call the shared BiCGStab solver in common/; do not implement Krylov here.
       5. Apply the selected model's positivity treatment and update muT in a kernel.
       6. Record initial / final SA residuals for the outer convergence check.
       No assembly or solve is launched while this scaffold is incomplete. */
    return TURB_NOT_IMPLEMENTED;
}

void saDestroy(Turbulence *t) {
    if (!t || !t->sa)
        return;
    SaState *sa = t->sa;
    if (sa->linear)
        linearDestroy(sa->linear);
    if (sa->pattern.rowPtr)
        csrDestroy(&sa->pattern);
    double *arrays[] = {sa->nuTilda, sa->nuTildaOld, sa->wallDistance, sa->sTilda, sa->fw,
                        sa->gradNuTildaSq, sa->gradNuX, sa->gradNuY, sa->dudx, sa->dudy,
                        sa->dvdx, sa->dvdy, sa->rhs, sa->matrixValues};
    for (size_t i = 0; i < sizeof arrays / sizeof arrays[0]; ++i)
        if (arrays[i])
            CK(cudaFree(arrays[i]));
    free(sa);
    t->sa = nullptr;
}
