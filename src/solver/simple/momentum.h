#ifndef SIMPLE_MOMENTUM_H
#define SIMPLE_MOMENTUM_H

#ifdef __CUDACC__
#define SIMPLE_MOMENTUM_HD __host__ __device__
#else
#define SIMPLE_MOMENTUM_HD
#endif

/* History is the actual relaxed step, alpha * V. */
SIMPLE_MOMENTUM_HD
static inline double simpleMomentumStep(double beta, double previous, double candidateStep) {
    return beta * previous + (1 - beta) * candidateStep;
}

SIMPLE_MOMENTUM_HD
static inline double simpleMomentumImplicitAlpha(double alpha, double beta) {
    return alpha * (1 - beta);
}

SIMPLE_MOMENTUM_HD
static inline double simpleMomentumHistorySource(double beta, double relaxedDiagonal, double previousStep) {
    return beta * relaxedDiagonal * previousStep;
}

/* Majumdar plus the matching face/cell predictor-step history. All face quantities are fluxes. */
SIMPLE_MOMENTUM_HD
static inline double simpleMomentumFluxMemory(double effectiveAlpha, double beta, double oldFlux,
                                               double oldInterpolatedFlux, double previousFluxStep,
                                               double interpolatedPreviousStepFlux) {
    return (1 - effectiveAlpha) * (oldFlux - oldInterpolatedFlux) +
           beta * (previousFluxStep - interpolatedPreviousStepFlux);
}

#undef SIMPLE_MOMENTUM_HD
#endif
