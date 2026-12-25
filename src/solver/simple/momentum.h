#ifndef SIMPLE_MOMENTUM_H
#define SIMPLE_MOMENTUM_H

/* History is the actual relaxed step, alpha * V. */
#ifdef __CUDACC__
__host__ __device__
#endif
static inline double simpleMomentumStep(double beta, double previous, double candidateStep) {
    return beta * previous + (1 - beta) * candidateStep;
}

#endif
