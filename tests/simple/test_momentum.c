#include "../../src/solver/simple/momentum.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>

static void closeEnough(double a, double b) {
    assert(isfinite(a) && isfinite(b));
    assert(fabs(a - b) < 1e-12);
}

static void solvePair(const double diagonal[2], const double off[2], const double rhs[2], double x[2]) {
    double det = diagonal[0] * diagonal[1] - off[0] * off[1];
    x[0] = (rhs[0] * diagonal[1] - off[0] * rhs[1]) / det;
    x[1] = (diagonal[0] * rhs[1] - off[1] * rhs[0]) / det;
}

static void implicitTest(void) {
    const double alpha = 0.7, beta = 0.5;
    const double gamma = simpleMomentumImplicitAlpha(alpha, beta);
    const double a[] = {4, 5}, off[] = {-1, -2}, b[] = {1, 2};
    const double old[] = {0.2, -0.1}, previous[] = {0.03, -0.02};
    double diagonal[2], rhs[2], actual[2], ordinary[2];
    for (int i = 0; i < 2; ++i) {
        diagonal[i] = a[i] / gamma;
        rhs[i] = b[i] + (1 - gamma) * diagonal[i] * old[i] +
                 simpleMomentumHistorySource(beta, diagonal[i], previous[i]);
    }
    solvePair(diagonal, off, rhs, actual);
    for (int i = 0; i < 2; ++i) {
        /* Neighbour values are the solved values: this is implicit, not a post-solve blend. */
        double target = (b[i] - off[i] * actual[1 - i]) / a[i];
        closeEnough(actual[i] - old[i], beta * previous[i] + gamma * (target - old[i]));
        diagonal[i] = a[i] / alpha;
        rhs[i] = b[i] + (1 - alpha) * diagonal[i] * old[i];
    }
    solvePair(diagonal, off, rhs, ordinary);
    double explicitBlend = old[0] + beta * previous[0] + (1 - beta) * (ordinary[0] - old[0]);
    assert(fabs(actual[0] - explicitBlend) > 1e-6);
    assert(simpleMomentumImplicitAlpha(alpha, 0) == alpha);
    assert(simpleMomentumHistorySource(0, 4, 123) == 0);
    /* On a diagonal equation, the first step matches the zero-history EMA formula. */
    closeEnough(4 / (2 / gamma), alpha * (1 - beta) * 2);

    closeEnough(simpleMomentumFluxMemory(gamma, beta, 2, 1, 0.3, 0.1),
                (1 - gamma) + beta * 0.2);
    closeEnough(simpleMomentumFluxMemory(alpha, 0, 2, 1, 0.3, 0.1), 1 - alpha);
    const double interpolated = 1.2, rc = 0.07;
    double fixedFlux = interpolated - rc / gamma;
    closeEnough(interpolated - rc + simpleMomentumFluxMemory(gamma, beta, fixedFlux, interpolated, 0, 0),
                fixedFlux);
}

int main(void) {
    const double alpha = 0.3, beta = 0.5;
    double velocity = 0, step = 0;
    const double directions[] = {2, -1, 3, 0, -4};
    for (unsigned i = 0; i < sizeof directions / sizeof directions[0]; ++i) {
        velocity = beta * velocity + (1 - beta) * directions[i];
        step = simpleMomentumStep(beta, step, alpha * directions[i]);
        assert(fabs(step - alpha * velocity) < 1e-15);
        assert(simpleMomentumStep(0, 123, directions[i]) == directions[i]);
    }
    assert(simpleMomentumStep(0.5, 0, 2) == 1);
    assert(simpleMomentumStep(0.5, 1, -2) == -0.5);
    implicitTest();
    puts("PASS momentum: implicit coupled equations, history source, matching face history, beta=0 and pressure EMA");
    return 0;
}
