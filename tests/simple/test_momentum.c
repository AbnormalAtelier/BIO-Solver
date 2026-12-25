#include "../../src/solver/simple/momentum.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>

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
    puts("PASS momentum: zero initialization, recurrence, alpha applied once, beta=0");
    return 0;
}
