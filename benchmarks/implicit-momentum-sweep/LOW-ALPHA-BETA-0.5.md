# Implicit momentum, beta 0.5 and low alpha

Repeat the [beta-0.9 low-alpha sweep](LOW-ALPHA.md) with only beta changed to 0.5.
Reuse the saved vanilla main results unchanged.

- Four Reynolds numbers: 1,200; 50,000; 100,000; 250,000.
- Both alphaU and alphaP are 0.1, or both are 0.05.
- Effective implicit velocity gamma is 0.05 or 0.025, respectively.
- Same 33,600-cell fine mesh, AMG pressure solver and BiCGStab/Jacobi velocity.
- outerTolerance 1e-6, tolerance 1e-3, pTolerance 0.1, maxIter 1000,
  and 30,000 outer-iteration cap.
- One new timed fresh-process run per momentum configuration, alternating alpha
  order between Reynolds numbers; same small unmeasured startup check.
- Original main baseline remains beta zero, alphaU 0.7 and alphaP 0.3.
  Its wall times are historical measurements, not new paired timings.
- Divergence, iteration limits and inner-solve warnings are reported separately.
  No automatic parameter tuning or iteration-cap increase.

## Results

**None of the eight new runs diverged, but none converged within 30,000 outer
iterations.** All were stopped by the iteration cap, not by the divergence
guard. Finite intermediate fields were written; these are not converged
solutions or accuracy-validation results.

| Re_L | Method | Wall seconds | Outer | Inner u | Inner v | Pressure PCG | Inner total | Status |
|---:|---|---:|---:|---:|---:|---:|---:|---|
| 1,200 | Main, reused | 86.39 | 14,097 | 16,098 | 42,958 | 116,130 | 175,186 | Converged |
| 1,200 | Beta 0.5, both alpha 0.1 | 144.68 | 30,000 | 30,000 | 29,999 | 176,185 | 236,184 | Iteration limit |
| 1,200 | Beta 0.5, both alpha 0.05 | 102.99 | 30,000 | 30,000 | 29,999 | 92,788 | 152,787 | Iteration limit |
| 50,000 | Main, reused | 30.65 | 3,267 | 11,753 | 17,931 | 44,471 | 74,155 | Converged |
| 50,000 | Beta 0.5, both alpha 0.1 | 231.21 | 30,000 | 30,000 | 29,999 | 347,220 | 407,219 | Iteration limit |
| 50,000 | Beta 0.5, both alpha 0.05 | 204.84 | 30,000 | 30,000 | 29,999 | 295,910 | 355,909 | Iteration limit |
| 100,000 | Main, reused | 27.62 | 2,494 | 9,835 | 13,782 | 42,212 | 65,829 | Converged |
| 100,000 | Beta 0.5, both alpha 0.1 | 255.30 | 30,000 | 30,000 | 29,999 | 398,048 | 458,047 | Iteration limit |
| 100,000 | Beta 0.5, both alpha 0.05 | 223.94 | 30,000 | 30,000 | 29,999 | 331,431 | 391,430 | Iteration limit |
| 250,000 | Main, reused | 36.58 | 1,714 | 8,245 | 9,727 | 64,219 | 82,191 | Converged with inner warnings |
| 250,000 | Beta 0.5, both alpha 0.1 | 321.11 | 30,000 | 30,000 | 29,999 | 524,192 | 584,191 | Iteration limit |
| 250,000 | Beta 0.5, both alpha 0.05 | 312.12 | 30,000 | 30,000 | 29,999 | 507,546 | 567,545 | Iteration limit |

The main Re 250,000 row retains its original warning: 4 pressure solves missed
their inner tolerance. New runs emitted iteration-cap warnings, with no
pressure-inner-tolerance warning reported.

### Final residuals

The required scaled residual threshold is \(10^{-6}\). In every new run the
maximum residual at the cap was the u-momentum residual:

| Re_L | AlphaU = alphaP = 0.1 | AlphaU = alphaP = 0.05 |
|---:|---:|---:|
| 1,200 | 1.994e-3 | 3.204e-3 |
| 50,000 | 6.235e-4 | 6.346e-3 |
| 100,000 | 1.746e-4 | 3.868e-3 |
| 250,000 | 7.708e-6 | 1.870e-3 |

Thus these failures to meet the stopping test are not merely due to the
additional small-field-update criterion. The Re 250,000 / alpha 0.1 run is
closest to the residual threshold, but still does not meet it. No extrapolated
convergence time is claimed.

Compared with beta 0.9, beta 0.5 avoided divergence during these runs. However,
every new run had already spent more wall time than its saved vanilla baseline
and still lacked convergence. A longer run might change the convergence
outcome; no cap increase or additional tuning was performed here. The original
baseline CSV passed its checksum check unchanged.

## Reproduction

```sh
bash benchmarks/implicit-momentum-sweep/run_low_alpha.sh 0.5
```

Artifacts are stored separately in `results-amg-beta-0.5-low-alpha/`, with a
checksum check that the reused original baseline CSV is unchanged.
