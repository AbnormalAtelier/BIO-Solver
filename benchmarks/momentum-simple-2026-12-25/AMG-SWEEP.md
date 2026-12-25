# Fine-mesh Reynolds-number sweep with AMG pressure solves

## Method

Repeat the [CG/Jacobi sweep](SWEEP.md) with only the pressure solver changed to
`pSolver amg` for both main and momentum configurations.

- Fine mesh: 33,600 cells; plate length \(L=12\), \(\nu=0.001\).
- \(Re_L=1200,\ 50000,\ 100000,\ 250000\), changing inlet speed only.
- Compare main `b5811c6` (passive iteration counters only), beta 0.25 and beta 0.5.
- AlphaU 0.7, alphaP 0.3; outerTolerance 1e-6, tolerance 1e-3,
  pTolerance 0.1, maxIter 1000; 30,000 outer-iteration cap.
- Velocity: BiCGStab/Jacobi, unchanged from the earlier sweep.
- Pressure: AmgX PCG with an aggregation-AMG V-cycle preconditioner. Existing
  configuration is unchanged: SIZE_2 aggregation, two pre- and post-smoothing
  sweeps, dense LU at the coarsest level and hierarchy resetup every 10 solves.
- One timed fresh-process run per configuration, sequentially with rotating
  order between Reynolds numbers. No automatic retuning on divergence.
- Wall time includes process and AmgX startup, hierarchy setup/resetup, mesh
  input, solution and final VTK output when successful.

Inner pressure counts are AmgX-reported PCG iterations, **not** all smoother,
coarse-grid or hierarchy-setup operations. They are not equal-cost units to
CG/Jacobi iterations, nor to velocity BiCGStab iterations.

Main and momentum executables use the same installed AmgX library and AMG
configuration. The original `linear.cu` is retained; unrelated unfinished
split solver modules are excluded from the current executable as before.
This is a fixed-mesh solver experiment, not transition prediction or a
high-Reynolds mesh-convergence study.

## Results

| Re_L | Version | Wall seconds | Outer | Inner u | Inner v | Inner pressure PCG | Inner total | Status |
|---:|---|---:|---:|---:|---:|---:|---:|---|
| 1,200 | Main | 86.13 | 14,097 | 16,067 | 42,981 | 112,629 | 171,677 | Converged |
| 1,200 | Beta 0.25 | 87.41 | 14,397 | 16,412 | 43,860 | 116,993 | 177,265 | Converged |
| 1,200 | Beta 0.5 | 86.82 | 14,520 | 16,755 | 44,380 | 115,994 | 177,129 | Converged |
| 50,000 | Main | 28.36 | 3,266 | 11,679 | 17,987 | 40,012 | 69,678 | Converged |
| 50,000 | Beta 0.25 | 31.13 | 3,262 | 11,907 | 18,185 | 45,523 | 75,615 | Converged |
| 50,000 | Beta 0.5 | 11.86 | 524 | 4,631 | 4,510 | 19,607 | 28,748 | Diverged |
| 100,000 | Main | 27.82 | 2,492 | 9,827 | 13,809 | 42,634 | 66,270 | Converged |
| 100,000 | Beta 0.25 | 28.70 | 2,492 | 9,976 | 13,907 | 44,388 | 68,271 | Converged |
| 100,000 | Beta 0.5 | 40.41 | 572 | 5,148 | 5,007 | 78,621 | 88,776 | Diverged |
| 250,000 | Main | 37.30 | 1,719 | 8,416 | 9,632 | 65,867 | 83,915 | Converged with inner warnings |
| 250,000 | Beta 0.25 | 95.39 | 1,775 | 9,992 | 10,647 | 185,279 | 205,918 | Converged with inner warnings |
| 250,000 | Beta 0.5 | 46.78 | 421 | 3,770 | 3,660 | 91,986 | 99,416 | Diverged |

**Momentum did not improve elapsed time in any converged AMG case.** Beta 0.5
still diverged at all three higher Reynolds numbers. Unlike the CG/Jacobi
pressure sweep, beta 0.25 reached outer convergence at Re 250,000, but took
95.39 s versus main's 37.30 s.

At Re 250,000, main missed the pressure inner tolerance in 4 of 1,719 solves;
beta 0.25 missed it in 100 of 1,775 solves. Both emitted inner-solve warnings,
so these rows are not clean convergences. The original run script initially
classified them as converged because stderr warnings were interleaved inside
stdout lines. Warning detection was corrected and the CSV statuses updated
from the preserved logs.

### AMG versus CG/Jacobi on main

| Re_L | Main, CG/Jacobi seconds | Main, AMG seconds | AMG elapsed-time change |
|---:|---:|---:|---:|
| 1,200 | 99.53 | 86.13 | 13.5% less |
| 50,000 | 35.18 | 28.36 | 19.4% less |
| 100,000 | 29.97 | 27.82 | 7.2% less |
| 250,000 | 23.35 | 37.30 | 59.7% more; inner warnings |

These are separate single-run sweeps, not paired repeated measurements.
The reduction in pressure iteration count does not imply a proportional time
reduction: AMG iterations include V-cycles and hierarchy overhead.

### Accuracy

All converged cases have the same printed Blasius discrepancies as the earlier
CG/Jacobi sweep: 12.37%, 17.82%, 18.06% and 18.18% in increasing Reynolds-number
order. Only Re 1,200 passes the existing 15% threshold. Every converged momentum
case fails the strict absolute 1e-6 field-comparison threshold against main:

| Re_L | Beta | Maximum velocity-component difference | Maximum mean-adjusted pressure difference |
|---:|---:|---:|---:|
| 1,200 | 0.25 | 3.725e-6 | 5.2e-7 |
| 1,200 | 0.5 | 5.043e-6 | 7.0e-7 |
| 50,000 | 0.25 | 1.507e-6 | 8.4e-8 |
| 100,000 | 0.25 | 9.487e-6 | 8.2e-7 |
| 250,000 | 0.25 | 3.007e-5 | 1.8e-5 |

## Reproduction

```sh
bash benchmarks/momentum-simple-2026-12-25/sweep.sh \
    /tmp/opencode/fvm-main-comparison/fvm amg
```

Artifacts are saved separately in `reynolds-sweep-amg/`. The script refuses to
overwrite existing sweep results.
