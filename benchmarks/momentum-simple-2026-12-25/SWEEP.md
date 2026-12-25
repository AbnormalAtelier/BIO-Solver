# Fine-mesh Reynolds-number sweep

## Method

- Fine flat plate: 33,600 cells; plate length \(L=12\).
- Density 1 and dynamic viscosity 0.001, so \(\nu=0.001\).
- Reynolds numbers are based on plate length, not the upstream inlet distance.
- Inlet speeds are calculated as \(U_\infty=Re_L\nu/L\):

| \(Re_L\) | Inlet speed |
|---:|---:|
| 1,200 | 0.1 |
| 50,000 | 4.166666666666667 |
| 100,000 | 8.333333333333334 |
| 250,000 | 20.83333333333333 |

Compare main (`b5811c6`) with no momentum against momentum beta 0.25 and 0.5.
The main source snapshot has only passive iteration-count instrumentation added;
its numerical algorithm is unchanged. The current build uses the original
`linear.cu`, excluding the pre-existing unfinished split solver modules, as in
the earlier benchmarks.

All configurations use alphaU 0.7, alphaP 0.3, outerTolerance 1e-6, tolerance
1e-3, pTolerance 0.1, maxIter 1000, CG/Jacobi pressure solves and an outer
iteration cap of 30,000. No retuning on divergence. Mesh, boundary conditions
(apart from inlet speed) and viscosity remain fixed.

One timed fresh-process run per configuration, sequentially on the same GPU.
Configuration order rotates between Reynolds numbers. Each executable was
smoke-tested on the small cavity before launching the sweep. Times include
process startup, mesh loading, all solves and final VTK output (when successful).
These are single-run wall times, not medians.

Inner iterations are cumulative solver-returned Krylov iteration counts,
reported separately for u, v and pressure. CG includes batched iterations;
BiCGStab and CG iterations have different costs, so the total is a work count,
not a time-weighted measure. Divergence counts include work in the last
partially completed outer iteration.

Blasius checks use each case's actual inlet speed. Fixed-grid high-Reynolds
results are solver experiments, not a mesh-convergence study or a prediction of
laminar-to-turbulent transition. Accuracy comparison failures are reported
separately from solver convergence.

## Results

| Re_L | Version | Wall seconds | Outer | Inner u | Inner v | Inner pressure | Inner total | Status |
|---:|---|---:|---:|---:|---:|---:|---:|---|
| 1,200 | Main | 99.53 | 14,105 | 16,097 | 43,088 | 2,360,540 | 2,419,725 | Converged |
| 1,200 | Beta 0.25 | 102.38 | 14,403 | 16,415 | 43,969 | 2,439,530 | 2,499,914 | Converged |
| 1,200 | Beta 0.5 | 100.99 | 14,517 | 16,715 | 44,714 | 2,385,720 | 2,447,149 | Converged |
| 50,000 | Main | 35.18 | 3,267 | 11,865 | 17,859 | 867,750 | 897,474 | Converged |
| 50,000 | Beta 0.25 | 34.41 | 3,261 | 11,925 | 17,809 | 840,730 | 870,464 | Converged |
| 50,000 | Beta 0.5 | 3.43 | 522 | 4,355 | 4,915 | 46,910 | 56,180 | Diverged |
| 100,000 | Main | 29.97 | 2,489 | 9,906 | 13,426 | 752,260 | 775,592 | Converged |
| 100,000 | Beta 0.25 | 28.91 | 2,500 | 10,454 | 14,042 | 714,980 | 739,476 | Converged |
| 100,000 | Beta 0.5 | 4.03 | 567 | 4,950 | 5,434 | 60,580 | 70,964 | Diverged |
| 250,000 | Main | 23.35 | 1,750 | 9,373 | 9,796 | 589,490 | 608,659 | Converged |
| 250,000 | Beta 0.25 | 5.00 | 341 | 2,545 | 2,612 | 115,760 | 120,917 | Diverged |
| 250,000 | Beta 0.5 | 3.97 | 513 | 4,519 | 4,825 | 63,730 | 73,074 | Diverged |

Diverged wall times are time to failure, not solution times. Main converged in
every case. Beta 0.25 saved 2.2% elapsed time at Re 50,000 and 3.5% at Re 100,000,
but diverged at Re 250,000. Beta 0.5 diverged at all three higher Reynolds numbers.
Neither momentum setting improved the Re 1,200 run.

The Re 100,000 comparison directly demonstrates why outer iteration counts
alone are insufficient: beta 0.25 needed 2,500 outer iterations instead of
2,489, but used 714,980 pressure iterations instead of 752,260 and finished
sooner. Pressure iterations dominate the cumulative inner counts throughout.

### Accuracy checks

The Re 1,200 solutions passed the existing 15% Blasius displacement-thickness
check (12.37% discrepancy). At higher Reynolds numbers, even the converged main
solutions failed that check: 17.82%, 18.06% and 18.18% discrepancy at Re 50,000,
100,000 and 250,000, respectively. Converged beta-0.25 solutions have the same
printed Blasius discrepancies as main. This sweep does not establish accurate
high-Reynolds solutions on the fixed mesh.

All converged momentum solutions failed the stricter absolute 1e-6 field
comparison against main at these stopping tolerances:

| Re_L | Beta | Maximum velocity-component difference | Maximum mean-adjusted pressure difference |
|---:|---:|---:|---:|
| 1,200 | 0.25 | 3.679e-6 | 5.1e-7 |
| 1,200 | 0.5 | 4.902e-6 | 6.8e-7 |
| 50,000 | 0.25 | 3.980e-6 | 2.1e-7 |
| 100,000 | 0.25 | 2.078e-5 | 1.6e-6 |

## Reproduction

```sh
bash benchmarks/momentum-simple-2026-12-25/sweep.sh \
    /tmp/opencode/fvm-main-comparison/fvm
```

The output directory must be new: the script refuses to overwrite a previous
sweep. CSV and per-configuration logs/checks are in `reynolds-sweep/`.
