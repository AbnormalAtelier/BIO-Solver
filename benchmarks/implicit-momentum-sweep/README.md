# Implicit momentum: fine-mesh Reynolds sweep

## Overall outcome: failed as a reliable SIMPLE improvement

The implicit formulation did **not** rescue the momentum-relaxation experiment.
It is not recommended as a replacement for ordinary under-relaxation:

- **Robustness failed:** beta 0.25 diverged at Re 100,000 and 250,000, where main
  reached outer convergence (main had inner warnings at 250,000).
- **Performance was inconsistent:** 17.5% less wall time at Re 1,200, but 2.28
  times main's time with pressure-solve warnings at Re 50,000.
- **No accuracy improvement was demonstrated:** converged momentum results
  essentially reproduce main's sampled skin friction and velocity profiles.
- **Validation remains incomplete:** inner-solve warnings, no mesh/domain
  convergence study, and an outer-flow-sensitive displacement-thickness metric.

The [NASA/Blasius comparison](ACCURACY.md) gives useful evidence that available
converged solutions have reasonable sampled wall friction and streamwise
profiles. It does not establish comprehensive solver accuracy, validate the
diverged cases or turn momentum into a robust method. The defensible conclusion
is negative for this momentum formulation at the tested settings; retain
ordinary under-relaxation as the baseline. This is not a claim that every
possible momentum formulation or tuning is impossible.

The subsequent [beta-0.9 / low-alpha sweep](LOW-ALPHA.md), retaining the saved
main results and setting both alphaU and alphaP to 0.1 or 0.05, diverged in
all eight new configurations. Smaller alpha delayed divergence but did not
restore stability.
At [beta 0.5 with the same low alpha settings](LOW-ALPHA-BETA-0.5.md), none of
the eight new runs diverged, but every run hit the 30,000-iteration cap above
the residual tolerance and took longer than the reused vanilla baseline.
This is nonconvergence within the cap, not evidence of inevitable divergence.
At [alphaU 0.25 / alphaP 0.1 / beta 0.5](ALPHAU-0.25-ALPHAP-0.1-BETA-0.5.md),
the three higher-Reynolds runs reached outer convergence (one with an inner
warning), but required 5.37–6.27 times the saved vanilla wall times. Re 1,200
still hit the iteration cap.

Compare main (`b5811c6`, with passive inner-iteration counters) against the
implicit velocity momentum formulation at beta 0.25. This is **not** the
post-solve blending method measured in the earlier momentum reports.

## Fixed settings

- Fine mesh: 33,600 cells; plate length \(L=12\), viscosity \(\nu=0.001\).
- \(Re_L=1200,\ 50000,\ 100000,\ 250000\), changing inlet velocity only:
  approximately 0.1, 4.1666667, 8.3333333 and 20.8333333.
- AlphaU 0.7, alphaP 0.3; outerTolerance 1e-6, tolerance 1e-3,
  pTolerance 0.1, maxIter 1000; 30,000 outer-iteration cap.
- Pressure: AmgX PCG/AMG, using the existing configuration in both builds.
  Velocity: BiCGStab/Jacobi.
- The implicit method uses \(\gamma=\alpha_U(1-\beta)\) in the diagonal and
  old-field source, adds the velocity-history source and matching face-flux
  history, and retains the pressure momentum EMA. It additionally requires
  small relative field changes before declaring convergence; ordinary main
  retains its original residual-only stop.

## Measurement

One fresh-process timed run per combination, alternating method order between
Reynolds numbers, sequentially on the same RTX 4060 Laptop GPU. Both executables
first receive a small unmeasured cavity check; there is no full fine-case
warm-up. Wall time covers startup, mesh input, AMG setup/resetup, all solves
and final VTK output when successful. No parameter retuning on divergence.

Inner counts are cumulative solver-reported iterations for u, v and pressure.
Pressure counts are PCG iterations, not AMG smoother/coarse-grid/setup operations.
Iteration counts are not equal-cost units. Diverged times are time to failure
and include work in the last partially completed outer iteration.

Blasius and direct field-agreement checks are saved separately from solver
status. This fixed mesh is not a high-Reynolds accuracy or transition study.

## Results: AMG

| Re_L | Method | Wall seconds | Outer | Inner u | Inner v | Pressure PCG | Inner total | Status |
|---:|---|---:|---:|---:|---:|---:|---:|---|
| 1,200 | Main | 86.39 | 14,097 | 16,098 | 42,958 | 116,130 | 175,186 | Converged |
| 1,200 | Implicit beta 0.25 | 71.25 | 14,553 | 15,194 | 32,762 | 85,934 | 133,890 | Converged |
| 50,000 | Main | 30.65 | 3,267 | 11,753 | 17,931 | 44,471 | 74,155 | Converged |
| 50,000 | Implicit beta 0.25 | 69.95 | 3,394 | 7,931 | 10,994 | 126,751 | 145,676 | Converged with inner warnings |
| 100,000 | Main | 27.62 | 2,494 | 9,835 | 13,782 | 42,212 | 65,829 | Converged |
| 100,000 | Implicit beta 0.25 | 15.87 | 203 | 966 | 974 | 30,616 | 32,556 | Diverged |
| 250,000 | Main | 36.58 | 1,714 | 8,245 | 9,727 | 64,219 | 82,191 | Converged with inner warnings |
| 250,000 | Implicit beta 0.25 | 18.76 | 195 | 925 | 952 | 36,188 | 38,065 | Diverged |

At Re 1,200, implicit momentum used **17.5% less wall time**, despite 3.2% more
outer iterations. Total reported inner iterations fell by 23.6%, including
26.0% fewer pressure PCG iterations. These are single-run measurements, not
repeat-run medians.

At Re 50,000 it instead took **2.28 times main's wall time**, and 34 of 3,394
pressure solves missed their inner tolerance. At Re 100,000 and 250,000 it
diverged; those short times are failures, not speedups. Main reached outer
convergence at all four Reynolds numbers, but at Re 250,000, 4 of 1,714
pressure solves missed their inner tolerance.

This implementation is therefore not a robust improvement over ordinary
SIMPLE at the fixed alpha/tolerance settings.

### Accuracy checks

At Re 1,200, both methods pass the existing Blasius check (12.37% maximum
displacement-thickness discrepancy). At higher Reynolds numbers, the converged
main solutions fail the 15% threshold: 17.82%, 18.06% and 18.18% discrepancy,
respectively. The Re 50,000 implicit solution has the same printed 17.82%
discrepancy as main.

The converged implicit solutions also fail the strict absolute 1e-6 field
comparison at the selected stopping criteria:

| Re_L | Maximum velocity-component difference | Maximum mean-adjusted pressure difference |
|---:|---:|---:|
| 1,200 | 5.365e-6 | 7.5e-7 |
| 50,000 | 2.021e-5 | 6.3e-7 |

No tighter-tolerance follow-up is included in this sweep.

### Follow-up literature comparison

The [NASA/Blasius accuracy report](ACCURACY.md) additionally checks published
velocity profiles and skin friction. The available high-Reynolds solutions
agree within 0.73% in sampled Cf and 0.64% of inlet speed in sampled velocity.
It also shows that the original full-height displacement-thickness metric
includes a negative outer-flow tail that dominates its approximately 18%
discrepancy. Earlier thickness PASS/FAIL records remain unchanged; that
discrepancy is not an 18% velocity-profile error.

## Reproduction

Build instrumented main separately using the same AmgX installation and the
original main sources apart from the passive counters in `main-counters.patch`.
The implicit executable is the working-tree `./fvm`, built from tracked source
files to avoid unrelated unfinished untracked linear-solver modules.
The branch now retains both `simple_explicit.cu` and `simple_implicit.cu`,
selected with `momentumForm explicit` (default) or `momentumForm implicit`.
The current implicit sweep scripts add the selector automatically.
Archived case files and source patches are preserved from the original
single-file experiments. Add the selector when rerunning an archived implicit
case on the new build, or apply the saved implementation patch to a separate
checkout of `results-amg/implicit-base.commit` to reconstruct the old layout.
No stored measurements were rerun or re-labelled by the file split.

```sh
bash benchmarks/implicit-momentum-sweep/run.sh /path/to/instrumented-main/fvm amg
```

The script refuses to overwrite existing `results-amg/`. It records commit
identifiers and the implicit numerical-code patch alongside the raw logs,
checks and `timings.csv`.
