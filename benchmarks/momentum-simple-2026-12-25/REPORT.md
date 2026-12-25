# SIMPLE momentum relaxation: coarse flat plate

**Final experiment assessment: failed as a reliable SIMPLE improvement.**
The broader sweeps and implicit follow-up showed inconsistent speed, divergence
where main converged, and no demonstrated accuracy advantage. Ordinary
under-relaxation remains the baseline. The [implicit follow-up](../implicit-momentum-sweep/README.md)
and [literature/validation assessment](../implicit-momentum-sweep/ACCURACY.md)
explain why isolated speedups and good sampled profiles do not rescue the method.

For the four-Reynolds-number fine-mesh sweep, including measured inner
iteration counts, see [SWEEP.md](SWEEP.md).
For the repeat with AMG-preconditioned pressure solves, see [AMG-SWEEP.md](AMG-SWEEP.md).

Implemented optional `momentumBeta` for the velocity predictor and pressure
update. Default 0 preserves ordinary SIMPLE. History starts at zero and stores
the already-relaxed step, so alpha is not applied twice. Velocity and face-flux
pressure corrections remain full-strength.

## Results

8,400 cells, RTX 4060 Laptop GPU. Original coarse-plate physics and mesh,
`alphaU 0.7`, `alphaP 0.3`, `outerTolerance 1e-6`, `tolerance 1e-3`,
default `pTolerance 0.1`, CG/Jacobi pressure solver.
Iteration cap increased to 20,000 for every configuration.

One unmeasured baseline warm-up, then three sequential fresh-process runs per
configuration, rotating their order. Time is wall-clock seconds from process
launch through mesh input, solution and VTK output. No concurrent GPU tests.

| momentumBeta | Iterations | Median seconds | Min–max seconds | Outcome |
|---|---:|---:|---:|---|
| 0 | 3,657 | 12.42 | 12.26–12.43 | Converged |
| 0.5 | 3,715 | 10.03 | 10.02–10.03 | Converged |
| 0.9 | 189 until divergence | 1.06 | 1.05–1.06 | Failed; not a speedup |

At beta 0.5, elapsed time fell **19.2%** (1.24 times baseline speed), despite
1.6% more outer iterations. This is a measured total-time improvement, not a
reduction in outer iterations. Timings do not separately attribute inner-solve
costs.

Both converged configurations passed the existing Blasius check: maximum
relative displacement-thickness discrepancy 10.60%, with the same printed
thickness and skin-friction values at x = 3, 6 and 10. The maximum velocity
component difference against baseline was \(7.727\times10^{-7}\); maximum
mean-adjusted pressure difference was \(7.8\times10^{-8}\). Beta 0.9 diverged
at iteration 189 in every repeat; the divergence guard stopped it without
writing a solution.

All SIMPLE regression tests passed, including the long plate check, cavity
mesh-order check, beta-zero identity, beta-0.5 fixed-point comparison, C99
recurrence unit test and invalid-beta rejection.

## Reproduction and build caveat

Add `momentumBeta 0.5` to a SIMPLE case. To repeat the measurements using the
built executable:

```sh
bash benchmarks/momentum-simple-2026-12-25/run.sh 3
bash tests/simple/run.sh --no-build --long
```

Raw times are in `timings.csv`; per-run logs and accuracy checks are in `results/`.

The initial `./build.sh` compiled the sources but failed linking because
pre-existing untracked `bicgstab.cu`, `cg.cu`, and `preconditioner.cu` duplicate
functions in the original `linear.cu` and reference unfinished shared symbols.
Those files were left untouched. The executable used for all measurements and
regressions was linked from the build objects excluding those three modules,
using the original `linear.cu`. After introducing the shared momentum-step
header, `simple.cu` was recompiled and the same object selection relinked before
the final three-repeat benchmark and regression suite.

## Direct main-branch comparison method

`main` points to commit `b5811c6`. A pristine `git archive main` was extracted
under `/tmp/opencode/fvm-main-comparison` and built there using its own
`build.sh`, with `AMGX_DIR` pointing at this workspace's AmgX installation to
match the current executable's build configuration. No branch switch or
working-tree reset was used.

`compare-main.sh` compares that executable with the current executable at beta
0 and beta 0.5. All three receive the same coarse-plate case, mesh and solver
tolerances. Each has one unmeasured warm-up followed by three measured runs in
rotating order. Raw timings, convergence logs and accuracy checks are saved in
`main-comparison/`.

| Version | Iterations | Median seconds | Min–max seconds |
|---|---:|---:|---:|
| Pristine main, ordinary under-relaxation | 3,657 | 12.46 | 12.40–12.49 |
| Current, momentumBeta 0 | 3,657 | 12.47 | 12.45–12.47 |
| Current, momentumBeta 0.5 | 3,715 | 10.06 | 10.05–10.06 |

Momentum beta 0.5 used **19.3% less time than pristine main** (1.24 times the
speed). The beta-zero path is within 0.1% of main's median time. All nine
measured runs converged without warnings and passed Blasius checks; the
momentum solution differs from main by at most \(7.727\times10^{-7}\) in a
velocity component and \(7.8\times10^{-8}\) in mean-adjusted pressure.

```sh
bash benchmarks/momentum-simple-2026-12-25/compare-main.sh \
    /tmp/opencode/fvm-main-comparison/fvm
```

## Fine-mesh comparison method

`compare-fine.sh` compares pristine main against momentum beta 0.5 on the
33,600-cell `flat_plate_fine` mesh. Both use `alphaU 0.7`, `alphaP 0.3`,
`outerTolerance 1e-6`, `tolerance 1e-3`, `pTolerance 0.1` and `maxIter 1000`.
The original 5,000 outer-iteration cap is insufficient on this mesh, so both
are allowed 30,000 iterations. There is one unmeasured warm-up per executable
and three measured runs each, alternating order. Checks and timing conventions
match the coarse comparison; artifacts go to `fine-comparison/`.

| Version | Iterations | Median seconds | Min–max seconds |
|---|---:|---:|---:|
| Pristine main | 14,105 | 99.24 | 99.24–99.28 |
| Momentum beta 0.5 | 14,517 | 100.64 | 100.57–100.73 |

On the fine mesh beta 0.5 is **1.4% slower**, with 2.9% more outer iterations.
The coarse-mesh speedup does not carry over to this mesh.

Both solvers converged without warnings in all measured runs and passed the
Blasius check, with maximum relative displacement-thickness discrepancy 12.37%.
However, momentum **failed the strict absolute 1e-6 same-solution check**:
maximum velocity-component difference from main was \(4.902\times10^{-6}\)
(0.004902% of inlet speed), and maximum mean-adjusted pressure difference was
\(6.8\times10^{-7}\). The status 1 entries in `fine-comparison/timings.csv`
reflect this comparison failure, not solver divergence or failure to converge.
Equal scaled residual thresholds do not guarantee this absolute field agreement;
no tighter-tolerance follow-up was included in these measurements.

```sh
bash benchmarks/momentum-simple-2026-12-25/compare-fine.sh \
    /tmp/opencode/fvm-main-comparison/fvm
```

### Fine mesh, beta 0.7

Repeated the same fine-mesh protocol with beta 0.7; alpha values, tolerances
and iteration limits were unchanged.

| Version | Iterations | Median seconds | Min–max seconds | Outcome |
|---|---:|---:|---:|---|
| Pristine main | 14,105 | 99.31 | 99.26–99.32 | Converged |
| Momentum beta 0.7 | 329 until divergence | 2.27 | 2.26–2.27 | Failed |

Beta 0.7 diverged at iteration 329 in the warm-up and all three measured runs.
The scaled momentum residuals reached \(9.295\times10^6\) and
\(4.353\times10^7\), above the \(10^6\) divergence threshold. No result was
written. Its short time is time to failure, not a speedup. Main converged in
all three repeats. Artifacts are in `fine-comparison-beta-0.7/`.

```sh
bash benchmarks/momentum-simple-2026-12-25/compare-fine.sh \
    /tmp/opencode/fvm-main-comparison/fvm 0.7
```

### Fine mesh, beta 0.25

Repeated the same fine-mesh protocol with beta 0.25 and otherwise unchanged
settings.

| Version | Iterations | Median seconds | Min–max seconds |
|---|---:|---:|---:|
| Pristine main | 14,105 | 98.90 | 98.88–98.91 |
| Momentum beta 0.25 | 14,403 | 101.98 | 101.96–102.07 |

Beta 0.25 is **3.1% slower** than its paired main baseline, with 2.1% more
outer iterations. All runs converged without warnings and momentum passed
the Blasius check (12.37% maximum displacement-thickness discrepancy).
The strict absolute 1e-6 same-solution comparison failed: maximum velocity
component difference was \(3.679\times10^{-6}\), and maximum mean-adjusted
pressure difference was \(5.1\times10^{-7}\). Status 1 in the timing CSV
indicates this field-comparison failure, not solver divergence.
Artifacts are in `fine-comparison-beta-0.25/`.

```sh
bash benchmarks/momentum-simple-2026-12-25/compare-fine.sh \
    /tmp/opencode/fvm-main-comparison/fvm 0.25
```

### Fine mesh, doubled inlet velocity

Inlet velocity increased from 0.1 to 0.2, with viscosity 0.001 unchanged:
\(Re_L=2400\). Both executables retain alphaU 0.7, alphaP 0.3, the original
solver tolerances and a 30,000-iteration cap. The same warm-up and three-repeat
alternating-order protocol was used. The Blasius checker now accepts `--u0`
and `--nu`; the reference calculation used `--u0 0.2` for these runs.

| Version | Iterations | Median seconds | Min–max seconds |
|---|---:|---:|---:|
| Pristine main | 9,897 | 77.39 | 77.37–77.40 |
| Momentum beta 0.5 | 10,125 | 50.58 | 50.53–50.61 |

At doubled inlet velocity, momentum beta 0.5 uses **34.6% less elapsed time**
(1.53 times main's speed), despite 2.3% more outer iterations. These are total
times; inner-solver costs were not separately profiled.

All measured runs converged without warnings. Both passed the velocity-adjusted
Blasius check, with maximum displacement-thickness discrepancy 14.18%.
Momentum failed the strict absolute 1e-6 same-solution comparison: maximum
velocity-component difference was \(3.090\times10^{-6}\), and maximum
mean-adjusted pressure difference was \(6.3\times10^{-7}\).
The status 1 entries reflect this comparison failure, not solver failure.
Artifacts are in `fine-comparison-u-0.2/`.

```sh
bash benchmarks/momentum-simple-2026-12-25/compare-fine.sh \
    /tmp/opencode/fvm-main-comparison/fvm 0.5 0.2
```
