# Implicit momentum: alphaU 0.25, alphaP 0.1, beta 0.5

## Protocol

- Same four Reynolds numbers: 1,200; 50,000; 100,000; 250,000.
- Same 33,600-cell fine mesh and AMG pressure solver.
- New momentum runs use alphaU 0.25, alphaP 0.1 and beta 0.5.
- Effective implicit velocity gamma is \(0.25(1-0.5)=0.125\).
- Other settings remain outerTolerance 1e-6, tolerance 1e-3,
  pTolerance 0.1, maxIter 1000 and outerIter 30,000.
- One timed fresh-process momentum run per Reynolds number, with the same
  unmeasured small cavity startup check.
- Vanilla results are reused without rerunning or modifying them:
  beta zero, alphaU 0.7, alphaP 0.3. Baseline wall times are historical,
  not new paired measurements.
- Report divergence, iteration limits and inner-solve warnings separately.
  No automatic retuning or cap increase.

Tables use the requested order: Re, method, convergence status, wall clock,
outer, total inner, velocity inner counts and pressure PCG.

## Results

No run diverged. The Re 1,200 momentum run reached the 30,000-iteration cap;
the three higher-Reynolds runs reached outer convergence, with one pressure
inner-tolerance warning at Re 250,000.

| Re | Method | Convergence status | Wall clock (s) | Outer | Total inner | Inner u | Inner v | Pressure PCG |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 1,200 | Vanilla, reused | Converged | 86.39 | 14,097 | 175,186 | 16,098 | 42,958 | 116,130 |
| 1,200 | Implicit momentum | Iteration limit | 187.19 | 30,000 | 321,503 | 30,009 | 30,023 | 261,471 |
| 50,000 | Vanilla, reused | Converged | 30.65 | 3,267 | 74,155 | 11,753 | 17,931 | 44,471 |
| 50,000 | Implicit momentum | Converged | 192.23 | 22,528 | 348,299 | 22,551 | 22,691 | 303,057 |
| 100,000 | Vanilla, reused | Converged | 27.62 | 2,494 | 65,829 | 9,835 | 13,782 | 42,212 |
| 100,000 | Implicit momentum | Converged | 168.82 | 17,255 | 315,908 | 17,643 | 17,881 | 280,384 |
| 250,000 | Vanilla, reused | Outer convergence, inner warnings | 36.58 | 1,714 | 82,191 | 8,245 | 9,727 | 64,219 |
| 250,000 | Implicit momentum | Outer convergence, inner warning | 196.44 | 12,678 | 380,944 | 15,485 | 16,928 | 348,531 |

The vanilla Re 250,000 result retains its original 4 missed pressure inner
tolerances. The new momentum result missed 1 of 12,678 pressure inner
tolerances. No other new inner-tolerance warning was reported.

The converged momentum configurations took **6.27, 6.11 and 5.37 times** the
saved vanilla wall times at Re 50,000, 100,000 and 250,000 respectively.
This comparison changes alpha values as requested, so it does not isolate the
effect of beta at matched alpha. Baselines are historical single-run timings.

At Re 1,200, the final scaled residuals were u 1.186e-3, v 1.170e-4 and
mass 1.074e-7; the u/v residuals remain above the 1e-6 stopping threshold.
The cap-limited output is not a converged solution. No convergence time beyond
the cap is extrapolated.

## Field checks

The three outer-converged momentum solutions fail the strict absolute 1e-6
field-comparison threshold against the reused vanilla output:

| Re | Maximum velocity-component difference | Maximum mean-adjusted pressure difference |
|---:|---:|---:|
| 50,000 | 4.082e-5 | 2.0e-6 |
| 100,000 | 7.197e-5 | 6.2e-6 |
| 250,000 | 1.967e-4 | 6.5e-5 |

Their printed full-height displacement-thickness discrepancies remain 17.82%,
18.06% and 18.18%, respectively, matching the saved baseline to printed
precision. As explained in [the literature comparison](ACCURACY.md), that
metric is outer-flow-sensitive and must not be equated to an 18% profile error.
No tighter-tolerance or new NASA-profile check was added for this configuration.

The baseline CSV passed its checksum verification unchanged.

## Reproduction

```sh
bash benchmarks/implicit-momentum-sweep/run_low_alpha.sh 0.5 0.25 0.1
```

Results are stored separately in `results-amg-beta-0.5-alphaU-0.25-alphaP-0.1/`.
The original baseline CSV is checksum-verified unchanged.
