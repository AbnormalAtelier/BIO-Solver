# Implicit momentum, beta 0.9 and low alpha

## Settings

Keep the saved vanilla SIMPLE results from `results-amg/timings.csv` unchanged
and run only these new momentum configurations:

- \(Re_L=1200,\ 50000,\ 100000,\ 250000\), same 33,600-cell fine mesh.
- Beta 0.9; alphaU and alphaP **both** 0.1, or **both** 0.05.
- AMG pressure solver, velocity BiCGStab/Jacobi.
- Other settings unchanged: outerTolerance 1e-6, tolerance 1e-3, pTolerance 0.1,
  maxIter 1000 and a 30,000 outer-iteration cap.
- The implicit velocity diagonal uses
  \(\gamma=\alpha_U(1-\beta)\): 0.01 or 0.005, respectively. Pressure retains
  its momentum EMA and full velocity/flux pressure projections.

The reused main baseline has beta zero, alphaU 0.7 and alphaP 0.3. Thus this
compares each requested configuration against the existing baseline; it is
not an isolated beta-only comparison at matched alpha.

## Protocol

One new timed fresh-process run per momentum configuration, sequentially,
alternating alpha order between Reynolds numbers. A small unmeasured cavity
startup check uses the known stable beta-0.25 configuration. Wall times include
process/AMG startup, mesh input, solving and final output when successful.
No retuning or automatic cap increases. Iteration-limit runs are not converged
solutions; diverged times are time to failure.

Main wall times are reused historical measurements, not newly paired timings.
The output CSV marks each row `reused_baseline` or `new_run`. A checksum verifies
that the original baseline CSV is unchanged. Inner counts have the same meaning
as in the earlier AMG sweep: returned BiCGStab iterations for u/v and PCG
iterations for pressure, excluding AMG smoothing/setup operations.

## Results

**All eight new momentum runs diverged.** None reached convergence or the
30,000-iteration cap. No valid momentum solution was written, so there is no
new accuracy result to compare against literature.

| Re_L | Method | Wall seconds | Outer | Inner u | Inner v | Pressure PCG | Inner total | Status |
|---:|---|---:|---:|---:|---:|---:|---:|---|
| 1,200 | Main, reused | 86.39 | 14,097 | 16,098 | 42,958 | 116,130 | 175,186 | Converged |
| 1,200 | Beta 0.9, both alpha 0.1 | 16.41 | 222 | 228 | 223 | 31,644 | 32,095 | Diverged |
| 1,200 | Beta 0.9, both alpha 0.05 | 7.77 | 378 | 384 | 389 | 13,367 | 14,140 | Diverged |
| 50,000 | Main, reused | 30.65 | 3,267 | 11,753 | 17,931 | 44,471 | 74,155 | Converged |
| 50,000 | Beta 0.9, both alpha 0.1 | 11.75 | 149 | 164 | 164 | 22,388 | 22,716 | Diverged |
| 50,000 | Beta 0.9, both alpha 0.05 | 12.57 | 279 | 295 | 291 | 23,558 | 24,144 | Diverged |
| 100,000 | Main, reused | 27.62 | 2,494 | 9,835 | 13,782 | 42,212 | 65,829 | Converged |
| 100,000 | Beta 0.9, both alpha 0.1 | 6.64 | 131 | 132 | 132 | 12,138 | 12,402 | Diverged |
| 100,000 | Beta 0.9, both alpha 0.05 | 3.30 | 277 | 280 | 277 | 4,780 | 5,337 | Diverged |
| 250,000 | Main, reused | 36.58 | 1,714 | 8,245 | 9,727 | 64,219 | 82,191 | Converged with inner warnings |
| 250,000 | Beta 0.9, both alpha 0.1 | 5.86 | 137 | 140 | 139 | 10,566 | 10,845 | Diverged |
| 250,000 | Beta 0.9, both alpha 0.05 | 5.99 | 218 | 221 | 217 | 10,450 | 10,888 | Diverged |

Momentum wall times are **time to failure**, not speedups. Counts include work
in the final partially completed outer iteration. The reused Re 250,000 main
row retains its original warning: 4 pressure solves missed the inner tolerance.

Reducing both alpha values from 0.1 to 0.05 delayed divergence in each Reynolds
case, but did not stabilize beta 0.9. This setting does not rescue the implicit
momentum method on the tested fine-mesh cases. The original baseline CSV passed
its checksum check unchanged.

## Reproduction

```sh
bash benchmarks/implicit-momentum-sweep/run_low_alpha.sh
```

The script refuses to overwrite `results-amg-beta-0.9-low-alpha/`.
