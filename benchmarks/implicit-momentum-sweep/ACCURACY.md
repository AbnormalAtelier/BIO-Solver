# Literature comparison: Blasius laminar flat plate

## Reference

The comparison uses NASA's NPARC laminar flat-plate validation archive, which
uses the classical Blasius solution and cites F. M. White, *Viscous Fluid Flow*
(1974). NASA's example is at approximately \(Re_L=200000\), with an upstream
slip region followed by a no-slip plate. It is a suitable similarity reference,
not an identical computational domain or boundary-condition configuration.

- [NASA validation case](https://www.grc.nasa.gov/www/wind/valid/fplam/fplam.html)
- [Published similarity table](https://www.grc.nasa.gov/www/wind/valid/fplam/fplam.blasius)
- [NASA profile postprocessor and similarity convention](https://www.grc.nasa.gov/www/wind/valid/fplam/fplam01/fppost1.f)
- [NASA skin-friction calculation](https://www.grc.nasa.gov/www/wind/valid/fplam/fplam01/fppost2.f)

NASA uses
\[
\eta_N=y\sqrt{\frac{U_\infty}{2\nu x}},\qquad
\frac{u}{U_\infty}=f'(\eta_N),\qquad
C_f=\frac{0.664}{\sqrt{Re_x}},\qquad Re_x=\frac{U_\infty x}{\nu}.
\]
The conventional displacement-thickness reference is
\[
\delta^*=1.7208\sqrt{\frac{\nu x}{U_\infty}}.
\]
The factor of two in NASA's similarity coordinate is explicitly accounted for;
its table must not be used with the other common convention
\(\eta=y\sqrt{U_\infty/(\nu x)}\) without rescaling.

## Method

Postprocess the six converged solution files from the implicit-momentum AMG
sweep; the two diverged cases have no valid solution to assess. No solver
reruns or accuracy-threshold changes were made.

- Sample at \(x=3,6,10\), linearly interpolating between the surrounding
  streamwise cell-centre columns to avoid evaluating a nominal x against a
  different cell-centre location.
- Compare streamwise velocity profiles at the 31 NASA table points with
  \(0\leq\eta_N\leq4\), interpolating between wall-normal cell centres and the
  no-slip wall. This range is inside the domain for all selected stations.
- Profile error is absolute velocity difference divided by inlet speed, not
  relative error divided by local velocity (which vanishes at the wall).
- Estimate wall shear from the first-cell velocity and its wall distance,
  using the same one-sided gradient definition as NASA's postprocessor and
  the existing project checker.
- Report the maximum over the sampled stations (and profile sample points).
  These are not whole-plate or grid-convergence error bounds.
- Retain the original full-height displacement-deficit calculation, normalized
  by the top-cell velocity. Also save a split at \(\eta_N=4\) as a diagnostic
  of contributions outside the boundary layer; this is not a replacement
  validation criterion.
- Check table transcription/scaling by Simpson integration of the published
  profile: the displacement coefficient is 1.72078489, agreeing with 1.7208.

The new C99 checker leaves `tests/simple/check.py` and all earlier PASS/FAIL
records unchanged. Small differences from the earlier printed thickness/Cf
values are expected because the original checker selected the cell column
containing nominal x without streamwise interpolation.

## Results

| Re_L | Method | Max relative Cf error | Max profile error / U_inf | Max original full-height thickness error |
|---:|---|---:|---:|---:|
| 1,200 | Main | 3.879% | 4.194% | 12.439% |
| 1,200 | Implicit beta 0.25 | 3.883% | 4.194% | 12.440% |
| 50,000 | Main | 0.719% | 0.638% | 17.890% |
| 50,000 | Implicit beta 0.25 | 0.721% | 0.638% | 17.890% |
| 100,000 | Main | 0.660% | 0.395% | 18.126% |
| 100,000 | Implicit beta 0.25 | — | — | Diverged |
| 250,000 | Main | 0.590% | 0.443% | 18.245% |
| 250,000 | Implicit beta 0.25 | — | — | Diverged |

The implicit Re 50,000 result and main Re 250,000 result have pressure
inner-tolerance warnings, as documented in the sweep report. Comparing their
output to a reference does not remove those warnings.

**Interpretation:** available high-Reynolds converged solutions agree with
published Blasius wall friction within 0.73% and sampled velocity profiles
within 0.64% of inlet speed in streamwise velocity. At Re 1,200 the largest discrepancies are about
3.9% in wall friction and 4.2% in velocity, at the upstream sampled station.
There \(Re_x=300\), so the asymptotic zero-pressure-gradient boundary-layer
model is a less exact match to the finite-domain, full Navier–Stokes case.
This explains a possible source of differences; it does not establish their
cause or eliminate numerical error.

Momentum does not materially improve these accuracy metrics; the two
converged momentum solutions closely match main. The higher-Reynolds momentum
cases cannot be validated because they diverged.

## Why the thickness check reports approximately 18% error

The original metric integrates
\[
\int_0^{H}\left(1-\frac{u(y)}{u_{\mathrm{top}}}\right)\,dy
\]
over the entire height \(H=2\). Blasius assumes a uniform outer velocity and
zero streamwise pressure gradient. In these finite-domain solutions, the
outer velocity is not exactly equal to its top-cell value. Small velocity
excesses over a large outer region produce a negative integral contribution
that is large relative to a thin boundary layer.

For main at Re 250,000 and \(x=3\):

| Quantity | Value |
|---|---:|
| Blasius displacement thickness | 0.0206496 |
| Original integral up to \(\eta_N=4\) | 0.0206892 |
| Remaining outer-region contribution | -0.00380710 |
| Original integral over full height | 0.0168821 |

Thus the near-boundary-layer part is close to the Blasius value, while the
outer-region contribution drives the full-height result 18.25% low.
At Re 50,000 and \(x=3\), the corresponding values are 0.0461739 (reference),
0.0456753 (inner part), -0.00776173 (outer contribution), and 0.0379136 (full).
The same mechanism appears in both methods.

This is a **diagnostic of edge-velocity/outer-domain sensitivity**, not grounds
to retroactively declare the original thickness test passed. The original
approximately 18% discrepancy is real for its defined metric, but is not an
18% velocity-profile error. A consistent boundary-layer-edge definition,
pressure-gradient assessment and domain/grid refinement are needed before
using that metric alone as a physical-accuracy verdict. The saved local-edge
cutoff integral is exploratory and is not used to claim validation.

## Limits and next checks

These accuracy checks do not change the overall negative outcome of momentum
relaxation: no accuracy gain, inconsistent performance and loss of robustness.
Ordinary under-relaxation remains the appropriate baseline for further work.

Good sampled Cf/profile agreement is useful literature evidence, not complete
validation: check mesh refinement, farfield/upstream-domain extent and outer
pressure gradients, and tighten convergence especially for warning cases.
This is a laminar similarity comparison, not an experimental transition
prediction. No whole-plate drag or transition accuracy is established here.

## Reproduction

```sh
TMPDIR=/tmp/opencode bash benchmarks/implicit-momentum-sweep/check_literature.sh
```

Reference data: `nasa-blasius.dat`. Raw station metrics and summaries:
`literature/stations.csv` and `literature/summary.csv`.
