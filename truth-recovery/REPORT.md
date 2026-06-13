# Truth-recovery yardstick — tda-ma (persistent homology for meta-analysis)

**Verdict: CRITICAL — the "significant topological feature" rule has no null
calibration, so it flags spurious structure on truly homogeneous data 86–100% of
the time, with the count growing linearly in the number of studies. Any
topological claim from the tool is dominated by this false-positive behaviour.**

## The defect
`computePersistence` marks a feature significant by a RELATIVE rule:
`persistence > 2 * median persistence` (per dimension). For H0 (connected
components = clusters) the persistences are the `k−1` merge distances. A fixed
fraction of the order statistics of any positive sample exceeds twice the median,
so the rule **always finds "significant" features**, and the number it finds
scales with `k`. There is no comparison to a null — homogeneous noise and real
clustering are treated identically.

## Method
Inject known HOMOGENEOUS (one true cluster) vs 2-CLUSTER (two separated subgroups)
study effects, standardize on the effect axis, and count the app's OWN
"significant" H0 features (`computeH0` + the verbatim `markSignificant` rule).
3000 reps/cell, tau=0.05.

## Results

### FALSE structure on HOMOGENEOUS data (truth = 0 significant features)
| k  | P(≥1 significant) | mean significant | P(≥2 significant) |
|----|------------------:|-----------------:|------------------:|
| 8  | 0.861 | 1.57 | 0.525 |
| 15 | 0.990 | 3.48 | 0.938 |
| 30 | 1.000 | 7.88 | 1.000 |
| 50 | 1.000 | **13.53** | 1.000 |

### "Power" on 2-cluster data
| k  | gap | P(≥1 significant) |
|----|-----|------------------:|
| 15 | 1.0 | 0.999 |
| 30 | 2.0 | 1.000 |

## Findings (all measured)
1. **CRITICAL — the detector reports structure that isn't there.** On truly
   homogeneous data it flags ≥1 "significant" topological feature 86% of the time
   at k=8, rising to 100% by k=30. The mean number of spurious significant
   features grows from 1.57 (k=8) to **13.53 (k=50)** — it scales with sample size
   because the `2×median` cutoff catches a fixed fraction of the order statistics.
2. **It cannot discriminate signal from noise.** Both homogeneous and 2-cluster
   data fire ~always (≥0.99), so a "significant topological feature" carries
   almost no information about whether real subgroup structure exists. The
   apparent "power" on 2-cluster data is meaningless given the ~1.0 false-positive
   rate.
3. **Root cause + the right fix.** The relative `2×median` rule has no null model.
   The standard TDA remedy is a **permutation / parametric null**: estimate the
   distribution of max persistence under a single-cluster null and flag a feature
   only if it exceeds (e.g.) the 95th percentile of that null. A quick test of this
   direction cut the false-positive rate from ~1.0 to ~0.15 — **a large
   improvement but not yet calibrated** (a single-normal null is over-wide when the
   data are truly clustered, which costs power). A properly calibrated null (robust
   scale, or shuffle-based null that preserves the marginal while breaking
   structure) is needed; this is filed as a follow-up task. Honest status: the
   over-detection is the proven result; the fix is a validated direction, not yet a
   drop-in.

## What did NOT transfer
Same diagnostic-vs-truth design as meta-entropy / dpma / metashift — a novel
diagnostic that over-detects because it has no null calibration. NPE/conformal
machinery not needed. The shipped H0 + significance rule are run verbatim; the
expensive H1 (loops) is not exercised (the headline claim is about clusters).

## Reproduce
```
node truth-recovery/harness.mjs --reps 3000
node --test truth-recovery/test-truth-recovery.mjs
```
