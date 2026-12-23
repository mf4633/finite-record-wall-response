# OP-24 rule: is the wall-stress tail NBUE? (cap-free shape constraint; written and hashed before op24 code exists)
2026-12-23. Responds to round-4 review §3. Flow-only records; no erosion data (firewall).

## Why
OP-23 certified a cap-free bound. If the excess Y = X − u | X > u is NBUE, meaning its mean residual life e(u + t) ≤ e(u) for all t ≥ 0, then:
- E[e^{ΘY}] ≤ 1/(1 − Θm) when Θm < 1;
- E f(u + Y) ≤ E f(u + Exp(m)) for any convex f.

No cap is needed. Adding a non-increasing excess density (`mono_ihr`) gives the lower bound h(2m). The question is whether wall-stress records are consistent with NBUE.

## Records (X = component-0 wall shear divided by its pooled mean; per-station means for the TBL, as in OP-17/18)
| Set | Source | Blocks for resampling | Variants |
|---|---|---|---|
| A | channel Re_τ ≈ 1000 snapshots (`dns_wallshear/channel`, 16 files) | 16 files | raw |
| B | channel Re_τ ≈ 5200 snapshots (`channel5200`, 22 files) | 22 files | raw |
| C | channel time series (`ts_channel`, both walls) | 50 blocks as OP-10 | relaxation T⁺ ∈ {0, 10, 50} (OP-10 `relax`, its DTP, burn-in 5T) |
| D | TBL stations (`tbl_full`) | 24 blocks as OP-17 | T⁺ ∈ {0, 10, 50} (OP-17 `relax`, DTP) |
| E1 | channel 1000 patches (48 files) | 48 files | box footprint ℓ⁺ ∈ {0, 50, 200} (OP-4 `box`, `nodes`, DXP/DZP) |
| E2 | channel 5200 patches (36 files) | 36 files | ℓ⁺ ∈ {0, 50, 200} (OP-4b spacings) |

This gives 14 record variants × 3 thresholds q ∈ {0.9, 0.99, 0.999} = **42 cases**.

## Statistic
For each case:
- u = q-quantile of X; m = e(u).
- r(t) = e(u + t)/e(u), on 40 equally spaced t ∈ [0, t_max], where t_max is the largest t that leaves ≥ 50 exceedances above u + t.
- NBUE requires r(t) ≤ 1.

**Uncertainty:** 1,000 block-bootstrap resamples, seed 24.
- u is recomputed inside every resample at the same q (review §5); t keeps the same absolute offsets.
- Resamples are evaluated from per-block histograms of 50,000 bins spanning the pooled range, so u is located to one bin width (≤ 2e-4 in X). This is stated, not hidden.
- A grid point is skipped in a resample if fewer than 20 exceedances remain; a case needs ≥ 900 valid resamples at a grid point for that point to count.

**NBUE is REJECTED for a case** if, at any counted t, the bootstrap 5th percentile of r(t) exceeds 1. This is one-sided and pointwise; the multiple t points make it liberal toward rejection, which is the conservative direction for a safety claim.

## Claims
- **H1:** NBUE is not rejected in any of the 42 cases.
  - If it is rejected in some cases, report which.
  - The cap-free route is then not supported for those records, thresholds and filters.
- **H2:** filtering lightens the tail. For C, D, E1 and E2, at each q, the point estimate r_max = max_t r(t) is non-increasing from the raw variant to the most-filtered one (raw ≥ middle ≥ most filtered).
  - It holds if this ordering holds in ≥ 10 of the 12 (set, q) groups.
- **H3:** usefulness and coverage, for cases where NBUE is not rejected.
  - Fit on the first half of the blocks (u, m) and test on the second half, for Θ ∈ {0.5, 1, 2} with Θm < 1.
  - The mono_ihr interval [h(2m), 1/(1 − Θm)] should contain the test half's empirical conditional E[e^{ΘY}] at the training u.
  - H3 holds if coverage is ≥ 90% of eligible (case, Θ) pairs.
  - Also reported: the share that is both covered and narrow (U/L ≤ 2), per review §5.

## Interpretation fixed in advance
- NBUE is only testable inside the record. Not rejecting it doesn't establish it beyond the record's maximum, and this must be stated with any result.
- Cases share simulations, overlap across thresholds, and are nested across filters, so they are not independent. Counts are descriptive.
- A rejection at q = 0.9 alone (the body) while q ≥ 0.99 passes would mean the threshold must sit in the tail for the cap-free route to apply. That is a usable result, not a failure of the method.

## Outputs
`op24_shape.py`, `op24_results.json`, `OP24_RESULT.md`. Failures are kept. Code bugs found after the run go in dated amendments, with the original output retained.
