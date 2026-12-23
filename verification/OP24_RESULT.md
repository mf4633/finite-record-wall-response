# OP-24 result: NBUE (cap-free) tail shape. H1 FAILED, H2 FAILED, H3 FAILED; one clear positive finding
Rule: OP24_SHAPE_CONSTRAINED_RULE.md (sha f503e1bd..., hashed before code). Code: op24_shape.py. Output: op24_shape.out, op24_results.json.
Single run, no amendments.

## H1, NBUE not rejected in all 42 cases: FAILED (6 rejected)
Rejected (bootstrap 5th percentile of e(u+t)/e(u) > 1):
- channel Re_τ 1000 snapshots, q = 0.99;
- channel 5200 snapshots, q = 0.9 and 0.99;
- channel 1000 time series (raw), q = 0.9 and 0.99;
- TBL (raw), q = 0.99.

The raw q = 0.999 cases were not rejected, but only for lack of power: every raw point record has a rising mean residual life there too (r_max 1.03, 1.16, 1.46, 1.20).

**Reading:** the instantaneous point wall shear has a mean residual life that grows with level, so its tail is heavier than exponential, in both channel and boundary layer, at both Re_τ. That fits the lognormal and stretched tails reported by Srinivas et al. **The cap-free NBUE bound does not apply to raw instantaneous wall stress.** As fixed in the rule, not rejecting a case would not have established NBUE beyond the record.

## The positive finding: a response lag restores NBUE
With first-order relaxation T⁺ = 10 or 50 (OP-10 filter), all 12 temporal cases are consistent with NBUE. The mean residual life falls steeply: r at the end of the observed range is 0.15–0.81.

| Record | q | r_max raw | T⁺ = 10 | T⁺ = 50 |
|---|---|---|---|---|
| channel ts | 0.9 / 0.99 / 0.999 | 1.66 / 1.66 / 1.46 | 1.00 / 1.02 / 1.00 | 1.00 / 1.02 / 1.00 |
| TBL | 0.9 / 0.99 / 0.999 | 1.33 / 1.34 / 1.20 | 1.00 / 1.08 / 1.08 | 1.00 / 1.00 / 1.00 |

So a boundary response that integrates load over ≥ 10 viscous times sees a stress whose tail, within the record, satisfies the shape constraint that gives finite cap-free bounds. This extends OP-10/OP-17 (lag lightens the tail) from a tail-scale diagnostic to the exact property the bound needs.

**Caution:**
- The filter level is an assumption about the material, not something the flow supplies.
- NBUE beyond the record remains untested.

## H2, every filter lightens the tail monotonically: FAILED (6 of 12 groups; needed 10)
- Temporal relaxation ordered 6 of 6.
- Spatial box footprints (ℓ⁺ = 50, 200) ordered 0 of 6: r_max went up at ℓ⁺ = 50 in four groups.

Spatial averaging over a patch does not act like a time lag on the tail shape.

**Unexplained:** the raw patch set at Re_τ 1000 (E1) shows r_max ≈ 1.0–1.02, while the raw full-plane snapshots at the same Re (A) show 1.09–1.12, with an identical point count of 393,216. The two sets come from different sampling (patch versus plane files). Not resolved.

## H3, cap-free interval covers a held-out half in ≥ 90%: FAILED (19 of 102 = 19%)
- 51 test values fell below L and 32 above U.
- Every covered case was also narrow (U/L ≤ 2).

The failures come from the training half's m differing from the test half's (half-to-half sampling), not from tail shape. A point bound with no sampling channel cannot predict another sample; OP-20 found the same. The NBUE route therefore needs the sampling channel as much as the capped route does.

## What this changes
1. The round-4 cap-free route is **valid mathematics (OP-23) but does not apply to raw wall stress.** It applies, within the record, to stress seen through a response lag of T⁺ ≥ 10.
2. The question "what replaces the cap" becomes "what is the response time of the boundary". That is a material property, so it cannot be settled from flow data alone, and it is a first-principles question.
3. Any engineering use must carry the sampling channel; H3 shows that without it the bound misses most held-out samples.

## Limits
- Cases are not independent: shared simulations, nested thresholds and filters.
- Histogram-based bootstrap (u to one bin width, ≤ 2e-4).
- The 5th-percentile pointwise test over 40 points.
- No outer-amplitude conditioning (review §4 suggestion), which is not done.

**Addendum (2026-12-23, round 5):** "A response lag restores NBUE" is WITHDRAWN. Filtering cannot remove a divergent exponential moment, and this test misses a filtered lognormal load in 68 % (T+ = 10) and 93 % (T+ = 50) of synthetic records (OP-31). Scores above unchanged.
