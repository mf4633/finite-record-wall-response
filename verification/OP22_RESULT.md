# OP-22 result: support floors implied by wall-shear moments
Rule: OP22_SUPPORT_FLOOR_RULE.md, sha256 6100184160184199489291318ee84d4f3ab59092d1227e971cd3be6301c61a2e, hashed 2026-12-23 09:46 −05:00. Code and output: OP21_files/code/op22.py and OP21_files/output/op22_results.json.

## Method change, disclosed
- **What failed:** the grid LP feasibility test named in the rule was numerically ill-conditioned for I6 with the free side at ±50. Z⁶ reaches about 10⁷, so the scaled right-hand sides fell below solver tolerance and every I6 case returned infeasible (NaN). I4 ran normally.
- **Replacement:** the exact truncated Hausdorff moment test (Krein–Nudelman): the Hankel matrix [m_{i+j}] and the localizing matrix for [a, b] must both be positive semidefinite. This answers the same question without a grid.
- **Validation:** on 60 (snapshot, order, interval) cases where the LP is well conditioned, the Hankel test and the LP agree 60/60. The I4 floors are identical under both methods.
- **Kept:** the LP version as op22_v1_lp_illconditioned.py.
- **What was seen before the switch:** the I4 floors and the NaN I6 values only.

## Floors (Z in σ units about the mean; X in τ0 units)

| t | I4 K_hi | I4 K_lo | I6 K_hi | I6 K_lo | I6 X_hi floor | I6 X_lo floor | m6^¼ (two-sided) |
|---|---|---|---|---|---|---|---|
| 8.51 | 1.58 | 0.68 | 3.15 | 1.12 | 1.93 | 0.19 | 2.79 |
| 16.15 | 1.54 | 0.69 | 3.09 | 1.25 | 1.67 | 0.03 | 2.88 |
| 31.03 | 1.47 | 0.73 | 2.97 | 1.53 | 1.19 | −0.23 | 2.99 |
| 57.20 | 1.18 | 0.93 | 2.43 | 2.80 | 0.62 | −0.71 | 3.38 |
| 65.46 | 1.10 | 1.01 | 2.28 | 3.15 | 0.52 | −0.84 | 3.49 |

## Claims
- **Q1 (K_hi_min ≥ 4): FAILED.** The I6 upper floor is only 2.3–3.2σ.
- **Q2 (non-decreasing in time): FAILED.** The upper floor falls from 3.15 to 2.28. As skewness vanishes, the required excursion moves to the lower side: K_lo rises from 1.1 to 3.2.
- **Q3 (X_hi_floor ≥ 1.0 τ0): FAILED.** Held for t ≤ 31 (1.19–1.93); failed after reversal (0.62 and 0.52).
- **Q4 (65.46 X_lo_floor ≤ −0.5 τ0): HELD** (−0.84). The moments force reversed streamwise stress of at least 0.84 τ0 somewhere in the support. That is caveated: P1 failed at this snapshot.

## Reading
- Moment floors are weak: about 3σ. OP-21's declared caps (12σ main, 20σ sensitivity) are 4–6× above the floor. So the moments cannot discriminate among plausible caps, and they cannot replace a physically argued cap.
- This supports OP-20b and OP-21 P3: the cap is a binding external input.
- After reversal the moments are close to symmetric, and the larger forced excursion is reversed (negative) stress.
