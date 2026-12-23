# OP-30 to OP-33: response to the round-5 review (2026-12-23)
Rules for OP-31 to OP-33 were hashed before their code (OP31_33_RULES.sha256); code hashes in OP30_33_CODE.sha256. OP-30 is a deterministic acceptance suite, not a scored claim. All data synthetic except OP-32 (public NASA/TMR moments).

## OP-30: implementation (op30_acceptance.out, 23 of 23 passed)
- Both counterexamples of review section 6 are real. v2's power kernel lost up to 9e-10 relative when the excess scale is 1e-7 to 9e-5 of (u - kappa), for every exponent tested, so v2 could exclude the exact value. Screen v4 accepted a negative delta and called an inverted interval "BOUNDED WITHIN TOLERANCE".
- robust_bounds_v3 (log1p/expm1 kernel, input checks, tight moment clamping) and screen v5 (invalid input refused; no verdict unless 0 < LO <= HI < inf; unassessed channels named in the verdict). Kernel checked against 60-digit values on 20,000 cases (worst 1.1e-14). OP-23 T1-T9 pass on v3.
- Scale of the effect on earlier results: v5 equals v4 to 1e-9 on an ordinary record; mean excesses in our runs are of order 0.1-1, far outside the affected range. Earlier runs were not redone.
- Wording: "numerically verified on benchmark cases", not "certified".

## OP-31: can the OP-24 test see a non-NBUE law? K1, K2, K3 all FAILED
Re-implementation reproduces OP-24 on its real channel series (r_max to 1e-9, all 9 decisions). 60 records per row; share rejected at one or more thresholds:
| Law | NBUE in truth | raw | T+ = 10 | T+ = 50 |
|---|---|---|---|---|
| Exponential | yes (raw) | 27 % | 8 % | 7 % |
| Gamma, shape 4 | yes (raw) | 12 % | 5 % | 0 % |
| Lognormal | **no, raw and filtered** | 68 % | 32 % | **7 %** |
| Weibull, shape 0.7 | **no, raw and filtered** | 100 % | 100 % | 83 % |
- A lognormal load, which is not NBUE after any such filter, passes the test 93 % of the time at T+ = 50. So "12 of 12 filtered cases not rejected" is weak evidence for NBUE. **"A response lag restores NBUE" is withdrawn.**
- The test also rejects true exponential records 27 % of the time, so single raw rejections are weak too. (Six of the 30 raw or footprint cases were rejected, all raw.)
- Limits: 60 records per law (standard error up to 6 points); Gaussian-copula AR(1) inputs.

## OP-32: which end of the support matters? V1, V2 HELD
- The reviewer's ratios are reproduced by the grid-free SDP: 167 / 182 / 264 (his 166 / 181 / 256) and 140 / 265 / 1,496 (his 140 / 264 / 1,495).
- The positive end dominates in 7 of 13 sensitive cells, the negative end in 6. In the 4 cells where the lower bound falls to zero, the negative end does it. **Neither directional claim holds in general.**
- What survives: two-sided widening moves the upper bound by at most x1.22; the lower bound falls by up to a factor of 14 in the other cells and to zero in those four. The upper bound is well determined; the lower bound is not.

## OP-33: joint region against screen v4 (32 configurations x 300). J1, J2 HELD; J3 FAILED
| | False verdict, worst | Coverage given verdict, worst | Correct with S <= 2, pooled |
|---|---|---|---|
| Joint region | 1.7 % | 98.3 % | 10.0 % |
| Screen v4 | 15.0 % | 81.2 % | 45.4 % |
- The joint region is safe and usually uninformative: 27 of 32 configurations are "not usable" (< 20 % correct with S <= 2). It is strongly conservative: Bonferroni over six limits, a quarter of the record spent on u, and Jensen slack in the lower limit.
- E40 exp(2X) at N = 2^14: 0 % useful, 47-56 % withheld. By the fixed decision rule, **steep cap-free responses are reported as a negative result**.
- By the same rule the joint region may replace v4 as the cap-free limit; it is not yet built into the screen, whose cap-free limit is labelled experimental.
- A less conservative region may do better. The rule closed this line, so it was not tuned.

## Where we differ from the review
- Section 5 calls the zeroed pivots an unresolved failure mechanism. In all 744 replications where the percentile limit was infinite and v4's finite, v4 was never wrong (review5c_check.out). The rule is still unjustified, but it did not cause OP-29's failures.
- Section 9 says widening the positive end has the greater effect "in these examples". True there, but not general (7 of 13).
