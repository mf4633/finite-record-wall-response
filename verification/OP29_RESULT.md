# OP-29 result: studentised upper limit for the cap-free class. A1, B2, B3, B4 HELD; A2 FAILED (narrowly); B1 FAILED
Rule: OP29_STUDENTISED_LIMIT_RULE.md (sha 199eece0..., hashed before screen v4 and the scored code). Code hashes: OP29_CODE.sha256. Output: op29_confirm.out, op29_results.json. 34 configurations x 400 replications (32 scored, 2 descriptive), new seeds.

## Corrections to OP-28 and to our own proposed repair
1. **The repair we proposed was wrong.** WRITEUP_v4 section 5 and the unsent round-5 prompt suggested putting an upper confidence limit on m through the bound. In development (unscored) that missed high in 14-37 % of replications, against 4-9 % for the original method, because it drops the uncertainty in u and the body.
2. **Screen v3 failed open.** With an infinite 97.5 % bootstrap limit, np.percentile returned NaN and max(HI, NaN) kept the plug-in HI. On OP-28's own seeds this gave a finite verdict in 128 of 3,200 cap-free replications and caused 6 of the 130 high-side misses. The other 124 are genuine under-coverage. Capped classes are not affected in OP-28 (their bounds are finite).

## Scores
| Claim | Result |
|---|---|
| A1 OP-28's criterion, same laws, new seeds | HELD: pooled 97.2 %, worst 89.8 % |
| A2 every Set A configuration >= 90 % | FAILED: worst 89.8 % (G15, N = 2^14, exp(2X), delta 0) |
| B1 every held-out configuration >= 90 % | FAILED: worst 76.0 % (E40, N = 2^14, correlation time 50, exp(2X)); 3 of 16 below 90 % |
| B2 high-side misses down >= 25 % against the percentile limit | HELD: down 36 % |
| B3 median S <= 1.20 x percentile in >= 28 of 32 | HELD: 30 of 32 |
| B4 NO VERDICT <= 10 % in Set A | HELD: max 4.5 % |

A1 holding does not reverse OP-28's failure.

## Reading
- The studentised limit is better than the percentile limit, but it is not a 95 % limit. Most delta = 0 configurations cover 93-97 %, slightly below or near nominal.
- **It fails for steep exponential responses where the bound has no slack.** E40 (excess exactly exponential, theta*m = 0.80) covers 76-91 % even though 2-17 % of its replications return NO VERDICT.
- Post hoc (op29_posthoc.out, not preregistered): all four configurations below 90 % are exp(2X) with theta*m of 0.70 or 0.80. For theta*m <= 0.58, coverage was 93-97 %. The quadratic response covered 93-100 % everywhere.
- Coverage is conditional on a verdict being issued. Withholding is not random, so it is not an unconditional confidence level.
- Set D violates the class (Weibull shape 0.8), yet the quadratic response covered 94-96 %. The test therefore does not detect class violation, and says nothing about exponential responses there.
- delta = 0.05 configurations cover 99-100 % because the error allowance adds slack.

## Not done
No guard on theta*m was added: a cut chosen from these results would need its own rule and new data. Synthetic AR(1) Gaussian-copula records only.
