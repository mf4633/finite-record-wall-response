# OP-29 rule: repair of the cap-free sampling channel (hashed before the scored code, and before screen v4, exist)
2026-12-23. Follows OP-28 C1 FAILED. Synthetic data only; no erosion data.

## Known before this rule (not scored here)
- Development run (OP29_DEV_NOTE.md, op29_dev.out; seeds 290000+; laws G4, G15, E30; delta 0; 500 replications per configuration). Upper-side misses: percentile (OP-28 method) 4.0-9.2 %; limit on m alone, then the bound, 14-37 % (WORSE: it ignores uncertainty in u and the body; this was the repair proposed in WRITEUP_v4 section 5 and the round-5 prompt); bootstrap-t on log HI 2.8-7.2 %; BCa 3.2-7.4 %, with up to 28 % unbounded.
- Defect in screen v3 (op29_bugcheck.out): if the 97.5 % bootstrap limit is infinite, np.percentile returns NaN and max(HI, NaN) keeps the plug-in HI, so a finite verdict is issued. 128 of 3,200 OP-28 cap-free replications were affected; 6 of 130 high-side misses came from it.

## Method frozen (screen v4, classes nbue and mono_ihr)
- HI limit = HI0 * exp(-z_2.5 * se0). se = delete-one-block jackknife SE of log HI; z* = (log HI* - log HI0)/se*, se* computed by the same jackknife inside each resample; z_2.5 = 2.5 % percentile of z* over the first 400 of nboot resamples; non-finite z* set to 0; limit never below HI0. u re-selected (quantile q) in every resample and every delete-one evaluation.
- Any infinite HI0 or se0 gives an infinite limit and NO VERDICT. LO limit unchanged (2.5 % percentile). Capped classes: only the NaN handling changes.

## Scored design (run through tools/sufficiency_screen.screen v4 itself)
q = 0.99, 32 blocks, nboot 1000, responses exp(2X) and (X-1.5)+^2, N = 2^14 and 2^16, 400 replications per configuration, seeds from 2900000.
- Set A (OP-28's cap-free configurations): G4, G15; correlation time 20; delta 0 and 0.05: 16 configurations.
- Set B (held out, delta 0): E40 = 0.6 + Exp(0.4) (bound attained, theta m = 0.8) and W13 = Weibull(shape 1.3), scaled and shifted to mean 1, sd 0.4; correlation times 20 and 50: 16 configurations.
- Set D (descriptive, not scored): class violated: L = 0.45 + Weibull(shape 0.8) scaled to mean 0.55, correlation time 20, response (X-1.5)+^2 only.
- Comparator on the same data: the percentile limit with the NaN defect corrected (M0).

Miss = the stated finite interval excludes R_true. NO VERDICT (infinite limit) is not a miss, and its rate is reported next to every coverage value. Coverage_v = 1 - misses/(replications with a verdict).

## Claims
- A1: Set A, OP-28's own criterion with Coverage_v: pooled >= 93 % and every configuration >= 85 %.
- A2: Set A, every configuration >= 90 %.
- B1: Set B, every configuration >= 90 %.
- B2: Set A+B pooled, high-side miss rate at least 25 % lower (relative) than M0's.
- B3 (cost): in at least 28 of 32 configurations the median S is <= 1.20 x M0's.
- B4: NO VERDICT rate <= 10 % in every configuration of Set A.

## Interpretation fixed in advance
- A1 holding does not reverse OP-28's failure; it says the revised method passes the same criterion on new seeds.
- B1 failing means the limit is still anti-conservative where the bound has no slack, whatever Set A shows.
- Nominal is 95 %. Coverage in 90-95 % is reported as "slightly below nominal", not as success at nominal.
