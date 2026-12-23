# OP-21 result: wall-shear moment bounds in strained channel DNS
Rule: OP21_STRAINED_MOMENT_RULE.md, sha256 5dad543b0505e9076113b4f1718f1faaf1a2892a6ed0bb224a78ddc43dce7aa9, hashed 2026-12-23 09:33 −05:00 before any analysis code.

Durable copies (data, code, outputs): NUMERICAL_VERIFICATION/OP21_files/ (see its README). Original local locations:
- code: `<local>\strained_channel_scripts\op21.py`
- output: `<local>\strained_channel_out\op21_results.json`

## Implementation bug, disclosed
- **What happened:** the first run read the 5th-order moment from the v5 column (index 5) instead of u5 (index 6). The rule specifies u5, so the code did not implement the rule.
- **What was seen from it:** the first run's claim outputs and its bound table, with m5 ≈ 0.
- **Fix:** one index change; then rerun. Nothing else changed.
- **Kept:** the buggy code as op21_v1_bug_u5col.py and its output as op21_results_v1_bug.json.
- **Effect on verdicts:** none. They were the same in both runs except P1, which the bug alone had failed for every snapshot. The P3 ratio was 544 with the bug and 166 after the fix; it fails either way.

## Checks
- **G0 = 391.74**, from t = 8.51. Cross-checks from t = 16.15 and 31.03 give 391.77 and 392.22 (≤ 0.12 %).
- **Grid LP:** the moment-residual of every solved law is ≤ 4e-5 (relative).
- **Two tables disagree:** S(u) and F(u) from the S/F table versus uuu/rms³ and u4/rms⁴ from the correlation tables differ by 1–3 % at t ≤ 31 but by 12–53 % at t = 57.2 and 65.5. The source tables disagree late. The cause is unknown (different averaging is possible).

## Moments at i = 2 (y⁺ ≲ 0.04), in τ0 units

| t | μ | σ | σ/μ | m3 | m4 | m5 | m6 |
|---|---|---|---|---|---|---|---|
| 8.51 | 0.645 | 0.407 | 0.63 | 0.88 | 4.58 | 11.8 | 60 |
| 16.15 | 0.505 | 0.377 | 0.75 | 0.83 | 4.69 | 11.2 | 69 |
| 31.03 | 0.254 | 0.314 | 1.23 | 0.72 | 5.00 | 9.9 | 80 |
| 57.20 | 0.0003 | 0.253 | ≈800 | 0.24 | 5.82 | −0.24 | 131 |
| 65.46 | −0.051 | 0.249 | mean reversed | 0.08 | 6.05 | −4.1 | 148 |

## Claims

**P1, proxy validity: HELD at 8.51, 16.15 and 31.03; FAILED at 57.20 and 65.46.**
- At the failing times, σ still agrees within 1.6 % between i = 2 and i = 3.
- m3 and m5 fail on relative error because they are close to 0 there: m3 differs by 19 % and 54 %; m5 differs by 727 % and 45 %.
- m6 differs by 8 % and 11 %.
- The late-time higher moments are therefore uncertain at about the 10 % level or worse, and the two source tables disagree there too.

**P2, mean-model failure: HELD.**
- At t = 57.20 and 65.46 the mean-shear model gives R = 0 for every κ.
- The sharp I6 lower bound for κ = 0.25, n = 1 is 5.2e-3 and 1.6e-3 respectively.
- Caveat: these are the P1-failing snapshots. The I4 lower bounds are also positive (5.6e-4 and 2.6e-4) and are less exposed to m5/m6 error.

**P3, information value: FAILED.**
- At t = 31.03, κ = 1.0 (2.4σ above the mean), n = 1, the I2 lower bound is 0, as predicted.
- The I6 bound is [5.6e-5, 9.3e-3], a ratio of 166, not ≤ 3.
- Six moments do not pin an excess 2.4σ out.

**P4, cap sensitivity: HELD.** Over 45 cells with a positive I6 lower bound, the largest change in the upper bound is 21.7 %.

## Reported regardless (not claims)
- **The mean model underpredicts** wherever it is nonzero. The I6 lower bound divided by I1 is:
  - 1.0–7 at t = 8.51;
  - up to about 3.5e3 at t = 16.15 (κ = 0.5, n = 2);
  - 17–2.6e3 at t = 31.03.
- **Gaussian (μ, σ) closure:** within or near the I6 interval at early times; it falls outside by at most ×1.6 there, mostly just below the lower bound for n = 2.
- **Late times:** at κ = 1.0 the Gaussian falls below the sharp I6 lower bound by:
  - ×1.9, ×8.7 and ×33 at t = 57.2 (n = 1, 1.5, 2);
  - ×3.1, ×14 and ×48 at t = 65.5.

  This rests on the P1-failing moments, so it is indicative only.
- **Spanwise mean shear** stays at |dW/dy| ≈ 2 while dU/dy falls. Its share of |τ̄| reaches about 10 % at 65.46, so τx alone is not |τ|.

## Reading
- In this decelerating flow, the mean-shear model badly underpredicts threshold-excess responses well before the mean reverses. After reversal it predicts zero, while the moments force a positive excess.
- Moment information is valuable near the mean while the flow is attached: for t ≤ 31 and κ within about 1σ of μ, I6 intervals are ×1.1–2.
- At 57.2 and 65.5 the same κ = 0.25 interval is ×7.7 and ×17.
- For thresholds ≥ 2σ out, even six moments leave wide intervals (P3), so the tail law or a declared class is still needed.
- This is consistent with OP-20b: the cap and class bind for steep or far-out responses.
- Limits: moments only (no sampling channel); one DNS; τx only; late-time moments uncertain (P1).
