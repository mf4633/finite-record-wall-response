# OP-20 result: blind record-truncation test (rule a7d6419c…; op20_blind_truncation.py/.out)
112 windows (k = 16, 8, 4 per station × 4 stations). The reference for each window is the same station's held-out data. τ_ref = 1.6. Class 'mono'; no infeasible resamples.

**B1 HELD, B2 HELD (94.0 % of 384), B3 HELD (91.7 % of 96), B4 FAILED.**

## Findings [D on this one simulation]
- **The distributional channel alone does not cover held-out data.**
  - Coverage of I_D is 19 %–94 %, lowest at small Θ and in short windows, where the body contribution B (not the tail) is mis-sampled.
  - The second-moment class (mono2) covers even less (0–62 %): treating the sample second moment as known makes the interval tighter but wrong.
  - The cubic response with I_D covers only 8–44 %.
  - **Every distributional bound must be paired with a sampling channel.**
- **Distributional + block-bootstrap sampling channel (I_DS) gives honest coverage:** 89–100 % per cell; 94 % pooled at Θ ≤ 2.5; 92 % at Θ = 3.
  - Misses in the shortest windows are mostly "reference above interval" at high Θ: short windows under-sample the extremes.
- **B4 FAILED; the mechanism is diagnosed.** The median I_DS width at Θ = 3 grows with window length (10.8, 29.4, 70 for k = 16, 8, 4), because the cap C = 2(window max − u) grows with the window's observed max.
  - At Θ ≤ 1.5, widths are flat (≈ 1.1–1.4).
  - **Lesson:** a cap derived from the record is not a declaration, because it moves with the data. For the bound to shrink with information, C must be fixed independently: physically, or from a model frozen in advance.
  - This is consistent with OP-12 and OP-18 (the cap is decisive) and adds that **it must not be estimated from the record being assessed.**

## Consequences
- **The tool and write-up should report the distributional and sampling channels separately and combined,** and require an externally declared cap (an absolute stress value), with the cap factor relative to the observed max only as a labelled sensitivity.
- **A next rule (OP-20b) should:** repeat with a fixed absolute cap (declared before looking, e.g. X_cap = 7 in τ_ref units), and test that the width then decreases with window length. It must not reuse this result to choose the cap.
- **Limits:** one simulation; the reference is finite; blocks are correlated; no discretisation channel.
