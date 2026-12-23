# OP-25 result: grid-free split-moment SDP for OP-21
Rule: OP25_SPLIT_MOMENT_SDP_RULE.md (sha c97d1d6c..., hashed before code). Amendment 1 (Q1 exception, traced to the grid). Code: op25_sdp.py. Output: op25_sdp.out, op25_results.json.

| Check | Result |
|---|---|
| Q1 consistency (SDP interval ⊇ grid interval) | 179/180. The one miss is an OP-21 grid solution with moment residual 7.2e-5 (infeasible); two SDP solvers agree. **The grid code accepted an infeasible solution.** |
| Q2 closed form | PASS. The cap-free order-2 bound reproduces the mean–variance stop-loss bound in all 15 cells (0.03174 at t = 31.03, κ = 1; the review quoted ≈ 0.0317). |
| Q3 P3 grid-free | ×166.8 (grid ×166.3). P3's FAIL stands. Sensitivity caps ×275 (review's finer grid ×279). |
| Q4 two-sided support sensitivity | **FAILED.** The ratio changes +65% at t = 31.03, κ = 1, n = 1 (review predicted ≈ +67%) and +57% for n = 2. At t = 57.20 and 65.46, for κ ≥ 0.5, it changes by factors of 5 to 3,600, and the n = 2 lower bound reaches 0 with the wider support. Early and low-κ cells are stable (≤ 4%). **OP-21's P4 "≤ 22%" tested only the upper endpoint and was misleading;** it is withdrawn as a robustness statement. |
| Q5 P2 grid-free | PASS: I6 lower bounds of 0.00517 (t = 57.20) and 0.00163 (t = 65.46) at κ = 0.25. The mean-shear model's zero is excluded by every admissible law. **This is the robust OP-21 finding.** |
| Q6 cap-free bounds | Finite in 30/30 cells. At κ = 0.25 the cap changes nothing (8.51: [0.395, 0.430] either way). At t = 31.03, κ = 1: [0.00004, 0.0102], against capped [0.00006, 0.0093] and mean–variance 0.0317, so six moments tighten the cap-free upper bound ×3. |
| Q7 eigenvalue floor | Matches the OP-22 bisection within 0.005σ at all 5 snapshots. Bisection can be replaced. |

## What it means
1. For threshold-excess (critical-shear) responses, **the upper bound does not need a cap**. It is set by the moments and is almost unchanged with or without one. The fragile end is the **lower** bound, which depends on how far negative the stress may go. The uncertainty there is about reversal, not extremes. This confirms review §7.6 and reverses the program's emphasis for this response family.
2. For exponential responses (OP-14..20), the cap or a shape constraint stays essential, and OP-24 shows that NBUE fails for raw stress. The two response families need different missing information: the far upper tail for exponential responses, the negative support for threshold responses.
3. These bounds are the actuarial stop-loss problem (Kaas & Goovaerts 1986). What is new is the application to wall stress and the split by response family, not the mathematics.

## Limits
- Numerical SDP (CLARABEL); not interval-certified.
- The cap-free half-line conditions are necessary, not always sufficient, so the cap-free intervals are outer bounds.
- n = 1.5 is not redone; its grid values remain approximations.
- The moments are single-ensemble values whose uncertainty is unknown (OP-26, not run).

**Addendum (2026-12-23, round 5):** the reading that the uncertainty "is about reversal, not extremes" is WITHDRAWN. Q4 widened both ends together; separated (OP-32), the positive end dominates in 7 of 13 sensitive cells. Scores above unchanged.
