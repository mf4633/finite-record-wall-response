# OP-26 result: bounds under moment uncertainty. U1 HELD, U2 HELD
Rule: OP26_ROBUST_MOMENTS_RULE.md (sha 85aa1edd..., hashed before code). Code: op26_robust.py (run after fixing the OUT reassignment that affected OP-27 run 1; op26 had not produced output before the fix). Output: op26_robust.out, op26_results.json.

**Uncertainty box:** the envelope of {row 2, linear wall, quadratic wall} (plus the dataset's own S and F tables for m3 and m4), widened ±5 % (scored) or ±10 % (sensitivity). σ is solved on a 5-point grid.

| Claim | Point moments (OP-25) | Robust ±5 % | Robust ±10 % | Verdict |
|---|---|---|---|---|
| U1: t = 57.20, κ = 0.25, n = 1, lower bound | 5.17e-3 | 3.46e-3 | 3.26e-3 | HELD |
| U1: t = 65.46, same | 1.63e-3 | 4.24e-4 | 2.49e-4 | HELD (lower bound cut ×4–7, still > 1e-5) |
| U2: t = 31.03, κ = 0.25, robust lower ÷ mean model | ×17.4 | ×16.6 | ×16.1 | HELD (≥ ×10) |

- At κ = 1 and late times, the robust lower bound reaches 0 (it was 2–4e-6 on point moments). The far-threshold, post-reversal response cannot be distinguished from zero once the moments are uncertain.
- Upper bounds widen by 1–15 %; all solves are optimal and the box is never infeasible.

**Reading:** the central strained-channel finding is that a mean-shear model predicts zero after reversal while every consistent law gives a positive response near the mean. It survives the proxy error (OP-27) and a declared ±5–10 % moment uncertainty. Its margin at the last snapshot shrinks ×4–7. The ±5 % ensemble allowance is an assumption: per-realisation moments (the NASA request) are what would replace it.

**Limits:** the σ grid is an approximation, not certified; the uncertainty box is internal evidence, not ensemble spread.
