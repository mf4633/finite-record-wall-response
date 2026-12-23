# OP-20 rule: blind record-truncation test of distributionally robust response intervals (round-3 review, P2; written 2026-12-23, before any OP-20 code or windowed analysis)
**Question:** do intervals computed from a short record contain the response measured on withheld data from the same flow, and does adding a sampling channel to the distributional channel matter?

## Data and units
- OP-17 record: JHTDB transition_bl, 4 stations × 60 points × 4701 times; streamwise du/dy.
- **Dimensional normalisation (review §11):** X = (du/dy)/τ_ref with τ_ref = 1.6, fixed for all stations. Disclosure: station means of 1.54–1.67 were seen in OP-16/17.
- **Response:** f = e^{ΘX}, Θ ∈ {1, 1.5, 2, 2.5, 3}.
- **Reported only:** the cubic f₃ = max(X, 0)³.

## Windows (blind)
- For k ∈ {16, 8, 4}, each station's record is cut into k contiguous, equal time windows: 64, 32 and 16 windows, giving 112 windows.
- **Reference for a window:** the mean of f over the same station's data OUTSIDE that window (held out).

## Prediction from a window only (all frozen now)
- u = the window's own q0.99. C = 2 × (window max − u). Class 'mono' (non-increasing excess density on [0, C]; robust_bounds.py).
- **I_D (distributional channel only):** [R_min, R_max] from the window's B, p, m.
- **I_DS (distributional + sampling):**
  - The window is split into 48 blocks: 8 contiguous time sub-blocks × 6 spanwise groups of 10 points.
  - 200 block-bootstrap resamples, seed 20. u and C are held fixed; B, p and m are recomputed from the resampled blocks.
  - I_DS = [2.5th percentile of R_min*, 97.5th percentile of R_max*].
- If the class is infeasible (2m > C) for a resample, that resample uses the 'mean' class, and the count is reported.

## Claims
- **B1 (sampling matters):** I_D alone covers the reference in < 80 % of windows in at least one (k, Θ) cell.
- **B2:** I_DS covers the reference in ≥ 90 % of pooled cases for k ∈ {16, 8} and Θ ≤ 2.5 (96 windows × 4 Θ).
- **B3:** I_DS covers the reference in ≥ 80 % of pooled cases for k ∈ {16, 8} at Θ = 3.
- **B4:** the median width R_max/R_min of I_DS strictly decreases from k = 16 to 8 to 4 at every Θ.

## Reported
- Per-cell coverage; miss direction (reference above or below); the same with class 'mono2'; the cubic response; infeasibility counts.

## Threats
- One simulation: the reference is itself finite and correlated with the window through slow motions.
- Blocks within a window are correlated, so the sampling channel may be optimistic.
- Windows at the same station share outer-scale history.
- There is no discretisation channel: this is the same grid, so that channel is untested.
