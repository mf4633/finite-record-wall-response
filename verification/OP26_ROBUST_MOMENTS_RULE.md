# OP-26 rule: bounds that survive moment uncertainty (hashed before op26 code exists; uses OP-27 outputs by a rule fixed here)
2026-12-23. Responds to round-4 review §7.2 and OP-26. No per-realisation data is available (the NASA request is undecided), so the uncertainty set is built from the internal evidence below, not from ensemble spread.

## Uncertainty set (per snapshot)
- μ: exact, from the row-1 wall gradient; G0 is as in OP-21.
- σ ∈ [σ_lo, σ_hi], the envelope of {row 2, OP-27 L, OP-27 Q} values of σ/y divided by G0.
- For each r = 3..6, m_r ∈ [lo_r, hi_r], the envelope of {row 2, L, Q}. For r = 3 and 4, the dataset's own skewness and flatness table values (S_tab, F_tab, row 2) are added. **Each envelope is then widened by 5 % of its midpoint on both sides.** That allowance is for the ensemble sampling error, which the public data cannot estimate (159 realisations, per the NASA documentation; not verified here).
- m0 = 1, m1 = 0 and m2 = 1 are exact by standardisation.

## Method
The OP-25 split-moment SDP (order 6, compact support), with the equality y⁺ + y⁻ = m replaced by lo_r ≤ y_r⁺ + y_r⁻ ≤ hi_r for r = 3..6.
- σ enters the objective and the threshold k = (κ − μ)/σ non-linearly, so each bound is solved on a 5-point σ grid spanning [σ_lo, σ_hi]. The reported lower bound is the minimum over the grid and the upper bound the maximum.
- This σ treatment is a stated approximation, not a certified one.
- Caps: main (6, 12).
- Responses: κ ∈ {0.25, 0.5, 1}, n ∈ {1, 2}.

## Claims
- **U1 (P2 robust):** at t = 57.20 and 65.46, κ = 0.25, n = 1, the robust lower bound is > 1e-5. If so, the mean-shear model's zero is excluded over the whole uncertainty set.
- **U2 (pre-reversal shortfall robust):** at t = 31.03, κ = 0.25, n = 1, the robust lower bound is ≥ 10 × the mean-shear-model value (μ − κ)₊. The point-moment ratio was ×17.
- **U3 (descriptive):** the robust interval and its widening over the OP-25 point-moment interval, for every cell. Also cells where the box is infeasible: no law matches any moments in the box, which would itself flag inconsistent data.

## Interpretation fixed in advance
- The ±5 % widening is a declared assumption, not measured. If U1 holds only because the box is narrow, the per-realisation data are what would settle it.
- The result will also be reported at ±10 % widening, as a sensitivity. That run is not scored.
