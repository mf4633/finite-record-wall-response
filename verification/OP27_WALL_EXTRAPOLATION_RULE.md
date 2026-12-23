# OP-27 rule: wall-normal extrapolation of the strained-channel stress moments (hashed before op27 code exists)
2026-12-23. Responds to round-4 review §7.1: the sublayer proxy u/y has an O(y) moment error, (ry/2)·E[a^{r−1}b].

## Data and quantities
The same five NASA/TMR snapshots and the same parsing as OP-21/22 (`OP21_files/data`, the `parse`/`section` code). Rows i = 2, 3, 4 (y = 1.3e-4, 5.4e-4, 1.2e-3) give, at each y:
- σ(y)/y, from rms_u/y;
- the standardised moments m_r(y) = ⟨u′^r⟩/rms^r for r = 3..6, with the column indices fixed in OP-21 (after the u5 fix).

Row 1 is the wall, where rms = 0; its mean gradient gives μ exactly and is not extrapolated.

## Method
For each snapshot and quantity q ∈ {σ/y, m3, m4, m5, m6}:
- **L:** linear extrapolation to y = 0 through rows 2 and 3;
- **Q:** quadratic through rows 2, 3 and 4.

Q is the primary wall estimate q(0). The relative proxy error is e = q(row 2)/q(0) − 1.

## Claims
- **E1 (proxy error small):** in every snapshot, |e| ≤ 2 % for σ/y, ≤ 5 % for m3 and m4, and ≤ 10 % for m5 and m6. These are P1's tolerances. Expected: holds for t ≤ 31.03; may fail at 57.20 and 65.46, as P1 did.
- **E2 (extrapolation stable):** L and Q wall estimates agree within the same tolerances, relative to Q. If they don't, the wall value is not determined by these rows. That is a finding, not a fix-up.
- **E3 (consequence for OP-25):** recompute the order-6 main-cap SDP bounds of OP-25 (same code) with the Q wall moments, keeping μ from row 1.
  - Report whether the Q moment sequence is feasible on the declared support (the SDP is infeasible otherwise).
  - Report whether P2 survives: lower bound > 1e-5 at t = 57.20 and 65.46 for κ = 0.25, n = 1.
  - Report the change in the t = 31.03, κ = 1, n = 1 ratio.

## Limits fixed in advance
- Three points, and the grid stretches.
- If the moments are not smooth in y over rows 2–4, the quadratic is not a Taylor estimate. E2 is the check on that.
- Extrapolation can produce a non-realisable moment sequence. That is reported, not repaired.
