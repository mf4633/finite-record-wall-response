# OP-21 rule: wall-shear moment bounds in strained (decelerating) channel DNS
Written 2026-12-23, before any OP-21 analysis code. Flow-only DNS: no erosion data, so the firewall does not apply.

## Data
NASA/TMR "DNS: High-Order Moments in Unstrained and Strained Channel Flow" ("Update as of 7/29/2014"), pasted by the user and saved verbatim as untrusted data:

| file | sha256 |
|---|---|
| snapshot_t8.51.txt | a5418ce0ca325b51639667d3780262541a31a98ac64c6b196c78b752e63a5a83 |
| snapshot_t16.15.txt | 9f577bccc622e39ba1a1ed22da7a0cbc8784dafd9db7adaaa6213d54ffc4fe5f |
| snapshot_t31.03.txt | 7432c61ebe761e76afdb4155bfd40cc75e79fc20f5bf293525e5d1034c5fe9ad |
| snapshot_t57.20.txt | 94df47ee35199894fbcfff69285bb6094fc637e04dd5563c23efa8bacf4616ca |
| snapshot_t65.46.txt | d774a8b9947ac6c589ebac75ff49d4e4c09e120514653722340b472b3aba30b1 |

**Disclosure of what was already seen:**
- the header values (u_tau ratio, total and spanwise u_tau) of every snapshot;
- at i = 1–3: dU/dy, rms_u, and S(u), F(u) from the S/F table for every snapshot;
- u3–u6 at i = 2 for 8.51, 16.15 and 31.03; u5, u6, w4–w6 at i = 2 for 65.46;
- the estimates dUdy(i=1)/r² = 391.7, 392.3 and 392.5 at 8.51, 16.15 and 31.03.

No bound, response value or i = 3 higher-moment comparison has been computed.

## Variable
Streamwise wall shear in units of the pre-strain mean, X = τx/τ0. Its parts:
- Mean: μ = dU/dy(i=1) / G0, with G0 = dU/dy(i=1, t=8.51) / r(8.51)². The spanwise share of u_tau² there is below 1 %.
- Fluctuation: σ = [rms_u(i=2)/y2] / G0.
- Standardised moments: m_r = u_r(i=2) / rms_u(i=2)^r, r = 3…6, from the correlation tables (uuu, u4, u5, u6). Central moments are assumed.
- Z = (X − μ)/σ.

## Responses and information sets
- Responses: R(κ, n) = E[(X − κ)₊ⁿ] for κ ∈ {0.25, 0.5, 1.0} and n ∈ {1, 1.5, 2}. These are convex threshold-excess responses, the critical-shear erosion-law form.
- Information sets:
  - I1: the mean-shear model, R = (μ − κ)₊ⁿ;
  - I2: (μ, σ);
  - I4: plus m3, m4;
  - I6: plus m5, m6.
- For I2, I4 and I6: the sharp lower and upper bound over all laws supported on Z ∈ [−K_lo, K_hi] that match the moments. This is a linear programme on a uniform grid of 4001 points (HiGHS), with constraints scaled by Z/K_hi. Reported grid status: INFEASIBLE if HiGHS finds no feasible law.
- Caps, declared from the general wall-shear literature and not tuned to these data:
  - main: K_lo = 6, K_hi = 12;
  - sensitivity: K_lo = 12, K_hi = 20.
- Reference only: the Gaussian value of R from (μ, σ).

## Claims
- **P1 (proxy validity):** in every snapshot, rms_u/y at i = 3 is within 2 % of its value at i = 2; m3 and m4 at i = 3 are within 5 % of i = 2; m5 and m6 are within 10 %.
- **P2 (mean-model failure):** at t = 57.20 and t = 65.46, I1 gives R = 0 for every κ, while the I6 lower bound (main caps) for κ = 0.25, n = 1 is strictly positive (> 1e-6).
- **P3 (information value):** at t = 31.03, κ = 1.0, n = 1:
  - the I2 lower bound is 0;
  - the I6 upper/lower ratio (main caps) is ≤ 3.
- **P4 (cap sensitivity):** for every snapshot, κ and n where the I6 lower bound is positive, the I6 upper bound changes by < 25 % between the main and sensitivity caps.

## Reported regardless of outcome
All bounds and statuses per cell; the G0 cross-check from 16.15 and 31.03; the S/F-table versus correlation-table consistency of m3 and m4; negative results are kept.

## Limits declared up front
- Moments only, so there is no sampling channel and no record-length test.
- τx only: |τ| would need cross moments that are mostly not tabulated, and the spanwise mean shear grows at late times.
- Proxy error is O(y) and is checked only through P1.
