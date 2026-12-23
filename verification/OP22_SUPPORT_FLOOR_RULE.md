# OP-22 rule: the minimum support (cap floor) implied by wall-shear moments
Written 2026-12-23, after OP-21 and before any OP-22 code. Data: the same five files as OP-21 (hashes in OP21_STRAINED_MOMENT_RULE.md). The variable and moments are as in OP-21, from the corrected op21.py parsing (u5 = column index 6).

## Question
The program needs an externally declared cap (OP-20/20b, OP-21 P3). Moments cannot give a cap, but they do give a **floor**: the smallest support any law with those moments can have. A declared cap below the floor is inconsistent with the data.

## Quantities
For each snapshot and moment order r ∈ {4, 6} (I4: m1..m4; I6: m1..m6):
- **K_hi_min:** the smallest K_hi such that some law on Z ∈ [−50, K_hi] matches the moments (lower side effectively free).
- **K_lo_min:** the smallest K_lo such that some law on Z ∈ [−K_lo, 50] matches (upper side effectively free).
- **Method:** a feasibility LP on a 4001-point uniform grid (HiGHS, constraints scaled as in OP-21), with bisection on K in [0.5, 50] to 0.01.
- **Physical floors in τ0 units:**
  - X_hi_floor = μ + σ K_hi_min;
  - X_lo_floor = μ − σ K_lo_min.

**Disclosed and already implied:** OP-21 found laws on [−6, 12] (I6) at every snapshot, so K_hi_min ≤ 12 and K_lo_min ≤ 6 are known. Floors cannot fall as moment order rises (more constraints), so I4 ≤ I6 is not a claim.

## Claims (I6)
- **Q1:** K_hi_min ≥ 4 at every snapshot.
- **Q2:** K_hi_min is non-decreasing across strain time (8.51 → 65.46), allowing a 0.05 tolerance.
- **Q3:** X_hi_floor ≥ 1.0 at every snapshot. Even after mean reversal, the moments force local streamwise stress at least equal to the pre-strain mean somewhere in the law's support.
- **Q4:** at 65.46, X_lo_floor ≤ −0.5: the moments force reversed stress of at least half the pre-strain mean.

## Reported regardless
- All floors for I4 and I6.
- The analytic check K_max ≥ m6^{1/4} (two-sided, from E[Z⁶] ≤ max|Z|⁴ E[Z²]).
- Comparison with OP-21's declared caps (main 6/12, sensitivity 12/20).

The 57.20 and 65.46 moments failed OP-21 P1, so claims there are reported with that caveat. The I4 floors (less exposed to m5 and m6 errors) are given alongside.
