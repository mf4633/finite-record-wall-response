# OP-25 rule: grid-free split-moment bounds for OP-21 (written and hashed before op25 code exists)
2026-12-23. Responds to round-4 review §§7.3–7.6, 8.2–8.3. Same data and moments as OP-21/OP-22 (op22_results.json 'm', 'mu', 'sig'; checked identical to OP-21's row-2 standardised moments).

## Method
- X = μ + σZ; R(κ, n) = σⁿ E[(Z − k)₊ⁿ] with k = (κ − μ)/σ, for n ∈ {1, 2}.
- **n = 1.5 is out of scope.** It is not polynomial, so the OP-21 grid values stay, labelled grid approximations.
- Split the law at k into ν₋ on [−K_lo, k] and ν₊ on [k, K_hi]. Their moment vectors y⁻ and y⁺ (orders 0..2d) sum to the given moments, with d = 1, 2, 3 for I2, I4, I6.
- **Constraints, for each part on its interval [a, b]:**
  - the Hankel matrix [y_{i+j}] (i, j = 0..d) is PSD;
  - the localizing matrix [(a + b)y_{i+j+1} − ab·y_{i+j} − y_{i+j+2}] (i, j = 0..d−1) is PSD.
  - This is necessary and sufficient for an even-degree truncated moment sequence on a compact interval, so the SDP is exact, not a relaxation.
- **Objective (linear in y⁺):** n = 1: σ(y₁⁺ − k·y₀⁺); n = 2: σ²(y₂⁺ − 2k·y₁⁺ + k²·y₀⁺).
- **Caps:** main (K_lo, K_hi) = (6, 12); sensitivity (12, 20), as in OP-21.
- **Cap-free variant:** ν₊ on [k, ∞) and ν₋ on (−∞, k], using the one-sided localizing matrices [y_{i+j+1} − k·y_{i+j}] and [k·y_{i+j} − y_{i+j+1}] (i, j = 0..d−1).
  - These conditions are necessary for half-line truncated sequences but can be non-sufficient at the boundary.
  - The cap-free SDP is therefore a valid outer bound (a relaxation), possibly not sharp.
- **Solver:** CLARABEL via cvxpy. Variables scaled by s = 3 (z/3), as in OP-21.
- **Solver tolerance for comparisons:** 1e-6 absolute + 1e-5 relative, called "tol". Results are numerical SDP solutions, not interval-certified.

## Checks and claims
- **Q1, consistency (must hold).** For every (t, κ, n ∈ {1, 2}, order ∈ {2, 4, 6}, caps) where the OP-21 grid status is ok:
  - SDP lo ≤ grid lo + tol and SDP hi ≥ grid hi − tol, because the grid is a restriction of the continuous problem.
  - A violation means a bug in one of the two codes; investigate it under an amendment.
- **Q2, closed-form validation (must hold).** The cap-free order-2 n = 1 upper bound equals the mean–variance stop-loss bound [√(σ² + (μ − κ)²) + μ − κ]/2 within tol. The review quotes about 0.0317 at t = 31.03, κ = 1.
- **Q3, P3 re-scored without the grid.** At t = 31.03, κ = 1, n = 1, main caps, report the order-6 SDP ratio hi/lo. OP-21 P3 required ≤ 3 and FAILED at ×166 on the grid. Expected here: still fails, ratio ≥ ×166.
- **Q4, two-sided support sensitivity (replaces P4's upper-only test).** For every cell with order-6 SDP lo > tol under the main caps, compute the change in hi/lo between the main and sensitivity caps.
  - Q4 holds if |change| < 25% in every such cell.
  - Expected (review §7.5): fails at the P3 cell, about +67%.
- **Q5, P2 re-checked grid-free.** At t = 57.20 and t = 65.46, κ = 0.25, n = 1, main caps: P2 survives only if the order-6 SDP lower bound is > 1e-5, which clears tol. The grid lower bound can exceed the true lower bound, so this can fail.
- **Q6, cap-free bounds (descriptive).** Report order-6 cap-free [lo, hi] for every snapshot, κ ∈ {0.25, 0.5, 1}, n ∈ {1, 2}, and whether hi is finite. Expected: finite for n = 1 and n = 2 at order 6, because the response grows more slowly than the sixth moment (review §7.6).
- **Q7, eigenvalue floor certificate (descriptive).** b_min = λ_max(M₂ − aM₁, M₁ − aM₀) with a = −50, against the OP-22 bisection floors for I6 (review §8.2). They should agree to 0.01σ.

## Verdict
- Q1 and Q2 are correctness checks. If either fails, the other claims are not scored until the cause is found and documented.
- Q3–Q5 are scored as written; failures are kept.
