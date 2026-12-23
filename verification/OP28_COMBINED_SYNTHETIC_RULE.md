# OP-28 rule: do the combined three-channel intervals cover a known truth? (hashed before op28 code exists)
2026-12-23. Responds to round-4 review §6 and the proposed OP-28. Synthetic data only; no erosion data.

## Truth
Two population laws for the "true" wall stress X (mean 1, sd 0.4, like wall shear normalised by its mean):
- **G4:** X = 0.2 + Gamma(k = 4, θ = 0.2).
- **G15:** X = 0.5101 + Gamma(k = 1.5, θ = 0.32660), with a heavier, still IHR tail.

Both have increasing hazard, so the excess above any threshold beyond the mode is NBUE and has a non-increasing density.

For the capped class, the law is truncated at x_cap = 6 (declared to the screen as --xcap 6). For the NBUE class the untruncated law is used.

R_true = E f(X) by numerical quadrature of the population law (scipy quad, relative tolerance 1e-10).

## Records
- **Correlation:** a latent AR(1) Gaussian Z with ρ = exp(−1/20), giving a correlation time of 20 samples. X_t = F⁻¹(Φ(Z_t)), so the marginal law is exact, with the truncated F for the capped class.
- **Grid error:** X_h = X + δ·s_t, where s_t = clip(0.3 + 0.6·W_t, −1, 1) and W is an independent AR(1) Gaussian with the same ρ. That gives |X_h − X| ≤ δ, with a bias.
- **Lengths:** N ∈ {2¹⁴, 2¹⁶}. Each record is one column of shape (N, 1).

## Screen
`tools/sufficiency_screen.screen()` (v3, as certified in OP-23) with q = 0.99, 32 blocks, 1,000 resamples, and the declared δ.

| Factor | Levels |
|---|---|
| Law | G4, G15 |
| N | 2¹⁴, 2¹⁶ |
| δ | 0, 0.05 |
| Class | mono with x_cap = 6; nbue (cap-free) |
| Response | exp(2X); max(X − 1.5, 0)² |

That is 32 configurations × 200 independent replications (seeds fixed per replication), run in 12 worker processes.

**Coverage:** a replication covers if LO ≤ R_true ≤ HI. A NO VERDICT with a finite interval is still scored for coverage, and NO VERDICT counts are reported separately. A replication with no finite interval counts as not covered.

**Ablations, on the same replications, not affecting the scored claims:**
- (a) no sampling channel (blocks = 0);
- (b) δ omitted (declared 0) when the true δ = 0.05.

## Claims
- **C1:** pooled coverage over all 6,400 replications is ≥ 93 %, and every configuration is ≥ 85 %.
- **C2:** dropping the sampling channel lowers coverage below 80 % in at least half of the configurations. This shows the channel is necessary, matching OP-20/OP-24 H3.
- **C3:** when the true δ = 0.05, omitting the discretisation channel lowers pooled coverage by ≥ 10 percentage points.
- **C4 (usefulness, descriptive):** the share of replications both covered and with S ≤ 2, by configuration.

## Interpretation fixed in advance
- C1 tests the method when its assumptions hold: a correct class, a true cap at or above the declared one, and a true |error| ≤ δ. It does not test whether real wall stress satisfies them; OP-24 showed raw stress is not NBUE.
- A C1 failure would mean the combination of channels is wrong even under ideal conditions, which is a method error.
