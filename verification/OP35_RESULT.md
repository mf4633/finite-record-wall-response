# OP-35 result (exploratory, not preregistered): does the OP-34 limit carry over to correlated records?
2026-12-23. Gaussian-copula AR(1); body, u, p = 1 % and the copula all known; only the mean m of an exponential excess unknown. Honest limits are still level-alpha tests, so Neyman-Pearson on the **full record likelihood** gives the best possible probabilities for this model. Output: op35_dependent.out (3,000 or 1,200 records per hypothesis; standard error up to about 1.5 points, plus error in the simulated critical value).

Theta m = 0.8, probability of a limit within 2x of T:
| N, correlation time | count k | independent formula | best possible, dependence known | using only the mean excess (k_eff) |
|---|---|---|---|---|
| 2^14, 1 | 164 | 0.43 | 0.44 | 0.42 (156) |
| 2^14, 20 | 164 | 0.43 | 0.56 | 0.13 (25) |
| 2^14, 50 | 164 | 0.43 | 0.53 | 0.10 (12) |
| 2^16, 20 | 655 | 0.91 | 0.97 | 0.32 (110) |
| 2^16, 50 | 655 | 0.91 | 0.98 | 0.18 (46) |

**Reading**
- **Our assumption in WRITEUP_v6 was wrong as a general statement.** Correlation does not always lower the information. If the dependence is known exactly, the shape of each excursion carries information about scale, and the best possible test beats the independent count.
- For methods that use only the mean excess (all of ours, and the published mean-excess bounds), the effective count is 6 to 14 times below the exceedance count at these correlation times.
- So the independent table is not a universal floor for correlated records. It is a floor for independent excesses, and an optimistic guide for mean-excess methods. A real record's dependence is not known, so the "best possible" column is not attainable in practice.
- k_eff printed as ">3000" at Theta m = 0.5 means the probability is saturated at 1, not a measured count.
