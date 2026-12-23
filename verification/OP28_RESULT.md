# OP-28 result: combined three-channel coverage on synthetic records with known truth. C1 FAILED (narrowly), C2 HELD, C3 FAILED
Rule: OP28_COMBINED_SYNTHETIC_RULE.md (sha 5037eddb..., hashed before code). Pre-run note: OP28_NOTE_PRERUN.md (smoke test exposed a NaN truth integral; fixed before scoring). Output: op28_synth.out, op28_results.json. 6,400 replications.

- **C1 FAILED:** pooled coverage was 97.4 % (≥ 93 % needed, met), but the worst configuration was 84.5 % (≥ 85 % needed): G15, N = 2¹⁴, NBUE class, exp(2X), δ = 0. All capped-class (mono) configurations covered 97–100 %. The NBUE configurations with δ = 0 covered 84.5–94.5 %, and their misses were almost all on the high side (truth above HI). **The cap-free upper bound under-covers through sampling: m is estimated from the record and the bootstrap does not fully carry its uncertainty.**
- **C2 HELD:** without the sampling channel, 21 of 32 configurations fell below 80 % (as low as 6 %). The sampling channel is necessary.
- **C3 FAILED:** omitting δ = 0.05 cut pooled coverage by only 4.4 points (needed ≥ 10). With this bias pattern the sampling channel absorbs most of it, so the discretisation channel's necessity is not shown here.
- **Usefulness:** capped-class intervals are wide (median S 4–7 for exp(2X)); NBUE intervals are narrow (S 1.2–2.0) and useful in up to 99 % of replications.

**Reading:** under ideal assumptions the combination is valid for capped classes and slightly anti-conservative for the cap-free NBUE class at short records. The NBUE upper bound 1/(1 − Θm) is steep in m, so a bootstrap percentile on m under-states its upper tail. Fix to test: a bias-corrected or studentised bootstrap, or a one-sided upper confidence bound on m before applying the bound.

**Addendum (2026-12-23, after OP-29; scores above unchanged):** the fix suggested above for m alone was tested and is worse. Screen v3 also failed open when the bootstrap limit was infinite: 128 of the 3,200 cap-free replications, 6 of the 130 high-side misses. See OP29_RESULT.md.
