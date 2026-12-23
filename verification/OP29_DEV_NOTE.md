# OP-29 development note (UNSCORED; written before any OP-29 code ran)
2026-12-23. Purpose: choose one repair for the OP-28 C1 failure (cap-free NBUE class misses high at short records).

Observation before running: the NBUE upper bound is increasing in m, and percentile limits are equivariant under monotone maps. An upper *percentile* limit on m, put through the bound, should therefore give nearly the same endpoint as OP-28's percentile limit on the bound. The repair proposed in WRITEUP_v4 section 5 is then not a repair unless the limit on m is built differently.

Candidates for the upper endpoint (lower endpoint unchanged: 2.5 % percentile):
- M0 percentile of HI (OP-28 method); M1 percentile limit on m, then the bound (control);
- M2 delete-one-block jackknife SE of m with t(31), then the bound (u and body at their point values);
- M3 delete-one-block jackknife SE of log HI with t(31);
- M4 bootstrap-t on log HI (jackknife SE inside every resample);
- M5 BCa on HI.
Development laws: G4, G15 (OP-28) and E30 = 0.7 + Exp(0.3), where the NBUE bound is attained (no slack). delta = 0, N = 2^14 and 2^16, seeds from 290000 (not used in OP-28).
The choice will be frozen in a hashed rule and scored on new seeds and on laws and correlation times not used here.
Run 1 (first engine) was stopped by me for speed before it printed any result; rerun with op29_fast.py, same seeds and replications.
