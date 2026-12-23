# OP-33 rule: joint-region limit for the cap-free class against screen v4 (hashed before op33 code exists)
2026-12-23. Round-5 review section 4. **This is the last attempt at a cap-free sampling limit in this program.** Synthetic data only.
**Method:** u = 95 % quantile of the first 8 of 32 blocks (training only). On the other 24 blocks, block means of B-score f(X)1{X<=u}, p-score 1{X>u}, a-score (X-u)+ and, for exp(Theta X), d-score 1{X>u} - Theta(X-u)+. One-sided t(23) limits at 0.05/6 each (three parameters per side, two sides).
- exp upper: B_U + e^{Theta u} p_U^2/d_L; infinite, hence NO VERDICT, if d_L <= 0. Quadratic upper: maximum of B_U + p E(c + Exp(a_U/p))+^2 over the ends of [p_L, p_U], c = u - 1.5; NO VERDICT if p_L <= 0.
- lower: B_L + min over p in [p_L, p_U] of p f(u + a_L/p) (Jensen), with p_L, a_L floored at 0.
**Data:** G4, G15, W13, E40 (OP-29 laws), delta 0, N = 2^14 and 2^16, correlation times 20 and 50, exp(2X) and (X-1.5)+^2: 32 configurations x 300 records, seeds from 3300000; generation and bootstrap use separate random streams. Comparator: screen v4 cap-free limit (OP-29) on the same records.
**Report** for both: false verdicts, coverage given a verdict, withheld, correct with S <= 2, all over all records.
**Claims:** J1: false verdicts <= 5 % in every configuration. J2: coverage given a verdict >= 90 % in every configuration. J3: correct-with-S<=2 share at least v4's in half or more of the configurations.
**Fixed decision:** J1 fails -> no cap-free sampling limit is offered. J1 holds -> it may replace v4 as the cap-free limit. A configuration with < 20 % correct-with-S<=2 is reported as "not usable", and steep cap-free responses are reported as a negative result if E40 exp(2X) is not usable at N = 2^14.
**Known before:** the reviewer's exploratory E40 run (infinite 46-64 %, one-sided misses 0-0.4 %) and our review5_feasibility.out.
