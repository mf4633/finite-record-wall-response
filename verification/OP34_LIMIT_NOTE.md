# OP-34: the best any honest upper limit can do (derivation + numeric check; not a scored claim)
2026-12-23. **Setting (favourable to the analyst):** threshold u, exceedance probability p and body B known; k independent excesses, exactly Exp(m); response exp(Theta x). True tail response T(m) = p e^{Theta u}/(1 - Theta m), infinite at m* = 1/Theta.
**Definition:** an upper limit U(record) is honest at level 1-alpha if P_m(U >= T(m)) >= 1-alpha for every m < m*.

**Proposition.** Let q = alpha-quantile of Gamma(k,1), F_k its CDF. For every honest U and every m < m*:
(a) P_m(U < infinity) <= F_k(q/(Theta m));
(b) for c > 1 with 1 - Theta m' = (1 - Theta m)/c:  P_m(U < c T(m)) <= F_k(q m'/m).
Both are attained by U = T(m_U), m_U = S/q, S = sum of excesses (infinite if Theta m_U >= 1).

**Proof.** (b) T(m') = c T(m). Honesty at m' gives P_{m'}(U < T(m')) <= alpha, so {U < T(m')} is a level-alpha test of m' against the smaller mean m. By Neyman-Pearson its power at m is at most that of rejecting for small S, which is P_m(S <= q m') = F_k(q m'/m). (a) For any K, T(m) > K for m near m*, so P_m(U < K) <= alpha there; the law of k excesses is continuous in m in total variation, so P_{m*}(U < K) <= alpha, and K -> infinity gives P_{m*}(U < infinity) <= alpha. Apply Neyman-Pearson at m*. Attainment: P_m(S/q < m) = P(Gamma(k) < q) = alpha, and U is increasing in S.

**Consequences.** Larger classes that contain these laws (NBUE, increasing hazard) and unknown u, p, B can only make it worse. This is the standard duality of tests and confidence limits, applied here; the ingredients are classical (Neyman-Pearson; compare Fieller 1954; Gleser & Hwang 1987).
**Limits.** Independent excesses. In a correlated record k is an effective number, usually far below the exceedance count, and the proposition is not proved for dependent data. The bound is on the tail part T, not on B + T; for c > 1 the total is within c more often when B is not small.
