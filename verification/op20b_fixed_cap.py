"""OP-20 per OP20B_FIXED_CAP_RULE.md (derived from op20_blind_truncation.py; only the cap changes)."""
import numpy as np
from robust_bounds import bounds, from_record
A = np.load('dns_wallshear/tbl_full/tbl_full.npy')[..., 0].astype(float)/1.6        # (4701, 240)
NT = A.shape[0]; st = A.reshape(NT, 4, 60); Ts = (1, 1.5, 2, 2.5, 3)
rng = np.random.default_rng(20); NB = 200
rows = []; infeas = 0
for k in (16, 8, 4):
    edges = np.linspace(0, NT, k + 1).astype(int)
    for s in range(4):
        S = st[:, s, :]
        for w in range(k):
            a, b = edges[w], edges[w+1]; W = S[a:b]; rest = np.concatenate([S[:a], S[b:]])
            u = np.quantile(W, 0.99); C = 7.0 - u
            tb = np.linspace(0, W.shape[0], 9).astype(int); blocks = [W[tb[i]:tb[i+1], g*10:(g+1)*10].ravel() for i in range(8) for g in range(6)]
            idx = rng.integers(0, 48, (NB, 48))
            for T in Ts:
                f = lambda x, T=T: np.exp(T*x)
                ref = f(rest).mean(); pt = from_record(f, W.ravel(), u, C, 'mono'); p2 = from_record(f, W.ravel(), u, C, 'mono2')
                st_b = np.array([[x.size, f(x[x <= u]).sum(), (x > u).sum(), (x[x > u] - u).sum()] for x in blocks])
                lo_s, hi_s = [], []
                for ii in idx:
                    n, sb, ce, se = st_b[ii].sum(0)
                    if ce == 0: lo_s.append(sb/n); hi_s.append(sb/n); continue
                    lo, hi, status = bounds(f, sb/n, ce/n, u, se/ce, C, 'mono')
                    if status != 'ok': infeas += 1; lo, hi, _ = bounds(f, sb/n, ce/n, u, se/ce, C, 'mean')
                    lo_s.append(lo); hi_s.append(hi)
                LDS, HDS = np.percentile(lo_s, 2.5), np.percentile(hi_s, 97.5)
                g3 = lambda x: np.maximum(x, 0)**3; ref3 = g3(rest).mean(); q3 = from_record(g3, W.ravel(), u, C, 'mono')
                rows.append(dict(k=k, s=s, w=w, T=T, ref=ref, Dlo=pt['R_min'], Dhi=pt['R_max'], DSlo=LDS, DShi=HDS, M2lo=p2['R_min'], M2hi=p2['R_max'],
                                 c3=q3['R_min'] <= ref3 <= q3['R_max'], D=pt['D']))
cov = lambda rs, lo, hi: np.mean([r[lo] <= r['ref'] <= r[hi] for r in rs])
print(f'windows: {len(rows)//5}; resamples falling back to mean class: {infeas}')
print(f"{'k':>3} {'Theta':>5} {'cov I_D':>8} {'cov I_DS':>9} {'cov mono2':>9} {'med width I_DS':>14} {'miss above/below (I_DS)':>24} {'cov cubic I_D':>13}")
cells = {}
for k in (16, 8, 4):
    for T in Ts:
        rs = [r for r in rows if r['k'] == k and r['T'] == T]; wds = np.median([r['DShi']/r['DSlo'] for r in rs]); cells[(k, T)] = wds
        ab = sum(r['ref'] > r['DShi'] for r in rs); be = sum(r['ref'] < r['DSlo'] for r in rs)
        print(f"{k:3d} {T:5} {cov(rs,'Dlo','Dhi'):8.2f} {cov(rs,'DSlo','DShi'):9.2f} {cov(rs,'M2lo','M2hi'):9.2f} {wds:14.3g} {ab:>12d}/{be:<11d} {np.mean([r['c3'] for r in rs]):13.2f}")
b1 = any(cov([r for r in rows if r['k'] == k and r['T'] == T], 'Dlo', 'Dhi') < 0.8 for k in (16, 8, 4) for T in Ts)
p2 = [r for r in rows if r['k'] in (16, 8) and r['T'] <= 2.5]; p3 = [r for r in rows if r['k'] in (16, 8) and r['T'] == 3]
c2, c3 = cov(p2, 'DSlo', 'DShi'), cov(p3, 'DSlo', 'DShi'); b4 = all(cells[(16, T)] > cells[(8, T)] > cells[(4, T)] for T in Ts)

print(f'F2 (I_DS >= 90%, k in 16/8, Theta<=2.5): {c2:.3f} over {len(p2)} -> {"HELD" if c2 >= 0.9 else "FAILED"}')
print(f'F3 (I_DS >= 80%, k in 16/8, Theta=3): {c3:.3f} over {len(p3)} -> {"HELD" if c3 >= 0.8 else "FAILED"}')
print(f'F1 (median I_DS width decreasing 16>8>4 at every Theta): {"HELD" if b4 else "FAILED"}')
