"""OP-26 per OP26_ROBUST_MOMENTS_RULE.md (sha 85aa1edd...). usage: python -E -P op26_robust.py <op27_results.json> <out_json>
SDP = OP-25 split-moment construction (part() from op25_sdp.py, verbatim exec) with interval moment constraints for r = 3..6."""
import sys, os, json, numpy as np, cvxpy as cp
HERE = os.path.dirname(os.path.abspath(__file__)); IN, OUT = sys.argv[1], sys.argv[2]
_a = sys.argv; sys.argv = ['x', os.path.join(HERE, 'OP21_files/output/op21_results.json'), os.path.join(HERE, 'OP21_files/output/op22_results.json'), 'NUL']
exec(open(os.path.join(HERE, 'op25_sdp.py'), encoding='utf-8').read().split('R = {}; Q1')[0]); sys.argv = _a; OUT = _a[2]
P = json.load(open(IN)); G0 = P['G0']
def box(d, widen):
    B = {}
    for r in (3, 4, 5, 6):
        q = d[f'm{r}']; vals = [q['rows'][0], q['L'], q['Q']]
        if r == 3: vals.append(d['S_tab2'])
        if r == 4: vals.append(d['F_tab2'])
        lo, hi = min(vals), max(vals); mid = (lo + hi)/2; B[r] = (lo - widen*abs(mid), hi + widen*abs(mid))
    s = d['sig_y']; sv = [s['rows'][0], s['L'], s['Q']]
    return B, (min(sv)/G0, max(sv)/G0)
def rsdp(B, mu, sig, kappa, n):
    d_ = 3; k = (kappa - mu)/sig; a, b = -6/S, 12/S; ks = k/S
    yp, c1 = part(d_, ks, b); ym, c2 = part(d_, a, ks); con = c1 + c2
    con += [yp[0] + ym[0] == 1, yp[1] + ym[1] == 0, yp[2] + ym[2] == 1/S**2]
    for r in (3, 4, 5, 6): con += [yp[r] + ym[r] >= B[r][0]/S**r, yp[r] + ym[r] <= B[r][1]/S**r]
    if ks <= a: con += [ym == 0]
    if ks >= b: con += [yp == 0]
    obj = sig*(S*yp[1] - k*yp[0]) if n == 1 else sig**2*(S**2*yp[2] - 2*k*S*yp[1] + k**2*yp[0])
    out = []
    for sense in (cp.Minimize, cp.Maximize):
        pr = cp.Problem(sense(obj), con); pr.solve(solver='CLARABEL')
        out.append((pr.value if pr.status in ('optimal', 'optimal_inaccurate') else np.nan, pr.status))
    return out
P25 = json.load(open(os.path.join(HERE, 'op25_results.json')))['R']
res = {}
for widen in (0.05, 0.10):
    W = {}
    for t in SN:
        d = P[t]; B, (s_lo, s_hi) = box(d, widen); mu = d['mu']; W[t] = dict(box={r: B[r] for r in B}, sig=[s_lo, s_hi], cells={})
        for kap in (0.25, 0.5, 1.0):
            for n in (1, 2):
                los, his, sts = [], [], []
                for sig in np.linspace(s_lo, s_hi, 5):
                    (lo, s1), (hi, s2) = rsdp(B, mu, sig, kap, n); los.append(lo); his.append(hi); sts += [s1, s2]
                pt = next(r for r in P25[t] if r['kappa'] == kap and r['n'] == n)['I6_main']
                W[t]['cells'][f'{kap}_{n}'] = dict(lo=float(np.nanmin(los)) if np.isfinite(los).any() else None, hi=float(np.nanmax(his)) if np.isfinite(his).any() else None,
                                                    statuses=sorted(set(sts)), point=[pt['lo'], pt['hi']], mean_model=max(mu - kap, 0)**n)
        print(f'widen {widen} {t} done', flush=True)
    res[widen] = W
W = res[0.05]
U1 = {t: dict(lo=W[t]['cells']['0.25_1']['lo'], pass_=bool((W[t]['cells']['0.25_1']['lo'] or 0) > 1e-5)) for t in ('57.20', '65.46')}
c = W['31.03']['cells']['0.25_1']; U2 = dict(lo=c['lo'], mean_model=c['mean_model'], ratio=c['lo']/c['mean_model'], pass_=bool(c['lo'] >= 10*c['mean_model']))
out = dict(U1=U1, U2=U2, by_widen=res)
json.dump(out, open(OUT, 'w', encoding='utf-8'), indent=1, default=lambda o: float(o) if isinstance(o, np.floating) else str(o))
print('U1', U1); print('U2', U2)
for wd in (0.05, 0.10):
    print(f'-- widen {wd}')
    for t in SN:
        print(t, 'sig', [round(x, 4) for x in res[wd][t]['sig']], {k: ((round(v['lo'], 6) if v['lo'] is not None else None), (round(v['hi'], 6) if v['hi'] is not None else None),
              'pt', [round(x, 6) for x in v['point']], v['statuses']) for k, v in res[wd][t]['cells'].items() if k in ('0.25_1', '1.0_1')})
