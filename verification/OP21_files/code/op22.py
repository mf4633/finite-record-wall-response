"""OP-22 per OP22_SUPPORT_FLOOR_RULE.md (sha 61001841...). Usage: python -E -P op22.py <data_dir> <out_json>"""
import sys, os, re, json
import numpy as np
from scipy.optimize import linprog
from scipy.stats import norm
from scipy.integrate import quad

DATA, OUT = sys.argv[1], sys.argv[2]  # OP-22 reuses OP-21 parsing verbatim
SNAPS = ['8.51', '16.15', '31.03', '57.20', '65.46']
KAPPAS = [0.25, 0.5, 1.0]; NS = [1.0, 1.5, 2.0]
CAPS = {'main': (6.0, 12.0), 'sens': (12.0, 20.0)}
NGRID = 4001

def section(lines, marker, ncol_idx):
    """rows i=1..97 following the first header line after `marker`; returns {i: [floats]}"""
    k = next(j for j, l in enumerate(lines) if marker in l)
    rows = {}
    for l in lines[k+1:k+110]:
        t = l.split()
        if not t or not re.fullmatch(r'\d+', t[0]): continue
        rows[int(t[0])] = [float(x) for x in t[1:]]
        if int(t[0]) == 97: break
    return rows

def parse(path):
    L = open(path, encoding='utf-8').read().splitlines()
    hdr = '\n'.join(L[:20])
    g = lambda pat: float(re.search(pat, hdr).group(1))
    d = dict(r=g(r'u_tau\(t\)/u_tau\(0\)\s*=\s*([-0-9.E+]+)'), utau_span=g(r'Spanwise u_tau\s*=\s*([-0-9.E+]+)'),
             utau_tot=g(r'Total u_tau\s*=\s*([-0-9.E+]+)'))
    B = section(L, 'Basic statistics', None)           # cols after i: yw Ubar dU/dy Wbar |dW/dy| rms_u rms_v rms_w q2
    SF = section(L, 'S(u){3}', None)                  # y S(u) S(v) S(w) S(p) F(u) ...
    O3 = section(L, '3-ORDER CORRELATIONS', None)     # Yw uuv uvv vvv uuu
    O4 = section(L, '4-ORDER CORRELATIONS', None)     # Yw u3v u2v2 uv3 v4 u4 ...
    O5 = section(L, '5-ORDER CORRELATIONS', None)     # Yw u4v u3v2 u2v3 uv4 v5 u5 w5
    M1 = section(L, 'MISCELLANEOUS CORRELATIONS-1', None)  # Yw w3 w4 uw2 vw2 u2w2 v2w2 uvw2 u6 v6 w6
    out = {}
    for i in (1, 2, 3):
        y, dudy, rms = B[i][0], B[i][2], B[i][5]
        out[i] = dict(y=y, dudy=dudy, dwdy=B[i][4], rms=rms, S_tab=SF[i][1], F_tab=SF[i][5],
                      u3=O3[i][4], u4=O4[i][5], u5=O5[i][6], u6=M1[i][8])
    d['rows'] = out
    return d

def feasible_lp(m, order, a, b):
    Z = np.linspace(a, b, NGRID); s = 3.0
    A = [np.ones_like(Z)]; bb = [1.0]
    for r in range(1, order+1):
        row = (Z/s)**r; sc = np.abs(row).max(); A.append(row/sc); bb.append(m[r]/s**r/sc)
    r = linprog(np.zeros_like(Z), A_eq=np.vstack(A), b_eq=np.array(bb), bounds=(0, None), method='highs')
    return r.success
def _psd(M, tol=1e-10):
    d = np.sqrt(np.abs(np.diag(M))); d[d == 0] = 1.0
    return np.linalg.eigvalsh(M/np.outer(d, d)).min() >= -tol
def feasible(m, order, a, b):
    """exact truncated Hausdorff moment test on [a,b] (even order 2n): Hankel [m_{i+j}]_{0..n} PSD and
    localizing [(a+b) m_{i+j+1} - ab m_{i+j} - m_{i+j+2}]_{0..n-1} PSD (Krein-Nudelman). Interior strictness ignored."""
    n = order//2
    H = np.array([[m[i+j] for j in range(n+1)] for i in range(n+1)])
    L = np.array([[(a+b)*m[i+j+1] - a*b*m[i+j] - m[i+j+2] for j in range(n)] for i in range(n)])
    return _psd(H) and _psd(L)
def floor(m, order, side):
    f = (lambda K: feasible(m, order, -50.0, K)) if side == 'hi' else (lambda K: feasible(m, order, -K, 50.0))
    lo, hi = 0.5, 50.0
    if not f(hi): return np.nan
    if f(lo): return lo
    while hi - lo > 0.01:
        mid = 0.5*(lo+hi)
        if f(mid): hi = mid
        else: lo = mid
    return hi
parsed = {k: parse(os.path.join(DATA, f'snapshot_t{k}.txt')) for k in SNAPS}
G0 = parsed['8.51']['rows'][1]['dudy']/parsed['8.51']['r']**2
R = {'G0': G0}
for k in SNAPS:
    rw = parsed[k]['rows']; r2 = rw[2]; rms = r2['rms']
    m = {0: 1.0, 1: 0.0, 2: 1.0, 3: r2['u3']/rms**3, 4: r2['u4']/rms**4, 5: r2['u5']/rms**5, 6: r2['u6']/rms**6}
    mu = rw[1]['dudy']/G0; sig = rms/r2['y']/G0
    e = dict(mu=mu, sig=sig, m=m, analytic_two_sided_min=m[6]**0.25)
    for order in (4, 6):
        kh = floor(m, order, 'hi'); kl = floor(m, order, 'lo')
        e[f'I{order}'] = dict(K_hi_min=kh, K_lo_min=kl, X_hi_floor=mu+sig*kh, X_lo_floor=mu-sig*kl)
    R[k] = e
    print(k, {o: {a: round(b, 3) for a, b in R[k][f'I{o}'].items()} for o in (4, 6)}, 'm6^.25=', round(e['analytic_two_sided_min'], 2), flush=True)
I6 = lambda k, q: R[k]['I6'][q]
Q1 = all(I6(k, 'K_hi_min') >= 4 for k in SNAPS)
seq = [I6(k, 'K_hi_min') for k in SNAPS]; Q2 = all(seq[i+1] >= seq[i]-0.05 for i in range(len(seq)-1))
Q3 = all(I6(k, 'X_hi_floor') >= 1.0 for k in SNAPS)
Q4 = I6('65.46', 'X_lo_floor') <= -0.5
R['claims'] = dict(Q1=Q1, Q2=Q2, Q3=Q3, Q4=Q4)
# validation of the Hankel test against the grid LP where the LP is well conditioned
val = []
for k in SNAPS:
    rw = parsed[k]['rows'][2]; rms = rw['rms']
    m = {0: 1.0, 1: 0.0, 2: 1.0, 3: rw['u3']/rms**3, 4: rw['u4']/rms**4, 5: rw['u5']/rms**5, 6: rw['u6']/rms**6}
    for order in (4, 6):
        for (a, b) in [(-6, 12), (-12, 20), (-50, 1.2), (-50, 3.0), (-50, 6.0), (-3.0, 50), (-8, 8), (-5, 5)]:
            if order == 6 and max(-a, b) > 20: continue
            val.append(dict(t=k, order=order, a=a, b=b, hankel=bool(feasible(m, order, a, b)), lp=bool(feasible_lp(m, order, a, b))))
R['validation'] = val
R['validation_agree'] = sum(v['hankel'] == v['lp'] for v in val), len(val)
print('validation agree', R['validation_agree'], [v for v in val if v['hankel'] != v['lp']])
print(R['claims'])
json.dump(R, open(OUT, 'w', encoding='utf-8'), indent=1, default=float)
