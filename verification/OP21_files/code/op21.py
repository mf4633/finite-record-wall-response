"""OP-21 analysis, per OP21_STRAINED_MOMENT_RULE.md (sha256 5dad543b...). Usage: python -I op21.py <data_dir> <out_json>"""
import sys, os, re, json
import numpy as np
from scipy.optimize import linprog
from scipy.stats import norm
from scipy.integrate import quad

DATA, OUT = sys.argv[1], sys.argv[2]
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

def moment_bounds(f, mu, sig, m, Klo, Khi, order):
    """sharp min/max of E[f(mu+sig Z)] over laws on [-Klo,Khi] grid with E[Z^r] = m[r], r<=order"""
    Z = np.linspace(-Klo, Khi, NGRID); s = 3.0
    A = [np.ones_like(Z)]; b = [1.0]
    for r in range(1, order+1):
        row = (Z/s)**r; sc = np.abs(row).max()
        A.append(row/sc); b.append(m[r]/s**r/sc)
    A = np.vstack(A); b = np.array(b)
    h = f(mu + sig*Z)
    res = []
    for sgn in (1, -1):
        r = linprog(sgn*h, A_eq=A, b_eq=b, bounds=(0, None), method='highs')
        if not r.success: return np.nan, np.nan, 'INFEASIBLE', np.nan
        res.append(r)
    # residual check on standardised moments
    resid = max(abs(np.sum(rr.x*Z**k) - m[k])/max(1.0, abs(m[k])) for rr in res for k in range(order+1))
    return res[0].fun, -res[1].fun, 'ok', resid

def gauss(f, mu, sig):
    return quad(lambda z: f(mu+sig*z)*norm.pdf(z), -12, 12, limit=400, points=[0])[0]

R = {}
parsed = {k: parse(os.path.join(DATA, f'snapshot_t{k}.txt')) for k in SNAPS}
G0 = parsed['8.51']['rows'][1]['dudy']/parsed['8.51']['r']**2
R['G0'] = G0
R['G0_check'] = {k: parsed[k]['rows'][1]['dudy']/parsed[k]['r']**2 for k in ('16.15', '31.03')}
for k in SNAPS:
    P = parsed[k]; rows = P['rows']; e = {}
    std = {}
    for i in (2, 3):
        rw = rows[i]; rms = rw['rms']
        std[i] = dict(sig_over_y=rms/rw['y'], m3=rw['u3']/rms**3, m4=rw['u4']/rms**4, m5=rw['u5']/rms**5, m6=rw['u6']/rms**6,
                      S_tab=rw['S_tab'], F_tab=rw['F_tab'])
    e['std'] = std
    e['P1'] = dict(sig=std[3]['sig_over_y']/std[2]['sig_over_y']-1, **{f'm{r}': std[3][f'm{r}']/std[2][f'm{r}']-1 for r in (3, 4, 5, 6)})
    e['tab_vs_corr'] = dict(m3=std[2]['m3']/std[2]['S_tab']-1, m4=std[2]['m4']/std[2]['F_tab']-1)
    mu = rows[1]['dudy']/G0; sig = std[2]['sig_over_y']/G0
    m = {0: 1.0, 1: 0.0, 2: 1.0, 3: std[2]['m3'], 4: std[2]['m4'], 5: std[2]['m5'], 6: std[2]['m6']}
    e.update(mu=mu, sig=sig, r=P['r'], utau_span=P['utau_span'], utau_tot=P['utau_tot'], dwdy_wall=rows[1]['dwdy'])
    cells = []
    for kap in KAPPAS:
        for n in NS:
            f = (lambda kap, n: (lambda x: np.maximum(x-kap, 0.0)**n))(kap, n)
            c = dict(kappa=kap, n=n, I1=max(mu-kap, 0.0)**n, gauss=gauss(f, mu, sig))
            for cap, (Klo, Khi) in CAPS.items():
                for order in (2, 4, 6):
                    lo, hi, st, rs = moment_bounds(f, mu, sig, m, Klo, Khi, order)
                    c[f'I{order}_{cap}'] = dict(lo=lo, hi=hi, status=st, resid=rs)
            cells.append(c)
    e['cells'] = cells
    R[k] = e

# claims
P1 = {k: (abs(R[k]['P1']['sig']) < 0.02 and all(abs(R[k]['P1'][f'm{r}']) < 0.05 for r in (3, 4))
          and all(abs(R[k]['P1'][f'm{r}']) < 0.10 for r in (5, 6))) for k in SNAPS}
def cell(k, kap, n): return next(c for c in R[k]['cells'] if c['kappa'] == kap and c['n'] == n)
P2 = {}
for k in ('57.20', '65.46'):
    i1zero = all(cell(k, kap, 1.0)['I1'] == 0 for kap in KAPPAS)
    lo = cell(k, 0.25, 1.0)['I6_main']['lo']
    P2[k] = dict(I1_all_zero=i1zero, I6_lo=lo, pass_=bool(i1zero and lo > 1e-6))
c3 = cell('31.03', 1.0, 1.0)
P3 = dict(I2_lo=c3['I2_main']['lo'], I6_ratio=c3['I6_main']['hi']/c3['I6_main']['lo'] if c3['I6_main']['lo'] > 0 else np.inf)
P3['pass_'] = bool(abs(P3['I2_lo']) < 1e-9 and P3['I6_ratio'] <= 3)
P4 = []
for k in SNAPS:
    for c in R[k]['cells']:
        if c['I6_main']['status'] == 'ok' and c['I6_main']['lo'] > 1e-12 and c['I6_sens']['status'] == 'ok':
            P4.append(dict(t=k, kappa=c['kappa'], n=c['n'], change=c['I6_sens']['hi']/c['I6_main']['hi']-1))
R['claims'] = dict(P1=P1, P2=P2, P3=P3, P4_cells=P4, P4_pass=bool(P4) and all(abs(x['change']) < 0.25 for x in P4))
json.dump(R, open(OUT, 'w', encoding='utf-8'), indent=1, default=float)
print(json.dumps(R['claims'], indent=1, default=float)[:4000])
