"""OP-25 per OP25_SPLIT_MOMENT_SDP_RULE.md (sha c97d1d6c...). usage: python -E -P op25_sdp.py <op21_results.json> <op22_results.json> <out_json>"""
import sys, json, numpy as np, cvxpy as cp
from scipy.linalg import eigh
A21, A22 = json.load(open(sys.argv[1])), json.load(open(sys.argv[2])); OUT = sys.argv[3]
SN = ['8.51', '16.15', '31.03', '57.20', '65.46']; KAP = [0.25, 0.5, 1.0]; S = 3.0
CAPS = {'main': (6.0, 12.0), 'sens': (12.0, 20.0), 'free': (None, None)}
tol = lambda v: 1e-6 + 1e-5*abs(v)

def part(d, a, b):
    """moment vector (scaled w = z/S, orders 0..2d) of a nonnegative measure on [a,b] (scaled); a or b may be None"""
    y = cp.Variable(2*d + 1); con = []
    H = cp.Variable((d + 1, d + 1), PSD=True); con += [H[i, j] == y[i + j] for i in range(d + 1) for j in range(d + 1)]
    if d >= 1:
        def loc(coef):     # coef: dict shift -> weight, matrix [sum_c w_c y_{i+j+c}]
            L = cp.Variable((d, d), PSD=True)
            return [L[i, j] == sum(w*y[i + j + c] for c, w in coef.items()) for i in range(d) for j in range(d)]
        if a is not None and b is not None: con += loc({2: -1.0, 1: a + b, 0: -a*b})
        elif a is not None: con += loc({1: 1.0, 0: -a})          # w - a >= 0
        elif b is not None: con += loc({0: b, 1: -1.0})          # b - w >= 0
    return y, con

def sdp(mz, mu, sig, kappa, n, order, caps):
    d = order//2; k = (kappa - mu)/sig; Klo, Khi = CAPS[caps]
    a = -Klo/S if Klo else None; b = Khi/S if Khi else None; ks = k/S
    m = np.array([mz[j]/S**j for j in range(2*d + 1)])
    yp, cp_ = part(d, ks, b); ym, cm = part(d, a, ks); con = cp_ + cm + [yp + ym == m]
    if a is not None and ks <= a: con += [ym == 0]
    if b is not None and ks >= b: con += [yp == 0]
    obj = sig*(S*yp[1] - k*yp[0]) if n == 1 else sig**2*(S**2*yp[2] - 2*k*S*yp[1] + k**2*yp[0])
    out = []
    for sense in (cp.Minimize, cp.Maximize):
        pr = cp.Problem(sense(obj), con)
        try: pr.solve(solver='CLARABEL')
        except Exception as e: out.append((np.nan, f'error {e}')); continue
        out.append((pr.value if pr.status in ('optimal', 'optimal_inaccurate') else (np.inf if pr.status == 'unbounded' else np.nan), pr.status))
    return dict(lo=out[0][0], hi=out[1][0], st=[out[0][1], out[1][1]])

R = {}; Q1 = []
for t in SN:
    mz = [A22[t]['m'][str(j)] for j in range(7)]; mu, sig = A22[t]['mu'], A22[t]['sig']; R[t] = []
    cells = {(c['kappa'], c['n']): c for c in A21[t]['cells']}
    for kap in KAP:
        for n in (1, 2):
            row = dict(kappa=kap, n=n)
            for order in (2, 4, 6):
                for caps in ('main', 'sens', 'free'):
                    s = sdp(mz, mu, sig, kap, n, order, caps); row[f'I{order}_{caps}'] = s
                    g = cells[(kap, float(n))].get(f'I{order}_{caps}') if caps != 'free' else None
                    if g and g['status'] == 'ok':
                        ok = (s['lo'] <= g['lo'] + tol(g['lo'])) and (s['hi'] >= g['hi'] - tol(g['hi']))
                        Q1.append(dict(t=t, kappa=kap, n=n, order=order, caps=caps, grid=[g['lo'], g['hi']], sdp=[s['lo'], s['hi']], ok=bool(ok), st=s['st']))
            R[t].append(row)
    print(t, 'done', flush=True)
q1_fail = [q for q in Q1 if not q['ok']]
# Q2 mean-variance stop-loss
Q2 = []
for t in SN:
    mu, sig = A22[t]['mu'], A22[t]['sig']
    for row in R[t]:
        if row['n'] != 1: continue
        lo_ = (np.sqrt(sig**2 + (mu - row['kappa'])**2) + mu - row['kappa'])/2; v = row['I2_free']['hi']
        Q2.append(dict(t=t, kappa=row['kappa'], closed=lo_, sdp=v, ok=bool(abs(v - lo_) <= tol(lo_))))
# Q3, Q4, Q5
cell = lambda t, k, n: next(r for r in R[t] if r['kappa'] == k and r['n'] == n)
c = cell('31.03', 1.0, 1); Q3 = dict(lo=c['I6_main']['lo'], hi=c['I6_main']['hi'], ratio=c['I6_main']['hi']/c['I6_main']['lo'] if c['I6_main']['lo'] > 0 else np.inf,
                                     sens_ratio=c['I6_sens']['hi']/c['I6_sens']['lo'] if c['I6_sens']['lo'] > 0 else np.inf)
Q3['pass_'] = bool(Q3['ratio'] <= 3)
Q4 = []
for t in SN:
    for r in R[t]:
        a, b = r['I6_main'], r['I6_sens']
        if a['lo'] > tol(0) and b['lo'] > 0:
            ch = (b['hi']/b['lo'])/(a['hi']/a['lo']) - 1
            Q4.append(dict(t=t, kappa=r['kappa'], n=r['n'], ratio_main=a['hi']/a['lo'], ratio_sens=b['hi']/b['lo'], change=ch,
                           hi_change=b['hi']/a['hi'] - 1, lo_change=b['lo']/a['lo'] - 1, ok=bool(abs(ch) < 0.25)))
        elif a['lo'] > tol(0): Q4.append(dict(t=t, kappa=r['kappa'], n=r['n'], ratio_main=a['hi']/a['lo'], ratio_sens=np.inf, change=np.inf, ok=False))
Q5 = {t: dict(lo=cell(t, 0.25, 1)['I6_main']['lo'], pass_=bool(cell(t, 0.25, 1)['I6_main']['lo'] > 1e-5)) for t in ('57.20', '65.46')}
Q6 = [dict(t=t, kappa=r['kappa'], n=r['n'], lo=r['I6_free']['lo'], hi=r['I6_free']['hi'], finite=bool(np.isfinite(r['I6_free']['hi'])),
           main=[r['I6_main']['lo'], r['I6_main']['hi']]) for t in SN for r in R[t]]
Q7 = []
for t in SN:
    m = [A22[t]['m'][str(j)] for j in range(7)]; M = lambda j: np.array([[m[r + s + j] for s in range(3)] for r in range(3)]); a = -50.0
    bmin = eigh(M(2) - a*M(1), M(1) - a*M(0), eigvals_only=True)[-1]
    Q7.append(dict(t=t, eig=float(bmin), bisect=A22[t]['I6']['K_hi_min'], ok=bool(abs(bmin - A22[t]['I6']['K_hi_min']) < 0.01)))
res = dict(Q1=dict(n=len(Q1), fails=q1_fail, pass_=not q1_fail), Q2=dict(cells=Q2, pass_=all(q['ok'] for q in Q2)), Q3=Q3,
           Q4=dict(cells=Q4, pass_=all(q['ok'] for q in Q4)), Q5=Q5, Q6=Q6, Q7=Q7, R=R)
json.dump(res, open(OUT, 'w', encoding='utf-8'), indent=1, default=lambda o: float(o) if isinstance(o, (np.floating,)) else str(o))
print('Q1', len(Q1), 'compared;', len(q1_fail), 'violations'); [print('  ', q) for q in q1_fail[:8]]
print('Q2', res['Q2']['pass_'], [(q['t'], q['kappa'], round(q['closed'], 5), round(q['sdp'], 5)) for q in Q2 if q['t'] == '31.03'])
print('Q3', {k: (round(v, 6) if isinstance(v, float) else v) for k, v in Q3.items()})
print('Q4 pass', res['Q4']['pass_'], [(q['t'], q['kappa'], q['n'], round(q['ratio_main'], 3), round(q['ratio_sens'], 3), round(q['change'], 3)) for q in Q4])
print('Q5', Q5)
print('Q6 finite', sum(q['finite'] for q in Q6), 'of', len(Q6)); [print('  ', q['t'], q['kappa'], q['n'], 'free', [round(x, 5) for x in (q['lo'], q['hi'])], 'main', [round(x, 5) for x in q['main']]) for q in Q6 if q['n'] == 1]
print('Q7', [(q['t'], round(q['eig'], 3), round(q['bisect'], 3), q['ok']) for q in Q7])
