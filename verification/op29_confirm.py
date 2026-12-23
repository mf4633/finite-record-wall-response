"""OP-29 scored run per OP29_STUDENTISED_LIMIT_RULE.md (sha 199eece0...). usage: python -E op29_confirm.py <out_json> [reps] [workers]"""
import sys, os, json, time, numpy as np
from multiprocessing import Pool
from math import gamma as G
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(HERE, '..', 'tools')]
from scipy.stats import gamma, norm, weibull_min
from scipy.signal import lfilter
from scipy.integrate import quad
wsd = lambda k: np.sqrt(G(1 + 2/k) - G(1 + 1/k)**2)
s13 = 0.4/wsd(1.3); sL = 0.55/G(1 + 1/0.8)
LAWS = {'G4': (0.2, gamma(4, scale=.2)), 'G15': (0.5101, gamma(1.5, scale=.32660)), 'E40': (0.6, gamma(1, scale=.4)), 'W13': (1 - s13*G(1 + 1/1.3), weibull_min(1.3, scale=s13)), 'L': (0.45, weibull_min(0.8, scale=sL))}
RESP = ['exp2', 'pow2']
def truth(l, n):
    a, D = LAWS[l]
    if n == 'pow2': return quad(lambda g: (a + g - 1.5)**2*D.pdf(g), 1.5 - a, np.inf, epsabs=0, epsrel=1e-10, limit=500)[0]
    return quad(lambda g: np.exp(2*(a + g) + D.logpdf(g)), 0, 1, epsabs=0, epsrel=1e-10, limit=500)[0] + quad(lambda g: np.exp(2*(a + g) + D.logpdf(g)), 1, np.inf, epsabs=0, epsrel=1e-10, limit=500)[0]
def ar1(rng, n, tc):
    r = np.exp(-1/tc); e = rng.standard_normal(n); return np.r_[e[0], lfilter([np.sqrt(1 - r*r)], [1, -r], e[1:], zi=[r*e[0]])[0]]
def task(a):
    import sufficiency_screen as ss; from robust_bounds_v2 import Exp, Power
    st, l, N, tc, d, seed = a; rng = np.random.default_rng(seed); A, D = LAWS[l]
    X = A + D.ppf(np.clip(norm.cdf(ar1(rng, N, tc)), 1e-16, 1 - 1e-16)); X = (X + d*np.clip(0.3 + 0.6*ar1(rng, N, tc), -1, 1)).reshape(-1, 1); out = []
    for n in RESP if st != 'D' else ['pow2']:
        o = ss.screen(X, Exp(2.) if n == 'exp2' else Power(2., 1.5), None, 'nbue', .99, None, 32, 1000, d, seed=seed)
        out.append(dict(set=st, law=l, N=N, tc=tc, delta=d, resp=n, seed=seed, LO=float(o['LO']), HI=float(o['HI']), M0=float(o.get('HI_percentile', np.inf)), verdict=o['verdict']))
    return out
if __name__ == '__main__':
    OUT = sys.argv[1]; reps = int(sys.argv[2]) if len(sys.argv) > 2 else 400; nw = int(sys.argv[3]) if len(sys.argv) > 3 else 16
    RT = {(l, n): truth(l, n) for l in LAWS for n in RESP if not (l == 'L' and n == 'exp2')}; print({f'{l}|{n}': float(v) for (l, n), v in RT.items()})
    print('closed forms E40 exp2', np.exp(1.2)/(1 - .8), 'pow2', np.exp(-.9/.4)*2*.16)
    cf = [('A', l, N, 20, d) for l in ('G4', 'G15') for N in (2**14, 2**16) for d in (0., .05)] + [('B', l, N, tc, 0.) for l in ('E40', 'W13') for N in (2**14, 2**16) for tc in (20, 50)] + [('D', 'L', N, 20, 0.) for N in (2**14, 2**16)]
    tasks = [(*c, 2900000 + 1000*i + r) for i, c in enumerate(cf) for r in range(reps)]; t0 = time.time(); rows = []
    with Pool(nw) as p:
        for r in p.imap_unordered(task, tasks, chunksize=8): rows += r
    print('time', round(time.time() - t0)); g = {}; summ = []
    for r in rows: g.setdefault((r['set'], r['law'], r['N'], r['tc'], r['delta'], r['resp']), []).append(r)
    for k, rs in sorted(g.items()):
        rt = RT[k[1], k[5]]; lo, hi, m0 = [np.array([r[q] for r in rs]) for q in ('LO', 'HI', 'M0')]; v = np.isfinite(hi); mh = v & (hi < rt); ml = v & (lo > rt)
        s = dict(cfg=k, n=len(rs), nv=1 - v.mean(), misses=int((mh | ml).sum()), verdicts=int(v.sum()), cov=1 - (mh | ml).sum()/v.sum(), miss_hi=mh.mean(), miss_lo=ml.mean(), m0_miss_hi=np.mean(m0 < rt), m0_nv=np.mean(~np.isfinite(m0)), S=np.median(hi/lo), S0=np.median(m0/lo)); summ.append(s)
        print(k, f"cov {s['cov']:.3f} miss_hi {s['miss_hi']:.3f} miss_lo {s['miss_lo']:.3f} NV {s['nv']:.3f} S {s['S']:.2f} | M0 miss_hi {s['m0_miss_hi']:.3f} NV {s['m0_nv']:.3f} S {s['S0']:.2f}")
    A, B = [[s for s in summ if s['cfg'][0] == q] for q in 'AB']; AB = A + B; pool = 1 - sum(s['misses'] for s in A)/sum(s['verdicts'] for s in A); red = 1 - np.mean([s['miss_hi'] for s in AB])/np.mean([s['m0_miss_hi'] for s in AB])
    nc = sum(s['S'] <= 1.2*s['S0'] for s in AB); wa, wb = min(s['cov'] for s in A), min(s['cov'] for s in B)
    C = dict(A1=(bool(pool >= .93 and wa >= .85), pool, wa), A2=(bool(wa >= .90), wa), B1=(bool(wb >= .90), wb), B2=(bool(red >= .25), red), B3=(bool(nc >= 28), nc), B4=(bool(max(s['nv'] for s in A) <= .10), max(s['nv'] for s in A)))
    for k, v in C.items(): print(k, 'HELD' if v[0] else 'FAILED', [float(x) for x in v[1:]])
    json.dump(dict(R_true={f'{l}|{n}': v for (l, n), v in RT.items()}, claims=C, summary=summ, rows=rows), open(OUT, 'w'), default=float)
