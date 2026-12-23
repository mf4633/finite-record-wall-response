"""OP-28 per OP28_COMBINED_SYNTHETIC_RULE.md (sha 5037eddb...). usage: python -E -P op28_synth.py <out_json> [reps]"""
import sys, os, json, time, numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'tools'))
from scipy.stats import gamma, norm
from scipy.signal import lfilter
from scipy.integrate import quad
LAWS = {'G4': (0.2, 4.0, 0.2), 'G15': (0.5101, 1.5, 0.32660)}; XCAP = 6.0; RHO = np.exp(-1/20)
NS = [2**14, 2**16]; DELTAS = [0.0, 0.05]; CLS = ['mono', 'nbue']; RESP = ['exp2', 'pow2']

def resp_obj(name):
    from robust_bounds_v2 import Exp, Power
    return Exp(2.0) if name == 'exp2' else Power(2.0, 1.5)
def fval(name, x): return np.exp(2*x) if name == 'exp2' else np.maximum(x - 1.5, 0)**2

def r_true(law, cls, name):
    a, k, th = LAWS[law]; up = (XCAP - a) if cls == 'mono' else np.inf
    Z = gamma.cdf(up, k, scale=th) if np.isfinite(up) else 1.0
    pts = [max(1.5 - a, 1e-9)] if name == 'pow2' else None
    integrand = (lambda g: np.exp(2*(a + g) + gamma.logpdf(g, k, scale=th))) if name == 'exp2' else (lambda g: fval(name, a + g)*gamma.pdf(g, k, scale=th))
    v = quad(integrand, 0, up, epsabs=0, epsrel=1e-10, limit=500, points=pts if np.isfinite(up) else None)[0]
    return v/Z

def ar1(rng, n):
    e = rng.standard_normal(n); s = np.sqrt(1 - RHO**2)
    return np.r_[e[0], lfilter([s], [1, -RHO], e[1:], zi=[RHO*e[0]])[0]]

def task(args):
    law, N, cls, rep, seed = args
    import sufficiency_screen as ss
    rng = np.random.default_rng(seed); a, k, th = LAWS[law]
    U = np.clip(norm.cdf(ar1(rng, N)), 1e-16, 1 - 1e-16)
    if cls == 'mono': U = U*gamma.cdf(XCAP - a, k, scale=th)
    X = a + gamma.ppf(U, k, scale=th); S = np.clip(0.3 + 0.6*ar1(rng, N), -1, 1)
    out = []
    for d in DELTAS:
        Xh = (X + d*S).reshape(-1, 1)
        for rn in RESP:
            r = resp_obj(rn); xc = XCAP if cls == 'mono' else None
            def run(blocks, dd):
                o = ss.screen(Xh, r, xc, cls, 0.99, None, blocks, 1000, dd, 1.25, seed=seed)
                lo, hi = o.get('LO', np.nan), o.get('HI', np.nan)
                return dict(LO=float(lo) if lo is not None else np.nan, HI=float(hi) if hi is not None else np.nan, verdict=o['verdict'], S=float(o.get('S', np.nan)))
            row = dict(law=law, N=N, cls=cls, delta=d, resp=rn, rep=rep, full=run(32, d), nosamp=run(0, d))
            if d > 0: row['nodelta'] = run(32, 0.0)
            out.append(row)
    return out

if __name__ == '__main__':
    OUT = sys.argv[1]; reps = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    RT = {f'{l}|{c}|{r}': r_true(l, c, r) for l in LAWS for c in CLS for r in RESP}
    print('R_true', {k: round(v, 6) for k, v in RT.items()}, flush=True)
    a, k, th = LAWS['G4']; print('closed-form check G4 nbue exp2:', np.exp(2*a)*(1 - 2*th)**(-k), flush=True)
    tasks = []; i = 0
    for l in LAWS:
        for N in NS:
            for c in CLS:
                for rep in range(reps): tasks.append((l, N, c, rep, 280000 + i)); i += 1
    t0 = time.time(); rows = []
    with Pool(12) as p:
        for j, res in enumerate(p.imap_unordered(task, tasks, chunksize=4)):
            rows += res
            if (j + 1) % 100 == 0: print(f'{j+1}/{len(tasks)} tasks, {time.time()-t0:.0f}s', flush=True)
    def cov(v, rt): return bool(np.isfinite(v['LO']) and np.isfinite(v['HI']) and v['LO'] <= rt <= v['HI'])
    for r in rows:
        rt = RT[f"{r['law']}|{r['cls']}|{r['resp']}"]; r['R_true'] = rt
        for key in ('full', 'nosamp', 'nodelta'):
            if key in r: r[key]['covered'] = cov(r[key], rt); r[key]['useful'] = bool(r[key]['covered'] and r[key]['S'] <= 2)
    cfg = {}
    for r in rows: cfg.setdefault((r['law'], r['N'], r['cls'], r['delta'], r['resp']), []).append(r)
    summ = []
    for kk, rs in sorted(cfg.items()):
        s = dict(cfg='|'.join(map(str, kk)), n=len(rs), cov=np.mean([r['full']['covered'] for r in rs]), cov_nosamp=np.mean([r['nosamp']['covered'] for r in rs]),
                 useful=np.mean([r['full']['useful'] for r in rs]), noverdict=np.mean([r['full']['verdict'] == 'NO VERDICT' for r in rs]),
                 medS=float(np.nanmedian([r['full']['S'] for r in rs])), below=np.mean([r['full']['HI'] < r['R_true'] for r in rs]), above=np.mean([r['full']['LO'] > r['R_true'] for r in rs]))
        if kk[3] > 0: s['cov_nodelta'] = np.mean([r['nodelta']['covered'] for r in rs])
        summ.append(s)
    pooled = np.mean([r['full']['covered'] for r in rows]); worst = min(s['cov'] for s in summ)
    c2 = sum(s['cov_nosamp'] < 0.80 for s in summ)
    d5 = [r for r in rows if r['delta'] > 0]; c3 = np.mean([r['full']['covered'] for r in d5]) - np.mean([r['nodelta']['covered'] for r in d5])
    claims = dict(C1=dict(pooled=pooled, worst=worst, pass_=bool(pooled >= 0.93 and worst >= 0.85)), C2=dict(configs_below_80=c2, of=len(summ), pass_=bool(c2 >= len(summ)/2)),
                  C3=dict(drop_pp=100*c3, pass_=bool(c3 >= 0.10)))
    json.dump(dict(R_true=RT, claims=claims, summary=summ, rows=rows), open(OUT, 'w', encoding='utf-8'), indent=0, default=float)
    for s in summ: print(f"{s['cfg']:28s} cov {s['cov']:.3f} nosamp {s['cov_nosamp']:.3f}" + (f" nodelta {s['cov_nodelta']:.3f}" if 'cov_nodelta' in s else ' ' * 15) +
                         f" useful {s['useful']:.3f} medS {s['medS']:.3g} miss_hi {s['below']:.3f} miss_lo {s['above']:.3f} NOVERD {s['noverdict']:.3f}")
    print('CLAIMS', claims)
