"""Does the v3 screen fail open when the bootstrap 97.5 % limit is infinite? Uses OP-28's own seeds and saved rows."""
import sys, os, json, numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(HERE, '..', 'tools')]
from scipy.stats import gamma, norm
import op28_synth as o; from op29_lib import R2, intervals; import op29_fast
def tasks():
    i = 0
    for l in o.LAWS:
        for N in o.NS:
            for c in o.CLS:
                for r in range(200):
                    if c == 'nbue': yield l, N, r, 280000 + i
                    i += 1
def job(a):
    l, N, rep, seed = a; rng = np.random.default_rng(seed); A, k, th = o.LAWS[l]
    X = A + gamma.ppf(np.clip(norm.cdf(o.ar1(rng, N)), 1e-16, 1 - 1e-16), k, scale=th); S = np.clip(0.3 + 0.6*o.ar1(rng, N), -1, 1); out = {}
    for d in o.DELTAS:
        for n, v in zip(o.RESP, intervals(op29_fast.Rec(X + d*S, [R2(n, -d) for n in o.RESP], [R2(n, d) for n in o.RESP]), seed, methods=('M0',))):
            out[l, N, d, n, rep] = (v['LO'], v['HI']['M0'], v['point'])
    return out
if __name__ == '__main__':
    J = json.load(open(os.path.join(HERE, 'op28_results.json'), encoding='utf-8')); new = {}
    with Pool(12) as p:
        for r in p.imap_unordered(job, tasks(), chunksize=8): new.update(r)
    cfg = {}
    for r in J['rows']:
        if r['cls'] != 'nbue': continue
        lo, hi, pt = new[r['law'], r['N'], r['delta'], r['resp'], r['rep']]; h0 = r['full']['HI']; rt = r['R_true']
        c = cfg.setdefault((r['law'], r['N'], r['delta'], r['resp']), dict(n=0, same=0, failopen=0, failopen_miss=0, miss_v3=0, miss_fixed=0)); c['n'] += 1
        fin = np.isfinite(h0) and np.isfinite(hi); c['same'] += bool((fin and abs(h0/hi - 1) < 1e-9) or (not np.isfinite(h0) and not np.isfinite(hi)))
        fo = bool(np.isfinite(h0) and np.isinf(hi)); c['failopen'] += fo; c['failopen_miss'] += bool(fo and h0 < rt and abs(h0/pt - 1) < 1e-9)
        c['miss_v3'] += bool(h0 < rt); c['miss_fixed'] += bool(hi < rt)
    for k, c in sorted(cfg.items()): print(k, c)
    print('TOTAL', {q: sum(c[q] for c in cfg.values()) for q in c})
