"""OP-29 development (UNSCORED). usage: python -E op29_dev.py check | run <reps>"""
import sys, os, time, json, numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(HERE, '..', 'tools')]
from scipy.stats import gamma, norm
from op29_lib import *
import op28_synth as o28
LAWS = dict(o28.LAWS, E30=(0.7, 1.0, 0.3)); o28.LAWS = LAWS; RN = ['exp2', 'pow2']
def record(law, N, seed):
    rng = np.random.default_rng(seed); a, k, th = LAWS[law]; U = np.clip(norm.cdf(o28.ar1(rng, N)), 1e-16, 1 - 1e-16)
    return a + gamma.ppf(U, k, scale=th)
def task(a):
    law, N, seed = a; X = record(law, N, seed); rs = [R2(n) for n in RN]; import op29_fast; return law, N, intervals(op29_fast.Rec(X, rs, rs), seed)
if __name__ == '__main__':
    if sys.argv[1] == 'check':
        import sufficiency_screen as ss
        for law in LAWS:
            for d in (0.0, 0.05):
                X = record(law, 2**14, 7); mine = intervals(Rec(X, [R2(n, -d) for n in RN], [R2(n, d) for n in RN]), 7, methods=('M0',))
                for k, n in enumerate(RN):
                    o = ss.screen(X.reshape(-1, 1), o28.resp_obj(n), None, 'nbue', 0.99, None, 32, 1000, d, 1.25, seed=7)
                    print(law, d, n, o['LO'], mine[k]['LO'], o['HI'], mine[k]['HI']['M0'])
        t = time.time(); task(('G15', 2**14, 1)); print('t14', time.time() - t); t = time.time(); task(('G15', 2**16, 1)); print('t16', time.time() - t); sys.exit()
    reps = int(sys.argv[2]); RT = {(l, n): o28.r_true(l, 'nbue', n) for l in LAWS for n in RN}; print(RT)
    tasks = [(l, N, 290000 + 10000*i + r) for i, (l, N) in enumerate((l, N) for l in LAWS for N in (2**14, 2**16)) for r in range(reps)]
    t0 = time.time(); res = {}
    with Pool(12) as p:
        for l, N, o in p.imap_unordered(task, tasks, chunksize=4): res.setdefault((l, N), []).append(o)
    print('time', time.time() - t0)
    for (l, N), rs in sorted(res.items()):
        for k, n in enumerate(RN):
            rt = RT[l, n]; print(l, N, n, f"miss_lo {np.mean([o[k]['LO'] > rt for o in rs]):.3f}", end=' ')
            for M in rs[0][k]['HI']:
                h = np.array([o[k]['HI'][M] for o in rs]); lo = np.array([o[k]['LO'] for o in rs])
                print(f"| {M} miss_hi {np.mean(h < rt):.3f} S {np.median(h/lo):.2f} inf {np.mean(~np.isfinite(h)):.2f}", end=' ')
            print()
