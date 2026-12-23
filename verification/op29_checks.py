"""OP-29 pre-run checks (deterministic): v4 vs development engine; v4 vs v3 on capped classes; fail-closed; unequal blocks."""
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(HERE, '..', 'tools')]
import sufficiency_screen as v4, sufficiency_screen_v3 as v3, op28_synth as o, op29_fast; from op29_lib import R2, intervals; from op29_dev import record
from robust_bounds_v2 import Exp, Power; ok = []
def chk(name, c): ok.append(bool(c)); print('PASS' if c else 'FAIL', name)
for law in ('G4', 'G15', 'E30'):
    X = record(law, 2**14, 5); A = X.reshape(-1, 1)
    for d in (0.0, 0.05):
        dev = intervals(op29_fast.Rec(X, [R2(n, -d) for n in o.RESP], [R2(n, d) for n in o.RESP]), 5)
        for k, n in enumerate(o.RESP):
            a = v4.screen(A, o.resp_obj(n), None, 'nbue', .99, None, 32, 1000, d, seed=5); H = dev[k]['HI']['M4']
            chk(f'{law} d={d} {n}: v4 = dev M4, LO ({a["LO"]:.6g}, {a["HI"]:.6g})', np.isclose(a['LO'], dev[k]['LO'], rtol=1e-9) and (a['HI'] == H or np.isclose(a['HI'], H, rtol=1e-8)))
    for c in ('mono', 'mean'):
        a, b = [v.screen(A, Exp(2.), 9., c, .99, None, 32, 200, 0., seed=5) for v in (v4, v3)]; chk(f'{law} {c}: v4 = v3', a['LO'] == b['LO'] and a['HI'] == b['HI'])
A = record('G4', 10007, 3).reshape(-1, 1)
for c in ('nbue', 'mono_ihr'):
    a = v4.screen(A, Exp(1.), None, c, .99, None, 32, 1000, 0.); b = v3.screen(A, Exp(1.), None, c, .99, None, 32, 1000, 0.)
    chk(f'unequal blocks {c}: LO and percentile HI = v3', np.isclose(a['LO'], b['LO'], rtol=1e-9) and np.isclose(a['HI_percentile'], b['HI'], rtol=1e-9))
a = v4.screen(A, Power(2., 1.5), None, 'nbue', .99, 1.8, 32, 1000, 0.); b = v3.screen(A, Power(2., 1.5), None, 'nbue', .99, 1.8, 32, 1000, 0.); chk('fixed u: percentile HI = v3', a.get('HI_percentile') is not None and np.isclose(a['HI_percentile'], b['HI'], rtol=1e-9))
n3 = n4 = 0
for s in range(40):
    A = record('G15', 2**14, 280400 + s).reshape(-1, 1); a, b = [v.screen(A, Exp(2.), None, 'nbue', .99, None, 32, 1000, 0., seed=s) for v in (v4, v3)] if s < 3 else (v4.screen(A, Exp(2.), None, 'nbue', .99, None, 32, 1000, 0., seed=s), None)
    n4 += bool((not np.isfinite(a['HI'])) != (a['verdict'] == 'NO VERDICT') and a['LO'] > 0)
chk('infinite limit <=> NO VERDICT in v4', n4 == 0); a = v4.screen(A, Exp(6.), None, 'nbue', .99, None, 32, 1000, 0.); chk('unbounded class -> NO VERDICT', a['verdict'] == 'NO VERDICT')
print(sum(ok), 'of', len(ok), 'passed'); sys.exit(0 if all(ok) else 1)
