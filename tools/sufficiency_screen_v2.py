"""Response-specific uncertainty bounds for a wall-stress record (internal tool, v2, after review round 3).

Question: given a finite wall-stress record and a declared convex response f, what interval of mean
responses <f(tau)> is consistent with (1) the unresolved tail beyond the record (distributional channel),
(2) finite sampling (sampling channel), and (3) a declared stress error (discretisation channel)?

usage examples:
  python sufficiency_screen.py rec.npy --tau-ref 1.6 --xcap 7 --theta 1 2 3
  python sufficiency_screen.py rec.npy --tau-ref 1.6 --xcap 7 --response power --exponent 1.5 --offset 1
  python sufficiency_screen.py rec.npy --tau-ref 1.6 --xcap 7 --blocks 48 --delta 0.05
Record: .npy (first axis = time; a trailing axis of size <= 3 is treated as components -> --component)
        or .csv/.txt (one column). X = tau / tau_ref. Use a POSITIVE, dimensionally fixed tau_ref
        (e.g. an upstream or reference traction); the response exp(Theta X) = exp(s tau) needs Theta = s tau_ref.
Channels:
  distributional  exact sharp bounds over all excess laws above u in the declared class on [0, C],
                  C = xcap - u (absolute cap, declared independently of the record; OP-20 showed a cap tied
                  to the record's own maximum grows with record length). Classes: mono (non-increasing excess
                  density; default), mean (support + mean only), mono2 (adds the 2nd moment; plug-in, under-covers
                  without the sampling channel - OP-20). Bounds are suprema (extremal laws use an atom at u).
  sampling        (--blocks N) block bootstrap over N contiguous time blocks, 200 resamples; u and C held fixed.
  discretisation  (--delta d) declared bound |X_true - X| <= d: mean f(X-d) .. mean f(X+d) for increasing f.
Verdict: from the combined ratio S = R_max/R_min against a user tolerance (--tol, default 1.25):
  S <= tol  BOUNDED WITHIN TOLERANCE | tol < S < 2 INTERMEDIATE | S >= 2 TAIL/SAMPLING-SET (factor >= 2).
The response share D above u is printed as a diagnostic only (round-3 review: D does not decide adequacy).
Limits: calibrated/checked on canonical channel and boundary-layer DNS only. Signed (sinh) responses need
positive and negative parts bounded separately - not supported. Not a validation of any material law.
"""
import argparse, numpy as np
from robust_bounds import bounds

def load(path, component=None):
    if path.endswith('.npy'):
        A = np.load(path)
        if component is not None: A = A[..., component]
        elif A.ndim >= 2 and A.shape[-1] <= 3:
            print(f'NOTE: shape {A.shape}: last axis treated as components; using 0 (override --component).'); A = A[..., 0]
        return A.reshape(A.shape[0], -1).astype(float)
    return np.loadtxt(path, delimiter=',' if path.endswith('.csv') else None, ndmin=1).astype(float).reshape(-1, 1)

def dist_interval(f, X, u, C, cls):
    exc = X > u; N = X.size
    if exc.sum() == 0: R = f(X).mean(); return R, R, 'no exceedances'
    e = X[exc] - u
    lo, hi, st = bounds(f, f(X[~exc]).sum()/N, exc.sum()/N, u, e.mean(), C, cls, np.mean(e**2))
    if st != 'ok' and cls != 'mean':
        lo, hi, st2 = bounds(f, f(X[~exc]).sum()/N, exc.sum()/N, u, e.mean(), C, 'mean'); st = f'{st}; used mean class'
    return lo, hi, st

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('record'); ap.add_argument('--component', type=int); ap.add_argument('--tau-ref', type=float)
    ap.add_argument('--xcap', type=float, help='absolute cap on X (declared, not from this record)')
    ap.add_argument('--u', type=float, help='threshold (default: record q0.99)'); ap.add_argument('--cls', default='mono', choices=['mono', 'mean', 'mono2'])
    ap.add_argument('--response', default='exp', choices=['exp', 'power']); ap.add_argument('--theta', type=float, nargs='+', default=[1, 2, 3])
    ap.add_argument('--exponent', type=float, default=1.5); ap.add_argument('--offset', type=float, default=1.0)
    ap.add_argument('--blocks', type=int, default=0); ap.add_argument('--delta', type=float, default=0.0); ap.add_argument('--tol', type=float, default=1.25)
    a = ap.parse_args(); A = load(a.record, a.component)
    if a.tau_ref is None: a.tau_ref = A.mean(); print(f'WARNING: no --tau-ref; using the record mean ({a.tau_ref:.4g}). Ill-posed where the mean is small vs fluctuations.')
    A = A/a.tau_ref; X = A.ravel(); u = a.u if a.u is not None else np.quantile(X, 0.99)
    if a.xcap is None: a.xcap = X.max() + (X.max() - u); print(f'WARNING: no --xcap declared; using 2x observed excess ({a.xcap:.3g}) as a SENSITIVITY ONLY. Not a declaration (OP-20).')
    if a.xcap <= X.max(): print(f'WARNING: xcap {a.xcap:.3g} <= observed max {X.max():.3g}; the record already violates the cap.')
    C = a.xcap - u
    print(f'record: n={X.size}  tau_ref={a.tau_ref:.4g}  mean X={X.mean():.3f}  rms={X.std():.3f}  max={X.max():.2f}  P(X<0)={np.mean(X<0):.2e}  u={u:.3f}  xcap={a.xcap:.3g}  class={a.cls}')
    if np.mean(X < 0) > 0.005: print('WARNING: backflow > 0.5 %: outside the checked regime.')
    specs = [(f'exp(Theta X), Theta={T}', (lambda x, T=T: np.exp(T*x))) for T in a.theta] if a.response == 'exp' else \
            [(f'max(X-{a.offset},0)^{a.exponent}', (lambda x: np.maximum(x - a.offset, 0)**a.exponent))]
    rng = np.random.default_rng(0)
    for name, f in specs:
        R = f(X).mean(); D = f(X[X > u]).sum()/f(X).sum(); lo, hi, st = dist_interval(f, X, u, C, a.cls)
        LO, HI = lo, hi
        if a.blocks:
            edges = np.linspace(0, A.shape[0], a.blocks + 1).astype(int); blk = [A[edges[i]:edges[i+1]].ravel() for i in range(a.blocks)]
            ls, hs = [], []
            for _ in range(200):
                xb = np.concatenate([blk[i] for i in rng.integers(0, a.blocks, a.blocks)]); l, h, _ = dist_interval(f, xb, u, C, a.cls); ls.append(l); hs.append(h)
            LO, HI = min(LO, np.percentile(ls, 2.5)), max(HI, np.percentile(hs, 97.5))
        if a.delta:
            LO *= f(X - a.delta).mean()/R; HI *= f(X + a.delta).mean()/R
        S = HI/LO; v = 'BOUNDED WITHIN TOLERANCE' if S <= a.tol else ('INTERMEDIATE' if S < 2 else 'TAIL/SAMPLING-SET (factor >= 2)')
        print(f'\n{name}\n  observed mean R = {R:.5g}   D (diagnostic) = {D:.3f}   class status: {st}')
        print(f'  distributional interval [{lo:.5g}, {hi:.5g}]  ratio {hi/lo:.4g}')
        if a.blocks: print(f'  + sampling ({a.blocks} blocks)')
        if a.delta: print(f'  + discretisation (delta={a.delta})')
        print(f'  combined interval      [{LO:.5g}, {HI:.5g}]  ratio S = {S:.4g}   -> {v} (tol {a.tol})')
        if not a.delta: print('  discretisation channel NOT assessed (no --delta).')
