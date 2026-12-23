"""Response-specific uncertainty bounds for a wall-stress record (internal tool, v5, round-5 review; v3 and v4 kept).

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
                  Cap-free shape classes (no --xcap needed): nbue (mean residual life never exceeds the mean excess)
                  and mono_ihr (non-increasing density + increasing hazard). Finite for exp only when Theta*m < 1.
                  These are ASSUMPTIONS about the unseen tail; OP-24 tests whether records are consistent with them.
  sampling        (--blocks N) block bootstrap over N contiguous time blocks, --nboot resamples (default 2000);
                  the threshold rule (quantile --q) is re-applied inside every resample; C (absolute cap) fixed.
                  Any resample with no exceedances -> NO VERDICT (p = 0 is a plug-in, not a bound).
  discretisation  (--delta d) declared bound |X_true - X| <= d: lower = min over class of E f(X-d), upper = max
                  over class of E f(X+d), body and tail both recomputed (v2 scaled endpoints: wrong except for exp).
                  v4 (OP-29): cap-free classes use a bootstrap-t upper limit on log HI (capfree_limits.py). v3 kept the
                  plug-in HI when the bootstrap limit was infinite (NaN), i.e. it failed open; now NO VERDICT.
                  Those cap-free limits are EXPERIMENTAL: OP-29 found 76-91 % coverage for steep exponential responses.
v5: invalid inputs raise ValueError; an interval that is not 0 < LO <= HI < inf gets NO VERDICT; any verdict names the
uncertainty channels that were NOT assessed (delta=None or blocks=0), because it is then not an adequacy verdict.
Fail-closed (v3-v5): NO VERDICT if the cap is undeclared (for capped classes), the cap <= observed max, the class is
infeasible or unbounded, a lower bound is <= 0, or the sampling channel hit zero-exceedance resamples. Error exit if
tau_ref <= 0 or the power exponent < 1.
Verdict: from the combined ratio S = R_max/R_min against a user tolerance (--tol, default 1.25):
  S <= tol  BOUNDED WITHIN TOLERANCE | tol < S < 2 INTERMEDIATE | S >= 2 TAIL/SAMPLING-SET (factor >= 2).
The response share D above u is printed as a diagnostic only (round-3 review: D does not decide adequacy).
Limits: calibrated/checked on canonical channel and boundary-layer DNS only. Signed (sinh) responses need
positive and negative parts bounded separately - not supported. Not a validation of any material law.
"""
import argparse, sys, numpy as np
from robust_bounds_v3 import Exp, Power, from_record
from capfree_limits import limits as capfree_limits

def load(path, component=None):
    if path.endswith('.npy'):
        A = np.load(path)
        if component is not None: A = A[..., component]
        elif A.ndim >= 2 and A.shape[-1] <= 3:
            print(f'NOTE: shape {A.shape}: last axis treated as components; using 0 (override --component).'); A = A[..., 0]
        return A.reshape(A.shape[0], -1).astype(float)
    return np.loadtxt(path, delimiter=',' if path.endswith('.csv') else None, ndmin=1).astype(float).reshape(-1, 1)

CAPPED = ('mono', 'mean', 'mono2')

def screen(A, resp, xcap, cls, q, u_fixed=None, blocks=0, nboot=2000, delta=None, tol=1.25, seed=0):
    """Returns dict with interval, ratio, verdict and reasons. A: (time, points) array of X = tau/tau_ref."""
    A = np.asarray(A, float)
    if A.ndim != 2 or A.size == 0 or not np.isfinite(A).all(): raise ValueError('record must be a finite (time, points) array')
    if u_fixed is None and not 0 < q < 1: raise ValueError(f'q must be in (0, 1), got {q}')
    if not all(np.isfinite(v) for v in (u_fixed, xcap, delta) if v is not None): raise ValueError('u, xcap and delta must be finite')
    if delta is not None and delta < 0: raise ValueError(f'delta must be >= 0 (got {delta})')
    if not (np.isfinite(tol) and tol >= 1): raise ValueError(f'tol must be >= 1 (got {tol})')
    if blocks != int(blocks) or blocks < 0 or blocks == 1 or blocks > A.shape[0]: raise ValueError(f'blocks must be 0 or 2..{A.shape[0]} (got {blocks})')
    missing = [n for n, no in (('sampling', not blocks), ('discretisation', delta is None)) if no]; delta = delta or 0.0
    X = A.ravel(); u = u_fixed if u_fixed is not None else np.quantile(X, q); why = []
    C = None
    if cls in CAPPED:
        if xcap is None: why.append('no cap declared for a capped class')
        elif xcap <= X.max(): why.append(f'declared cap {xcap:.4g} <= observed max {X.max():.4g}')
        else: C = xcap - u
    out = dict(u=u, C=C)
    if why: out.update(verdict='NO VERDICT', reasons=why); return out
    d = from_record(resp, X, u, C, cls, delta); out.update(d)
    LO, HI = d.get('R_min', np.nan), d.get('R_max', np.nan)
    if d['status'] != 'ok': why.append(f"class status: {d['status']}")
    if blocks and not why and cls not in CAPPED:
        try: LO, HI, info = capfree_limits(A, resp, cls, q, u_fixed, blocks, nboot, delta, seed); out.update(info); out['nboot_used'] = nboot
        except ZeroDivisionError: why.append('a resample had no exceedances')
    elif blocks and not why:
        rng = np.random.default_rng(seed); edges = np.linspace(0, A.shape[0], blocks + 1).astype(int)
        blk = [A[edges[i]:edges[i+1]].ravel() for i in range(blocks)]; ls, hs, zero = [], [], 0
        for _ in range(nboot):
            xb = np.concatenate([blk[i] for i in rng.integers(0, blocks, blocks)])
            ub = u_fixed if u_fixed is not None else np.quantile(xb, q)
            Cb = (xcap - ub) if cls in CAPPED else None
            if Cb is not None and xb.max() >= xcap: continue
            db = from_record(resp, xb, ub, Cb, cls, delta)
            if 'R_min' not in db: zero += 1; continue
            ls.append(db['R_min']); hs.append(db['R_max'])
        if zero: why.append(f'{zero} of {nboot} resamples had no exceedances')
        if ls:
            pl, ph = np.percentile(ls, 2.5), np.percentile(hs, 97.5)
            if np.isfinite(pl) and np.isfinite(ph): LO, HI = min(LO, pl), max(HI, ph)
            else: HI = np.inf; why.append('bootstrap limit not finite')
        out['nboot_used'] = len(ls)
    if not LO <= HI: why.append('interval inverted or undefined')
    if not (LO > 0): why.append('lower bound <= 0: ratio undefined')
    if not np.isfinite(HI): why.append('upper bound infinite')
    out.update(LO=LO, HI=HI)
    if why: out.update(verdict='NO VERDICT', reasons=why); return out
    S = HI/LO; out['S'] = S
    out['verdict'] = 'BOUNDED WITHIN TOLERANCE' if S <= tol else ('INTERMEDIATE' if S < 2 else 'TAIL/SAMPLING-SET (factor >= 2)')
    if missing: out['verdict'] += f' [NOT ASSESSED: {", ".join(missing)}]'
    out['reasons'] = []; return out

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('record'); ap.add_argument('--component', type=int); ap.add_argument('--tau-ref', type=float)
    ap.add_argument('--xcap', type=float, help='absolute cap on X (declared, not from this record)')
    ap.add_argument('--q', type=float, default=0.99, help='threshold quantile (re-applied in each resample)')
    ap.add_argument('--u', type=float, help='fixed threshold (overrides --q)')
    ap.add_argument('--cls', default='mono', choices=['mono', 'mean', 'mono2', 'nbue', 'mono_ihr'])
    ap.add_argument('--response', default='exp', choices=['exp', 'power']); ap.add_argument('--theta', type=float, nargs='+', default=[1, 2, 3])
    ap.add_argument('--exponent', type=float, default=1.5); ap.add_argument('--offset', type=float, default=1.0)
    ap.add_argument('--blocks', type=int, default=0); ap.add_argument('--nboot', type=int, default=2000)
    ap.add_argument('--delta', type=float, default=None); ap.add_argument('--tol', type=float, default=1.25)
    a = ap.parse_args(argv)
    if a.tau_ref is None: sys.exit('ERROR: --tau-ref is required (a positive, dimensionally fixed reference stress).')
    if not a.tau_ref > 0: sys.exit(f'ERROR: tau_ref must be positive (got {a.tau_ref}).')
    if a.response == 'power' and a.exponent < 1: sys.exit(f'ERROR: power exponent {a.exponent} < 1 is not convex; bounds do not apply.')
    if a.response == 'exp' and min(a.theta) <= 0: sys.exit('ERROR: Theta must be positive.')
    A = load(a.record, a.component)/a.tau_ref; X = A.ravel()
    print(f'record: n={X.size}  tau_ref={a.tau_ref:.4g}  mean X={X.mean():.3f}  rms={X.std():.3f}  max={X.max():.3f}  P(X<0)={np.mean(X<0):.2e}  class={a.cls}  xcap={a.xcap}')
    if np.mean(X < 0) > 0.005: print('WARNING: backflow > 0.5 %: outside the checked regime.')
    resps = [Exp(T) for T in a.theta] if a.response == 'exp' else [Power(a.exponent, a.offset)]
    results = []
    for r in resps:
        o = screen(A, r, a.xcap, a.cls, a.q, a.u, a.blocks, a.nboot, a.delta, a.tol); results.append(o)
        print(f'\n{r}   u={o["u"]:.4g}')
        if 'R_obs' in o: print(f'  observed mean R = {o["R_obs"]:.5g}   D (diagnostic only) = {o.get("D", np.nan):.3f}   class status: {o.get("status")}')
        if 'LO' in o: print(f'  interval [{o["LO"]:.5g}, {o["HI"]:.5g}]' + (f'  ratio S = {o["S"]:.4g}' if 'S' in o else ''))
        print(f'  -> {o["verdict"]}' + (f'  ({"; ".join(o["reasons"])})' if o['reasons'] else f' (tol {a.tol})'))
        if a.delta is None: print('  discretisation channel NOT assessed (no --delta).')
        if not a.blocks: print('  sampling channel NOT assessed (no --blocks).')
    return results

if __name__ == '__main__':
    main()
