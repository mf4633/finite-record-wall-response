"""Block-resampling limits for the cap-free classes (nbue, mono_ihr); rule OP-29. Upper limit: bootstrap-t on log HI with a
delete-one-block jackknife SE (also inside each resample). Lower limit: 2.5 % percentile. Threshold re-selected everywhere."""
import numpy as np
from robust_bounds_v3 import Exp, Power

def _tail(r, u, m):
    if isinstance(r, Exp):
        ok = r.t*m < 1; return np.where(ok, r.c*np.exp(r.t*u)/np.where(ok, 1 - r.t*m, 1), np.inf)
    if isinstance(r, Power) and r.n == 2 and (m > 0).all():
        c = u - r.k; return r.c*np.where(c >= 0, c*c + 2*c*m + 2*m*m, 2*m*m*np.exp(np.minimum(c, 0)/m))
    return np.array([r.exp_tail(a, b) for a, b in zip(u, m)], float)

class BlockRecord:
    """A: (time, points). stat(W) evaluates (u, m, LO, HI) for rows of block-count weights W, using per-block prefix sums."""
    def __init__(s, A, resp, cls, q=0.99, u_fixed=None, nb=32, delta=0.0, topfrac=0.16):
        X = A.ravel(); N = X.size; e = np.linspace(0, A.shape[0], nb + 1).astype(int); w = A.shape[1]
        blk = np.repeat(np.arange(nb), np.diff(e)*w); s.nb, s.q, s.uf, s.cls = nb, q, u_fixed, cls; s.L = np.bincount(blk, minlength=nb).astype(float)
        K = min(N, max(int(topfrac*N), int((X > u_fixed).sum()) + 1 if u_fixed is not None else 0, 2))
        ix = np.argsort(-X, kind='stable') if K == N else np.argpartition(-X, K)[:K]; ix = ix[np.argsort(-X[ix], kind='stable')]
        s.x, b, s.K, s.full = X[ix], blk[ix], K, K == N
        def pre(v): P = np.zeros((K + 1, nb)); P[np.arange(1, K + 1), b] = v; return np.cumsum(P, 0)
        s.C, s.PX = pre(1.0), pre(s.x); s.r = (resp.shift(-delta), resp.shift(delta)) if delta else (resp, resp)
        s.T = [np.bincount(blk, r(X), minlength=nb) for r in s.r]; s.P = [pre(r(s.x)) for r in s.r]
    def _rank(s, W, r):
        lo, hi = np.zeros(len(W), int), np.full(len(W), s.K - 1)
        while (lo < hi).any():
            mid = (lo + hi)//2; ok = (W*s.C[mid + 1]).sum(1) >= r
            hi, lo = np.where(ok, mid, hi), np.where(ok, lo, np.minimum(mid + 1, hi))
        return lo
    def stat(s, W):
        W = np.atleast_2d(W).astype(float); n = W@s.L
        if s.uf is None:
            pos = (n - 1)*s.q; j = np.floor(pos); g = pos - j
            if not s.full and (W@s.C[-1] < n - j).any(): raise OverflowError('top set too small')
            i1, i2 = s._rank(W, n - j), s._rank(W, n - j - 1); u = s.x[i1] + g*(s.x[i2] - s.x[i1])
        else: u = np.full(len(W), float(s.uf))
        e = np.searchsorted(-s.x, -u, side='left'); ne = (W*s.C[e]).sum(1)
        if (ne == 0).any(): raise ZeroDivisionError('zero-exceedance resample')
        m = (W*s.PX[e]).sum(1)/ne - u; p = ne/n; B = [(W@T - (W*P[e]).sum(1))/n for T, P in zip(s.T, s.P)]
        tl = s.r[0](u + m) if s.cls == 'nbue' else np.array([s.r[0].H_lo(2*a, b) for a, b in zip(m, u)])
        return dict(u=u, m=m, LO=B[0] + p*tl, HI=B[1] + p*_tail(s.r[1], u, m))
    def se(s, w):
        ok = w > 0; J = np.repeat(w[None, :].astype(float), s.nb, 0); J[np.arange(s.nb), np.arange(s.nb)] -= 1
        h = s.stat(J[ok])['HI']; c = w[ok].astype(float); n = c.sum()
        if n < 2 or not np.isfinite(h).all(): return np.inf
        v = np.log(h); return float(np.sqrt((n - 1)/n*(c*(v - (c*v).sum()/n)**2).sum()))

def limits(A, resp, cls, q, u_fixed, blocks, nboot, delta, seed, nt=400):
    """(LO, HI, info). HI is inf when the plug-in bound or any delete-one bound is unbounded. Raises ZeroDivisionError on zero exceedances."""
    for tf in (0.16, 1.0):
        try:
            R = BlockRecord(A, resp, cls, q, u_fixed, blocks, delta, tf); rng = np.random.default_rng(seed)
            W = np.array([np.bincount(rng.integers(0, blocks, blocks), minlength=blocks) for _ in range(nboot)]); one = np.ones(blocks, int)
            P, B = R.stat(one), R.stat(W); h0, se0 = float(P['HI'][0]), R.se(one); lo = min(float(P['LO'][0]), float(np.percentile(B['LO'], 2.5)))
            hb = B['HI']; k = min(int(np.ceil(0.975*(nboot - 1))), nboot - 1)
            pct = float(np.percentile(hb, 97.5)) if np.isfinite(hb).all() else float(np.sort(hb)[k]); info = dict(HI0=h0, HI_percentile=max(h0, pct))
            if not (h0 > 0 and np.isfinite(h0) and np.isfinite(se0)): return lo, np.inf, info
            z = []
            for h, w in zip(hb[:nt], W[:nt]):
                s = R.se(w) if np.isfinite(h) else np.inf; z.append((np.log(h) - np.log(h0))/s if np.isfinite(s) and s > 0 else 0.0)
            return lo, max(h0, h0*float(np.exp(-np.percentile(z, 2.5)*se0))), info
        except OverflowError: continue
