"""OP-29 engine v2: same statistic as op29_lib.Rec, via per-block prefix sums + bisection (checked equal in __main__)."""
import numpy as np
import op29_lib as L
from op29_lib import NB, R2
class Rec(L.Rec):
    def __init__(s, X, resp_lo, resp_hi, q=0.99, topfrac=0.16):
        super().__init__(X, resp_lo, resp_hi, q, topfrac); K = s.x.size
        def pre(v):
            A = np.zeros((K + 1, NB)); A[np.arange(1, K + 1), s.b] = v; return np.cumsum(A, 0)
        s.C, s.PX = pre(1.0), pre(s.x); s.Pl = [pre(f) for f in s.fl]; s.Ph = [pre(f) for f in s.fh]; s.K = K
    def _rank(s, W, r):                      # first index i with weighted count of x[0..i] >= r
        lo = np.zeros(len(W), int); hi = np.full(len(W), s.K - 1)
        while (lo < hi).any():
            mid = (lo + hi)//2; ok = (W*s.C[mid + 1]).sum(1) >= r; hi = np.where(ok, mid, hi); lo = np.where(ok, lo, np.minimum(mid + 1, hi))
        return lo
    def stat(s, W):
        W = np.atleast_2d(W).astype(float); n = W.sum(1)*s.L
        assert (W@s.C[-1] > (1 - s.q)*n + 2).all(), 'topfrac too small'
        pos = (n - 1)*s.q; j = np.floor(pos); g = pos - j
        i1, i2 = s._rank(W, n - j), s._rank(W, n - j - 1); u = s.x[i1] + g*(s.x[i2] - s.x[i1])
        e = np.searchsorted(-s.x, -u, side='left')          # number of top entries with x > u
        ne = (W*s.C[e]).sum(1); m = (W*s.PX[e]).sum(1)/ne - u; p = ne/n; LO, HI, BD = [], [], []
        for r, T, P in zip(s.rl, s.Tl, s.Pl): LO.append((W@T - (W*P[e]).sum(1))/n + p*r.f(u + m))
        for r, T, P in zip(s.rh, s.Th, s.Ph): b = (W@T - (W*P[e]).sum(1))/n; BD.append(b); HI.append(b + p*r.tail(u, m))
        return dict(u=u, m=m, p=p, LO=np.array(LO), HI=np.array(HI), body=np.array(BD))
if __name__ == '__main__':
    import time; from op29_dev import record
    rs = [R2('exp2', .05), R2('pow2', .05)]; rng = np.random.default_rng(0); W = np.array([np.bincount(rng.integers(0, NB, NB), minlength=NB) for _ in range(200)])
    for law in ('G4', 'G15', 'E30'):
        for N in (2**14, 2**16):
            X = record(law, N, 11); a, b = L.Rec(X, rs, rs), Rec(X, rs, rs); A, B = a.stat(W), b.stat(W)
            d = max(float(np.max(np.abs(np.where(A[k] == B[k], 0, A[k]/B[k] - 1)))) for k in A)
            t = time.time(); L.intervals(b, 1); print(law, N, 'max rel diff', d, 'time all methods', round(time.time() - t, 3))
