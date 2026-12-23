"""OP-29 fast block-resampling engine for the cap-free NBUE class. Same statistic as sufficiency_screen v3 (checked in op29_dev.py check)."""
import numpy as np
from scipy.stats import norm, t as tdist
NB = 32
class R2:   # closed-form vectorised responses with shift d
    def __init__(s, name, d=0.0): s.name, s.d = name, d
    def f(s, x): return np.exp(2*(x + s.d)) if s.name == 'exp2' else np.maximum(x + s.d - 1.5, 0)**2
    def tail(s, u, m):                      # E f(u + Exp(m)); inf if theta m >= 1
        if s.name == 'exp2':
            with np.errstate(divide='ignore'): return np.where(2*m < 1, np.exp(2*(u + s.d))/np.where(2*m < 1, 1 - 2*m, 1), np.inf)
        c = u + s.d - 1.5; mm = np.maximum(m, 1e-300)
        return np.where(c >= 0, c*c + 2*c*m + 2*m*m, 2*m*m*np.exp(np.minimum(c, 0)/mm))
class Rec:
    """Column record, NB equal contiguous blocks; stat(counts) evaluates (u, p, m, body, HI, LO) for block-count weights."""
    def __init__(s, X, resp_lo, resp_hi, q=0.99, topfrac=0.16):
        N = X.size; assert N % NB == 0; s.L = N//NB; s.q = q
        blk = np.repeat(np.arange(NB), s.L); K = int(topfrac*N)
        idx = np.argpartition(-X, K)[:K]; idx = idx[np.argsort(-X[idx], kind='stable')]
        s.x = X[idx]; s.b = blk[idx]; s.rl, s.rh = resp_lo, resp_hi
        F = lambda r: r.f(X).reshape(NB, s.L).sum(1)
        s.Tl = [F(r) for r in resp_lo]; s.Th = [F(r) for r in resp_hi]
        s.fl = [r.f(s.x) for r in resp_lo]; s.fh = [r.f(s.x) for r in resp_hi]
    def stat(s, W):
        W = np.atleast_2d(W).astype(float); n = W.sum(1)*s.L; w = W[:, s.b]; cw = np.cumsum(w, 1)
        assert (cw[:, -1] > (1 - s.q)*n + 2).all(), 'topfrac too small'
        pos = (n - 1)*s.q; j = np.floor(pos); g = pos - j       # numpy linear quantile
        rl, rh = n - j, n - j - 1                               # descending 1-based ranks
        i1 = (cw < rl[:, None]).sum(1); i2 = (cw < rh[:, None]).sum(1)
        u = s.x[i1] + g*(s.x[i2] - s.x[i1])
        ex = w*(s.x[None, :] > u[:, None]); ne = ex.sum(1); m = (ex@s.x)/ne - u; p = ne/n
        LO, HI = [], []
        for r, T, f in zip(s.rl, s.Tl, s.fl): LO.append((W@T - ex@f)/n + p*r.f(u + m))
        for r, T, f in zip(s.rh, s.Th, s.fh): HI.append((W@T - ex@f)/n + p*r.tail(u, m))
        return dict(u=u, m=m, p=p, LO=np.array(LO), HI=np.array(HI), body=np.array([(W@T - ex@f)/n for T, f in zip(s.Th, s.fh)]))
def lg(x): return np.log(x)
def jack(rec, w):
    """delete-one-block SE of m and log HI for one count vector w (blocks drawn c times count c times)."""
    J = np.repeat(w[None, :], NB, 0).astype(float); J[np.arange(NB), np.arange(NB)] -= 1; c = w.astype(float); ok = c > 0
    s = rec.stat(J[ok]); c = c[ok]; n = c.sum()
    def se(v):
        if not np.isfinite(v).all(): return np.inf, v
        mu = (c*v).sum()/n; return np.sqrt((n - 1)/n*(c*(v - mu)**2).sum()), v
    hs = [se(lg(h)) for h in s['HI']]; return se(s['m'])[0], np.array([h[0] for h in hs]), [h[1] for h in hs]
def intervals(rec, seed, nboot=1000, nt=400, methods=('M0', 'M1', 'M2', 'M3', 'M4', 'M5')):
    rng = np.random.default_rng(seed); draws = np.array([rng.integers(0, NB, NB) for _ in range(nboot)])
    W = np.zeros((nboot, NB)); np.add.at(W, (np.arange(nboot)[:, None], draws), 1)
    one = np.ones(NB); P = rec.stat(one); B = rec.stat(W); sm, slog, jv = jack(rec, one); tc = tdist.ppf(0.975, NB - 1); out = []
    if 'M4' in methods: T = np.array([jack(rec, w)[1] for w in W[:nt]]).T
    for k, r in enumerate(rec.rh):
        hi0 = P['HI'][k][0]; u, p, body, m = P['u'][0], P['p'][0], P['body'][k][0], P['m'][0]; hb = B['HI'][k]; H = {}
        pc = lambda v, q: float(np.percentile(v, q, method='higher')) if not np.isfinite(v).all() else float(np.percentile(v, q))
        H['M0'] = pc(hb, 97.5); H['M1'] = float(body + p*r.tail(u, np.percentile(B['m'], 97.5)))
        H['M2'] = float(body + p*r.tail(u, m + tc*sm)); H['M3'] = float(hi0*np.exp(tc*slog[k])) if np.isfinite(hi0) else np.inf
        if 'M4' in methods:
            with np.errstate(invalid='ignore', divide='ignore'): z = (lg(hb[:nt]) - lg(hi0))/T[k]
            z = np.where(np.isfinite(z), z, 0.0)   # infinite resample: SE infinite, no information on the lower pivot tail
            H['M4'] = float(hi0*np.exp(-np.percentile(z, 2.5)*slog[k])) if np.isfinite(hi0) else np.inf
        if 'M5' in methods:
            z0 = norm.ppf(np.clip(np.mean(hb < hi0), 1e-3, 1 - 1e-3)); v = jv[k]
            if np.isfinite(v).all():
                d = v.mean() - v; a = (d**3).sum()/(6*(d**2).sum()**1.5); zz = z0 + norm.ppf(0.975); H['M5'] = pc(hb, 100*norm.cdf(z0 + zz/(1 - a*zz)))
            else: H['M5'] = np.inf
        lo = min(P['LO'][k][0], np.percentile(B['LO'][k], 2.5)); out.append(dict(LO=float(lo), HI={a: max(b, float(hi0)) for a, b in H.items()}, point=float(hi0)))
    return out
