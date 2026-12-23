"""OP-24 per OP24_SHAPE_CONSTRAINED_RULE.md (sha f503e1bd...). usage: python -E -P op24_shape.py <out_json>
Filters/footprints copied verbatim from op10_analyze.py (relax, DTP channel), op17_tbl_temporal.py (relax, DTP tbl), op4_footprint.py (box, nodes)."""
import sys, glob, json, numpy as np
OUT = sys.argv[1]; D = 'dns_wallshear'
QS = [0.9, 0.99, 0.999]; NB = 1000; NBIN = 50000; NT = 40; THETAS = [0.5, 1.0, 2.0]
def relax_dtp(x, Tp, DTP):
    if Tp == 0: return x
    a = DTP/Tp; y = np.empty_like(x); y[0] = x[0]
    for n in range(1, len(x)): y[n] = y[n-1] + a*(x[n-1] - y[n-1])
    return y[int(np.ceil(5*Tp/DTP)):]
def box(a, nx, nz):
    if nx == 1 and nz == 1: return a.ravel()
    c = np.pad(a.cumsum(0).cumsum(1), ((1, 0), (1, 0)))
    s = c[nx:, nz:] - c[:-nx, nz:] - c[nx:, :-nz] + c[:-nx, :-nz]
    return (s/(nx*nz)).ravel()
SP = {'E1': (0.01227184630308513*998.0, 0.006135923151542565*998.0), 'E2': (0.002454369260617026*5187.0, 0.001227184630308513*5187.0)}
def nodes(l, DXP, DZP): return (1, 1) if l == 0 else (max(1, round(l/DXP)), max(1, round(l/DZP)))

def variants():
    F = sorted(glob.glob(f'{D}/channel/*.npy')); P = [np.load(f).astype(float) for f in F]; m = np.concatenate(P).mean()
    yield 'A ch1000 snap', 'raw', [p/m for p in P]
    F = sorted(glob.glob(f'{D}/channel5200/*.npy')); P = [np.load(f).astype(float) for f in F]; m = np.concatenate(P).mean()
    yield 'B ch5200 snap', 'raw', [p/m for p in P]
    W = [np.load(f'{D}/ts_channel/ts_{w}.npy').astype(np.float64)[..., 0] for w in ('bot', 'top')]
    m = np.concatenate([w.ravel() for w in W]).mean(); W = [w/m for w in W]
    Bc = [w[:, ix*10:(ix+1)*10] for w in W for ix in range(25)]; DTPc = 0.0065*0.0499*998.0
    for T in (0, 10, 50): yield 'C ch1000 ts', f'T+={T}', [relax_dtp(b, T, DTPc).ravel() for b in Bc]
    A = np.load(f'{D}/tbl_full/tbl_full.npy').astype(np.float64); DTPt = 0.25*A[..., 0].mean()
    st = A.reshape(A.shape[0], 4, 60, 2)[..., 0]; mus = st.mean((0, 2)); Wt = st/mus[None, :, None]
    Bt = [Wt[:, s, g*10:(g+1)*10] for s in range(4) for g in range(6)]
    for T in (0, 10, 50): yield 'D TBL', f'T+={T}', [relax_dtp(b, T, DTPt).ravel() for b in Bt]
    for key, d in (('E1', 'patches_channel'), ('E2', 'patches_channel5200')):
        P = [np.load(f).astype(float) for f in sorted(glob.glob(f'{D}/{d}/*.npy'))]; m = np.concatenate([p.ravel() for p in P]).mean(); P = [p/m for p in P]
        for l in (0, 50, 200):
            nx, nz = nodes(l, *SP[key]); yield f'{key} patches', f'l+={l}', [box(p, nx, nz) for p in P]

def mrl_exact(xs, cs, s):          # xs sorted ascending, cs suffix sums; mean residual life above s
    j = np.searchsorted(xs, s, side='right'); n = xs.size - j
    return (cs[j]/n - s) if n > 0 else np.nan, n

res = []; rng = np.random.default_rng(24)
for name, var, blocks in variants():
    X = np.concatenate(blocks); xs = np.sort(X); cs = np.r_[np.cumsum(xs[::-1])[::-1], 0.0]
    lo, hi = xs[0], xs[-1]; edges = np.linspace(lo, hi*(1 + 1e-12), NBIN + 1)
    Cm = np.array([np.histogram(b, edges)[0] for b in blocks], float); Sm = np.array([np.histogram(b, edges, weights=b)[0] for b in blocks])
    nb = len(blocks); idx = [rng.integers(0, nb, nb) for _ in range(NB)]
    half = nb//2; tr = np.concatenate(blocks[:half]); te = np.concatenate(blocks[half:])
    for q in QS:
        u = np.quantile(X, q); e0, n0 = mrl_exact(xs, cs, u); tmax = xs[-50] - u; tg = np.linspace(0, max(tmax, 0), NT)
        r = np.array([mrl_exact(xs, cs, u + t)[0]/e0 for t in tg])
        R = np.full((NB, NT), np.nan)
        for k, ii in enumerate(idx):
            w = np.bincount(ii, minlength=nb).astype(float); C = w @ Cm; S = w @ Sm
            Cr = np.r_[np.cumsum(C[::-1])[::-1], 0.0]; Sr = np.r_[np.cumsum(S[::-1])[::-1], 0.0]; N = Cr[0]
            jb = np.searchsorted(np.cumsum(C), q*N); ub = edges[min(jb + 1, NBIN)]
            js = np.searchsorted(edges, ub + tg, side='left'); js = np.minimum(js, NBIN)
            sv = edges[js]; cnt = Cr[js]; e = np.where(cnt >= 20, Sr[js]/np.maximum(cnt, 1) - sv, np.nan)
            R[k] = e/e[0] if np.isfinite(e[0]) and e[0] > 0 else np.nan
        valid = np.sum(np.isfinite(R), 0); p5 = np.array([np.nanpercentile(R[:, j], 5) if valid[j] >= 900 else np.nan for j in range(NT)])
        rejected = bool(np.nanmax(p5) > 1) if np.isfinite(p5).any() else None
        cov = []
        if rejected is False:
            ut = np.quantile(tr, q); mt = np.mean(tr[tr > ut] - ut); Y = te[te > ut] - ut
            for th in THETAS:
                if th*mt >= 1 or Y.size == 0: continue
                L = np.expm1(2*th*mt)/(2*th*mt); U = 1/(1 - th*mt); emp = float(np.mean(np.exp(th*Y)))
                cov.append(dict(theta=th, m_train=float(mt), L=float(L), U=float(U), test=emp, covered=bool(L <= emp <= U), narrow=bool(U/L <= 2), n_test=int(Y.size)))
        rec = dict(set=name, variant=var, q=q, n=int(X.size), u=float(u), m=float(e0), n_exc=int(n0), tmax=float(tmax), r_max=float(np.nanmax(r)),
                   t_at_rmax=float(tg[int(np.nanargmax(r))]), r_end=float(r[-1]), p5_max=float(np.nanmax(p5)) if np.isfinite(p5).any() else None,
                   rejected=rejected, coverage=cov, r_curve=[float(x) for x in r], t_grid=[float(x) for x in tg])
        res.append(rec)
        print(f'{name:15s} {var:8s} q={q:<6} u={u:.3f} m={e0:.3f} n_exc={n0:7d} r_max={rec["r_max"]:.3f}@t={rec["t_at_rmax"]:.2f} r_end={rec["r_end"]:.3f} p5max={rec["p5_max"]:.3f} NBUE {"REJECTED" if rejected else "not rejected"}'
              + ('' if not cov else '  cov ' + ' '.join(f'Th{c["theta"]}:{"Y" if c["covered"] else "N"}{"n" if c["narrow"] else "w"}({c["test"]:.3f} in [{c["L"]:.3f},{c["U"]:.3f}])' for c in cov)), flush=True)
json.dump(res, open(OUT, 'w', encoding='utf-8'), indent=1)
