"""Distributionally robust bounds on R = B + p*E[f(u+Y)] (v3, after review round 5). Analytically sharp formulas, numerically
verified on benchmark cases (op30_acceptance.py). NOT certified enclosures: double precision, no interval arithmetic.
v3 changes: Power.H uses log1p/expm1 (v2 lost up to 9e-10 relative for a/(u-kappa) between 1e-7 and 1e-4, so it returned
intervals excluding the exact value); inputs are validated; second-moment clamping is tight (1e-12) and reported in the status.
v2 (robust_bounds_v2.py; rule OP23, sha 47c764f2...) is kept unchanged for reproducibility.
v1 (robust_bounds.py) is kept unchanged for reproducibility of OP-14..OP-20; it had R4-C11 (grid-mean kernel gave false
bounds) and R4-C12 (grid LP gave false infeasibility).

Responses (convex, increasing on the support):
  Exp(theta, c)          f(x) = c*exp(theta x), theta > 0            closed-form kernel, H''' >= 0
  Power(n, kappa, c)     f(x) = c*max(x-kappa,0)^n, n >= 1          closed-form kernel, H''' >= 0 iff n >= 2
  Generic(fn)            any convex callable                        midpoint (lower) / trapezoid (upper) enclosures
  resp.shift(d) returns x -> f(x+d) in the same family (discretisation channel, review section 6).
Classes for the excess Y = X-u | X>u:
  mean      support [0,C], E[Y] = m                                 Jensen / Edmundson-Madansky
  mono      + non-increasing density (Khintchine Y = A U, E[A]=2m)   needs 2m <= C
  mono2     + E[Y^2] = s2 (E[A^2] = 3 s2)                           closed-form feasibility mu^2 <= nu <= C mu;
            two-point extremals when H''' >= 0, else grid LP labelled APPROXIMATE
  nbue      mean residual life <= m at every level, NO CAP          Y <=cx Exp(m) (derivation in OP23 rule)
  mono_ihr  non-increasing density + increasing hazard, NO CAP       [H(2m), E f(u+Exp(m))]
Bounds are suprema/infima; extremal laws may carry an atom at Y=0 (X=u), not attained by strict exceedances.
Outward rounding 1e-12 relative. Floating point, not interval arithmetic."""
import numpy as np
from scipy.optimize import linprog
import mpmath as mp

RTOL = 1e-12

class Exp:
    def __init__(s, theta, c=1.0):
        assert theta > 0, 'Exp needs theta > 0'; s.t, s.c = float(theta), float(c); s.h3 = True
    def __call__(s, x): return s.c*np.exp(s.t*np.asarray(x, float))
    def H(s, a, u):
        return s.c*np.exp(s.t*u)*(np.expm1(s.t*a)/(s.t*a) if a > 0 else 1.0)
    H_lo = H_hi = H
    def exp_tail(s, u, m):               # E f(u + Exp(m))
        return np.inf if s.t*m >= 1 else s.c*np.exp(s.t*u)/(1 - s.t*m)
    def shift(s, d): return Exp(s.t, s.c*np.exp(s.t*d))
    def __repr__(s): return f'exp({s.t:g} X)' + (f'*{s.c:.4g}' if s.c != 1 else '')

class Power:
    def __init__(s, n, kappa=0.0, c=1.0):
        assert n >= 1, 'Power needs n >= 1 (convexity)'; s.n, s.k, s.c = float(n), float(kappa), float(c); s.h3 = s.n >= 2
    def __call__(s, x): return s.c*np.maximum(np.asarray(x, float) - s.k, 0)**s.n
    def H(s, a, u):
        n, c0 = s.n, u - s.k
        if a <= 0: return float(s(u))
        if c0 >= 0:
            if c0 == 0: return s.c*a**n/(n + 1)
            z = a/c0; return s.c*c0**n*np.expm1((n + 1)*np.log1p(z))/((n + 1)*z)
        d = -c0
        return 0.0 if a <= d else s.c*(a - d)**(n+1)/((n+1)*a)
    H_lo = H_hi = H
    def exp_tail(s, u, m):
        n, c0 = s.n, u - s.k
        if m <= 0: return float(s(u))
        if c0 >= 0: return s.c*float(mp.mpf(m)**n*mp.exp(mp.mpf(c0)/m)*mp.gammainc(n+1, mp.mpf(c0)/m))
        return s.c*float(mp.exp(mp.mpf(c0)/m)*mp.mpf(m)**n*mp.gamma(n+1))
    def shift(s, d): return Power(s.n, s.k - d, s.c)
    def __repr__(s): return f'max(X-{s.k:g},0)^{s.n:g}' + (f'*{s.c:.4g}' if s.c != 1 else '')

class Generic:
    NQ = 20000
    def __init__(s, fn, name='f'): s.fn, s.name, s.h3 = fn, name, False
    def __call__(s, x): return s.fn(np.asarray(x, float))
    def H_lo(s, a, u):                   # midpoint rule <= integral for convex integrand
        if a <= 0: return float(s(u))
        v = (np.arange(s.NQ) + 0.5)/s.NQ; return float(np.mean(s(u + a*v)))
    def H_hi(s, a, u):                   # trapezoid rule >= integral for convex integrand
        if a <= 0: return float(s(u))
        y = s(u + a*np.linspace(0, 1, s.NQ + 1)); return float((y[1:-1].sum() + 0.5*(y[0] + y[-1]))/s.NQ)
    def exp_tail(s, u, m): return None
    def shift(s, d): return Generic(lambda x, fn=s.fn, d=d: fn(x + d), f'{s.name}(x{d:+g})')
    def __repr__(s): return s.name

def _out(lo, hi): return lo - RTOL*abs(lo), hi + RTOL*abs(hi)

def tail_bounds(r, u, m, C=None, cls='mono', s2=None):
    """(Emin, Emax, status) for E f(u+Y) over the class. status in ok | APPROXIMATE | UNBOUNDED | INFEASIBLE ..."""
    if not all(np.isfinite(v) for v in (u, m) + tuple(v for v in (C, s2) if v is not None)): return np.nan, np.nan, 'INVALID (non-finite input)'
    if m < 0 or (C is not None and C <= 0) or (s2 is not None and s2 < 0): return np.nan, np.nan, 'INFEASIBLE (needs m >= 0, C > 0, s2 >= 0)'
    if cls in ('nbue', 'mono_ihr'):
        hi = r.exp_tail(u, m)
        lo = float(r(u + m)) if cls == 'nbue' else r.H_lo(2*m, u)
        if hi is None: return lo, np.nan, 'APPROXIMATE (no closed-form exponential tail for a generic response)'
        if not np.isfinite(hi): return lo, np.inf, 'UNBOUNDED (theta*m >= 1)'
        return (*_out(lo, hi), 'ok')
    if C is None: return np.nan, np.nan, 'INFEASIBLE (class needs a declared cap)'
    if cls == 'mean':
        if m > C*(1 + RTOL): return np.nan, np.nan, 'INFEASIBLE (m > C)'
        m = min(m, C); return (*_out(float(r(u + m)), (1 - m/C)*float(r(u)) + (m/C)*float(r(u + C))), 'ok')
    mu = 2*m
    if mu > C*(1 + RTOL): return np.nan, np.nan, f'INFEASIBLE (class empty: 2m = {mu:.4g} > C = {C:.4g})'
    mu = min(mu, C)
    if cls == 'mono':
        return (*_out(r.H_lo(mu, u), (1 - mu/C)*float(r(u)) + (mu/C)*r.H_hi(C, u)), 'ok')
    if cls == 'mono2':
        if s2 is None: return np.nan, np.nan, 'INFEASIBLE (class needs a second moment)'
        nu = 3*s2
        if nu < mu**2*(1 - RTOL) or nu > C*mu*(1 + RTOL):
            return np.nan, np.nan, f'INFEASIBLE (needs mu^2 <= nu <= C mu: {mu**2:.6g} <= {nu:.6g} <= {C*mu:.6g})'
        nu = min(max(nu, mu**2), C*mu)
        if mu == 0: v = float(r(u)); return (*_out(v, v), 'ok')
        if r.h3:
            t, q = nu/mu, mu**2/nu
            lo = (1 - q)*r.H(0, u) + q*r.H(t, u)
            if mu >= C: hi = r.H(C, u)
            else:
                s_ = (C*mu - nu)/(C - mu); q2 = (mu - s_)/(C - s_) if C > s_ else 0.0
                hi = (1 - q2)*r.H(s_, u) + q2*r.H(C, u)
            return (*_out(lo, hi), 'ok')
        a = np.unique(np.r_[np.linspace(0, C, 2001), nu/mu, (C*mu - nu)/max(C - mu, 1e-300), mu])
        a = a[(a >= 0) & (a <= C)]
        Aeq = np.vstack([np.ones_like(a), a, a**2]); beq = [1.0, mu, nu]
        l = linprog([r.H_lo(x, u) for x in a], A_eq=Aeq, b_eq=beq, bounds=(0, None), method='highs')
        h = linprog([-r.H_hi(x, u) for x in a], A_eq=Aeq, b_eq=beq, bounds=(0, None), method='highs')
        st = 'APPROXIMATE (grid LP; H\'\'\' sign not established for this response)'
        return (l.fun if l.success else np.nan), (-h.fun if h.success else np.nan), st + ('' if l.success and h.success else '; LP failed')
    raise ValueError(cls)

def bounds(r, B, p, u, m, C=None, cls='mono', s2=None):
    if not (np.isfinite(B) and 0 <= p <= 1): return np.nan, np.nan, 'INVALID (needs finite B and 0 <= p <= 1)'
    lo, hi, st = tail_bounds(r, u, m, C, cls, s2)
    return B + p*lo, B + p*hi, st

def from_record(r, X, u, C=None, cls='mono', delta=0.0):
    """Distributional (+ discretisation if delta > 0) interval from a record X (already X = tau/tau_ref).
    Lower bound uses x -> f(x - delta), upper uses x -> f(x + delta), each optimised over the class (review section 6)."""
    X = np.asarray(X, float).ravel()
    if X.size == 0 or not np.isfinite(X).all() or not np.isfinite(u): raise ValueError('record and threshold must be finite and non-empty')
    if not (np.isfinite(delta) and delta >= 0): raise ValueError(f'delta must be finite and >= 0 (got {delta})')
    exc = X > u; N = X.size
    if exc.sum() == 0: return dict(status='NO EXCEEDANCES above u', R_obs=float(np.mean(r(X))))
    e = X[exc] - u; m, s2, p = e.mean(), np.mean(e**2), exc.sum()/N
    rl, rh = (r.shift(-delta), r.shift(delta)) if delta else (r, r)
    lo, _, st1 = bounds(rl, rl(X[~exc]).sum()/N, p, u, m, C, cls, s2)
    _, hi, st2 = bounds(rh, rh(X[~exc]).sum()/N, p, u, m, C, cls, s2)
    st = st1 if st1 == st2 else f'{st1} | {st2}'
    return dict(R_obs=float(np.mean(r(X))), R_min=lo, R_max=hi, status=st, p=p, m=m, s2=s2, u=u,
                D=float(r(X[exc]).sum()/r(X).sum()))
