"""Distributionally robust bounds on E[f(X)] for a convex response f (round-3 review, sections 1.2, 1.3, 2.3, 5).
Setting: the record fixes the law below threshold u (contribution B = E[f(X) 1{X<=u}]) and p = P(X>u);
the excess Y = X-u | X>u is constrained by a declared class on [0, C].
Classes:
  'mean'      Y in [0,C], E[Y] = m                                   (Jensen / Edmundson-Madansky)
  'mono'      plus non-increasing density (Khintchine: Y = A U)      requires 2m <= C, else INFEASIBLE
  'mono2'     plus E[Y^2] = s2 (=> E[A] = 2m, E[A^2] = 3 s2)         LP over the law of A on a grid
Bounds are suprema/infima: the extremal laws may include an atom at Y = 0 (X = u), approached but not
attained by strict exceedances (review 1.2).
Returns (R_min, R_max, status) where R = B + p * E[f(u+Y)]."""
import numpy as np
from scipy.optimize import linprog
GRID = np.linspace(0, 1, 4001)
def H(f, u, a):                                   # H(a;u) = int_0^1 f(u + a v) dv, convex in a for convex f
    return np.mean(f(u + a*GRID)) if a > 0 else float(f(u))
def bounds(f, B, p, u, m, C, cls='mono', s2=None, na=801):
    if cls == 'mean':
        if m > C: return np.nan, np.nan, 'INFEASIBLE (m > C)'
        lo = f(u + m); hi = (1 - m/C)*f(u) + (m/C)*f(u + C)
        return B + p*lo, B + p*hi, 'ok'
    if 2*m > C: return np.nan, np.nan, 'INFEASIBLE (monotone class needs 2m <= C)'
    if cls == 'mono':
        lo = H(f, u, 2*m); hi = (1 - 2*m/C)*f(u) + (2*m/C)*H(f, u, C)
        return B + p*lo, B + p*hi, 'ok'
    if cls == 'mono2':
        a = np.linspace(0, C, na); h = np.array([H(f, u, x) for x in a])
        Aeq = np.vstack([np.ones_like(a), a, a**2]); beq = np.array([1.0, 2*m, 3*s2])
        r1 = linprog(h, A_eq=Aeq, b_eq=beq, bounds=(0, None), method='highs')
        r2 = linprog(-h, A_eq=Aeq, b_eq=beq, bounds=(0, None), method='highs')
        if not (r1.success and r2.success): return np.nan, np.nan, 'INFEASIBLE (moments incompatible with monotone class on [0,C])'
        return B + p*r1.fun, B + p*(-r2.fun), 'ok'
    raise ValueError(cls)
def from_record(f, X, u, C, cls='mono'):
    exc = X > u; N = X.size; e = X[exc] - u
    B = f(X[~exc]).sum()/N; p = exc.sum()/N; m = e.mean(); s2 = np.mean(e**2)
    lo, hi, st = bounds(f, B, p, u, m, C, cls, s2)
    return dict(R_obs=f(X).mean(), R_min=lo, R_max=hi, S_C=hi/lo if st == 'ok' else np.nan, status=st, D=f(X[exc]).sum()/f(X).sum(), p=p, m=m)
