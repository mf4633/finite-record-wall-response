"""Response-weighted sufficiency screen for wall-stress records (internal tool; OP-13, OP-13b, OP-14).

Question answered: does this finite wall-stress record determine the mean of a steep response
f = exp(Theta * tau/mean), and if not, how far could the answer move?

usage:
  python sufficiency_screen.py RECORD [--theta 1 2 2.5 3] [--u-grid 2.18] [--cap-factor 1.0] [--no-normalise]
  RECORD: .npy (any shape) or .csv/.txt (one column, or all numeric values).
  Values are wall shear (any units); they are divided by their mean unless --no-normalise.
  For a multi-component .npy (last axis = components), pick the streamwise one with --component.
  For spatially developing flows, normalise each homogeneous region by its own mean first.

Two thresholds (axes):
  grid      u = 2.18 (Yang et al. 2021 resolved limit for standard DNS grids; set with --u-grid for your grid)
  duration  u = the record's own 99.9th percentile
Outputs per axis and Theta:
  D       share of the response from samples above u
  kappa   Theta x mean excess above u (tail sensitivity; >= 1 means exponential-type tails diverge)
  S_typ   typical-case spread over four tail families (OP-13b closed form)
  S_cap   exact worst/best-case spread over all non-increasing tails up to the declared cap (OP-14)
  verdict
Cap: C = cap_factor x (observed max - u). cap_factor 1.0 = no extrapolation beyond the record.
Verdict rules (OP-14 revised screen):
  D <= 0.05        DETERMINED at this cap (if the cap is accepted). No D is cap-free: OP-18 found
                   D ~ 0.01 cases reaching x7 when the cap was 4x the observed excess.
  0.05 < D < 0.5   BOUNDED: answer known to within S_cap at the declared cap
  D >= 0.5         ASSUMPTION-DOMINATED if S_cap >= 2; if S_cap < 2 the threshold is not acting as
                   a tail threshold (OP-19) and the verdict is BOUNDED within S_cap
Limits: calibrated on channel and zero-pressure-gradient boundary-layer DNS only; assumes a
non-negative-dominated, monotone upper tail; untested in separated/impinging flow.
"""
import argparse, numpy as np
from scipy import integrate, special

def _weib_mgf(T, m, g, cap=np.inf):
    lam = m/special.gamma(1 + 1/g); pdf = lambda y: (g/lam)*(y/lam)**(g-1)*np.exp(T*y - (y/lam)**g)
    if not np.isfinite(cap) and g < 1: return np.inf
    if not np.isfinite(cap) and g == 1: return np.inf if T*m >= 1 else 1/(1 - T*m)
    v = integrate.quad(pdf, 0, cap, limit=500)[0]
    return v/(1 - np.exp(-(cap/lam)**g)) if np.isfinite(cap) else v

def _h(a, T): return np.expm1(T*a)/(T*a) if a > 0 else 1.0

def screen_case(X, T, u, cap_factor=1.0):
    f = np.exp(T*X); exc = X > u; D = f[exc].sum()/f.sum()
    if exc.sum() < 10: return dict(D=D, kappa=np.nan, S_typ=np.nan, S_cap=np.nan, n_exc=int(exc.sum()), verdict='TOO FEW EXCEEDANCES')
    e = X[exc] - u; m = e.mean(); kap = T*m; C = cap_factor*(X.max() - u)
    # typical-case closed form (OP-13b)
    if kap >= 1: S_typ = np.inf
    else:
        c = 2*(X.max() - u)/m; p1 = _weib_mgf(kap, 1.0, 1.0)
        r = [1.0] + [1 - D + D*_weib_mgf(kap, 1.0, g, cc)/p1 for g, cc in ((2.0, np.inf), (1.0, np.inf), (0.8, c))]
        S_typ = max(r)/min(r)
    # exact bound, monotone class (OP-14); falls back to mean-only class if 2m > C
    N = X.size; B = f[~exc].sum()/N; w = exc.sum()/N*np.exp(T*u)
    if 2*m <= C: mx, mn = 1 - 2*m/C + (2*m/C)*_h(C, T), _h(2*m, T)
    else: mx, mn = 1 - m/C + (m/C)*np.exp(T*C), np.exp(T*m)
    S_cap = (B + w*mx)/(B + w*mn)
    if D <= 0.05: v = 'DETERMINED at this cap'
    elif D < 0.5: v = f'BOUNDED within x{S_cap:.3g} at this cap'
    elif S_cap < 2: v = f'BOUNDED within x{S_cap:.3g} at this cap (D high but region well sampled; u likely not in the tail, OP-19)'
    else: v = 'ASSUMPTION-DOMINATED'
    return dict(D=D, kappa=kap, S_typ=S_typ, S_cap=S_cap, n_exc=int(exc.sum()), verdict=v)

def load(path, component=None):
    if path.endswith('.npy'):
        A = np.load(path)
        if component is not None: A = A[..., component]
        elif A.ndim >= 2 and A.shape[-1] <= 3:
            print(f'NOTE: array shape {A.shape} looks like it holds {A.shape[-1]} components in its last axis; using component 0. Override with --component.')
            A = A[..., 0]
        return A.ravel().astype(float)
    return np.loadtxt(path, delimiter=',' if path.endswith('.csv') else None, ndmin=1).ravel().astype(float)

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('record'); ap.add_argument('--theta', type=float, nargs='+', default=[1, 1.5, 2, 2.5, 3])
    ap.add_argument('--u-grid', type=float, default=2.18); ap.add_argument('--cap-factor', type=float, default=1.0)
    ap.add_argument('--no-normalise', action='store_true'); ap.add_argument('--component', type=int, default=None)
    a = ap.parse_args()
    X = load(a.record, a.component); X = X[np.isfinite(X)]; mu = X.mean()
    if not a.no_normalise: X = X/mu
    neg = np.mean(X < 0)
    print(f'record: n={X.size}  mean={mu:.4g}  I={X.std():.3f}  max={X.max():.2f}  backflow fraction={neg:.2e}  cap factor={a.cap_factor}')
    if neg > 0.005: print('WARNING: backflow > 0.5 % - outside the calibrated regime (screen assumes a positive-dominated record).')
    for name, u in (('grid', a.u_grid), ('duration', np.quantile(X, 0.999))):
        print(f'\n[{name} axis, u = {u:.3f}]')
        print(f'{"Theta":>6} {"D":>7} {"kappa":>6} {"S_typ":>9} {"S_cap":>9}  verdict')
        for T in a.theta:
            r = screen_case(X, T, u, a.cap_factor)
            print(f'{T:6.2f} {r["D"]:7.3f} {r["kappa"]:6.2f} {r["S_typ"]:9.3g} {r["S_cap"]:9.3g}  {r["verdict"]}')
