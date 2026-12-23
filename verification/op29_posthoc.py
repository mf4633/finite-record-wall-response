"""POST HOC (not preregistered): Set A/B exp(2X), delta=0 coverage against the true Theta*m at the 99 % threshold."""
import json, os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE]
from op29_confirm import LAWS
from scipy.integrate import quad
from scipy.stats import beta
J = json.load(open(os.path.join(HERE, 'op29_results.json'))); tm = {}
for l, (a, D) in LAWS.items():
    u = D.ppf(.99); tm[l] = 2*quad(D.sf, u, np.inf)[0]/.01
for s in sorted(J['summary'], key=lambda s: tm[s['cfg'][1]]):
    st, l, N, tc, d, r = s['cfg']
    if st == 'D' or d or r != 'exp2': continue
    k, n = s['misses'], s['verdicts']; print(f"{l:4s} theta*m {tm[l]:.3f} N {N:6d} tc {tc} blocks/tc {N/32/tc:5.1f} cov {s['cov']:.3f} [{beta.ppf(.025, n-k, k+1):.3f}, {beta.ppf(.975, n-k+1, k):.3f}] NV {s['nv']:.3f}")
p = [s['cov'] for s in J['summary'] if s['cfg'][5] == 'pow2' and s['cfg'][0] != 'D']; print('pow2 min/max coverage over', len(p), 'configs', min(p), max(p))
print('configs < 0.90:', [s['cfg'] for s in J['summary'] if s['cov'] < .9])
