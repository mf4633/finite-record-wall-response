"""OP-23 per OP23_CERTIFIED_BOUNDS_RULE.md (sha 47c764f2...). Usage: python -E -P op23_certified.py <scratch_dir> <out_json>"""
import sys, os, json, io, contextlib, numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, linprog
from scipy.stats import norm
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'tools'))
import robust_bounds_v3 as rb
from robust_bounds_v3 import Exp, Power, Generic, tail_bounds, from_record
SCR, OUT = sys.argv[1], sys.argv[2]
res = {}; rel = lambda a, b: abs(a - b)/max(abs(b), 1e-300)
inside = lambda x, lo, hi: lo <= x <= hi

# T1
lo, hi, st = tail_bounds(Power(2, 0), 0, 1.0, 2.0, 'mono'); res['T1'] = dict(L=lo, U=hi, exact=4/3, status=st, pass_=bool(st == 'ok' and inside(4/3, lo, hi)))
# T2
A0 = 0.500625; r = Exp(2); lo, hi, st = tail_bounds(r, 0, A0/2, 1.0, 'mono2', A0**2/3); ex = r.H(A0, 0)
res['T2'] = dict(L=lo, U=hi, exact=ex, status=st, pass_=bool(st == 'ok' and inside(ex, lo, hi) and rel(lo, ex) < 1e-9 and rel(hi, ex) < 1e-9))
# T3
d = from_record(Power(1, 2), np.array([1., 4.]), 0.0, 10.0, 'mean', delta=0.25)
res['T3'] = dict(L=d['R_min'], U=d['R_max'], admissible_true=0.25, status=d['status'], pass_=bool(d['status'] == 'ok' and inside(0.25, d['R_min'], d['R_max'])))
# T4 / T5
rng = np.random.default_rng(23); t4 = []; t5_ok = True; t5_n = 0; lp_gap = []
for i in range(200):
    th = [0.5, 2, 5][i % 3]; C = rng.uniform(0.5, 5); mu = rng.uniform(0.05, 0.95)*C; nu = rng.uniform(mu**2, C*mu)
    r = Exp(th); lo, hi, st = tail_bounds(r, 0, mu/2, C, 'mono2', nu/3)
    t, q = nu/mu, mu**2/nu; s_ = (C*mu - nu)/(C - mu); q2 = (mu - s_)/(C - s_)
    adm = (0 <= t <= C*(1+1e-12) and 0 <= q <= 1 and -1e-12 <= s_ <= C and 0 <= q2 <= 1 and
           abs((1-q2)*s_ + q2*C - mu) < 1e-9*C and abs((1-q2)*s_**2 + q2*C**2 - nu) < 1e-9*C*C)
    Lx = (1-q)*r.H(0, 0) + q*r.H(t, 0); Ux = (1-q2)*r.H(s_, 0) + q2*r.H(C, 0)
    t4.append(bool(st == 'ok' and adm and rel(lo, Lx) < 1e-9 and rel(hi, Ux) < 1e-9))
    a = np.r_[np.linspace(0, C, 4001)]; h = np.array([r.H(x, 0) for x in a]); Aeq = np.vstack([np.ones_like(a), a, a**2])
    l1 = linprog(h, A_eq=Aeq, b_eq=[1, mu, nu], bounds=(0, None), method='highs'); h1 = linprog(-h, A_eq=Aeq, b_eq=[1, mu, nu], bounds=(0, None), method='highs')
    if l1.success and h1.success: lp_gap.append((l1.fun - lo)/lo); lp_gap.append((hi + h1.fun)/hi)
    found = 0; tries = 0
    while found < 50 and tries < 20000:
        tries += 1; x = np.sort(rng.uniform(0, C, 3)); M = np.vstack([np.ones(3), x, x**2])
        try: w = np.linalg.solve(M, [1, mu, nu])
        except np.linalg.LinAlgError: continue
        if (w < 0).any(): continue
        found += 1; v = float(w @ np.array([r.H(xx, 0) for xx in x]))
        if not inside(v, lo, hi): t5_ok = False
    t5_n += found
res['T4'] = dict(cases=200, attained=int(sum(t4)), lp_grid_inside_min_rel_margin=float(min(lp_gap)) if lp_gap else None, pass_=bool(all(t4)))
res['T5'] = dict(laws_tested=t5_n, pass_=bool(t5_ok and t5_n >= 200*50*0.9))
# T6
r = Exp(2); C, mu = 2.0, 0.8; ok = []
lo, hi, st = tail_bounds(r, 0, mu/2, C, 'mono2', mu**2/3); ok.append(st == 'ok' and rel(lo, r.H(mu, 0)) < 1e-9 and rel(hi, r.H(mu, 0)) < 1e-9)
v = (1 - mu/C)*r.H(0, 0) + (mu/C)*r.H(C, 0); lo, hi, st = tail_bounds(r, 0, mu/2, C, 'mono2', C*mu/3); ok.append(st == 'ok' and rel(lo, v) < 1e-9 and rel(hi, v) < 1e-9)
lo, hi, st = tail_bounds(r, 0, C/2, C, 'mono'); ok.append(st == 'ok' and rel(lo, r.H(C, 0)) < 1e-9 and rel(hi, r.H(C, 0)) < 1e-9)
res['T6'] = dict(checks=[bool(x) for x in ok], pass_=bool(all(ok)))
# T7
m = 0.4; t7 = []; det = []
for th in (0.5, 1.0, 2.0):
    r = Exp(th); Ln, Un, sn = tail_bounds(r, 0, m, None, 'nbue'); Lm, Um, sm = tail_bounds(r, 0, m, None, 'mono_ihr')
    expo = 1/(1 - th*m); unif = r.H(2*m, 0)
    lam = brentq(lambda l: (1/l - 2*m/np.expm1(l*2*m)) - m, 1e-6, 100) if False else None
    # truncated exponential on [0, b] with b = 4m, rate solved for mean m
    b = 4*m; mean_te = lambda l: 1/l - b/np.expm1(l*b); lt = brentq(lambda l: mean_te(l) - m, 1e-8, 1e3)
    te = quad(lambda y: np.exp(th*y)*lt*np.exp(-lt*y)/(-np.expm1(-lt*b)), 0, b)[0]
    sg = m*np.sqrt(np.pi/2); hn = 2*np.exp(th**2*sg**2/2)*norm.cdf(th*sg)
    wb = {k: quad(lambda y, k=k, L=lamk: (k/L)*(y/L)**(k-1)*np.exp(th*y - (y/L)**k), 0, 40*m, limit=200)[0]
          for k, lamk in ((1.5, m/__import__('math').gamma(1+1/1.5)), (3, m/__import__('math').gamma(1+1/3)))}
    ga = {k: (1 - th*m/k)**(-k) for k in (2, 4)}
    c = [sn == 'ok', sm == 'ok', rel(Un, expo) < 1e-9, rel(Um, expo) < 1e-9, rel(Lm, unif) < 1e-9,
         inside(te, Lm, Um), inside(hn, Lm, Um)] + [bool(np.isfinite(v)) and inside(v, Ln, Un) for v in list(wb.values()) + list(ga.values())]
    t7.append(all(c)); det.append(dict(theta=th, nbue=[Ln, Un], mono_ihr=[Lm, Um], trunc_exp=te, half_normal=hn, weibull=wb, gamma=ga, checks=[bool(x) for x in c]))
_, U3, s3 = tail_bounds(Exp(3.0), 0, m, None, 'nbue'); t7.append(s3.startswith('UNBOUNDED') and U3 == np.inf)
res['T7'] = dict(detail=det, unbounded_at_theta3=s3, pass_=bool(all(t7)))
# T8
u, m, C = 0.3, 0.5, 2.0; g = Generic(np.cosh, 'cosh'); Hx = lambda a: (np.sinh(u + a) - np.sinh(u))/a
lo, hi, st = tail_bounds(g, u, m, C, 'mono'); ex_lo = Hx(2*m); ex_hi = (1 - 2*m/C)*np.cosh(u) + (2*m/C)*Hx(C)
res['T8'] = dict(L=lo, U=hi, exact_lo=ex_lo, exact_hi=ex_hi, pass_=bool(st == 'ok' and lo <= ex_lo and ex_hi <= hi))
# T9
import sufficiency_screen as ss
rec = os.path.join(SCR, 'op23_rec.npy'); np.save(rec, np.random.default_rng(9).gamma(4, 0.25, 20000) + 0.2)
def run(argv):
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf): r = ss.main(argv)
        return [o['verdict'] for o in r]
    except SystemExit as e: return f'EXIT: {e}'
t9 = dict(no_cap=run([rec, '--tau-ref', '1', '--theta', '1']), cap_below_max=run([rec, '--tau-ref', '1', '--xcap', '2', '--theta', '1']),
          tau_ref_neg=run([rec, '--tau-ref', '-1', '--xcap', '9']), exponent_half=run([rec, '--tau-ref', '1', '--xcap', '9', '--response', 'power', '--exponent', '0.5']),
          sanity_good=run([rec, '--tau-ref', '1', '--xcap', '9', '--theta', '1']))
t9['pass_'] = bool(t9['no_cap'] == ['NO VERDICT'] and t9['cap_below_max'] == ['NO VERDICT'] and str(t9['tau_ref_neg']).startswith('EXIT')
                   and str(t9['exponent_half']).startswith('EXIT') and t9['sanity_good'][0] != 'NO VERDICT')
res['T9'] = t9
# T10 (documentation only)
sys.path.insert(0, HERE); import robust_bounds as v1
l1, h1, _ = v1.bounds(lambda y: y**2, 0, 1, 0, 1.0, 2.0, 'mono')
s2 = v1.bounds(np.exp, 0, 1, 0, A0/2, 1.0, 'mono2', A0**2/3)[2]
res['T10'] = dict(v1_T1=[l1, h1], v1_T1_excludes_exact=bool(not (l1 <= 4/3 <= h1)), v1_T2_status=s2, v1_T3_lower=0.5*(f := (lambda x: np.maximum(x - 2, 0)))(np.array([0.75, 3.75])).mean()/f(np.array([1., 4.])).mean())
res['VERDICT'] = 'PASS' if all(res[k]['pass_'] for k in ['T1', 'T2', 'T3', 'T4', 'T5', 'T6', 'T7', 'T8', 'T9']) else 'FAIL'
json.dump(res, open(OUT, 'w', encoding='utf-8'), indent=1, default=float)
for k, v in res.items(): print(k, v if k in ('VERDICT',) else {kk: vv for kk, vv in v.items() if kk in ('pass_', 'status', 'L', 'U', 'attained', 'laws_tested', 'lp_grid_inside_min_rel_margin', 'v1_T1', 'v1_T2_status', 'v1_T3_lower', 'no_cap', 'cap_below_max', 'tau_ref_neg', 'exponent_half', 'sanity_good', 'unbounded_at_theta3')})
