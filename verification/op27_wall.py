"""OP-27 per OP27_WALL_EXTRAPOLATION_RULE.md (sha b481ca07...). usage: python -E -P op27_wall.py <data_dir> <out_json>
Parsing: `section` from OP21_files/code/op22.py (verbatim exec); column indices as OP-21 (after u5 fix). SDP: sdp() from op25_sdp.py (verbatim exec)."""
import sys, os, re, json, numpy as np
DATA, OUT = sys.argv[1], sys.argv[2]; HERE = os.path.dirname(os.path.abspath(__file__))
_argv = sys.argv; sys.argv = ['x', DATA, 'NUL']
exec(open(os.path.join(HERE, 'OP21_files/code/op22.py'), encoding='utf-8').read().split('def feasible_lp')[0])
sys.argv = ['x', os.path.join(HERE, 'OP21_files/output/op21_results.json'), os.path.join(HERE, 'OP21_files/output/op22_results.json'), 'NUL']
exec(open(os.path.join(HERE, 'op25_sdp.py'), encoding='utf-8').read().split('R = {}; Q1')[0])
sys.argv = _argv; OUT = _argv[2]   # op25 header reassigns OUT; restore (run 1 wrote JSON to NUL)
TOL = {'sig_y': 0.02, 'm3': 0.05, 'm4': 0.05, 'm5': 0.10, 'm6': 0.10}
def rows(path):
    L = open(path, encoding='utf-8').read().splitlines(); hdr = '\n'.join(L[:20])
    r = float(re.search(r'u_tau\(t\)/u_tau\(0\)\s*=\s*([-0-9.E+]+)', hdr).group(1))
    B = section(L, 'Basic statistics', None); SF = section(L, 'S(u){3}', None); O3 = section(L, '3-ORDER CORRELATIONS', None)
    O4 = section(L, '4-ORDER CORRELATIONS', None); O5 = section(L, '5-ORDER CORRELATIONS', None); M1 = section(L, 'MISCELLANEOUS CORRELATIONS-1', None)
    out = {}
    for i in (1, 2, 3, 4):
        y, rms = B[i][0], B[i][5]
        out[i] = dict(y=y, dudy=B[i][2], sig_y=rms/y if y > 0 else np.nan, m3=O3[i][4]/rms**3 if rms else np.nan, m4=O4[i][5]/rms**4 if rms else np.nan,
                      m5=O5[i][6]/rms**5 if rms else np.nan, m6=M1[i][8]/rms**6 if rms else np.nan, S_tab=SF[i][1], F_tab=SF[i][5])
    return r, out
P = {t: rows(os.path.join(DATA, f'snapshot_t{t}.txt')) for t in SN}
G0 = P['8.51'][1][1]['dudy']/P['8.51'][0]**2
R = {'G0': G0}; E1 = True; E2 = True
for t in SN:
    r, rw = P[t]; y = np.array([rw[i]['y'] for i in (2, 3, 4)]); d = dict(mu=rw[1]['dudy']/G0, S_tab2=rw[2]['S_tab'], F_tab2=rw[2]['F_tab'])
    for q in TOL:
        v = np.array([rw[i][q] for i in (2, 3, 4)])
        Lw = v[0] - y[0]*(v[1] - v[0])/(y[1] - y[0]); Qw = np.polyfit(y, v, 2)[-1]
        e = v[0]/Qw - 1; lq = Lw/Qw - 1
        d[q] = dict(rows=[float(x) for x in v], L=float(Lw), Q=float(Qw), e=float(e), LQ=float(lq), E1=bool(abs(e) <= TOL[q]), E2=bool(abs(lq) <= TOL[q]))
        E1 &= d[q]['E1']; E2 &= d[q]['E2']
    mz = [1.0, 0.0, 1.0] + [d[f'm{k}']['Q'] for k in (3, 4, 5, 6)]; sigQ = d['sig_y']['Q']/G0
    d['E3'] = {f'{kap}_{n}': sdp(mz, d['mu'], sigQ, kap, n, 6, 'main') for kap in (0.25, 0.5, 1.0) for n in (1, 2)}
    R[t] = d
    print(f"{t}: " + ' | '.join(f"{q} row2={d[q]['rows'][0]:.4g} Q={d[q]['Q']:.4g} e={d[q]['e']:+.3f} L/Q={d[q]['LQ']:+.3f}{'' if d[q]['E1'] and d[q]['E2'] else ' *'}" for q in TOL), flush=True)
p2 = {t: R[t]['E3']['0.25_1'] for t in ('57.20', '65.46')}
c = R['31.03']['E3']['1.0_1']
R['claims'] = dict(E1=bool(E1), E2=bool(E2), E3_P2={t: dict(lo=v['lo'], st=v['st'], pass_=bool(v['lo'] > 1e-5)) for t, v in p2.items()},
                   E3_ratio_31=dict(lo=c['lo'], hi=c['hi'], ratio=c['hi']/c['lo'] if c['lo'] > 0 else float('inf'), point_moment_ratio=166.847))
json.dump(R, open(OUT, 'w', encoding='utf-8'), indent=1, default=lambda o: float(o) if isinstance(o, np.floating) else str(o))
print('E1', E1, 'E2', E2); print('E3 P2', R['claims']['E3_P2']); print('E3 31.03 k=1', R['claims']['E3_ratio_31'])
for t in SN: print(t, {k: (round(v['lo'], 6), round(v['hi'], 6), v['st'][0]) for k, v in R[t]['E3'].items()})
