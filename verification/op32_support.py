"""OP-32 per rule; part() and sdp() taken from op25_sdp.py source unchanged."""
import json, numpy as np, cvxpy as cp
from concurrent.futures import ProcessPoolExecutor
src=open('op25_sdp.py',encoding='utf-8').read(); src=src[src.index('SN = ['):src.index('R = {}; Q1')]; exec(src)
CAPS.update(main=(6.,12.),neg=(12.,12.),pos=(6.,20.),both=(12.,20.)); A=json.load(open('OP21_files/output/op22_results.json'))
def cell(a):
    t,k,n=a; mz=[A[t]['m'][str(j)] for j in range(7)]; return a,{c:sdp(mz,A[t]['mu'],A[t]['sig'],k,n,6,c) for c in ('main','neg','pos','both')}
if __name__=='__main__':
    with ProcessPoolExecutor(4) as p: R=list(p.map(cell,[(t,k,n) for t in SN for k in KAP for n in (1,2)]))
    cnt=[0,0]; V={}; cu=[]
    for (t,k,n),d in R:
        q={c:(v['hi']/v['lo'] if v['lo']>1e-7 else np.inf) for c,v in d.items()}; V[t,k,n]=q; print(t,k,n,' '.join(f"{c} x{q[c]:.4g} [{d[c]['lo']:.3g},{d[c]['hi']:.3g}]" for c in d),{s for v in d.values() for s in v['st']})
        if np.isfinite(q['main']) and q['both']/q['main']>=1.05:
            a,b=np.log(q['pos']/q['main']),np.log(q['neg']/q['main']); cnt[0]+=a>b; cnt[1]+=1; cu.append((d['both']['lo']/d['main']['lo'],d['both']['hi']/d['main']['hi']))
    ref={('31.03',1.,1):(166,181,256),('65.46',.5,1):(140,264,1495)}; v1=all(abs(V[k][c]/r-1)<=.15 for k,rs in ref.items() for c,r in zip(('main','neg','pos'),rs))
    print('V1','HELD' if v1 else 'FAILED',{k:[round(V[k][c],1) for c in ('main','neg','pos','both')] for k in ref}); print('V2','HELD' if cnt[0]>cnt[1]/2 else 'FAILED','positive end dominates in',cnt[0],'of',cnt[1]); print('lower-bound factor, upper-bound factor under two-sided widening:',[(f'{a:.3g}',f'{b:.3g}') for a,b in cu])
