"""OP-33 per rule. usage: op33_joint.py <reps> <workers>"""
import sys, os, json, time, numpy as np
from multiprocessing import Pool
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[HERE,os.path.join(HERE,'..','tools')]
from scipy.stats import norm, t as tdist
from op29_confirm import LAWS, truth, ar1
from op29_lib import R2
TC=tdist.ppf(1-.05/6,23); CF=[(l,N,tc) for l in ('G4','G15','W13','E40') for N in (2**14,2**16) for tc in (20,50)]
def joint(X,name):
    b=X.reshape(32,-1); u=np.quantile(b[:8],.95); x=b[8:]; e=x>u; r=R2(name); y=np.maximum(x-u,0)
    def lim(s): v=s.mean(1); h=TC*v.std(ddof=1)/np.sqrt(24); return v.mean()-h,v.mean()+h
    BL,BU=lim(r.f(x)*~e); pL,pU=lim(e*1.); aL,aU=lim(y); pL,aL,BL=max(pL,0.),max(aL,0.),max(BL,0.)
    if name=='exp2':
        dL=lim(e-2.*y)[0]; hi=BU+np.exp(2*u)*pU**2/dL if dL>0 else np.inf; cand=[pL,pU,np.clip(2*aL,pL,pU)]
    else:
        c=u-1.5; hi=max(BU+p*float(r.tail(np.array(u),np.array(aU/p))) for p in (pL,pU)) if pL>0 else np.inf; cand=[pL,pU]+([np.clip(aL/abs(c),pL,pU)] if c else [])
    return BL+min((p*float(r.f(u+aL/p)) if p>0 else 0.) for p in cand),hi
def job(a):
    i,rep=a; import sufficiency_screen_v4 as s4; from robust_bounds_v2 import Exp, Power; l,N,tc=CF[i]; A,D=LAWS[l]; seed=3300000+1000*i+rep; X=A+D.ppf(np.clip(norm.cdf(ar1(np.random.default_rng(seed),N,tc)),1e-16,1-1e-16)); out=[]
    for n in ('exp2','pow2'):
        o=s4.screen(X.reshape(-1,1),Exp(2.) if n=='exp2' else Power(2.,1.5),None,'nbue',.99,None,32,1000,0.,seed=seed+50000000); out.append((i,n,*map(float,joint(X,n)),float(o['LO']),float(o['HI'])))
    return out
def four(lo,hi,rt): f=np.isfinite(hi)&(lo>0); c=f&(lo<=rt)&(rt<=hi); return (f&~c).mean(),c.sum()/max(f.sum(),1),(~f).mean(),(c&(hi<=2*lo)).mean()
if __name__=='__main__':
    n,w=int(sys.argv[1]),int(sys.argv[2]); t0=time.time(); g={}; S=[]
    with Pool(w) as p:
        for o in p.imap_unordered(job,[(i,r) for i in range(len(CF)) for r in range(n)],chunksize=4):
            for r in o: g.setdefault(r[:2],[]).append(r[2:])
    for (i,nm),v in sorted(g.items(),key=lambda k:(k[0][1],k[0][0])):
        v=np.array(v); rt=truth(CF[i][0],nm); J,V=four(v[:,0],v[:,1],rt),four(v[:,2],v[:,3],rt); S.append((CF[i],nm,J,V)); print(CF[i],nm,'joint false %.3f cond %.3f withheld %.3f useful %.3f'%J,'| v4 false %.3f cond %.3f withheld %.3f useful %.3f'%V)
    j1=max(s[2][0] for s in S); j2=min(s[2][1] for s in S if s[2][2]<1); j3=sum(s[2][3]>=s[3][3] for s in S)
    print('J1','HELD' if j1<=.05 else 'FAILED',j1,'| J2','HELD' if j2>=.9 else 'FAILED',j2,'| J3','HELD' if j3>=16 else 'FAILED',j3,'of',len(S)); print('not usable (<20 % correct with S<=2), joint:',[(s[0],s[1]) for s in S if s[2][3]<.2]); print('pooled useful joint/v4',np.mean([s[2][3] for s in S]),np.mean([s[3][3] for s in S]),'time',round(time.time()-t0)); json.dump(S,open('op33_results.json','w'),default=float)
