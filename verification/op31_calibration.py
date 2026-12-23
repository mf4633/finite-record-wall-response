"""OP-31 per rule. usage: op31_calibration.py check | run <reps> <workers>"""
import sys, os, json, time, numpy as np
from multiprocessing import Pool
from math import gamma as G
from scipy.stats import norm, gamma, weibull_min
from scipy.signal import lfilter
HERE=os.path.dirname(os.path.abspath(__file__)); QS=[.9,.99,.999]; NB=1000; NBIN=50000; NT=40; DTP=0.0065*0.0499*998.0
def op24(blocks, seed):     # OP-24 loop body; resamples evaluated in chunks
    X=np.concatenate(blocks); xs=np.sort(X); cs=np.r_[np.cumsum(xs[::-1])[::-1],0.]; edges=np.linspace(xs[0],xs[-1]*(1+1e-12),NBIN+1); nb=len(blocks); rng=np.random.default_rng(seed)
    Cm=np.array([np.histogram(b,edges)[0] for b in blocks],float); Sm=np.array([np.histogram(b,edges,weights=b)[0] for b in blocks]); W=np.array([np.bincount(rng.integers(0,nb,nb),minlength=nb) for _ in range(NB)],float)
    def mrl(s): j=np.searchsorted(xs,s,side='right'); n=xs.size-j; return cs[j]/n-s if n>0 else np.nan
    P=[]
    for q in QS: u=np.quantile(X,q); tg=np.linspace(0,max(xs[-50]-u,0),NT); e0=mrl(u); P.append((q,u,tg,np.array([mrl(u+t)/e0 for t in tg])))
    R=np.full((3,NB,NT),np.nan)
    for i in range(0,NB,100):
        C=W[i:i+100]@Cm; S=W[i:i+100]@Sm; z=np.zeros((len(C),1)); fw=np.cumsum(C,1); Cr=np.hstack([np.cumsum(C[:,::-1],1)[:,::-1],z]); Sr=np.hstack([np.cumsum(S[:,::-1],1)[:,::-1],z])
        for h,(q,u,tg,_) in enumerate(P):
            for k in range(len(C)):
                jb=np.searchsorted(fw[k],q*Cr[k,0]); js=np.minimum(np.searchsorted(edges,edges[min(jb+1,NBIN)]+tg),NBIN); cnt=Cr[k,js]; e=np.where(cnt>=20,Sr[k,js]/np.maximum(cnt,1)-edges[js],np.nan)
                if np.isfinite(e[0]) and e[0]>0: R[h,i+k]=e/e[0]
    out=[]
    for h,(q,u,tg,r) in enumerate(P):
        v=np.isfinite(R[h]).sum(0); p5=np.array([np.nanpercentile(R[h][:,j],5) if v[j]>=900 else np.nan for j in range(NT)]); out.append((q,float(np.nanmax(r)),bool(np.nanmax(p5)>1) if np.isfinite(p5).any() else None))
    return out
def relax(x,T):
    if T==0: return x
    a=DTP/T; y=np.empty_like(x); y[0]=x[0]; y[1:]=lfilter([a],[1,-(1-a)],x[:-1],axis=0,zi=((1-a)*x[0])[None])[0]; return y[int(np.ceil(5*T/DTP)):]
s=np.sqrt(np.log(1.16)); sw=.4/np.sqrt(G(1+2/.7)-G(1+1/.7)**2)
Z=np.linspace(-8.2,8.2,40001); pq=lambda D:np.where(Z<0,D.ppf(norm.cdf(Z)),D.isf(norm.sf(Z)))
TAB=dict(Exp=lambda:.6+pq(gamma(1,scale=.4)),Gamma=lambda:.2+pq(gamma(4,scale=.2)),LN=lambda:np.exp(s*Z-s*s/2),SE=lambda:1-sw*G(1+1/.7)+pq(weibull_min(.7,scale=sw)))
def job(a):
    l,rep=a; rng=np.random.default_rng([31,list(TAB).index(l),rep]); T=TAB[l](); r=np.exp(-1/52); e=rng.standard_normal((4000,500)); z=np.vstack([e[:1],lfilter([np.sqrt(1-r*r)],[1,-r],e[1:],axis=0,zi=r*e[:1])[0]]); x=np.interp(z,Z,T); out=[]
    for f in (0,10,50):
        y=relax(x,f); out+=[(l,f,q,rm,rj) for q,rm,rj in op24([y[:,i*10:i*10+10].ravel() for i in range(50)],rep)]
    return out
if __name__=='__main__':
    if sys.argv[1]=='check':
        W=[np.load(f'dns_wallshear/ts_channel/ts_{w}.npy').astype(np.float64)[...,0] for w in ('bot','top')]; m=np.concatenate([w.ravel() for w in W]).mean(); B=[w[:,i*10:(i+1)*10]/m for w in W for i in range(25)]; J=json.load(open('op24_results.json')); good=True
        for T in (0,10,50):
            for q,rm,rj in op24([relax(b,T).ravel() for b in B],24):
                o=next(r for r in J if r['set']=='C ch1000 ts' and r['variant']==f'T+={T}' and r['q']==q); g=abs(rm/o['r_max']-1)<1e-9 and rj==o['rejected']; good&=g; print(T,q,rm,o['r_max'],rj,o['rejected'],'OK' if g else 'DIFF')
        print('CHECK','PASS' if good else 'FAIL'); sys.exit(0 if good else 1)
    n,w=int(sys.argv[2]),int(sys.argv[3]); t0=time.time(); g={}
    with Pool(w) as p:
        for o in p.imap_unordered(job,[(l,r) for r in range(n) for l in TAB]):
            for l,f,q,rm,rj in o: g.setdefault((l,f),{}).setdefault(q,[]).append((bool(rj),rm))
            g.setdefault('any',{}); [g['any'].setdefault((o[0][0],f),[]).append(any(bool(x[4]) for x in o if x[1]==f)) for f in (0,10,50)]
    any_={k:float(np.mean(v)) for k,v in g.pop('any').items()}
    for l in TAB:
        for f in (0,10,50): print(f'{l:6s} T+={f:<3d} rejected at q .9/.99/.999: '+' '.join(f'{np.mean([x[0] for x in g[l,f][q]]):.3f}' for q in QS)+f' | any {any_[l,f]:.3f} | median r_max '+' '.join(f'{np.median([x[1] for x in g[l,f][q]]):.2f}' for q in QS))
    k1=max(np.mean([x[0] for x in g['Gamma',0][q]]) for q in QS); k2=min(any_[l,0] for l in ('LN','SE')); k3=min(any_[l,f] for l in ('LN','SE') for f in (10,50))
    print('K1','HELD' if k1<=.05 else 'FAILED',k1,'| K2','HELD' if k2>=.8 else 'FAILED',k2,'| K3','HELD' if k3>=.5 else 'FAILED',k3,'| time',round(time.time()-t0)); json.dump(dict(any={f'{k[0]}|{k[1]}':v for k,v in any_.items()},K=[k1,k2,k3],reps=n),open('op31_results.json','w'))
