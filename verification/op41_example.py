"""OP-41 per OP41_WORKED_EXAMPLE_RULE.md. usage: python op41_example.py"""
import json, numpy as np
from scipy.stats import gamma
DTP=0.0065*0.0499*998.0; RET=998.0
W=[np.load(f'dns_wallshear/ts_channel/ts_{w}.npy').astype(float)[...,0] for w in ('bot','top')]
X=np.concatenate(W,1); X/=X.mean(); NT,NS=X.shape; TP=NT*DTP
print(f'stations {NS} steps {NT} T+={TP:.1f} = {TP/RET:.3f} h/u_tau; sd {X.std():.4f} max {X.max():.3f}')
def tail(x,q,th):
    u=np.quantile(x,q); e=x[x>u]; return u,(x>u).mean(),(e-u).mean()
def prob(k,thm,cT):
    mp=(1-(1-thm)/cT)/thm; return gamma.cdf(gamma.ppf(.05,k)*mp,k)
def need(thm,BT,c=2.):
    if thm>=1: return None
    cT=c+(c-1)*BT; hi=1
    while prob(hi,thm,cT)<.9: hi*=2
    lo=hi//2
    while hi-lo>1:
        mid=(hi+lo)//2
        if prob(mid,thm,cT)>=.9: hi=mid
        else: lo=mid
    return hi
print('check against Table 2 (621, 54, 320 at 40% share):',need(.8,0),need(.5,0),need(.8,1.5))
def events(u,rp):
    g=rp/DTP; n=[]
    for s in range(NS):
        i=np.flatnonzero(X[:,s]>u); n.append(0 if i.size==0 else 1+int((np.diff(i)>g).sum()))
    return np.array(n)
G=X.reshape(NT,50,10); rng=np.random.default_rng(41); idx=rng.integers(0,50,(2000,50)); out={}
for q in (.99,.95):
    u,p,m=tail(X.ravel(),q,0)
    mb=np.array([tail(G[:,i].ravel(),q,0)[2] for i in idx[:2000]]); lo,hi=np.quantile(mb,[.025,.975])
    ev={r:events(u,r) for r in (10,20,50)}
    print(f'\nq={q} u={u:.3f} p={p:.4f} m={m:.4f} [{lo:.4f},{hi:.4f}]')
    for r,n in ev.items(): print(f'  gap {r}: total {n.sum()} mean/station {n.mean():.2f} median {np.median(n)} none {np.mean(n==0):.3f}')
    for th in (1.,2.,3.):
        body=np.where(X<=u,np.exp(th*X),0).mean(); direct=np.exp(th*X).mean(); row=dict(u=u,p=p,m=m,thm=th*m,lo=th*lo,hi=th*hi,B=body,direct=direct)
        for nm,mm in (('pt',m),('lo',lo),('hi',hi)):
            if th*mm>=1: row[nm]=None; print(f'  Th={th} {nm}: Theta*m={th*mm:.3f} >=1 -> none'); continue
            T=p*np.exp(th*u)/(1-th*mm); k=need(th*mm,body/T); row[nm]=dict(T=T,share=T/(body+T),k=k)
            s=f'  Th={th} {nm}: Theta*m={th*mm:.3f} B={body:.3f} T={T:.3f} R={body+T:.3f} (direct {direct:.3f}) share {T/(body+T):.2f} need k={k}'
            for r,n in ev.items():
                L=k/(n.sum()/(NS*TP)); row[nm][f'L{r}']=L; s+=f' | gap{r}: T+={L:.0f} = {L/RET:.1f} h/ut = {L/TP:.1f} stations'
            print(s)
        out[f'{q}|{th}']=row
print()
for nm,f in [('mean X',X)]+[(f'exp({t}X)',np.exp(t*X)) for t in (1,2,3)]:
    r=f.mean(0)/f.mean(); print(f'{nm}: station/pooled 5-95% {np.quantile(r,.05):.3f}-{np.quantile(r,.95):.3f} median {np.median(r):.3f} below half {np.mean(r<.5):.3f} above twice {np.mean(r>2):.3f} max {r.max():.2f}')
json.dump(out,open('op41_results.json','w'),indent=1)
