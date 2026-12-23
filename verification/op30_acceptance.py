"""Acceptance suite for robust_bounds_v3 / sufficiency_screen v5 (round-5 review section 6). Exact values at 60 digits. Exit 1 on any failure."""
import sys, os, numpy as np, mpmath as mp
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[os.path.join(HERE,'..','tools')]
import robust_bounds_v3 as b3, robust_bounds_v2 as b2, sufficiency_screen as ss, sufficiency_screen_v4 as s4
from robust_bounds_v3 import Exp, Power, tail_bounds
mp.mp.dps=60; ok=[]
def chk(n,c): ok.append(bool(c)); print('PASS' if c else 'FAIL',n)
F=mp.mpf
def exactH(n,k,u,a): n,k,u,a=map(F,(n,k,u,a)); c=u-k; lo=max(c,F(0)); return (max(c+a,F(0))**(n+1)-lo**(n+1))/((n+1)*a)
a=1.0001e-7; ex=exactH(2,0,1,a); v3=tail_bounds(Power(2.),1.,a/2,a,'mono'); v2=b2.tail_bounds(b2.Power(2.),1.,a/2,a,'mono')
chk('review 6.1: v3 encloses exact value',F(v3[0])<=ex<=F(v3[1])); chk('review 6.1: v2 did not (defect is real)',not F(v2[0])<=ex<=F(v2[1]))
rng=np.random.default_rng(30); w=0; bad=0; wt=0
for _ in range(20000):
    n=float(rng.choice([1,1.5,2,2.5,3,4])); u=float(rng.uniform(.5,5)); k=float(rng.choice([0,u-10**rng.uniform(-8,.5),u+10**rng.uniform(-6,0)])); aa=float(10**rng.uniform(-12,1.2)); x=exactH(n,k,u,aa); h=Power(n,k).H(aa,u)
    if x>0:
        c=abs(F(u)-F(k)); cond=1 if u>=k else aa/abs(aa-float(c))     # input-rounding condition number near the kink
        e=abs(float(F(h)/x-1)); w=max(w,e/cond)
    lo,hi,st=tail_bounds(Power(n,k),u,aa/2,aa,'mono'); xo=x     # C = 2m: uniform law is the only member
    bad+=not(F(lo)<=xo<=F(hi)) and abs(float(F(lo)-xo))>1e-300 and (u>=k)
print('Power.H worst conditioned rel err %.2e; enclosure misses (u >= kappa) %d of 20000'%(w,bad)); chk('Power.H accurate to 1e-13',w<1e-13); chk('uniform law always enclosed (u >= kappa)',bad==0)
wt=0
for _ in range(1500):
    n=float(rng.choice([1,1.5,2,3])); u=float(rng.uniform(.5,5)); k=float(rng.choice([0.,u-10**rng.uniform(-4,.3),u+10**rng.uniform(-3,0)])); m=float(10**rng.uniform(-6,.5)); c=F(u)-F(k)
    # E(c+Y)+^n, Y~Exp(m), independent closed form
    x=F(m)**n*mp.exp(c/F(m))*(mp.gammainc(n+1,max(c,F(0))/F(m))); h=Power(n,k).exp_tail(u,m)
    if x>F('1e-280'): wt=max(wt,abs(float(F(h)/x-1))/(1+abs(float(c))/m*(c<0)))
print('Power.exp_tail worst rel err %.2e'%wt); chk('Power.exp_tail accurate to 1e-12',wt<1e-12)
S=np.array([.95,1,1.05,1.1]).reshape(-1,1); o=s4.screen(S,Exp(2),2.0,'mean',.5,delta=-.2); chk('review 6.2: v4 passed an inverted interval (defect is real)',o['HI']<o['LO'] and 'BOUNDED' in o['verdict'])
def raises(**k):
    d=dict(A=S,resp=Exp(2),xcap=2.0,cls='mean',q=.5); d.update(k)
    try: ss.screen(**d); return False
    except ValueError: return True
chk('review 6.2: v5 refuses delta < 0',raises(delta=-.2))
for n,k in dict(nan_record=dict(A=np.array([[1.],[np.nan]])),inf_record=dict(A=np.array([[1.],[np.inf]])),nan_delta=dict(delta=np.nan),inf_cap=dict(xcap=np.inf),q0=dict(q=0.),q1=dict(q=1.),tol=dict(tol=.5),tolnan=dict(tol=np.nan),blocks1=dict(blocks=1),blocksbig=dict(blocks=99)).items(): chk('refuses '+n,raises(**k))
chk('verdict names unassessed channels','NOT ASSESSED: sampling, discretisation' in ss.screen(S,Exp(2),2.0,'mean',.5)['verdict']); chk('delta=0 declared counts as assessed',ss.screen(S,Exp(2),2.0,'mean',.5,delta=0.)['verdict'].endswith('[NOT ASSESSED: sampling]'))
chk('p outside [0,1] refused','INVALID' in b3.bounds(Exp(1.),0.,1.2,1.,.1,1.,'mean')[2]); chk('mono2 slightly infeasible moments refused (v2 clamped them)',tail_bounds(Exp(1.),0.,.5,2.,'mono2',s2=(1-5e-10)/3)[2].startswith('INFEAS') and b2.tail_bounds(b2.Exp(1.),0.,.5,2.,'mono2',s2=(1-5e-10)/3)[2]=='ok')
R=rng.gamma(4,.2,(2048,1))+.2; bad=0; nv=0
for i in range(300):     # random valid calls: any verdict must have 0 < LO <= HI < inf
    c=str(rng.choice(['mono','mean','mono2','nbue','mono_ihr'])); r=Exp(float(rng.uniform(.1,6))) if rng.random()<.5 else Power(float(rng.choice([1,2,3])),float(rng.uniform(0,4)))
    o=ss.screen(R,r,float(rng.uniform(2,8)),c,float(rng.choice([.9,.99])),None,int(rng.choice([0,16])),60,float(rng.uniform(0,.3)),seed=i)
    if o['verdict']=='NO VERDICT': nv+=1
    else: bad+=not(0<o['LO']<=o['HI']<np.inf)
print('fuzz: 300 calls,',nv,'NO VERDICT'); chk('no verdict ever issued on an invalid interval',bad==0)
X=R; d=[]
for r in (Exp(2.),Power(2.,1.5)):
    for c in ('mono','mean','mono2'): p,q=[s.screen(X,r,9.,c,.99,None,16,200,.05,seed=1) for s in (ss,s4)]; d+=[abs(p['LO']/q['LO']-1),abs(p['HI']/q['HI']-1)]
print('v5 vs v4 on ordinary record: max rel diff %.1e'%max(d)); chk('v5 = v4 on an ordinary record (1e-9)',max(d)<1e-9)
print(sum(ok),'of',len(ok),'passed'); sys.exit(0 if all(ok) else 1)
