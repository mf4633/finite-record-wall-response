"""OP-37: extended event-count tables and the unrestricted-dependence values (deterministic unless marked MC)."""
import numpy as np
from scipy.stats import gamma
A=.05; q=lambda k:gamma.ppf(A,k); F=lambda k,x,c:gamma.cdf(q(k)*(1-(1-x)/c)/x,k); fin=lambda k,x:gamma.cdf(q(k)/x,k)
def need(g,t=.9):
    lo,hi=1,10**6
    while lo<hi:
        m=(lo+hi)//2; lo,hi=(lo,m) if g(m)>=t else (m+1,hi)
    return lo
X=(.3,.5,.6,.7,.8,.9)
print('1.3 below 2T, 90%:',[need(lambda k:F(k,x,2)) for x in X]); print('1.3 correct AND below 2T, 90% (gamma limit):',[need(lambda k:F(k,x,2)-A) for x in X])
rng=np.random.default_rng(37); S=rng.gamma(781,.8,400000)/q(781); U=np.where(S<1,.2/np.where(S<1,1-S,1),np.inf); print('   MC k=781 x=.8 correct and <2T: %.4f'%np.mean((U>=1)&(U<2)))
print('1.4 whole response, x=.8, tail share w:',{w:need(lambda k:F(k,.8,2+(1-w)/w)) for w in (1,.5,.2,.1)})
print('1.4 whole response within 2x, tail share .4, all x:',[need(lambda k:F(k,x,2+1.5)) for x in X])
print('1.5 E40 threshold p: tail share p^(1-x), k, samples:',[(p,round(p**.2,3),(k:=need(lambda k:F(k,.8,2+(1-p**.2)/p**.2))),round(k/p)) for p in (.01,.05,.1)])
print('2.2 unrestricted dependence (k=1), x=.8: finite %.4f, below 2T %.4f; x=.5: %.4f, %.4f'%(fin(1,.8),F(1,.8,2),fin(1,.5),F(1,.5,2)))
