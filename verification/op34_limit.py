import numpy as np
from scipy.stats import gamma
A=.05; q=lambda k:gamma.ppf(A,k)
fin=lambda k,x:gamma.cdf(q(k)/x,k); use=lambda k,x,c:gamma.cdf(q(k)*(1-(1-x)/c)/x,k)
ks=[10,20,50,100,164,200,500,1000,2000]; xs=[.3,.5,.6,.7,.8,.9]
print('best P(finite), honest 95 % limit; rows k, cols Theta*m',xs); [print(k,' '.join(f'{fin(k,x):.3f}' for x in xs)) for k in ks]
print('best P(limit < 2 x true tail response)'); [print(k,' '.join(f'{use(k,x,2):.3f}' for x in xs)) for k in ks]
def need(g,t=.9):
    lo,hi=1,10**7
    while lo<hi:
        m=(lo+hi)//2
        if g(m)>=t: hi=m
        else: lo=m+1
    return lo
print('k needed for 90 %: finite',{x:need(lambda k:fin(k,x)) for x in xs}); print('k needed for 90 %: within 2x',{x:need(lambda k:use(k,x,2)) for x in xs})
rng=np.random.default_rng(34); w=0
for k in (20,164):
    for x in (.5,.8):
        S=rng.gamma(k,x,2000000); mU=S/q(k); T=1/(1-x); U=np.where(mU<1,1/np.where(mU<1,1-mU,1),np.inf); r=(np.mean(U<T),np.mean(np.isfinite(U)),np.mean(U<2*T)); print('MC k',k,'x',x,'miss %.4f finite %.4f (%.4f) within2 %.4f (%.4f)'%(r[0],r[1],fin(k,x),r[2],use(k,x,2))); w=max(w,abs(r[0]-A),abs(r[1]-fin(k,x)),abs(r[2]-use(k,x,2)))
print('max |MC - formula| %.4f'%w,'PASS' if w<.002 else 'FAIL')
# does any constructed honest rule beat it? percentile-type U = T(mean*(1+z/sqrt k)) calibrated to alpha has the same ordering; use half the data as a check
k,x=164,.8; S=rng.gamma(k//2,x,2000000); print('honest rule using half the data: finite %.3f <= %.3f'%(np.mean(S/q(k//2)<1),fin(k,x)))
