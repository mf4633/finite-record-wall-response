"""OP-35 (exploratory): Neyman-Pearson limit for DEPENDENT records. Gaussian-copula AR(1), body, u, p and copula all known; only the
excess law above the 99 % quantile is unknown: Exp(m). Any honest limit is still a level-alpha test, so the full-record likelihood-ratio
test of m' against m gives the best possible P(finite) (m'=1/Theta) and P(within 2x) (1-Theta m'=(1-Theta m)/2).
Compared with the test that uses only the sum of excesses given their count (what mean-excess methods use). usage: N tc reps"""
import sys, numpy as np
from scipy.stats import gamma
from scipy.special import ndtri, ndtr
from scipy.signal import lfilter
N,tc,R=map(int,sys.argv[1:]); r=np.exp(-1/tc); s=np.sqrt(1-r*r); zu=ndtri(.99); lp=lambda z:-z*z/2
def sim(seed):
    e=np.random.default_rng(seed).standard_normal(N); return np.r_[e[0],lfilter([s],[1,-r],e[1:],zi=[r*e[0]])[0]]
def y_of(z,m): return np.where(z>zu,-m*(np.log(ndtr(-z))-np.log(.01)),0.)      # excess Exp(m), p=.01
def llr(z,m,m1):   # log L(m) - log L(m1) for the record generated from latent z under m; z1 = latent under m1
    ex=z>zu; y=y_of(z,m)[ex]; z1=z.copy(); z1[ex]=-ndtri(.01*np.exp(-y/m1))
    d=lp(z[0])-lp(z1[0])+(lp((z[1:]-r*z[:-1])/s)-lp((z1[1:]-r*z1[:-1])/s)).sum()
    return d-(np.log(m)+y/m+lp(z[ex])).sum()+(np.log(m1)+y/m1+lp(z1[ex])).sum(),y.sum(),ex.sum()
for x in (.5,.8):
    for name,x1 in (('finite',1.),('within 2x',1-(1-x)/2)):
        H1=[];H0=[]
        for i in range(R):
            z=sim(i); H1.append(llr(z,x,x1)); z=sim(10**6+i); a,S,k=llr(z,x1,x); H0.append((-a,S,k))
        H1,H0=np.array(H1),np.array(H0); full=np.mean(H1[:,0]>np.quantile(H0[:,0],.95)); mean=lambda H:H[:,1]/np.maximum(H[:,2],1)
        sm=np.mean(mean(H1)<np.quantile(mean(H0),.05)); iid=gamma.cdf(gamma.ppf(.05,.01*N)*x1/x,.01*N)
        ks=np.arange(1,3000); g=gamma.cdf(gamma.ppf(.05,ks)*x1/x,ks); ke=lambda p:int(ks[np.argmax(g>=p)]) if p<g.max() else '>3000'
        print(f'N {N} tc {tc} theta*m {x} {name:9s}: independent {iid:.3f} (k={.01*N:.0f}) | full likelihood {full:.3f} (k_eff {ke(full)}) | mean excess only {sm:.3f} (k_eff {ke(sm)})',flush=True)
