"""Figures 2-5 of the manuscript (Fig. 1 needs the turbulence data: fig_record.py). Reads the saved results in ../verification; nothing is simulated for display."""
import os, sys, json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.stats import gamma
H=os.path.dirname(os.path.abspath(__file__)); N=os.path.join(H,'..','verification'); O=H; sys.path.insert(0,N)
INK,MUT,GRID='#191919','#666666','#e6e6e6'; B,OR,AQ='#257de0','#f47230','#00b894'; SEQ=['#8bbcf0','#4b96e6','#1f66b8','#0d3a70']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.edgecolor':MUT,'axes.labelcolor':INK,'xtick.color':MUT,'ytick.color':MUT,'text.color':INK,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.color':GRID,'grid.linewidth':.7,'axes.axisbelow':True,'lines.linewidth':2,'pdf.fonttype':42})
def save(f,n): f.savefig(f'{O}/{n}.png',dpi=220,bbox_inches='tight',facecolor='white'); f.savefig(f'{O}/{n}.pdf',bbox_inches='tight',facecolor='white'); plt.close(f)
# F2
q=lambda k:gamma.ppf(.05,k); k=np.unique(np.round(np.geomspace(3,6000,300))); f,a=plt.subplots(figsize=(6.4,3.7))
for x,c in zip((.5,.7,.8,.9),SEQ):
    y=gamma.cdf(q(k)*(1-(1-x)/2)/x,k); a.plot(k,y,color=c); n=k[np.argmax(y>=.9)]; a.plot(n,.9,'o',ms=7,mfc=c,mec='white',mew=1.5); i=np.argmin(abs(y-.62)); a.annotate(f'{x}',(k[i],y[i]),xytext=(6,-9),textcoords='offset points',fontsize=9)
a.axhline(.9,color=MUT,lw=1,ls=(0,(4,3))); a.text(3.1,.915,'90 % chance',color=MUT,fontsize=8); a.set_xscale('log'); a.set_xticks([10,54,230,621,2937]); a.set_xticklabels(['10','54','230','621','2,937']); a.minorticks_off(); a.set_ylim(0,1.02)
a.set_xlabel('Independent extreme events in the record'); a.set_ylabel('Best possible probability'); save(f,'F2_limit')
# F3
S=[s for s in json.load(open(N+'/op33_results.json')) if s[1]=='exp2']; f,a=plt.subplots(figsize=(6.4,3.7))
for s in S: a.plot([s[3][3],s[2][3]],[s[3][0],s[2][0]],color='#d0d0d0',lw=1,zorder=1)
for j,c,m,l in ((3,OR,'o','Studentised bootstrap'),(2,B,'s','Joint confidence region')): a.scatter([s[j][3] for s in S],[s[j][0] for s in S],s=52,color=c,marker=m,edgecolor='white',lw=1,label=l,zorder=3)
a.axhline(.05,color=MUT,lw=1,ls=(0,(4,3))); a.text(1.045,.05,'5 %\ntarget',va='center',color=MUT,fontsize=8); a.set_xlim(-.03,1.03); a.set_ylim(-.006,.165)
from matplotlib.ticker import PercentFormatter as PF
a.xaxis.set_major_formatter(PF(1,0)); a.yaxis.set_major_formatter(PF(1,0)); a.set_xlabel('Records with a correct interval within a factor of 2'); a.set_ylabel('Records with a false interval'); a.legend(frameon=False,loc='upper right'); save(f,'F3_methods')
# F4
R=json.load(open(N+'/op31_results.json'))['any']; f,a=plt.subplots(figsize=(6.4,3.7)); X=[0,1,2]; off=dict(SE=0,LN=5,Exp=None,Gamma=0)
for l,nm,c,ls in (('SE','Weibull 0.7',OR,'-'),('Exp','',B,'-'),('LN','Lognormal, exponential',OR,'--'),('Gamma','Gamma',B,'--')):
    y=[R[f'{l}|{T}'] for T in (0,10,50)]; a.plot(X,y,color=c,ls=ls,marker='o',ms=7,mec='white',mew=1.2)
    if nm: a.annotate(nm,(2,y[2]),xytext=(9,off[l]),textcoords='offset points',va='center',fontsize=9)
from matplotlib.lines import Line2D
a.legend(handles=[Line2D([],[],color=OR,label='Violates the benign-tail class'),Line2D([],[],color=B,label='Satisfies it (unfiltered)')],frameon=False,loc='upper right',bbox_to_anchor=(1.0,.80)); a.set_xticks(X); a.set_xticklabels(['none','10','50']); a.set_xlim(-.1,2.85); a.set_ylim(-.05,1.05); a.yaxis.set_major_formatter(PF(1,0)); a.set_xlabel('Response lag applied to the load (viscous times)'); a.set_ylabel('Records in which the test rejects'); save(f,'F4_filter')
# F5
J=json.load(open(N+'/op25_results.json'))['R']; A=json.load(open(N+'/OP21_files/output/op22_results.json')); T=list(J); f,a=plt.subplots(figsize=(6.4,3.7))
for i,t in enumerate(T):
    c=next(r for r in J[t] if r['kappa']==.25 and r['n']==1)['I6_main']; a.plot([i,i],[c['lo'],c['hi']],color=B,lw=8,solid_capstyle='butt',zorder=2,label='Every law matching six moments' if i==0 else None); m=A[t]['mu']-.25
    if m>0: a.plot(i-.17,m,'D',color=OR,ms=8,mec='white',mew=1.3,zorder=4,label='Mean-stress model' if i==0 else None)
    else: a.annotate('mean model: 0',(i,1.25e-3),ha='center',va='top',fontsize=8.5)
a.set_yscale('log'); a.set_ylim(7e-4,1); a.set_xticks(range(5)); a.set_xticklabels([f'{float(t):.1f}\n({A[t]["mu"]:.2f})' for t in T]); a.set_xlim(-.5,4.5); a.set_xlabel('Time in the strained channel (mean wall stress / initial)'); a.set_ylabel('Mean excess stress above 0.25'); a.legend(frameon=False,loc='upper right'); save(f,'F5_threshold')
