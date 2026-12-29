"""Fig. 1: one station's record and the station-to-station spread (OP-41 rule for which station). Run from figures/; needs verification/dns_wallshear/ts_channel."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
B,OR,MUT,INK='#257de0','#f47230','#666666','#191919'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.edgecolor':MUT,'axes.labelcolor':INK,'xtick.color':MUT,'ytick.color':MUT,'text.color':INK,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.color':'#e6e6e6','grid.linewidth':.7,'axes.axisbelow':True,'pdf.fonttype':42})
D='../verification/dns_wallshear/ts_channel/ts_'; X=np.concatenate([np.load(D+w+'.npy').astype(float)[...,0] for w in ('bot','top')],1); X/=X.mean()
u=np.quantile(X,.99); pk=X.max(0); s=np.argsort(pk,kind='stable')[len(pk)//2]; x=X[:,s]; T=np.arange(len(x))*0.0065*0.0499*998
f,(a,b)=plt.subplots(2,1,figsize=(6.4,5.4),gridspec_kw={'height_ratios':[1.25,1],'hspace':.42})
a.plot(T,x,color=B,lw=1.1); a.fill_between(T,u,x,where=x>u,color=OR,lw=0,interpolate=True); a.plot(T,np.where(x>u,x,np.nan),color=OR,lw=1.6)
a.axhline(u,color=MUT,lw=1,ls=(0,(4,3))); a.text(T[-1]+12,u,'99%\nquantile',ha='left',va='center',color=MUT,fontsize=8); a.axhline(1,color=MUT,lw=.8); a.text(T[-1]+12,1,'mean',ha='left',va='center',color=MUT,fontsize=8)
a.set_xlim(0,T[-1]); a.set_ylim(min(0,x.min()-.1),None); a.set_xlabel('Time (viscous units)'); a.set_ylabel('Wall stress / mean'); a.text(-.11,1.03,'(a)',transform=a.transAxes,fontweight='bold')
for i,(n,g) in enumerate((('$X$',X),('$e^{X}$',np.exp(X)),('$e^{2X}$',np.exp(2*X)),('$e^{3X}$',np.exp(3*X)))):
    r=g.mean(0)/g.mean(); lo,md,hi=np.quantile(r,[.05,.5,.95]); b.plot([lo,hi],[i,i],color=B,lw=6,solid_capstyle='butt'); b.plot(md,i,'o',ms=8,color=OR,mec='white',mew=1.3); print(n,lo,md,hi)
b.axvline(1,color=MUT,lw=1); b.set_xscale('log'); b.set_xticks([.1,.2,.5,1,2]); b.set_xticklabels(['0.1','0.2','0.5','1','2']); b.minorticks_off(); b.set_xlim(.1,2.2); b.set_yticks(range(4)); b.set_yticklabels(['$X$','$e^{X}$','$e^{2X}$','$e^{3X}$'],fontsize=10,color=INK); b.set_ylim(3.6,-.6); b.grid(axis='y',visible=False)
b.set_xlabel('One station\'s average / average over all 500 stations'); b.set_ylabel('Quantity averaged'); b.text(-.11,1.03,'(b)',transform=b.transAxes,fontweight='bold')
f.savefig('F1_record.png',dpi=400,bbox_inches='tight',facecolor='white'); f.savefig('F1_record.pdf',bbox_inches='tight',facecolor='white'); print('station',s,'peak',pk[s],'median peak',np.median(pk))
