"""F-1 sampling (layout fixed before reading; rule sha c47a19de...).
channel (Re_tau~1000): x stride 16 nodes (dx+~196), z stride 8 (dz+~49) -> 128x192 = 24576 pts/wall/time; 8 times linspace(0,25.9,8); both walls.
channel5200: x stride 64, z stride 32 -> 160x240 = 38400 pts/wall/snapshot; snapshots 1..11 as access allows; both walls.
Value stored: du/dy at wall (fd4noint, node-exact), sign-flipped on top wall. Chunks of 4096 (testing token)."""
import numpy as np, sys, os, time
from givernylocal.turbulence_dataset import turb_dataset
from givernylocal.turbulence_toolkit import getData
tok=os.environ['JHTDB_TOKEN']
ds=sys.argv[1]
if ds=='channel':
    dx,dz,nx,nz=0.01227184630308513,0.006135923151542565,2048,1536; sx,sz=16,8; times=np.round(np.linspace(0,25.9,8),4)
else:
    dx,dz,nx,nz=0.002454369260617026,0.001227184630308513,10240,7680; sx,sz=64,32; times=np.arange(1,12)
X,Z=np.meshgrid(np.arange(0,nx,sx)*dx, np.arange(0,nz,sz)*dz, indexing='ij'); X=X.ravel(); Z=Z.ravel()
cube=turb_dataset(ds,'jhtdb_out',tok); os.makedirs(f'jhtdb_out/{ds}',exist_ok=True)
for t in times:
    for wall,yw,sg in (('bot',-1.0,1.0),('top',1.0,-1.0)):
        f=f'jhtdb_out/{ds}/t{t}_{wall}.npy'
        if os.path.exists(f): continue
        out=[]
        for i in range(0,len(X),4096):
            pts=np.column_stack([X[i:i+4096],np.full(len(X[i:i+4096]),yw),Z[i:i+4096]])
            for attempt in range(4):
                try: g=getData(cube,'velocity',float(t),'none','fd4noint','gradient',pts,verbose=False); break
                except Exception as e: print('retry',t,wall,i,repr(e)[:200],flush=True); time.sleep(20)
            else: raise SystemExit('failed')
            out.append(sg*np.asarray(g[0])[:,1])
        np.save(f,np.concatenate(out)); print(ds,t,wall,'saved',time.strftime('%H:%M:%S'),flush=True)
print('DONE',ds)
