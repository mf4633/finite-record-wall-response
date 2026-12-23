"""OP-4 patch sampling per OP4_FOOTPRINT_RULE.md. Saves (64,128) arrays of du/dy at wall (top wall sign-flipped)."""
import numpy as np, os, sys, time
from givernylocal.turbulence_dataset import turb_dataset
from givernylocal.turbulence_toolkit import getData
tok = os.environ['JHTDB_TOKEN']
ds = sys.argv[2] if len(sys.argv) > 2 else 'channel'
if ds == 'channel':
    dx, dz, NX, NZ = 0.01227184630308513, 0.006135923151542565, 2048, 1536; TIMES = np.round(np.linspace(0, 25.9, 8), 4); ORIG = ((0, 0), (680, 512), (1360, 1024))
else:
    dx, dz, NX, NZ = 0.002454369260617026, 0.001227184630308513, 10240, 7680; TIMES = [1, 3, 5, 7, 9, 11]; ORIG = ((0, 0), (3400, 2560), (6800, 5120))
out = sys.argv[1]; os.makedirs(out, exist_ok=True); cube = turb_dataset(ds, out, tok)
ix, iz = np.meshgrid(np.arange(64), np.arange(128), indexing='ij')
for t in TIMES:
    for (x0, z0) in ORIG:
        for wall, yw, sg in (('bot', -1.0, 1.0), ('top', 1.0, -1.0)):
            f = os.path.join(out, f't{t}_x{x0}_z{z0}_{wall}.npy')
            if os.path.exists(f): continue
            X = ((x0+ix.ravel()) % NX)*dx; Z = ((z0+iz.ravel()) % NZ)*dz; vals = []
            for i in range(0, len(X), 4096):
                pts = np.column_stack([X[i:i+4096], np.full(len(X[i:i+4096]), yw), Z[i:i+4096]])
                for a in range(5):
                    try: g = getData(cube, 'velocity', float(t), 'none', 'fd4noint', 'gradient', pts, verbose=False); break
                    except Exception as e: print('retry', t, x0, wall, repr(e)[:120], flush=True); time.sleep(20)
                else: raise SystemExit('failed')
                vals.append(sg*np.asarray(g[0])[:, 1])
            np.save(f, np.concatenate(vals).reshape(64, 128)); print('saved', f, time.strftime('%H:%M:%S'), flush=True)
print('DONE')
