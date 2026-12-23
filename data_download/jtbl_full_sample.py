"""OP-17 sampling per OP17_TBL_TEMPORAL_RULE.md. Writes tbl_full.npy: (4701 times, 240 points, 2) = (du/dy, dw/dy).
Points: station-major, 4 x stations x 60 z points. Resumable chunks of 20 times."""
import numpy as np, os, sys, time
from givernylocal.turbulence_dataset import turb_dataset
from givernylocal.turbulence_toolkit import getData
out = sys.argv[1]; os.makedirs(os.path.join(out, 'chunks'), exist_ok=True)
cube = turb_dataset('transition_bl', out, os.environ['JHTDB_TOKEN'])
P = np.array([[x, 0.0, z] for x in (700., 775., 850., 925.) for z in np.arange(60)*4.0])
T = np.arange(4701)*0.25; CH = 20
for k in range(0, len(T), CH):
    f = os.path.join(out, 'chunks', f'c{k:05d}.npy')
    if os.path.exists(f): continue
    a, b = T[k], T[min(k+CH, len(T))-1]
    for att in range(8):
        try: r = getData(cube, 'velocity', a, 'none', 'fd4noint', 'gradient', P, option=[b, 0.25], verbose=False) if b > a else getData(cube, 'velocity', a, 'none', 'fd4noint', 'gradient', P, verbose=False); break
        except Exception as e: print('retry', k, repr(e)[:120], flush=True); time.sleep(20*(att+1))
    else: raise SystemExit('failed at chunk %d' % k)
    r = r if isinstance(r, list) else [r]
    np.save(f, np.stack([np.stack([df.values[:, 1], df.values[:, 7]], -1) for df in r]).astype(np.float32))
    print(k, a, len(r), time.strftime('%H:%M:%S'), flush=True)
C = np.concatenate([np.load(os.path.join(out, 'chunks', f'c{k:05d}.npy')) for k in range(0, len(T), CH)])
np.save(os.path.join(out, 'tbl_full.npy'), C); print('DONE', C.shape)
