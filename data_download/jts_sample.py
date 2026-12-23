"""OP-10 time-series sampling per OP10_TEMPORAL_VECTOR_RULE.md + OP10_ADDENDUM_1.md (procedural: 10-step chunks, both walls per query, resumable).
Writes ts_bot.npy / ts_top.npy: (times, 250 points, 2) = (du/dy, dw/dy), top wall sign-flipped. Points/times unchanged from the rule."""
import numpy as np, os, sys, time
from givernylocal.turbulence_dataset import turb_dataset
from givernylocal.turbulence_toolkit import getData
tok = os.environ['JHTDB_TOKEN']; dx, dz = 0.01227184630308513, 0.006135923151542565
out = sys.argv[1]; os.makedirs(os.path.join(out, 'chunks'), exist_ok=True); cube = turb_dataset('channel', out, tok)
xs = np.arange(25)*80*dx; zs = np.arange(10)*150*dz; DT = 0.0065; NT = 4000; CH = 10       # t = 0 .. 25.9935
P = np.array([[x, yw, z] for yw in (-1.0, 1.0) for x in xs for z in zs])                  # 500: first 250 bottom, last 250 top
for k in range(0, NT, CH):
    f = os.path.join(out, 'chunks', f'c{k:05d}.npy')
    if os.path.exists(f): continue
    a, b = round(k*DT, 4), round((k+CH-1)*DT, 4)
    for att in range(8):
        try: r = getData(cube, 'velocity', a, 'none', 'fd4noint', 'gradient', P, option=[b, DT], verbose=False); break
        except Exception as e: print('retry', k, repr(e)[:120], flush=True); time.sleep(20*(att+1))
    else: raise SystemExit('failed at chunk %d' % k)
    np.save(f, np.stack([np.stack([df.values[:, 1], df.values[:, 7]], -1) for df in r]).astype(np.float32))
    if k % 200 == 0: print(k, a, time.strftime('%H:%M:%S'), flush=True)
C = np.concatenate([np.load(os.path.join(out, 'chunks', f'c{k:05d}.npy')) for k in range(0, NT, CH)])   # (4000, 500, 2)
np.save(os.path.join(out, 'ts_bot.npy'), C[:, :250]); np.save(os.path.join(out, 'ts_top.npy'), -C[:, 250:]); print('DONE', C.shape)
