"""How well the model follows a calm day, and what step size, gravity degree and sunlight change."""
import time, numpy as np
from storm import common, orbit as O
k, X, V, field, ix = common.load()
ap = np.array([ix.ap[(ix.t3 >= d) & (ix.t3 < d+1)].max() for d in range(60400, 60464)]); print('days with every ap at 15 or less:', [d-60400+0 for d in range(60400, 60464) if ap[d-60400] <= 15])
i0 = int(np.where(k == 60400*86400)[0][0])
def day(j, nmax=60, h=60., seg=5640., srp=0.01, n=16):
    i = i0 + j*1440; a = O.Arc(k[i], 86400., field, nmax, ix, srp=srp); s = time.time()
    y, B, res = a.fit(X[i:], np.r_[X[i], V[i]], np.full(n, 0.005), seg, 86400., h=h); return np.sqrt((res**2).sum(1).mean()), B, time.time()-s, O.rtn(X[i:i+1441], V[i:i+1441], res), y, a
calm = [d-60400 for d in range(60400, 60464) if ap[d-60400] <= 15][:3]
for j in calm:
    s, B, t, e, y, a = day(j); print(f'day {j}: per-revolution fit {s:.2f} m rms, parts R/T/N {np.sqrt((e**2).mean(0)).round(2)}, drag factor {B.mean():.4f} +- {B.std():.4f}, {t:.1f} s')
Y1 = a.run(y, B, 5640., h=60.); Y2 = a.run(y, B, 5640., h=30.); print('step 60 s against 30 s after a day: %.4f m' % np.linalg.norm(Y1[-1, :3]-Y2[-1, :3]))
for nm in (30, 45, 55, 60): print('degree', nm, 'fit %.2f m' % day(calm[-1], nm)[0])
for srp in (0., 0.02): print('sunlight factor', srp, 'fit %.2f m' % day(calm[-1], srp=srp)[0])
