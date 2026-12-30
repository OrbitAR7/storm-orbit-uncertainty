"""Does the orbit model follow quiet days in every year, also when the Sun is quiet and other small forces show?

Ten quiet days per year, spread evenly, one drag factor per revolution. python quiet_days.py A 2014 2019
"""
import os
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ[v] = '1'
import sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
from storm import common, orbit as O


def year(a):
    sat, y, burn = a; k, X, V, field, ix = common.load_years(sat, y, y); d0 = int(k[0] // 86400) + 1; n = int(k[-1] // 86400) - 1
    ok = [d for d in range(d0, n) if ix.ap[(d-ix.mjd[0])*8:(d-ix.mjd[0])*8+8].max() <= 15 and d not in burn]; out = []
    for d in np.array(ok)[np.linspace(0, len(ok)-1, 10).round().astype(int)]:
        i = np.searchsorted(k, d*86400); row = []
        for srp in (0.01, 0.0, 0.02):
            arc = O.Arc(k[i], 86400., field, 60, ix, srp=srp); y0, B, r = arc.fit(X[i:], np.r_[X[i], V[i]], np.full(16, 0.0065), 5640., 86400.); row.append(np.sqrt((r**2).sum(1).mean()))
        out.append(row + [B.mean()])
    return y, np.array(out)


if __name__ == '__main__':
    sat, first, last = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); burn = set(np.load(f'data/burns{sat}_{first}_{last}.npy') // 86400)
    with ProcessPoolExecutor(6) as p:
        for y, r in p.map(year, [(sat, y, burn) for y in range(first, last + 1)]):
            print(y, 'fit left %.2f m (median), %.2f m (worst) | without sunlight %.2f, with twice as much %.2f | drag factor %.4f' % (np.median(r[:, 0]), r[:, 0].max(), np.median(r[:, 1]), np.median(r[:, 2]), np.median(r[:, 3])))
