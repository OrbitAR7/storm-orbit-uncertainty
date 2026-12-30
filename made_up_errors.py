"""Put made-up density errors of a known size into the real orbit code and see whether the rules give the right spread.

For each day a "true" orbit is flown through air that differs from the model by a fading random share. It is then
fitted and predicted like a real one, with a model that knows nothing about the difference.
"""
import os
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ[v] = '1'
import sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
import predict as P
from storm import orbit as O, uncertainty as U

RATE = 3e-6


def one(a):
    day, seed, s0, s1 = a; k, X, V, field, ix = P.G['orbit']; i = np.searchsorted(k, day*86400); s = i - 1440; g = np.random.default_rng(seed)
    ap = ix.ap[(day-1-ix.mjd[0])*8:(day-ix.mjd[0])*8].mean(); fc = P.G['noaa'].at(day); lev = U.storm_level(np.array([ap]), fc[0][None])[0]
    tab = lambda t: ix.drivers(t, day, 'forecast', fc[:2]); sky = O.Arc(k[s], 4*86400., field, 60, ix, table=tab)
    y0 = np.r_[X[s], V[s]]; B = np.array([0.0065]); Y = sky.run(y0, B, 1e12); sky.air(Y, 60.); Y = sky.run(y0, B, 1e12); sky.air(Y, 60.)
    e = np.empty(len(sky.tr)); f = np.exp(-RATE*sky.dtR); z = g.normal(size=len(e)); e[0] = z[0]
    for j in range(1, len(e)): e[j] = f*e[j-1] + np.sqrt(1-f*f)*z[j]
    size = (s0 + s1*lev/100)[np.minimum((sky.tr/86400).astype(int), 3)]; sky.lnrho = sky.lnrho + np.log(np.maximum(1 + size*e, 0.05)); T = sky.run(y0, B, 1e12)
    arc = O.Arc(k[s], 86400., field, 60, ix, table=tab); y, Bf, _ = arc.fit(T[:, :3], y0, [0.0065], 1e9, 86400., rounds=4); Yf = arc.run(y, Bf, 1e9)
    far = O.Arc(k[i], 3*86400., field, 60, ix, table=tab); Q = far.run(Yf[-1], Bf, 1e9)
    for _ in range(2): far.air(Q, 60.); Q = far.run(Yf[-1], Bf, 1e9)
    d = O.rtn(T[1440:, :3], T[1440:, 3:], T[1440:, :3] - Q[:, :3])[[1440, 2880, 4320], 1]
    return d, np.r_[O.drag_along(arc, Yf, Bf[0]), O.drag_along(far, Q, Bf[0])], lev


if __name__ == '__main__':
    sat, first, last, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    d0 = int((np.datetime64(f'{first}-03-01') - np.datetime64('1858-11-17')).astype(int)); days = np.linspace(d0, d0 + 365*(last-first+1) - 90, n).astype(int)
    for s0, s1, name in ((0.2, 0.0, 'the same size every day'), (0.1, 0.5, 'larger in storms')):
        with ProcessPoolExecutor(8, initializer=P.start, initargs=(sat, first, last)) as p: R = list(p.map(one, [(int(d), 1000+j, s0, s1) for j, d in enumerate(days)]))
        miss, drag, lev = (np.array([r[j] for r in R]) for j in range(3)); W = U.weights(drag)
        C = U.covariance(W, U.storm_size(s0, s1, lev), RATE, 0.0); z = miss / np.sqrt(np.einsum('nii->ni', C))
        for h in range(3): print(f'{name}, {U.HOURS[h]} h: inside 95% {(np.abs(z[:, h]) < 1.96).mean():.3f}, inside 68% {(np.abs(z[:, h]) < 1).mean():.3f}, mean squared {(z[:, h]**2).mean():.2f}')
        print('   counting error of the 95%% number: %.3f' % np.sqrt(.05*.95/n), '| recovered from the misses:', np.array(U.fit(W, miss, None if s1 == 0 else lev)[0]).round(7), 'put in:', (s0, s1, RATE))
