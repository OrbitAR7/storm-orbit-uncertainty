"""One prediction a day: fit the last 24 hours, carry the orbit 72 hours ahead with three kinds of space weather, compare.

python predict.py A 2014 2019
"""
import os
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ[v] = '1'
import sys, time, numpy as np
from concurrent.futures import ProcessPoolExecutor
from storm import common, orbit as O
from storm.forecasts import Forecasts

FUTURES = ('forecast', 'carried', 'real'); DAY = 1440; G = {}


def predict(day):
    """Returns None if the orbit has a gap in the fit or the first 24 hours."""
    k, X, V, field, ix = G['orbit']; i = np.searchsorted(k, day*86400); s = i - DAY
    if s < 0 or i + DAY >= len(k) or k[s] != (day-1)*86400 or k[i+DAY] - k[s] != 2*86400: return None
    ap, flux, age = G['noaa'].at(day)
    arc = O.Arc(k[s], 86400., field, 60, ix, table=lambda t: ix.drivers(t, day, 'carried'))
    y, B, res = arc.fit(X[s:], np.r_[X[s], V[s]], [0.0065], 1e9, 86400., rounds=G.get('rounds', 4)); Y = arc.run(y, B, 1e9)
    fit_drag = O.drag_along(arc, Y, B[0]); y1 = Y[-1]
    n = min(3*DAY, len(k)-1-i); n = n if k[i+n] - k[i] == n*60 else int(np.argmax(np.diff(k[i:i+n+1]) != 60))
    miss, effect, drag = np.full((3, 433, 3), np.nan), np.empty((3, 433)), np.empty((3, 144))
    arc = O.Arc(k[i], 3*86400., field, 60, ix, table=lambda t: ix.drivers(t, day, 'forecast', (ap, flux))); Y = arc.run(y1, B, 1e9); free = Y
    for f, name in enumerate(FUTURES):
        if f: arc.tab = ix.drivers(arc_utc(arc), day, name)
        for _ in range(G.get('passes', 2) if f == 0 else G.get('passes', 2) - 1): arc.air(Y, 60.); Y = arc.run(y1, B, 1e9)
        d = O.rtn(X[i:i+n+1], V[i:i+n+1], X[i:i+n+1] - Y[:n+1, :3])[::10]; miss[f, :len(d)] = d
        effect[f] = O.rtn(Y[:, :3], Y[:, 3:], Y[:, :3] - free[:, :3])[::10, 1]; drag[f] = O.drag_along(arc, Y, B[0])
    return day, B[0], np.sqrt((res**2).sum(1).mean()), age, ap, flux, miss, effect, fit_drag, drag


def arc_utc(arc):
    from storm.frames import to_utc
    return to_utc(arc.k0/86400 + arc.tr/86400)


def start(sat, first, last): G['orbit'] = common.load_years(sat, first, last); G['noaa'] = Forecasts()


if __name__ == '__main__':
    sat, first, last = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); t0 = time.time()
    d0, d1 = (int((np.datetime64(f'{y}-01-01') - np.datetime64('1858-11-17')).astype(int)) for y in (first, last + 1))
    burn = np.load(f'data/burns{sat}_{first}_{last}.npy'); days = [d for d in range(d0 + 1, d1 - 1) if not ((burn > (d-1)*86400) & (burn <= (d+1)*86400)).any()]
    print(d1 - d0 - 2, 'days,', len(days), 'without a burn in the fit or the next 24 hours')
    with ProcessPoolExecutor(8, initializer=start, initargs=(sat, first, last)) as p: R = [r for r in p.map(predict, days, chunksize=8) if r]
    after = lambda d: min([b/86400 - d for b in burn if b > (d+1)*86400], default=np.inf)
    np.savez(f'data/predictions{sat}_{first}_{last}.npz', clean=[after(r[0]) for r in R], **{n: np.array([r[j] for r in R]) for j, n in enumerate(('day', 'B', 'rms', 'age', 'ap', 'flux', 'miss', 'effect', 'fit_drag', 'drag'))})
    print(len(R), 'predictions in %.0f s' % (time.time() - t0))
