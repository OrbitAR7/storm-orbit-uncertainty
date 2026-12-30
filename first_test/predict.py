"""Fit every calm day, then predict 24 hours ahead from every 12th hour, with the storm index as known at the start and as it really was."""
import os
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ[v] = '1'
import numpy as np, time
from concurrent.futures import ProcessPoolExecutor
from storm import common, orbit as O
G = {}
def init(): G['d'] = common.load()
def job(a):
    kind, i = a; k, X, V, field, ix = G['d']
    if kind == 'fit':
        arc = O.Arc(k[i], 86400., field, 60, ix); y, B, res = arc.fit(X[i:], np.r_[X[i], V[i]], np.full(16, 0.0065), 5640., 86400.)
        return a, np.sqrt((res**2).sum(1).mean()), B
    out = []
    for known in (True, False):
        s = i-1440; arc = O.Arc(k[s], 172800., field, 60, ix, known_at=k[i] if known else None)
        y, B, res = arc.fit(X[s:], np.r_[X[s], V[s]], [0.0065], 1e9, 86400., rounds=6)
        Y = arc.run(y, B, 1e9); e = O.rtn(X[i:i+1441], V[i:i+1441], X[i:i+1441]-Y[1440:, :3])
        # effect of drag over the predicted day alone
        Z = arc.run(y, [B[0], 0.0], 86400.); d = O.rtn(X[i:i+1441], V[i:i+1441], Y[1440:, :3]-Z[1440:, :3])
        out.append((B[0], np.sqrt((res**2).sum(1).mean()), e[::10], d[::10, 1], arc.lnrho[::20]))
    return a, out
if __name__ == '__main__':
    k, X, V, field, ix = common.load(); t0 = time.time()
    def ap(a, b): q = (ix.t3 >= a-1e-6) & (ix.t3 < b-1e-6); return ix.ap[q].max()
    starts = [i for i in range(1440, len(k)-1440, 720)]; days = [i for i in range(0, len(k)-1440, 1440) if ap(k[i]/86400, k[i]/86400+1) <= 15]
    print(len(starts), 'predictions,', len(days), 'calm days to fit')
    with ProcessPoolExecutor(8, initializer=init) as p: R = list(p.map(job, [('fit', i) for i in days] + [('pred', i) for i in starts]))
    F = [r for r in R if r[0][0] == 'fit']; Q = [r for r in R if r[0][0] == 'pred']
    np.savez('data/test.npz', fit_i=[r[0][1] for r in F], fit_rms=[r[1] for r in F], fit_B=np.array([r[2] for r in F]),
             start=[k[r[0][1]] for r in Q], B=[[c[0] for c in r[1]] for r in Q], rms=[[c[1] for c in r[1]] for r in Q],
             err=np.array([[c[2] for c in r[1]] for r in Q]), drag=np.array([[c[3] for c in r[1]] for r in Q]), lnrho=np.array([[c[4] for c in r[1]] for r in Q]),
             ap_fit=[ap(k[r[0][1]]/86400-1, k[r[0][1]]/86400) for r in Q], ap_pred=[ap(k[r[0][1]]/86400, k[r[0][1]]/86400+1) for r in Q])
    print('done in %.0f s' % (time.time()-t0))
