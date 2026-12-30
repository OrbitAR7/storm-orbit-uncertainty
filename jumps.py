"""Carry the precise orbit forward minute by minute with the model and save what the velocity does beyond it.

A thruster burn shows as a jump within one minute. No prediction is used.

python jumps.py A 2014 2019
"""
import os
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ[v] = '1'
import sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
from storm import common, orbit as O

DRAG = 0.0065            # a typical drag factor for Swarm, good enough for one minute


def year(a):
    sat, y = a; k, X, V, field, ix = common.load_years(sat, y, y); out = []
    for i in range(0, len(k), 1440):
        n = min(1441, len(k) - i)
        if n < 2: continue
        kk = k[i:i+n]
        if kk[-1] - kk[0] != (n - 1) * 60:                 # a data gap: go through the pieces one by one
            cut = np.r_[0, np.where(np.diff(kk) != 60)[0] + 1, n]
        else: cut = np.array([0, n])
        for p, q in zip(cut[:-1], cut[1:]):
            if q - p < 3: continue
            arc = O.Arc(kk[p], float((q - p - 1) * 60), field, 60, ix); dv, dx = arc.step_miss(X[i+p:i+q], V[i+p:i+q], DRAG)
            out.append(np.c_[kk[p+1:q], dv * 1e3])
    out = np.concatenate(out); np.savez(f'data/jumps{sat}_{y}.npz', k=out[:, 0].astype(int), dv=out[:, 1:].astype('f4')); return y, len(out)


if __name__ == '__main__':
    sat, first, last = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    with ProcessPoolExecutor(min(8, last - first + 1)) as p:
        for r in p.map(year, [(sat, y) for y in range(first, last + 1)]): print(sat, *r)
