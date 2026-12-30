"""Turn the daily orbit files into one file per satellite and year, every 60 seconds.

python prepare.py A 2014 2019
"""
import sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
from storm.data import read_orbits


def month(a):
    sat, y, m = a
    # a file named after day d ends on day d; it also holds the last seconds of the day before
    return read_orbits('data/orbits', sat, f'{y}{m:02d}01', f'{y}{m:02d}31')


if __name__ == '__main__':
    sat, first, last = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    jobs = [(sat, y, m) for y in range(first, last + 1) for m in range(1, 13)]
    with ProcessPoolExecutor(8) as p: R = list(p.map(month, jobs))
    for y in range(first, last + 1):
        q = [r for r, j in zip(R, jobs) if j[1] == y and len(r[0])]
        k, i = np.unique(np.concatenate([r[0] for r in q]), return_index=True)
        np.savez(f'data/swarm{sat}_{y}.npz', k=k, P=np.concatenate([r[1] for r in q])[i], V=np.concatenate([r[2] for r in q])[i])
        gaps = np.where(np.diff(k) > 60)[0]
        print(sat, y, len(k), 'points,', len(gaps), 'gaps', [f'{(k[g+1]-k[g])/3600:.1f} h from day {k[g]/86400:.2f}' for g in gaps][:6])
