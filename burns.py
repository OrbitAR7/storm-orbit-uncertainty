"""List thruster burns: minutes where the velocity jumps by more than the drag and the orbit's own noise ever do.

python burns.py A 2014 2019
"""
import sys, numpy as np

LIMIT = np.array([0.5, 0.3, 1.0])     # radial, along-track, cross-track [mm/s in one minute]; normal minutes stay below about half of this


def burns(sat, first, last):
    z = [np.load(f'data/jumps{sat}_{y}.npz') for y in range(first, last + 1)]
    k = np.concatenate([a['k'] for a in z]); dv = np.concatenate([a['dv'] for a in z]); return k, dv, (np.abs(dv) > LIMIT).any(1)


if __name__ == '__main__':
    sat, first, last = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); k, dv, hit = burns(sat, first, last)
    np.save(f'data/burns{sat}_{first}_{last}.npy', k[hit]); lines = ['day         minutes  radial  along  cross  [mm/s, summed]']
    for d in np.unique(k[hit] // 86400):
        g = hit & (k // 86400 == d); lines.append('%s  %7d  %6.1f %6.1f %6.1f' % (np.datetime64('1858-11-17') + np.timedelta64(int(d), 'D'), g.sum(), *dv[g].sum(0)))
    open(f'results/burns_{sat}_{first}_{last}.txt', 'w').write('\n'.join(lines) + '\n'); print(len(lines) - 1, 'days with burns')
    rest = ~np.isin(k // 86400, np.unique(k[hit] // 86400)); print('largest on all other days [mm/s]: radial %.2f, along %.2f, cross %.2f' % tuple(np.abs(dv[rest]).max(0)))
