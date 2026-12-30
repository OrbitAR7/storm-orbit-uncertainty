"""Tried after the test: how much of the misses comes from one-day spikes in F10.7, such as a flare during the measurement?

A spike is a day with F10.7 more than 20% above the median of the three days on each side. The predictions that use
such a day in the fit or in the first predicted day are made again with that median in its place.
This looks at later days too, so it explains misses and is not a rule for real predictions.

python flux_spikes.py AB 2020 2026
"""
import json, sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
import predict
from score import numbers
from set_rules import load, spread
from storm import uncertainty as U
from storm.data import Indices

LIMIT = 1.2
date = lambda d: np.datetime64('1858-11-17') + np.timedelta64(int(d), 'D')


def smooth(ix):
    f = ix.f107; near = np.array([np.median(np.r_[f[max(0, i-3):i], f[i+1:i+4]]) for i in range(len(f))]); high = f > LIMIT * near
    return np.where(high, near, f), high, near


def start(*a):
    predict.start(*a); ix = predict.G['orbit'][4]; ix.f107 = smooth(ix)[0]


if __name__ == '__main__':
    sats, first, last = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); settings = json.load(open('settings.json')); ix = Indices('data/indices/Kp_ap_Ap_SN_F107_since_1932.txt'); _, high, near = smooth(ix)
    spikes = set(ix.mjd[high].tolist()); print('One-day spikes in F10.7: day, value, median of the days around it')
    for d, a, b in zip(ix.mjd[high], ix.f107[high], near[high]):
        if first <= int(str(date(d))[:4]) <= last: print(date(d), '%4.0f %4.0f' % (a, b))
    z0, z1, m0, m1, hit, level, day = [], [], [], [], [], [], []; print('\n            miss after 24 h [m]    in units of the storm-aware sigma\n            as published  smoothed   as published  smoothed')
    for sat in sats:
        d = load(sat, first, last); touched = np.array([bool({int(k)-1, int(k)-2} & spikes) for k in d['day']]); ok = np.isfinite(d['miss'][:, 0]); do = touched & ok
        with ProcessPoolExecutor(8, initializer=start, initargs=(sat, first, last)) as p: R = list(p.map(predict.predict, [int(k) for k in d['day'][do]]))
        miss = np.array([r[6][0][[6*h for h in U.HOURS], 1] for r in R]); new = {n: (v.copy() if isinstance(v, np.ndarray) else v) for n, v in d.items()}
        new['miss'][do] = miss; new['drag'][do] = [np.r_[r[8], r[9][0]] for r in R]; new['effect'][do] = [r[7][0][[6*h for h in U.HOURS]] for r in R]
        a, b = (x['miss'][:, 0] / spread(x, settings)['storm-aware'][:, 0] for x in (d, new))
        for i in np.where(do)[0]: print(f"{sat} {date(d['day'][i])} {d['miss'][i, 0]:9.0f} {new['miss'][i, 0]:9.0f} {a[i]:12.1f} {b[i]:9.1f}")
        for l, v in zip((z0, z1, m0, m1, hit, level, day), (a, b, d['miss'][:, 0], new['miss'][:, 0], do, d['level'][:, 1], d['day'])): l.append(v)
    z0, z1, m0, m1, hit, level, day = map(np.concatenate, (z0, z1, m0, m1, hit, level, day)); ok = np.isfinite(z0); out = lambda z, g: int((np.abs(z[g]) > 1.959964).sum())
    print(f'\n{hit.sum()} predictions use a spike. Median miss {np.median(abs(m0[hit])):.0f} m as published, {np.median(abs(m1[hit])):.0f} m smoothed.')
    print(f'Outside the storm-aware 95% range: {out(z0, hit)} of {hit.sum()} as published, {out(z1, hit)} smoothed. All {ok.sum()} predictions: {out(z0, ok)} and {out(z1, ok)}.')
    for name, g in (('all', ok), ('storm level 30 and over', ok & (level >= 30))):
        for what, z in (('as published', z0), ('smoothed', z1)):
            r = numbers(z[g], ((day - day.min()) // 27)[g]); print(f'storm-aware, {name}, {what}: {100*r[1][0]:.1f} ({100*r[2][0,0]:.1f} to {100*r[2][1,0]:.1f}) inside 95%, mean squared {r[1][2]:.2f}')
