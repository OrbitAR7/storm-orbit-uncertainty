"""Worked out after the test, to explain its result. Nothing here changes the settings.

python explain.py
"""
import json, numpy as np
from scipy.stats import norm
from set_rules import load, spread
from storm.data import Indices

ix = Indices('data/indices/Kp_ap_Ap_SN_F107_since_1932.txt'); settings = json.load(open('settings.json'))


def gather(parts):
    """Misses after 24 hours, one sigma of each rule and what sorts them, for several satellites and spans of years."""
    d = [load(*p) for p in parts]; join = lambda f: np.concatenate([f(x) for x in d]); day = join(lambda x: x['day']); i = day - ix.mjd[0]
    return dict(day=day, miss=join(lambda x: x['miss'][:, 0]), start=join(lambda x: x['level'][:, 1]), worst=join(lambda x: x['worst']), sun=np.array([ix.f107[j-81:j].mean() for j in i]),
                sd={r: join(lambda x: spread(x, settings)[r][:, 0]) for r in ('published', 'fitted', 'storm-aware')}, real=np.concatenate([load(*p, 'real')['miss'][:, 0] for p in parts]))


def crps(miss, sd):
    """Average distance between the predicted range and what happened [m]. Rewards a range that is both true and narrow."""
    z = miss / sd; return (sd * (z * (2*norm.cdf(z) - 1) + 2*norm.pdf(z) - 1/np.sqrt(np.pi))).mean()


def surprise(miss, sd):
    """Minus the log likelihood of what happened. Punishes a miss far outside the range much harder than the score above."""
    return (0.5*(miss/sd)**2 + np.log(sd) + 0.5*np.log(2*np.pi)).mean()


if __name__ == '__main__':
    old, new = gather([('A', 2014, 2019)]), gather([('A', 2020, 2026), ('B', 2020, 2026)]); ok = np.isfinite(new['miss']); print('All numbers are for 24 hours ahead.')
    print('\nIs the storm-aware rule only better because it is wider? Test years, smaller is better in both scores.\n' + ' ' * 24 + 'published  fitted  storm-aware')
    for name, lo, hi in (('storm level under 15', 0, 15), ('15 to 30', 15, 30), ('30 and over', 30, 1e9)):
        g = ok & (new['start'] >= lo) & (new['start'] < hi); print(name)
        for what, f, form in (('  half width, median [m]', lambda m, s: 1.96*np.median(s), '%8.0f %7.0f %12.0f'), ('  CRPS [m]', crps, '%8.0f %7.0f %12.0f'), ('  minus log likelihood', surprise, '%8.2f %7.2f %12.2f')): print(f'{what:24s}', form % tuple(f(new['miss'][g], s[g]) for s in new['sd'].values()))
    print('\nStrongest storms: inside the 95% range\n                        published  fitted  storm-aware     n   separate days')
    for name, lo, hi in (('storm level 30 to 50', 30, 50), ('50 to 80', 50, 80), ('80 and over', 80, 1e9)):
        g = ok & (new['start'] >= lo) & (new['start'] < hi); print(f'{name:22s}', '%10.1f %7.1f %12.1f' % tuple(100*np.mean(np.abs(new['miss'][g]/s[g]) < 1.959964) for s in new['sd'].values()), f'{g.sum():6d} {len(np.unique(new["day"][g])):8d}')
    print('\nMean squared miss of the storm-aware rule (1 is right) by solar activity, storm level under 30\nF10.7, mean of 81 days     Swarm A 2014 to 2019        Swarm A and B 2020 to 2026')
    for lo, hi in ((60, 75), (75, 100), (100, 140), (140, 180), (180, 300)):
        t = []
        for d in (old, new):
            g = np.isfinite(d['miss']) & (d['start'] < 30) & (d['sun'] >= lo) & (d['sun'] < hi); t.append('%5.2f  (n = %4d)' % (((d['miss']/d['sd']['storm-aware'])[g]**2).mean(), g.sum()) if g.sum() > 20 else '    -           ')
        print(f'{lo:3d} to {hi:3d}               ', '            '.join(t))
    g = ok & (new['worst'] >= 80); a, b = (np.sqrt(np.mean(new[n][g]**2)) for n in ('miss', 'real'))
    print(f'\nDays with ap of 80 or more ({g.sum()} predictions): root mean square miss {a:.0f} m with the forecast, {b:.0f} m with the space weather that really came.\nThe real space weather takes away {100*(1-(b/a)**2):.0f}% of the squared miss.')
