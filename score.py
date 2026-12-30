"""Count how often the real satellite is inside the predicted range. Uses settings.json as it is.

python score.py AB 2020 2026
"""
import json, sys, numpy as np
from set_rules import load, spread
from storm import uncertainty as U

SEEN = (60401, 60461)                              # April and May 2024, already seen in the small test
LEVELS = (('all', 0, 1e9), ('storm level under 15', 0, 15), ('15 to 30', 15, 30), ('30 and over', 30, 1e9))
WORST = (('ap up to 15', 0, 15), ('ap 18 to 67', 16, 67), ('ap 80 and over', 80, 1e9))


def numbers(z, block, draws=2000, seed=1):
    """Share inside 95% and 68%, mean squared z, each with a 95% interval from resampled 27-day blocks."""
    ok = np.isfinite(z); z, block = z[ok], block[ok]
    if not len(z): return None
    u, b = np.unique(block, return_inverse=True); s = np.stack([np.bincount(b, w, len(u)) for w in (np.ones(len(z)), np.abs(z) < 1.959964, np.abs(z) < 1, z**2)], 1)
    pick = np.random.default_rng(seed).integers(0, len(u), (draws, len(u))); r = s[pick].sum(1); r = r[:, 1:] / r[:, :1]
    return len(z), s[:, 1:].sum(0) / len(z), np.percentile(r, [2.5, 97.5], axis=0)


def verdict(ci): return 'too narrow' if ci[1, 0] < 0.95 else 'too wide' if ci[0, 0] > 0.95 else 'no difference found'


def table(d, sd, groups, key, hour, keep):
    h = U.HOURS.index(hour)
    for name, lo, hi in groups:
        g = keep & ((d[key] >= lo) & (d[key] < hi) if key == 'start' else (d[key] >= lo) & (d[key] <= hi))
        for rule in sd:
            r = numbers((d['miss'][:, h] / sd[rule][:, h])[g], d['block'][g])
            if r: print(f'{name:21s} {rule:12s} {r[0]:5d}  {100*r[1][0]:5.1f} ({100*r[2][0,0]:4.1f} to {100*r[2][1,0]:5.1f})  {100*r[1][1]:5.1f} ({100*r[2][0,1]:4.1f} to {100*r[2][1,1]:5.1f})  {r[1][2]:5.2f} ({r[2][0,2]:4.2f} to {r[2][1,2]:5.2f})' + ('  ' + verdict(r[2]) if key == 'start' else ''))


if __name__ == '__main__':
    sats, first, last = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); settings = json.load(open('settings.json')); parts = {s: load(s, first, last) for s in sats}
    d = {n: np.concatenate([p[n] for p in parts.values()]) for n in parts[sats[0]]}; d['sat'] = np.concatenate([[s] * len(p['day']) for s, p in parts.items()])
    d['block'] = (d['day'] - d['day'].min()) // 27; d['start'] = d['level'][:, 1]; sd = spread(d, settings); new = (d['day'] < SEEN[0]) | (d['day'] > SEEN[1]); every = np.ones(len(new), bool)
    head = f"{'':21s} {'rule':12s} {'n':>5s}  inside 95% range       inside 68% range       mean squared (1 is right)"
    for hour in U.HOURS: print(f'\nAfter {hour} hours, sorted by the storm level known at the start\n{head}'); table(d, sd, LEVELS, 'start', hour, every)
    if not new.all(): print(f'\nThe same after 24 hours without April and May 2024\n{head}'); table(d, sd, LEVELS, 'start', 24, new)
    if len(sats) > 1:
        for s in sats: print(f'\nSwarm {s} alone, after 24 hours\n{head}'); table(d, sd, LEVELS, 'start', 24, d['sat'] == s)
    print(f'\nAfter 24 hours, sorted by what then happened (highest ap in the predicted day)\n{head}'); table(d, sd, WORST, 'worst', 24, every)
    print('\nSize of the miss after 24 hours [m], median and 95th percentile\n' + ' ' * 21 + ' NOAA forecast    yesterday carried on   what really came'); other = {f: np.concatenate([load(s, first, last, f)['miss'] for s in sats]) for f in ('carried', 'real')}
    for name, lo, hi in WORST:
        g = (d['worst'] >= lo) & (d['worst'] <= hi) & np.isfinite(d['miss'][:, 0]); print(f'{name:21s}', '   '.join('%5.0f %6.0f' % tuple(np.percentile(np.abs(m[g, 0]), [50, 95])) for m in (d['miss'], other['carried'], other['real'])), f'   n = {g.sum()}')
    r = d['miss'][:, 0] / sd['storm-aware'][:, 0]; print('\nFarthest outside the storm-aware range after 24 hours')
    for i in np.argsort(-np.nan_to_num(np.abs(r)))[:12]: print(f"Swarm {d['sat'][i]} {np.datetime64('1858-11-17') + np.timedelta64(int(d['day'][i]), 'D')}  miss {d['miss'][i, 0]:7.0f} m, {abs(r[i]):4.1f} sigma, storm level at start {d['start'][i]:3.0f}, highest ap that day {d['worst'][i]:3.0f}")
