"""List every day without a prediction, and why.

python left_out.py A 2014 2019
"""
import sys, numpy as np

DAY = 86400
date = lambda d: str(np.datetime64('1858-11-17') + np.timedelta64(int(d), 'D'))


def spans(days):
    """Days in a row as one entry."""
    s = np.split(np.array(days), np.where(np.diff(days) != 1)[0] + 1) if len(days) else []
    return ', '.join(date(a[0]) if len(a) == 1 else f'{date(a[0])} to {date(a[-1])}' for a in s) or 'none'


if __name__ == '__main__':
    sat, first, last = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); z = np.load(f'data/predictions{sat}_{first}_{last}.npz'); burn = np.load(f'data/burns{sat}_{first}_{last}.npy')
    k = np.concatenate([np.load(f'data/swarm{sat}_{y}.npz')['k'] for y in range(first, last + 1)]); d0, d1 = k[0] // DAY + 1, k[-1] // DAY; done = set(z['day'].tolist())
    fired = {d for d in range(d0, d1) if ((burn > (d-1)*DAY) & (burn <= (d+1)*DAY)).any()}; gone = [d for d in range(d0, d1) if d not in done]
    b = [d for d in gone if d in fired]; g = [d for d in gone if d not in fired]; m = z['miss'][:, 0, :, 1]; ok = [np.isfinite(m[:, 6*h]) & (z['clean'] > h/24) for h in (24, 48, 72)]
    text = f'Swarm {sat}, starts from {date(d0)} to {date(d1-1)}: {d1-d0} days, {len(done)} predictions\nWith a full 24, 48 and 72 hours: {ok[0].sum()}, {ok[1].sum()}, {ok[2].sum()}\n\n{len(b)} left out for a burn in the fit or the next 24 hours:\n{spans(b)}\n\n{len(g)} left out for a gap in the precise orbit:\n{spans(g)}\n'
    open(f'results/left_out_{sat}_{first}_{last}.txt', 'w').write(text); print(text)
