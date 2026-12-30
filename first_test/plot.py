"""Miss along the orbit after 24 hours against the start of the prediction."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, matplotlib.dates as md
z = np.load('data/test.npz'); e = z['err'][:, :, -1, 1]/1e3; a, b = z['ap_fit'], z['ap_pred']; calm = (a <= 15) & (b <= 15); t = z['start']/86400
burn = (60415+4.5/24 > t-1) & (60415+4.5/24 < t+1); print('predictions touched by the 15 April burn:', burn.sum(), '| calm among them', (burn & calm).sum(), '| their T errors [m]', (e[burn & calm, 1]*1e3).round())
for n, g in (('all calm', calm), ('without the burn', calm & ~burn)): print(n, g.sum(), 'median |T| known %.0f, observed %.0f; sd known %.0f, observed %.0f m' % (*np.median(np.abs(e[g]), 0)*1e3, *e[g].std(0, ddof=1)*1e3))
sd = e[calm & ~burn, 0].std(ddof=1); T = np.datetime64('1858-11-17T00:00') + (t*1440).round().astype('timedelta64[m]')
print('10 May 12:00 known: %.1f calm sd' % (e[np.argmin(abs(t-60440.5)), 0]/sd), '| 11 May 00:00: %.1f' % (e[np.argmin(abs(t-60441)), 0]/sd))
fig, ax = plt.subplots(figsize=(8, 4.2)); ax.axhspan(-3*sd, 3*sd, color='0.88', label='three times the calm-day spread', zorder=0); ax.axhline(0, color='0.5', lw=.7)
ax.plot(T, e[:, 0], 'o', ms=4.5, color='#b5512b', label='space weather as known at the start'); ax.plot(T, e[:, 1], '^', ms=4.5, mfc='none', color='#2f5d8a', label='space weather as it really was')
ax.set_ylabel('Along-track miss after 24 hours [km]'); ax.set_xlabel('Start of the prediction, 2024'); ax.xaxis.set_major_locator(md.WeekdayLocator(interval=1)); ax.xaxis.set_major_formatter(md.DateFormatter('%-d %b'))
ax.grid(color='0.9', lw=.6); ax.set_axisbelow(True); ax.legend(frameon=True, fontsize=9, loc='upper left'); ax.tick_params(direction='in', top=True, right=True); ax.set_title('Swarm A: predicted against precise orbit', fontsize=11)
fig.tight_layout(); fig.savefig('results/first_test.png', dpi=150)
