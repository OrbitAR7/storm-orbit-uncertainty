"""Plots of the result: how often each rule was right, and one storm season as an example."""
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, matplotlib.dates as md
from explain import gather
from score import numbers

COLORS = {'published': '#8a8a8a', 'fitted': '#2f5d8a', 'storm-aware': '#b5512b'}; MARKS = {'published': 's', 'fitted': '^', 'storm-aware': 'o'}
style = lambda ax: (ax.grid(color='0.9', lw=.6), ax.set_axisbelow(True), ax.tick_params(direction='in', top=True, right=True))

if __name__ == '__main__':
    d = gather([('A', 2020, 2026), ('B', 2020, 2026)]); block = (d['day'] - d['day'].min()) // 27; ok = np.isfinite(d['miss'])
    fig, ax = plt.subplots(figsize=(7, 4.2)); ax.axhline(95, color='0.25', lw=1, ls='--'); ax.text(1.5, 95.3, 'should be 95%', fontsize=8.5, color='0.25', va='bottom', ha='center')
    levels = (('calm\n(under 15)', 0, 15), ('unsettled\n(15 to 30)', 15, 30), ('stormy\n(30 and over)', 30, 1e9)); names = []
    for j, (name, lo, hi) in enumerate(levels):
        g = ok & (d['start'] >= lo) & (d['start'] < hi); names.append(f'{name}\n{g.sum()} predictions')
        for i, (rule, sd) in enumerate(d['sd'].items()):
            n, mid, ci = numbers((d['miss']/sd)[g], block[g]); x = j + (i - 1)*0.17
            ax.errorbar(x, 100*mid[0], yerr=[[100*(mid[0]-ci[0, 0])], [100*(ci[1, 0]-mid[0])]], fmt=MARKS[rule], ms=6, color=COLORS[rule], capsize=3, lw=1.3, label=rule if j == 0 else None)
    ax.set_xticks(range(3), names); ax.set_xlim(-0.5, 2.5); ax.set_ylim(72, 101); ax.set_xlabel('Storm level known at the start'); ax.set_ylabel('Real satellite inside the 95% range [%]')
    style(ax); ax.legend(title='uncertainty rule', loc='lower left', fontsize=9, title_fontsize=9); ax.set_title('Swarm A and B, 2020 to 2026, 24 hours ahead', fontsize=11); fig.tight_layout(); fig.savefig('results/inside_95.png', dpi=150); plt.close(fig)

    d = gather([('B', 2020, 2026)]); g = (d['day'] >= 60401) & (d['day'] < 60492); T = np.datetime64('1858-11-17') + d['day'][g].astype('timedelta64[D]'); miss = np.abs(d['miss'][g])
    fig, ax = plt.subplots(figsize=(8, 4.2))
    for rule in ('published', 'storm-aware'): ax.plot(T, 1.96*d['sd'][rule][g], '-', lw=1.4, color=COLORS[rule], drawstyle='steps-mid', label=f'95% limit, {rule} rule')
    ax.plot(T, miss, 'o', ms=4, color='0.15', label='real miss'); ax.set_yscale('log'); ax.set_ylim(1, 5e4); ax.set_ylabel('Along-track miss after 24 hours [m]'); ax.set_xlabel('Start of the prediction, 2024')
    ax.xaxis.set_major_locator(md.WeekdayLocator(interval=2)); ax.xaxis.set_major_formatter(md.DateFormatter('%-d %b')); style(ax); ax.legend(fontsize=9, loc='lower right'); ax.set_title('Swarm B around the storm of May 2024', fontsize=11); fig.tight_layout(); fig.savefig('results/may_2024.png', dpi=150)
    for r in ('published', 'storm-aware'): print(r, 'outside', int((miss > 1.96*d['sd'][r][g]).sum()), 'of', int(np.isfinite(miss).sum()))
