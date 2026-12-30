"""Print the numbers of the small test."""
import numpy as np
z = np.load('data/test.npz'); f = z['fit_rms']; print('calm-day fits: median %.2f m, 9 of 10 under %.2f m, worst %.2f m, n=%d' % (np.median(f), np.quantile(f, .9), f.max(), len(f)))
e, d, a, b = z['err'], z['drag'], z['ap_fit'], z['ap_pred']; t = z['start']/86400
calm = (a <= 15) & (b <= 15); storm = b >= 80; mid = ~calm & ~storm; N = e.shape[2]-1
print('predictions: calm', calm.sum(), 'in between', mid.sum(), 'storm', storm.sum())
med = lambda x: np.median(np.abs(x)); lab = ['known at start', 'observed']
for c in (0, 1):
    x = e[calm, c]; print(f'calm, {lab[c]}: median |R| {med(x[:, N, 0]):.1f}, |N| {med(x[:, N, 2]):.1f}, |T| {med(x[:, N, 1]):.0f} m; mean T {x[:, N, 1].mean():.0f}, sd {x[:, N, 1].std(ddof=1):.0f} m; drag effect {med(d[calm, c, N]):.0f} m; ratio {med(x[:, N, 1])/med(d[calm, c, N]):.2f}')
    print('   growth of |T| at 3, 6, 12, 24 h:', [round(med(x[:, h*6, 1])) for h in (3, 6, 12, 24)])
sd = e[calm, 0, N, 1].std(ddof=1)
for g, n in ((mid, 'in between'), (storm, 'storm')):
    for c in (0, 1): print(f'{n}, {lab[c]}: median |T| {med(e[g, c, N, 1]):.0f} m, largest {np.abs(e[g, c, N, 1]).max():.0f} m, outside 3 calm sd: {(np.abs(e[g, c, N, 1]) > 3*sd).sum()} of {g.sum()}')
print('around 10 May  (3 calm sd = %.0f m)' % (3*sd)); 
for i in range(len(t)):
    if 60437.9 < t[i] < 60444: 
        day = np.datetime64('1858-11-17') + int(round(t[i]*24))*np.timedelta64(1, 'h'); print(day, 'ap max fit/pred %3d %3d' % (a[i], b[i]), '| T error after 24 h: known %7.0f  observed %7.0f m | drag effect observed %6.0f m | factor %.4f' % (e[i, 0, N, 1], e[i, 1, N, 1], d[i, 1, N], z['B'][i, 1]))
print('drag factor (24 h, observed): calm median %.4f, sd %.4f' % (np.median(z['B'][calm, 1]), z['B'][calm, 1].std()))
print('one-day fit rms with one factor, calm: median %.1f m' % np.median(z['rms'][calm, 1]))
big = np.argsort(-np.abs(e[calm, 1, N, 2]))[:3]; print('largest calm cross-track:', np.abs(e[calm, 1, N, 2])[big].round(1), 'radial max', np.abs(e[calm, 1, N, 0]).max().round(1))
print('--- worst calm days'); fi = z['fit_i']; k = np.load('data/swarmA.npz')['k']
for j in np.argsort(-f)[:3]: print(np.datetime64('1858-11-17') + int(k[fi[j]]//86400), 'fit %.2f m' % f[j], 'factors', z['fit_B'][j].min().round(4), 'to', z['fit_B'][j].max().round(4))
print('--- first look at the 2021 rule, model error 15%, slow fading (1e-6 per s)')
x = 86400e-6; k1 = 2/x**2*np.sqrt(2*x**3/3-x*x-2*x*np.exp(-x)-2*np.exp(-x)+2)
for c in (0, 1):
    s = 0.15*k1*np.abs(d[:, c, N]); r = np.abs(e[:, c, N, 1])/s
    print(lab[c], {n: 'inside 2 sigma %d of %d, largest %.1f sigma' % ((r[g] <= 2).sum(), g.sum(), r[g].max()) for g, n in ((calm, 'calm'), (mid, 'in between'), (storm, 'storm'))})
