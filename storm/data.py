"""Reading Swarm orbits and storm indices."""
import glob, zipfile, numpy as np

def read_orbits(folder, sat='A', first='20140101', last='20991231', step=60):
    """Precise positions [m] and velocities [m/s] in the Earth-fixed frame, every `step` seconds of GPS time.
    `first` and `last` are the days in the file names (the later one of the two)."""
    out = {}
    for f in sorted(glob.glob(f'{folder}/SW_OPER_SP3{sat}COM_2__*.ZIP')):
        if not first <= f.split('_')[-2][:8] <= last: continue
        z = zipfile.ZipFile(f); t = z.read([n for n in z.namelist() if n.lower().endswith('.sp3')][0]).decode().splitlines()
        key = None
        for l in t:
            if l[0] == '*':
                y, mo, d, h, mi = (int(l[a:b]) for a, b in ((3, 7), (8, 10), (11, 13), (14, 16), (17, 19))); s = float(l[20:31])
                mjd = int((np.datetime64(f'{y:04d}-{mo:02d}-{d:02d}') - np.datetime64('1858-11-17')).astype(int))
                key = mjd * 86400 + h * 3600 + mi * 60 + round(s); key = key if key % step == 0 else None
            elif key is not None and l[0] in 'PV':
                v = [float(l[4:18]), float(l[18:32]), float(l[32:46])]
                out.setdefault(key, [None, None])[0 if l[0] == 'P' else 1] = np.array(v) * (1e3 if l[0] == 'P' else 0.1)
    if not out: return np.empty(0, int), np.empty((0, 3)), np.empty((0, 3))
    k = np.array(sorted(out)); P = np.array([out[i][0] for i in k]); Vv = np.array([out[i][1] for i in k])
    bad = np.abs(P).max(1) < 1e3
    return k[~bad], P[~bad], Vv[~bad]


class Indices:
    def __init__(self, path):
        r = [l.split() for l in open(path) if not l.startswith('#')]
        r = [x for x in r if int(x[0]) >= 2013]
        self.mjd = np.array([int((np.datetime64(f'{x[0]}-{x[1]}-{x[2]}') - np.datetime64('1858-11-17')).astype(int)) for x in r])
        self.ap = np.array([[float(v) for v in x[15:23]] for x in r]).ravel(); self.t3 = (self.mjd[:, None] + np.arange(8) / 8).ravel()
        self.Ap = np.array([float(x[23]) for x in r]); self.f107 = np.array([float(x[25]) for x in r])
        self.missing = self.f107 < 50                       # the file marks a missing day with -1
        self.f107 = self.f107[np.maximum.accumulate(np.where(self.missing, 0, np.arange(len(self.f107))))]     # carry the last value on
        if self.ap.min() < 0 or self.f107.min() < 50: raise ValueError('missing storm index')
    def slot(self, mjd): return ((np.asarray(mjd) - self.mjd[0]) * 8 + 1e-9).astype(int)
    def table(self, mjd, start=None):
        """Values for the atmosphere model. With `start`, nothing after that moment is used: the last day is carried on."""
        ap = self.ap; f = self.f107; k0 = self.slot(mjd); d = np.floor(mjd).astype(int) - self.mjd[0]
        if start is None:
            fa = np.array([f[max(i-40, 0):i+41].mean() for i in d]); fd = f[d - 1]
        else:
            ap = ap.copy(); s = int(self.slot(start)); ap[s:] = ap[s-8:s].mean()
            ds = int(np.floor(start)) - self.mjd[0]; fd = f[np.minimum(d, ds) - 1]; fa = np.full(len(d), f[ds-81:ds].mean())
            past = mjd < start; fa = np.where(past, fa, fa)
        A = np.empty((len(k0), 7)); A[:, 0] = np.array([ap[k//8*8:k//8*8+8].mean() for k in k0])
        for j in range(4): A[:, 1+j] = ap[k0 - j]
        A[:, 5] = np.array([ap[k-11:k-3].mean() for k in k0]); A[:, 6] = np.array([ap[k-19:k-11].mean() for k in k0])
        return fd, fa, A

    def drivers(self, mjd, start, future, forecast=None):
        """Values for the atmosphere model around a prediction that begins on day `start`.

        future: 'forecast' (NOAA's predicted Ap and F10.7), 'carried' (the last day carried on) or 'real' (what came).
        The 81-day mean of F10.7 always ends the day before the start.
        """
        s = int(start) - self.mjd[0]; ap, f = self.ap[(s-4)*8:(s+4)*8].copy(), self.f107[s-4:s+4].copy(); now = 4
        if future == 'forecast':
            ap[now*8:] = np.repeat(np.r_[forecast[0], forecast[0][-1:]], 8); f[now:] = np.r_[forecast[1], forecast[1][-1:]]
        elif future == 'carried':
            ap[now*8:] = ap[now*8-8:now*8].mean(); f[now:] = f[now-1]
        elif future != 'real': raise ValueError(future)
        k = np.floor((np.asarray(mjd) - (start - 4)) * 8 + 1e-9).astype(int); d = k // 8
        A = np.empty((len(k), 7)); A[:, 0] = ap.reshape(-1, 8).mean(1)[d]
        for j in range(4): A[:, 1+j] = ap[k - j]
        c = np.r_[0, np.cumsum(ap)]; A[:, 5] = (c[k-3] - c[k-11]) / 8; A[:, 6] = (c[k-11] - c[k-19]) / 8
        return f[d-1], np.full(len(k), self.f107[s-81:s].mean()), A
