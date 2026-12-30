"""Fit an orbit to a stretch of precise positions and carry it forward."""
import warnings, numpy as np, erfa, pymsis
from . import forces as F, frames as R

DAY = 86400.0


class Arc:
    """All tables for one stretch of time, starting at gps second k0."""
    def __init__(self, k0, seconds, field, nmax, indices, known_at=None, srp=0.01, table=None):
        self.k0, self.T, self.nmax, self.srp = k0, seconds, nmax, srp
        self.C, self.S = field[0][:nmax+1, :nmax+1].copy(), field[1][:nmax+1, :nmax+1].copy(); self.f = F.factors(nmax)
        self.ix, self.known = indices, known_at
        m0 = k0 / DAY; self.dtQ, self.dtB, self.dtR = 1800.0, 600.0, 30.0
        tq = np.arange(0, seconds + 2*self.dtQ, self.dtQ); Q, _, W = R.rotation_parts(m0 + tq/DAY)
        _, era, _ = R.rotation_parts(np.array([m0, m0 + seconds/DAY])); turns = np.round((seconds/DAY*2*np.pi*1.00273781191 - (era[1]-era[0]))/(2*np.pi))
        self.era0, self.rate = era[0], (era[1] - era[0] + 2*np.pi*turns)/seconds
        self.Q = np.ascontiguousarray(Q); self.W = np.ascontiguousarray(W[len(W)//2])
        self.sun, self.moon = (np.ascontiguousarray(x) for x in R.sun_moon(m0 + np.arange(0, seconds + 2*self.dtB, self.dtB)/DAY))
        self.tr = np.arange(0, seconds + self.dtR/2, self.dtR); self.Mr = R.matrix(m0 + self.tr/DAY)
        self.tab = table(R.to_utc(m0 + self.tr/DAY)) if table else indices.table(R.to_utc(m0 + self.tr/DAY), None if known_at is None else known_at/DAY)
        n = len(self.tr); self.lnrho = np.full(n, -60.0); self.slope = np.zeros(n); self.rnom = np.full(n, 6.85e6)

    def air(self, Y, h):
        """Density along the current orbit, and how it changes with height."""
        t = np.arange(len(Y))*h; X = np.empty((len(self.tr), 3))
        i = np.minimum((self.tr/h).astype(int), len(Y)-2); u = (self.tr/h - i)[:, None]      # Hermite between steps
        p0, p1, v0, v1 = Y[i, :3], Y[i+1, :3], Y[i, 3:]*h, Y[i+1, 3:]*h
        X = (2*u**3-3*u**2+1)*p0 + (u**3-2*u**2+u)*v0 + (-2*u**3+3*u**2)*p1 + (u**3-u**2)*v1
        E = np.einsum('nij,nj->ni', self.Mr, X); lon, lat, hgt = erfa.gc2gd(1, E)
        m = R.to_utc(self.k0/DAY + self.tr/DAY); dates = np.datetime64('1858-11-17') + (m*DAY*1000).astype('timedelta64[ms]')
        fd, fa, ap = self.tab
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            a, b = (np.asarray(pymsis.calculate(dates, np.degrees(lon), np.degrees(lat), (hgt+dz)/1e3, fd, fa, ap, version=2.1, geomagnetic_activity=-1)).reshape(len(m), -1)[:, 0].astype(float) for dz in (-1000., 1000.))
        self.lnrho = 0.5*(np.log(a)+np.log(b)); self.slope = (np.log(b)-np.log(a))/2000.; self.rnom = np.linalg.norm(X, axis=1)

    def run(self, y0, drag, seg, seconds=None, h=60.0, nmax=None):
        nm = self.nmax if nmax is None else nmax
        f = self.f if nm == self.nmax else F.factors(nm)
        env = (self.era0, self.rate, self.Q, self.W, self.dtQ, self.sun, self.moon, self.dtB, self.lnrho, self.slope, self.rnom, self.dtR)
        C, S = np.ascontiguousarray(self.C[:nm+1, :nm+1]), np.ascontiguousarray(self.S[:nm+1, :nm+1])
        return F.integrate(np.asarray(y0, float), int(round((seconds or self.T)/h)), h, env, C, S, nm, f, np.asarray(drag, float), float(seg), self.srp, F.A8, F.B8, F.C8)

    def step_miss(self, X, V, drag, h=60.0):
        """How much the velocity changes in each step beyond what the model gives, in radial, along-track and cross-track parts [m/s]."""
        Y = np.c_[X, V]; self.air(Y, h); nm = self.nmax
        env = (self.era0, self.rate, self.Q, self.W, self.dtQ, self.sun, self.moon, self.dtB, self.lnrho, self.slope, self.rnom, self.dtR)
        Z = F.one_step(Y[:-1], h, env, np.ascontiguousarray(self.C), np.ascontiguousarray(self.S), nm, self.f, np.array([drag]), 1e12, self.srp, F.A8, F.B8, F.C8)
        return rtn(X[1:], V[1:], V[1:] - Z[:, 3:]), rtn(X[1:], V[1:], X[1:] - Z[:, :3])

    def fit(self, X, y0, drag, seg, seconds, rounds=5, h=60.0):
        """Least squares on positions X (every 60 s, inertial). Returns state, drag factors, residuals."""
        y0 = np.array(y0, float); drag = np.array(drag, float); k = int(round(60/h)); n = int(round(seconds/60)); obs = X[:n+1]
        for it in range(rounds):
            Y = self.run(y0, drag, seg, seconds, h); self.air_fit(Y, y0, drag, seg, h)
            Y = self.run(y0, drag, seg, seconds, h); res = obs - Y[::k, :3]
            if it == rounds-1: break
            if it < 2:                                   # partials with a coarse gravity field are good enough
                base = self.run(y0, drag, seg, seconds, 60.0, 8)[:, :3]; J = []
                for j in range(6):
                    d = np.zeros(6); d[j] = 50.0 if j < 3 else 0.05; J.append((self.run(y0+d, drag, seg, seconds, 60.0, 8)[:, :3]-base).ravel()/d[j])
                for j in range(len(drag)):
                    d = np.zeros(len(drag)); d[j] = 0.003; J.append((self.run(y0, drag+d, seg, seconds, 60.0, 8)[:, :3]-base).ravel()/0.003)
                J = np.array(J).T; sc = np.linalg.norm(J, axis=0)
            dx = np.linalg.lstsq(J/sc, res.ravel(), rcond=1e-13)[0]/sc; y0 += dx[:6]; drag += dx[6:]
        return y0, drag, res

    def air_fit(self, Y, y0, drag, seg, h):
        """Refresh the density table over the whole stretch, not only the fitted part."""
        full = Y if len(Y) > round(self.T/h) else self.run(y0, drag, seg, self.T, h)
        self.air(full, h)


def drag_along(arc, Y, drag, h=60.0):
    """Modelled drag along the track [m/s^2], averaged over half hours."""
    i = np.minimum((arc.tr/h).astype(int), len(Y)-1); r, v = Y[i, :3], Y[i, 3:]; w = v - np.cross([0, 0, F.OMEGA], r)
    a = 0.5*np.exp(arc.lnrho)*drag*np.linalg.norm(w, axis=1)*(w*v).sum(1)/np.linalg.norm(v, axis=1); n = int(1800/arc.dtR)
    return a[:len(a)//n*n].reshape(-1, n).mean(1)


def rtn(X, V, d):
    """Difference d in radial, along-track and cross-track parts."""
    r = X/np.linalg.norm(X, axis=1)[:, None]; c = np.cross(X, V); c /= np.linalg.norm(c, axis=1)[:, None]; t = np.cross(c, r)
    return np.stack([(d*r).sum(1), (d*t).sum(1), (d*c).sum(1)], 1)
