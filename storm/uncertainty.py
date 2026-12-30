"""Three rules for the along-track uncertainty of a predicted orbit.

All of them say: the atmosphere model is off by a share of the density, and that share fades with time
(correlation exp(-rate * time)). An error in the drag pushes the satellite along its track by three times
its double integral over time.
"""
import numpy as np
from scipy.optimize import minimize

BIN = 1800.0; FIT = 48; N = 48 + 144             # half hours: 24 h of fit, then 72 h of prediction
HOURS = (24, 48, 72)


def published(effect, hours, s=0.15, rate=1e-6):
    """Schiemenz 2021, equation 2.249, with the drag effect along the track taken from the orbit model."""
    x = rate * np.asarray(hours) * 3600.0
    return s * np.abs(effect) * 2/x**2 * np.sqrt(2*x**3/3 - x**2 - 2*x*np.exp(-x) - 2*np.exp(-x) + 2)


def weights(drag):
    """How a relative density error in each half hour moves the miss after 24, 48 and 72 h. drag: (n, 192) in m/s^2.

    The fit of position, velocity and drag factor takes out whatever looks like an offset, a drift or
    the modelled drag itself during the first 24 hours.
    """
    t = np.arange(N + 1) * BIN; mid = t[:-1] + BIN/2
    L = 3 * BIN * np.clip(t[:, None] - mid, 0, None)                       # double integral, from bins to times
    E = L[None] * drag[:, None, :]; D = E.sum(2)                           # (n, times, bins), modelled drag alone
    out = np.empty((len(drag), 3, N)); at = [FIT + 2*h for h in HOURS]; u = t / t[FIT]
    for i in range(len(drag)):
        A = np.c_[np.ones(N + 1), u, D[i] / D[i, FIT]]
        out[i] = E[i, at] - A[at] @ np.linalg.lstsq(A[:FIT+1], E[i, :FIT+1], rcond=None)[0]
    return out


def fading(rate):
    t = np.arange(N) * BIN; return np.exp(-rate * np.abs(t[:, None] - t))


def covariance(W, size, rate, rest):
    """Covariance of the misses after 24, 48 and 72 h. size: relative density error, one number or one per half hour."""
    Z = W * (size if np.ndim(size) == 0 else size[:, None, :]); C = Z @ fading(rate) @ Z.transpose(0, 2, 1)
    h = np.array(HOURS) / 24.0; return C + (rest * h[:, None]) * (rest * h)


def storm_size(s0, s1, level):
    """Relative density error for every half hour. level: storm level (n, 4) for the fitted day and the three predicted days."""
    return np.repeat(s0 + s1 * level / 100.0, 48, axis=1)


def storm_level(last_day, forecast):
    """Mean ap of the last 24 hours for the fitted day, then the larger of that and NOAA's predicted Ap."""
    return np.c_[last_day, np.maximum(forecast, last_day[:, None])]


def cost(C, miss):
    """Minus the log likelihood (normal errors), averaged over predictions."""
    s, d = np.linalg.slogdet(C); return 0.5 * (d + (miss * np.linalg.solve(C, miss[..., None])[..., 0]).sum(1)).mean()


def fit(W, miss, level=None):
    """Maximum likelihood. Returns (size, rate, rest) or, with storm levels, (size at zero, growth per 100 Ap, rate, rest)."""
    if level is None:
        f = lambda p: cost(covariance(W, np.exp(p[0]), np.exp(p[1]), np.exp(p[2])) + np.eye(3)*1e-2, miss); start = [[np.log(s), np.log(r), np.log(10.)] for s in (.1, .3) for r in (1e-6, 1e-5)]
    else:
        f = lambda p: cost(covariance(W, storm_size(np.exp(p[0]), np.exp(p[1]), level), np.exp(p[2]), np.exp(p[3])) + np.eye(3)*1e-2, miss); start = [[np.log(s), np.log(g), np.log(r), np.log(10.)] for s in (.1,) for g in (.1, 1.) for r in (1e-6, 1e-5)]
    best = min((minimize(f, p, method='Nelder-Mead', options=dict(xatol=1e-3, fatol=1e-6, maxiter=2000)) for p in start), key=lambda r: r.fun)
    return np.exp(best.x), best.fun
