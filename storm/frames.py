"""Times, Earth rotation, and the positions of the Sun and Moon."""
import numpy as np, erfa
from astropy.utils import iers
import astropy_iers_data
from scipy.interpolate import CubicSpline

iers.conf.auto_download = False
_eop = iers.IERS_A.open(astropy_iers_data.IERS_A_FILE)
_emjd = np.asarray(_eop['MJD'].value, float)
_eut1 = np.asarray(_eop['UT1_UTC'].value, float)
_ex = np.asarray(_eop['PM_x'].to_value('rad'), float)
_ey = np.asarray(_eop['PM_y'].to_value('rad'), float)
J2000 = 2451545.0


def gps_minus_utc(mjd):
    """Leap seconds between GPS time and UTC: 16 until July 2015, 17 until January 2017, then 18."""
    return 16.0 + (np.asarray(mjd) >= 57204) + (np.asarray(mjd) >= 57754)


def to_utc(mjd_gps):
    return mjd_gps - gps_minus_utc(mjd_gps) / 86400


# UT1-UTC jumps by a second at a leap second, UT1-GPS doesn't, so the second one is safe to interpolate
_ut1_gps = _eut1 - gps_minus_utc(_emjd)


def eop(mjd_utc):
    """UT1-GPS [s] and pole [rad]."""
    return np.interp(mjd_utc, _emjd, _ut1_gps), np.interp(mjd_utc, _emjd, _ex), np.interp(mjd_utc, _emjd, _ey)


def rotation_parts(mjd_gps):
    """Celestial-to-intermediate matrix Q, Earth rotation angle, polar motion matrix W. ITRF = W R3(era) Q GCRF."""
    mjd_gps = np.atleast_1d(mjd_gps)
    utc = to_utc(mjd_gps)
    tt = mjd_gps + 51.184 / 86400
    ut1, xp, yp = eop(utc)
    x, y = erfa.xy06(2400000.5, tt)
    s = erfa.s06(2400000.5, tt, x, y)
    Q = erfa.c2ixys(x, y, s)
    era = erfa.era00(2400000.5, mjd_gps + ut1 / 86400)
    W = erfa.pom00(xp, yp, erfa.sp00(2400000.5, tt))
    return Q, era, W


def matrix(mjd_gps):
    """Full GCRF-to-ITRF rotation matrices.

    The slow part (precession and nutation) is worked out every hour and joined with a cubic spline.
    """
    t = np.atleast_1d(mjd_gps); utc = to_utc(t); ut1, xp, yp = eop(utc)
    if len(t) > 100:
        a, b = np.floor(t.min()*24) - 3, np.ceil(t.max()*24) + 3; g = np.arange(a, b + 1)/24
        Q = CubicSpline(g, rotation_parts(g)[0])(t)
    else: Q = rotation_parts(t)[0]
    era = erfa.era00(2400000.5, t + ut1 / 86400); W = erfa.pom00(xp, yp, erfa.sp00(2400000.5, t + 51.184 / 86400))
    c, s = np.cos(era), np.sin(era)
    R = np.zeros((len(era), 3, 3)); R[:, 0, 0] = c; R[:, 0, 1] = s; R[:, 1, 0] = -s; R[:, 1, 1] = c; R[:, 2, 2] = 1
    return W @ R @ Q


def sun_moon(mjd_gps):
    """Geocentric GCRF positions of Sun and Moon [m]."""
    tt = np.atleast_1d(mjd_gps) + 51.184 / 86400
    pvh, _ = erfa.epv00(2400000.5, tt)
    AU = 149597870700.0
    sun = -pvh['p'] * AU
    moon = erfa.moon98(2400000.5, tt)['p'] * AU
    return sun, moon
