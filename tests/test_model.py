import numpy as np
from storm import forces as F, frames as R, orbit as O


def test_leap_seconds():
    # 30 June 2015, 1 July 2015, 31 December 2016, 1 January 2017
    assert R.gps_minus_utc(np.array([57203, 57204, 57753, 57754])).tolist() == [16, 17, 17, 18]


def test_earth_turns_evenly_through_a_leap_second():
    t = 57203 + np.arange(0, 48, 0.5) / 24                   # 30 June and 1 July 2015
    turn = np.unwrap(R.rotation_parts(t)[1])
    assert np.ptp(np.diff(turn)) < 1e-9


def test_gravity_is_the_slope_of_the_potential():
    n = 20; g = np.random.default_rng(1); C = np.tril(g.normal(size=(n+1, n+1))) * 1e-6; S = np.tril(g.normal(size=(n+1, n+1)), -1) * 1e-6
    S[:, 0] = 0; C[0, 0] = 1; C[1] = S[1] = 0
    f = F.factors(n); V = np.zeros((n+2, n+2)); W = V.copy(); p = np.array([4.1e6, -3.2e6, 4.4e6])
    acc = np.array(F.gravity(tuple(p), C, S, n, *f, V, W))
    def potential(q):
        F.gravity(tuple(q), C, S, n, *f, V, W)
        return F.GM / F.RE * ((C * V[:n+1, :n+1]).sum() + (S * W[:n+1, :n+1]).sum())
    slope = np.array([(potential(p+e) - potential(p-e)) / 20 for e in np.eye(3) * 10.0])
    assert np.allclose(acc, slope, rtol=1e-7)


def test_rotation_matrices():
    M = R.matrix(np.array([57000.3, 60440.7]))
    assert np.allclose(M @ M.transpose(0, 2, 1), np.eye(3), atol=1e-13) and np.allclose(np.linalg.det(M), 1)


def test_radial_along_cross():
    X, V = np.array([[7e6, 0, 0]]), np.array([[0, 7.5e3, 0]])
    assert np.allclose(O.rtn(X, V, np.array([[1.0, 2.0, 3.0]])), [[1, 2, 3]])


def test_missing_solar_flux_is_filled(tmp_path):
    from storm.data import Indices
    row = '2015 01 {:02d} 0 0.5 1 1 ' + '1 ' * 8 + '4 ' * 8 + '4 50 {} {} 2\n'
    f = tmp_path / 'kp.txt'; f.write_text(''.join(row.format(d, x, x) for d, x in ((12, 158.6), (13, -1.0), (14, 141.8))))
    assert Indices(f).f107.tolist() == [158.6, 158.6, 141.8]
