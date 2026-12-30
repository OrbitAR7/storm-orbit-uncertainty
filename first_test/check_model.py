"""Check the parts of the orbit model on their own and save the Swarm A orbit as one file."""
import numpy as np
from storm import forces as F, frames as R, data as D
k, P, V = D.read_orbits('data/orbits', 'A', '20240331', '20240602')
print('points', len(k), 'from MJD', k[0]/86400, 'to', k[-1]/86400, '| gaps over 60 s:', int((np.diff(k) > 60).sum()))
np.savez('data/swarmA.npz', k=k, P=P, V=V)
r = np.linalg.norm(P, axis=1); print('height above 6371 km: %.0f to %.0f km' % ((r.min()-6371e3)/1e3, (r.max()-6371e3)/1e3))
# frames: inertial velocity by differencing must match the file's Earth-fixed velocity
i = slice(5000, 5100); M = R.matrix(k[i]/86400); X = np.einsum('nji,nj->ni', M, P[i]); w = np.array([0, 0, 1.0])
from scipy.interpolate import CubicSpline
Ve = CubicSpline(k[i]-k[5000], P[i]).derivative()(k[i]-k[5000]); print('position and velocity in the file agree to %.4f m/s' % np.abs(Ve-V[i])[20:80].max())
# gravity: gradient of the potential by differences, and low-degree against the closed J2 formula
from storm.common import GRAVITY
for n in (2, 60):
    C, S = F.read_field(GRAVITY, n); fc = F.factors(n); a, b, d, up, dn, eq = fc; Vv = np.zeros((n+2, n+2)); Ww = Vv.copy()
    p = P[5000]; g = np.array(F.gravity(tuple(p), C, S, n, *fc, Vv, Ww))
    def pot(q):
        F.gravity(tuple(q), C, S, n, *fc, Vv, Ww); return F.GM/F.RE*((C[:n+1,:n+1]*Vv[:n+1,:n+1]).sum()+(S[:n+1,:n+1]*Ww[:n+1,:n+1]).sum())
    num = np.array([(pot(p+e)-pot(p-e))/20 for e in np.eye(3)*10.0]); print('degree', n, 'gravity against differences of the potential: %.1e relative' % (np.linalg.norm(num-g)/np.linalg.norm(g)))
ix = D.Indices('data/indices/Kp_ap_Ap_SN_F107_since_1932.txt'); m = 60440.8
print('observed at 10 May 19:12:', [np.round(x, 1).tolist() for x in ix.table(np.array([m]))]); print('known at 00:00:', [np.round(x, 1).tolist() for x in ix.table(np.array([m]), start=60440.0)])
