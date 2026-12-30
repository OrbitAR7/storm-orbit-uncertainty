"""Load everything one run needs: orbit, gravity field and storm indices."""
import numpy as np
from . import forces as F, frames as R, data as D
W = np.array([0, 0, F.OMEGA])
GRAVITY = 'data/gravity/GSM-2_2024122-2024152_GRFO_UTCSR_BA01_0603.gz'

def load(nmax=60, field=None):
    z = np.load('data/swarmA.npz'); k, P, V = z['k'], z['P'], z['V']
    M = R.matrix(k/86400); X = np.einsum('nji,nj->ni', M, P); Vi = np.einsum('nji,nj->ni', M, V + np.cross(W, P))
    return k, X, Vi, F.read_field(field or GRAVITY, nmax), D.Indices('data/indices/Kp_ap_Ap_SN_F107_since_1932.txt')


def load_years(sat, first, last, nmax=60):
    """The same from the yearly files."""
    z = [np.load(f'data/swarm{sat}_{y}.npz') for y in range(first, last + 1)]
    k, P, V = (np.concatenate([a[n] for a in z]) for n in 'kPV')
    X, Vi = np.empty_like(P), np.empty_like(P)
    for i in range(0, len(k), 100000):
        s = slice(i, i + 100000); M = R.matrix(k[s]/86400); X[s] = np.einsum('nji,nj->ni', M, P[s]); Vi[s] = np.einsum('nji,nj->ni', M, V[s] + np.cross(W, P[s]))
    return k, X, Vi, F.read_field(GRAVITY, nmax), D.Indices('data/indices/Kp_ap_Ap_SN_F107_since_1932.txt')
