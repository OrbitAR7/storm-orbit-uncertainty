"""Set the second and third rule on Swarm A, 2014 to 2019, and write settings.json. The published rule needs no setting.

python set_rules.py
"""
import json, numpy as np
from storm import uncertainty as U
from storm.data import Indices


def load(sat, first, last, future='forecast'):
    """Misses along the track after 24, 48 and 72 h (NaN where a burn or gap comes first) and what each rule needs."""
    z = np.load(f'data/predictions{sat}_{first}_{last}.npz'); f = ('forecast', 'carried', 'real').index(future); at = [6*h for h in U.HOURS]
    miss = z['miss'][:, f][:, at, 1].copy(); miss[np.stack([z['clean'] <= h/24 for h in U.HOURS], 1)] = np.nan
    ix = Indices('data/indices/Kp_ap_Ap_SN_F107_since_1932.txt'); s = z['day'] - ix.mjd[0]; ap = ix.ap.reshape(-1, 8)
    return dict(day=z['day'], miss=miss, effect=z['effect'][:, f][:, at], drag=np.concatenate([z['fit_drag'], z['drag'][:, f]], 1),
                level=U.storm_level(ap[s-1].mean(1), z['ap']), worst=ap[s].max(1), age=z['age'])


def spread(d, settings):
    """One sigma after 24, 48 and 72 h from each rule."""
    W = U.weights(d['drag']); a, b = settings['fitted'], settings['storm-aware']; sd = lambda C: np.sqrt(np.einsum('nii->ni', C))
    return {'published': U.published(d['effect'], U.HOURS), 'fitted': sd(U.covariance(W, a['size'], a['rate'], a['rest'])),
            'storm-aware': sd(U.covariance(W, U.storm_size(b['size'], b['growth'], d['level']), b['rate'], b['rest']))}


if __name__ == '__main__':
    d = load('A', 2014, 2019); g = np.isfinite(d['miss']).all(1); W = U.weights(d['drag'][g]); m = d['miss'][g]; print(g.sum(), 'predictions with 72 clean hours')
    p, c = U.fit(W, m); q, e = U.fit(W, m, d['level'][g])
    s = {'set_on': 'Swarm A, 2014 to 2019, NOAA forecast', 'predictions': int(g.sum()), 'fitted': dict(zip(('size', 'rate', 'rest'), map(float, p))), 'storm-aware': dict(zip(('size', 'growth', 'rate', 'rest'), map(float, q)))}
    print('fitted      size %.3f, fading rate %.2e per s (%.1f days), rest %.1f m | cost %.4f' % (*p[:2], 1/p[1]/86400, p[2], c)); print('storm-aware size %.3f + %.3f per 100 Ap, fading rate %.2e per s (%.1f days), rest %.1f m | cost %.4f' % (*q[:3], 1/q[2]/86400, q[3], e))
    json.dump(s, open('settings.json', 'w'), indent=1)
