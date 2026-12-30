"""15 April 2024 fits badly. Find the hours where the orbit jumps."""
import numpy as np
from storm import common, orbit as O
k, X, V, field, ix = common.load(); i = int(np.where(k == (60400+15)*86400)[0][0])
print(np.datetime64('1858-11-17') + np.timedelta64(int(k[i]//86400), 'D'))
def seg(a, b):
    arc = O.Arc(k[a], float((b-a)*60), field, 60, ix); y, B, r = arc.fit(X[a:], np.r_[X[a], V[a]], [0.0065], 1e9, float((b-a)*60)); return y, B, r, arc
# slide a 3-hour fit through the day; carry each forward 3 hours and look for the jump
for h in range(0, 21, 3):
    a = i+h*60; y, B, r, _ = seg(a, a+180); arc = O.Arc(k[a], 21600., field, 60, ix); Y = arc.run(y, [0.0065], 1e9); arc.air(Y, 60.); Y = arc.run(y, [0.0065], 1e9)
    e = O.rtn(X[a:a+361], V[a:a+361], X[a:a+361]-Y[:, :3]); print(f'{h:02d}-{h+3:02d} UT: 3 h fit {np.sqrt((r**2).sum(1).mean()):6.2f} m, then missed 3 h later by R {e[-1,0]:7.1f} T {e[-1,1]:8.1f} N {e[-1,2]:6.1f} m')
