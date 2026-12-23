"""After the reading, no vote: errors of north and south apart (bootstrap of lenses only)."""
import warnings
from measure import *
warnings.filterwarnings('ignore', message='.*matmul.*')
AL = np.load(BIG+'sum_lens.npy'); AR = np.load(BIG+'sum_rand_usable.npy').sum(0)
for n, r in (('north', 0), ('south', 1)):
    s = L['south'] == r; m = M(AL, AR, sel=s); b = m.amp(draws('boot', s, 1000)); v = m.amp(draws('full', s))
    print(n, s.sum(), 'classes', v[0, 6:9].round(3), b.std(0)[6:9].round(3), 'f', fl(v)[0].round(3), '+-', fl(b).std().round(3))
