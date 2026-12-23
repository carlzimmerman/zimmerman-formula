"""The main number (PAGE.md section 6), run once after the controls were saved."""
import json, os
from b_lib import *
assert all(os.path.exists(os.path.join(HERE, 'b_controls_%s.json' % f)) for f in A0)
log = Log('b_main.out'); big = Big(); R = {}
for f, a0 in A0.items():
    P = [Prep(load(k), k, a0, big) for k in 'FA']; r = result(both(*P)); R[f] = r
    for n, o in zip(('FASHI', 'ALFALFA', 'both'), r): log('%-10s %-8s q %s' % (f, n, fmt(o)))
    log('%-10s telescopes differ by %+.4f, %.2f of their joint error' % (f, r[0]['q']-r[1]['q'], (r[0]['q']-r[1]['q'])/np.hypot(r[0]['err'], r[1]['err'])))
log.close(); json.dump(R, open(os.path.join(HERE, 'b_main.json'), 'w'), indent=1)
