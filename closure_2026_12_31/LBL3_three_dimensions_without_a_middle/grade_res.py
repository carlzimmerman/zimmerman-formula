# LBL3; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""LBL3: the resolution runs that grade.py does not know (cubes finer by 1.5, DEPARTURES.md number 4), the same lines; and for every run
   the noise of one draw: how far the number moves between its last five outputs.   python3 -B grade_res.py"""
import numpy as np
from grade import num, line, inside, ORB
for s in ('way', 'off'):
    for g, o in ORB:
        b = num(s, g, o)
        for t, kw in (('20,000 bits', dict(n=20000)), ('cubes finer by 1.5', dict(extra='fine')), ('cubes half as large', dict(extra='half'))):
            r = num(s, g, o, base='off', **kw)
            if r is None or b is None: continue
            line('%s %s %s %s' % (s, g, o, t), r); x, y = b['L'][0], r['L'][0]; print('      %+.4f -> %+.4f  moved %+.4f %s' % (x, y, y - x, 'NOT SETTLED' if abs(y - x) > .02 or inside(x) != inside(y) else 'settled'))
for s in ('way', 'off', 'nomeet', 'reach'):
    for g, o in ORB:
        for d in (1, 2):
            r = num(s, g, o, d=d)
            if r is not None: print('%-7s %s %-10s draw %d: %+.4f, scatter between the last five outputs %.4f' % (s, g, o, d, r['L'][0], r['sc']))
