#!/usr/bin/env python3
"""SRM1, after the main run: the five variations again at the memory times where alpha = 2 with the Sun at rest, and the exponential
inside the action at 230 km/s, come closest to the line of 15 m. Both a0. Prints metres after the generous fit and the words."""
import srm1 as s
L = [.1, .15, .2, .25, 10.7, 30.]
VAR = (('main', {}), ('step halved', dict(dt=s.DAY/2)), ('10 years', dict(t0=10., span=10.)), ('35 years', dict(t0=-15., span=35.)),
       ('Jup +0.3, Sat -0.8', dict(shift={'Jupiter': .3, 'Saturn': -.8})), ('Jup -0.3, Sat +0.8', dict(shift={'Jupiter': -.3, 'Saturn': .8})))
print('%-19s %-10s %-20s ' % ('', '', '')+' '.join('%16s' % ('%g yr' % l) for l in L))
for nm, kw in VAR:
    c = s.Case(L, **kw)
    for ft, _ in s.FOOT:
        for fun, f in ((s.FUN[0], 0), (s.FUN[2], 1)):
            print('%-19s %-10s %-20s ' % (nm, ft, fun)+' '.join('%16s' % ('%.3g %s' % (c.rms(fun, ft, l, s.FRAMES[f][1], 'generous'), c.word(fun, ft, l, s.FRAMES[f][1]))) for l in L))
