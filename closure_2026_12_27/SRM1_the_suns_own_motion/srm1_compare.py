#!/usr/bin/env python3
"""SRM1 against the second reader's program (second_reader/h_sun_reflex.py: another author, flat orbits, FFT filter, opened only after
srm1.py had run). Compared is the Sun's extra acceleration itself, rms over 1980 to 2020. Then the metres for 1980 to 2000, the years
the reader's h3_range.py took the Sun's motion from; it applied them to Earth and Mars of 2000 to 2020, so its metres are rough only.
Exits 1 if a ratio is off by more than 1 per cent."""
import os
import sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, 'second_reader')]
import srm1 as s
import h_sun_reflex as H

flat = {k: (p[0], p[1], 0., p[3], p[4], 0.)+p[6:] for k, p in s.EL.items()}
V = s.FRAMES[1][1]/s.KMS
AC, dt, N = s.AU/s.YR**2, .005, 20000
A, W = s.sun((np.arange(2*N)-N)*dt, flat)
i0, i1 = int(.8*N), int(1.2*N)
rms = lambda F: np.sqrt((F**2).sum(0).mean())
off = []
for foot, a0 in s.FOOT:
    for hn, nm, fun in (('eq14', s.FUN[0], s.tail(s.K2)), ('explaw', s.FUN[1], s.tail(s.KLAW)), ('exp', s.FUN[2], s.inside)):
        for v in (0*V, V):
            row = []
            for l in (0, 1., 10.7):
                a = rms(H.anomaly(hn, a0*AC, l, 1e3*v, span=200., dt=dt)[0])
                u = v*s.KMS
                m = rms(np.einsum('k,kit->it', np.r_[1, u, u.dot(u)], s.extra(A, W, fun, a0, l, dt, i0, i1)))*AC
                off.append(m/a-1)
                row.append('%g yr: %.3e / %.3e = %.4f' % (l, m, a, m/a))
            print('%-9s %-22s Sun at %3.0f km/s  mine / reader, m/s^2: ' % (foot, nm, np.sqrt(v.dot(v)))+'   '.join(row))
print('largest difference of %d: %.2f per cent' % (len(off), 100*max(map(abs, off))))
few = [0., 1., 10.7, 47.]
c = s.Case(few, t0=-20.)
print('\nmetres left in the Earth-Mars distance, 1980 to 2000, lean / generous fit')
for foot, _ in s.FOOT:
    for nm, f in ((s.FUN[0], 0), (s.FUN[1], 0), (s.FUN[2], 0), (s.FUN[2], 1)):
        print('%-9s %-22s %-17s ' % (foot, nm, s.FRAMES[f][0])+'   '.join('%g yr: %.3g / %.3g' % (l, *[c.rms(nm, foot, l, s.FRAMES[f][1], q) for q in ('lean', 'generous')]) for l in few))
sys.exit(1 if max(map(abs, off)) > .01 else 0)
