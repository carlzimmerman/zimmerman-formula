"""
ECS3 case B: are there enough places in the tables?  Far time, C and volume of single slices with the tables as they are used and with
twice as many places.  Slices without pull of every kind, and held ones.
"""
import warnings
import numpy as np
from ecs3_caseB import *
warnings.filterwarnings('ignore')

if __name__ == '__main__':
    print('ECS3 case B, twice as many places in every table: relative change of far time, C and volume of a slice'); top = 0.0
    for kap in (0.5, 0.01):
        c, d = CaseB(kap), CaseB(kap, fine=2); M = c.M; print('shift %.2f' % kap)
        for o in (c, d): o.out.rtol = 1e-11; o.vol1(0.5)
        xH = c.A1.r1['xH']; d1 = c.A1.r1['d1']
        L = [('without pull, meets the edge between the cones', lambda o, q: o.free_at('between', xH+q), (0.3, 2.0, 6.0, 12.0)),
             ('without pull, inside p\'s first light cone', lambda o, q: o.free_at('zeta', q), (12.0, 4.0, 2.0)),
             ('the same, further in', lambda o, q: o.free_at('d', q*d1), (0.9, 0.3)),
             ('without pull, all gas on its way out', lambda o, q: o.free_at('late', q*c.rturn), (1.2, 6.0)),
             ('held at p', lambda o, q: o.held_at(q), (2.5, 4.0, 8.0, 14.0))]
        for nm, f, qs in L:
            for q in qs:
                x, y = f(c, q), f(d, q); ch = [y[k]/x[k]-1 for k in (4, 3, 5)]; top = max([top]+[abs(k) for k in ch])
                print('   %-46s T_p %+12.6f M   %+.1e   %+.1e   %+.1e' % ((nm, x[4]/M)+tuple(ch)), flush=True)
    print('largest change %.1e' % top)
