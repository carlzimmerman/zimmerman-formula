"""After the first runs, no vote: do two small changes mend S2 and S5? stay = once settled a place stays so while it rests; count = the cold pull is counted first, the law comes on after; both = the two together. python3 fixes.py"""
import sys; sys.argv = ['x']
from runs import *
J = [(f, M, s, z, m, 200, 'settled', 500, 140, .004, .1) for m in ('law', 'count', 'stay', 'both') for f in A0 for M, s, z in SUM]
with ThreadPoolExecutor(10) as ex:
    for j, d in ex.map(go, J):
        m = d['MEAN']; hole = [t for t in d['T'] if t[3] > 3 and t[0] > 3]
        print(f'{j[4]:5s} [{j[0]}] {j[1]:.0e} Msun, cold {j[2]:g}: ' + (f'ENDS at {d["END"][0]:.2f} Gyr' if d['END'] else 'pull over the law\'s, 30, 100, 300 kpc: ' + ', '.join(f'{m[2 * i]:.2f} +- {m[2 * i + 1]:.2f}' for i in range(3)) + '; zone ends, z = 2, 1, .5, .2, 0: ' + ', '.join(f'{d["E"][x][0]:.0f}' for x in (2., 1., .5, .2, 0.)) + f'; most pull over the larger of the two {d["S5"][0]:.2f} at {d["S5"][2]:.0f} kpc; least q in the inner half {d["S5"][3]:.2f}; ' + (f'holes {hole[0][0]:.1f} to {hole[-1][0]:.1f} Gyr' if hole else 'no holes')), flush=True)
