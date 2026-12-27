"""After the lines, no vote: how much the groups' word leans on their stars, which the table does not give. Stars over gas 0.4 at both radii in the reading; here up to as much as the gas, or twice it, at R2500. python3 -W ignore groups_stars.py -> ln(measured / the law on the ordinary matter), the case in which a group has the law all over"""
import sys
sys.argv = ['x', 'no']; from clusters import *
for f, a in A0.items():
    for s25, s5 in ((.4, .4), (.7, .5), (1., .5), (2., .7)):
        d = np.array([np.log(G * t['M'] / t['r']**2 / law(G * t['Mb'] / 1.4 * np.array([1 + s25, 1 + s5]) / t['r']**2, a)) for t in groups().values()]); print(f'[{f}] stars {s25:g} of the gas at R2500, {s5:g} at R500: law all over too weak by ' + ', '.join(f'{k} {m:+.2f} +- {e:.2f} ({m / e:.1f})' for k, (m, e) in (('R2500', level(d[:, 0], .2)), ('R500', level(d[:, 1], .2)))))
