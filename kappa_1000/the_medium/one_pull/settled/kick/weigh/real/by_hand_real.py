"""Before any run: what the switch would read round a galaxy of measured size (galaxy.py), standing still. Cold dark energy: as the kick's clock without this switch left it (stored runs, compact galaxies, z = 0.2, both programs' folder of 27 December). Reading as in the rule: two radii a third of an e-fold apart.
python3 -W ignore by_hand_real.py > by_hand_real.out"""
import math, pathlib, sys
import numpy as np
H = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(H)); import galaxy as g
W = H.parents[6] / '_external_data' / 'one_pull_settled_weigh'; G = 4.49850e-6; MID = (12.5 + 13.28) / 2
def look(r, m):
    """log10 of the mass read, and the density over the mean inside"""
    l = np.log(m); L = np.log(r); u, d = (np.interp(L + s / 6, L, l) for s in (1, -1)); a = 3 * (u - d); return ((u + d) / 2 - 2 * np.log(np.abs(1 - a / 3))) / math.log(10), a / 3
for n, said in (('compact_off', 'cold dark energy as program one left it'), ('two', 'as program two left it')):
    z = np.load(W / ('two_compact_off.npz' if n == 'two' else 'more_compact_off.npz')); print(f'== {said}: share of the zone (10 kpc to its edge, in ln r) where the switch reads over 10^{MID:.2f} (law gone, cold pull still counted) | the same with over 10^12.5 (law weakened) | greatest reading inside 100 kpc | nearest dark place')
    for f in ('canonical', 'alt'):
        for x in (10., 10.5, 11., 11.25, 11.5, 11.75, 12.):
            k = f'{f} {x:.2f} 0.2' if n == 'two' else f'{f} 5.41 {x:.3f} 02'; o = []
            if k not in z: continue
            q = z[k]; r = q[:, 0]; mc = np.maximum.accumulate(q[:, 2] * r * r / (4.30091e-6 if n == 'two' else G)); on = q[:, 4] > .5; e = r[on].max() if on.any() else 100.; R = np.geomspace(8, e * 1.2, 400); C = np.exp(np.interp(np.log(R), np.log(r), np.log(np.maximum(mc, 1.))))
            for size, rest, w in ((1, 1, ''), (1, .5, 'rest closer'), (1, 2, 'rest farther'), (1.5, 1, 'wider'), (3, 1, '3 times as wide')):
                M, a = look(R, g.inside(R, 10**x, size, rest) + C); i = (R > 10) & (R < e); d = i & (M > MID); o.append(f'{w} {d.sum() / i.sum():.2f} | {(i & (M > 12.5)).sum() / i.sum():.2f} | {M[(R > 10) & (R < 100)].max():.1f} | ' + (f'{R[d].min():.0f} kpc' if d.any() else 'none'))
            print(f'   {f} 10^{x:g} (edge {e:.0f}): ' + ';  '.join(o))
