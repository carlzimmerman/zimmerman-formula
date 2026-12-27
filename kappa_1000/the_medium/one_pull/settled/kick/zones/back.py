"""How much of the cold matter a galaxy would hold had the law never been on is back inside 10, 30 and 100 kpc, 1 to 4 billion years after its law goes off (refill.py's stored runs, galaxies alone). python3 back.py"""
import pathlib
import numpy as np
KZ = pathlib.Path(__file__).resolve().parents[6] / '_external_data' / 'kick_zones'; T, R = (1, 2, 3, 4), (10, 30, 100)
for f in ('canonical', 'alt'):
    g, w = np.load(KZ / f'gal_{f}.npz'), np.load(KZ / f'refill_{f}.npz'); top = {}
    for x in (10., 10.5, 11., 11.5):
        t, c = w[f'{x:g} t'], w[f'{x:g} c']; q = {(u, r): np.mean([np.interp(r, w['r'], y) for s, y in zip(t, c) if abs(s - u) < .16]) / np.interp(r, g['r'], g[f'{x:g} 0'][1]) for u in T for r in R}
        for (u, r), v in q.items(): top.setdefault(r, []).append(v)
        print(f'{f} 10^{x:g} Msun: share back after 1, 2, 3, 4 billion years inside ' + '; '.join(f'{r} kpc ' + ' '.join(f'{q[u, r]:.2f}' for u in T) for r in R))
    print(f'{f}, least and most: ' + '; '.join(f'{r} kpc {min(v):.2f} to {max(v):.2f}' for r, v in top.items()))
