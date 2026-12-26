"""What the cold shares amount to (after the reading): all the matter inside the settled zone at z = 0.2 over the ordinary mass that gives the spin, since matter goes on falling in after a patch comes together. python3 weigh.py"""
import pathlib, numpy as np
S = pathlib.Path(__file__).resolve().parents[4] / '_external_data' / 'one_pull_settled'; G = 4.49850e-6
for n, sh in (('main', '5.41'), ('shares', '8'), ('shares', '12'), ('shares', '18'), ('main', '29')):
    D = np.load(S / f'runs_{n}.npz'); o = []
    for m in (10., 10.5, 11.):
        r, gb, gc, X, q, e = D[f'canonical {sh} {m:.3f} 02'].T; M = np.interp(e[0], r, (gb + gc) * r * r) / G; o.append(f'10^{m:g}: {M / 10**m:.0f} (zone {e[0]:.0f} kpc, ordinary part {np.interp(e[0], r, gb * r * r) / G / 10**m:.1f})')
    print(f'cold share {sh:>4s} at the start: all matter in the zone over the spin\'s mass at ' + '; '.join(o))
