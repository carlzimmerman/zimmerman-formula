"""The kick's program (../kick.c) in lumps as heavy as groups and clusters. python3 grid.py <canonical|alt> <usual|early|late> <v_k> ... -> _external_data/kick_clusters/<footing>_<when>_<v_k>.npz : per lump, z = 0.2 and 0: radius, ordinary pull, cold pull, push, q (settled law on), s (clock rests); cold share 5.41. v_k 0: the law never comes on"""
import pathlib, sys
import numpy as np
HC = pathlib.Path(__file__).resolve().parent; mine = sys.argv[1:]; sys.argv = ['x']; p = HC.parent / 'runs_kick.py'; t = p.read_text(); __file__ = str(p); exec(compile(t[:t.index("if __name__ == '__main__':\n    {'scan'")], str(p), 'exec'))
OUT = HC.parents[5] / '_external_data' / 'kick_clusters'; LM = np.arange(12., 15.51, .25)
when = lambda x, w: float(np.interp(x, [12, 13, 14.5, 15.5], [1.5, 1., .5, .3])) * {'usual': 1, 'early': 2, 'late': .5}[w]      # redshift near which the lump gathers
if __name__ == '__main__':
    f, w, V = mine[0], mine[1], [float(x) for x in mine[2:]]; OUT.mkdir(exist_ok=True); J = {(v, float(x)): (f, 10**float(x), 5.41, when(x, w), 200, 140, 0, v, 1) for v in V for x in LM}; R = many(list(J.values()))
    for v in V:
        o = dict(lm=LM); s = ''
        for x in LM:
            d = R[J[v, float(x)]]
            if .2 not in d['D'] or 0. not in d['D']: s += f' {x:.2f}: STOPS;'; continue
            for z in (.2, 0.): o[f'{x:.2f} {z:g}'] = d['D'][z][1]
            q = d['D'][0.][1]; on = q[:, 4] > .5; r = q[:, 0]; k = np.flatnonzero(np.diff(np.concatenate([[0], on.astype(int), [0]]))); s += f' {x:.2f}: ' + (' '.join(f'{r[a]:.0f}-{r[b - 1]:.0f}' for a, b in zip(k[::2], k[1::2]) if r[b - 1] > 10) or 'none') + ';'
        np.savez_compressed(OUT / f'{f}_{w}_{v:g}.npz', **o); print(f'{f}, {w}, v_k {v:g}: law on between (kpc, today), by log ordinary mass:{s}', flush=True)
