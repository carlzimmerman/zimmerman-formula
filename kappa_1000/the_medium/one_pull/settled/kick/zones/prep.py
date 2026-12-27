"""Profiles for LINE_ZONES.md from ../kick.c: lone galaxies with the law on (v_k 300) and with the law never on (v_k 0). python3 prep.py <canonical|alt> -> _external_data/kick_zones/gal_<footing>.npz : radius, ordinary mass, cold mass at z = 0.2, cold share 5.41; how far the zone reaches"""
import pathlib, sys
import numpy as np
HC = pathlib.Path(__file__).resolve().parent; mine = sys.argv[1:]; sys.argv = ['x']; p = HC.parent / 'runs_kick.py'; t = p.read_text(); __file__ = str(p); exec(compile(t[:t.index("if __name__ == '__main__':\n    {'scan'")], str(p), 'exec'))
OUT = HC.parents[5] / '_external_data' / 'kick_zones'; f = mine[0]; OUT.mkdir(exist_ok=True); LM = (9.5, 10., 10.5, 11., 11.5, 12.)
J = {(x, v): (f, 10**x, 5.41, zg(x), 200, 140, 0, v, 1) for x in LM for v in (0., 300.)}; R = many(list(J.values())); o = {}; r = np.geomspace(1, 3000, 240)
for (x, v), j in J.items():
    d = R[j]
    if .2 not in d['D']: print(f, x, v, 'STOPS', d['END']); continue
    e, q = d['D'][.2]; m = [np.maximum.accumulate(q[:, k] * q[:, 0]**2 / G) for k in (1, 2)]; o[f'{x:g} {v:g}'] = np.array([np.interp(r, np.concatenate([[0], q[:, 0]]), np.concatenate([[0], y])) for y in m]); o[f'{x:g} {v:g} edge'] = e
    print(f'{f} 10^{x:g} v_k {v:g}: law on out to {e:.0f} kpc; cold mass over 10^{x:g} inside 10, 30, 100, 300 kpc ' + ', '.join(f'{np.interp(s, r, o[f"{x:g} {v:g}"][1]) / 10**x:.2f}' for s in (10, 30, 100, 300)), flush=True)
np.savez_compressed(OUT / f'gal_{f}.npz', r=r, **o)
