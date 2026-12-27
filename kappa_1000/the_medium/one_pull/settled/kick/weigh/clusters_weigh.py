"""Z1, Z2, Z3, P of LINE_WEIGH.md: ../zones/travel/travel_one.py and travel_two.py as they stand, all matter read, step 10^12.5 to 10^13.28, with lone galaxies taken from the runs of weigh.c.
python3 clusters_weigh.py prep <row of runs_weigh.py> | run <one|two> <canonical|alt> <row of runs_weigh.py> <cluster 14.25|14|14.5|before> <log mass> | sum <row> ..."""
import importlib, os, pathlib, shutil, sys
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ.setdefault(v, '1')
import numpy as np
H = pathlib.Path(__file__).resolve().parent; KZ = H.parents[5] / '_external_data' / 'kick_zones'; W = H.parents[5] / '_external_data' / 'one_pull_settled_weigh'; mine = sys.argv[1:]; sys.path[:0] = [str(H.parent / 'zones' / 'travel'), str(H.parent / 'zones'), str(H.parent / 'clusters')]; sys.argv = ['x', 'none']; X = (10., 10.5, 11., 11.5); G = 4.49850e-6
CL = {'14.25': {}, '14': dict(cl=14.), '14.5': dict(cl=14.5), 'before': dict(lo=12.75, hi=13.25)}
if mine[0] == 'prep':
    for n in mine[1:]:
        D = W / f'gal_{n}'; D.mkdir(exist_ok=True)
        for f in ('canonical', 'alt'):
            z, o = np.load(W / f'more_{n}.npz'), dict(np.load(KZ / f'gal_{f}.npz')); shutil.copy(KZ / f'refill_{f}.npz', D)      # what comes back after the zone is lost is not used here: these zones have no memory
            for x in X:
                k = f'{f} 5.41 {x:.3f} 02'
                if k not in z: print(f'{n}, {f}: no run for 10^{x:g} Msun, the kick\'s kept'); continue
                q = z[k]; e = float(np.load(W / f'runs_{n}.npz')[k][0, 5]); new = np.array([np.interp(o['r'], np.append(0, q[:, 0]), np.append(0, np.maximum.accumulate(q[:, j] * q[:, 0]**2 / G))) for j in (1, 2)]); old = o[f'{x:g} 300']; at = lambda y: ' '.join(f'{np.interp(s, o["r"], y[1]) / 10**x:.2f}' for s in (10, 30, 100, 300)); print(f'{n}, {f}, 10^{x:g} Msun: zone {e:.0f} kpc (the kick\'s {float(o[f"{x:g} 300 edge"]):.0f}); cold mass over 10^{x:g} inside 10, 30, 100, 300 kpc {at(new)} (the kick\'s {at(old)})'); o[f'{x:g} 300'] = new; o[f'{x:g} 300 edge'] = e
            np.savez_compressed(D / f'gal_{f}.npz', **o)
if mine[0] == 'run':
    p, f, n, c, x = mine[1:5] + [float(mine[5])]; T = importlib.import_module('travel_' + p)
    if p == 'one': T.O.OUT = W / f'gal_{n}'
    else: T.Z.KZ = W / f'gal_{n}'
    o = T.run(f, x, **{**dict(what='all', lo=12.5, hi=13.28), **CL[c]}); np.savez(W / f'cl_{p}_{f}_{n}_{c}_{x:g}.npz', **o); importlib.import_module('travel_one').tell(f, f'{n}, cluster {c}, program {p}', x, o, 0)
if mine[0] == 'sum':
    import travel_sum as Q, rest_sum as S; D = S.D
    for f in Q.K.A0:
        E = D.O.ready(f); I = [D.place(q)[0] < 1 for q in E]; z3 = lambda n: float(np.concatenate([D.on(S.table(f, n), q)[i] for q, i in zip(E, I)]).mean())
        for n in mine[1:]:
            for c in CL:
                got = []
                for p in ('one', 'two'):
                    z = {x: W / f'cl_{p}_{f}_{n}_{c}_{x:g}.npz' for x in X}
                    if not all(y.exists() for y in z.values()): continue
                    z = {x: np.load(y) for x, y in z.items()}; m = np.mean([z[x]['n'][1:] for x in X[1:]], 0); a = z3({x: z[x]['n'][1:] for x in X}); b = z3({x: z[x]['pushed'] for x in X}); e2, e3, eh = abs(m[0] - .005) / .03, *[abs(S.READ - k * a) / S.ERR for k in (.75, .5)]; P = np.mean([z[x]['depth'] for x in X[1:]]); s = .44 * max(q['n'][0] for q in z.values()); w = Q.safe(s), Q.word(e2), Q.word(e3), Q.hard(P); got.append(w)
                    print(f'[{f}] galaxies of row {n}, cluster {c}, program {p}: Z1 {s:.4f} {w[0]} | Z2 {m[0]:+.3f} dex, {e2:.1f} errors {w[1]} | Z3 {.75 * a:+.3f}, {e3:.1f} errors {w[2]}; one in two inside {eh:.1f} {Q.word(eh)}; with the push {.75 * b:+.3f} | P {P:.2f} {w[3]} | at 10, 20, 30 kpc ' + ' '.join(f'{y:+.2f}' for y in m[1:]), flush=True)
