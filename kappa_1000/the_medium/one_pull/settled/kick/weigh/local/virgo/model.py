"""How much pull does a small galaxy lose inside Virgo under the local action? ../clusters_local.py's two programs, carried to smaller galaxies (10^9, 10^9.5 Msun of ordinary matter), fixed radii, a lighter cluster.
python3 model.py prep | <one|two|old> <canonical|alt> <row> <log ordinary mass>        old = the last page's rule (free fall, not local), program one, beside
-> vir_<program>_<f>_<row>_<x>.npz in _external_data/one_pull_settled_weigh: change of log pull at RAD kpc for each distance DS from the cluster's middle.
Cluster masses here are ORDINARY mass; all matter is 6.41 times that. 13.75 = 3.6e14 Msun in all, r200 about 1.5 Mpc; 13.25 = 1.1e14, 1.0 Mpc; 14 = 6.4e14, 1.8 Mpc."""
import pathlib, sys, time
import numpy as np
H = pathlib.Path(__file__).resolve().parent; L = H.parent; W = H.parents[7] / '_external_data' / 'one_pull_settled_weigh'; G = 4.49850e-6; MY = sys.argv[1:]
RAD = (2., 3., 4.5, 7., 10., 15., 20., 30.); DS = (2500., 1750., 1250., 900., 600., 400.); X = (9., 9.5, 10., 10.5, 11.); RE = {9.: 1.5, 9.5: 2., 10.: 2.5, 10.5: 3.5, 11.: 6.5}
#        l, reach, cluster
ROWS = {'main': (5., 200., 13.75), 'light': (5., 200., 13.25), 'heavy': (5., 200., 14.), 'reach100': (5., 100., 13.75), 'reach50': (5., 50., 13.75), 'reach400': (5., 400., 13.75), 'l1': (1., 200., 13.75), 'l10': (10., 200., 13.75)}
if MY[0] == 'prep':
    D = W / 'gal_virgo'; D.mkdir(exist_ok=True)
    for f in ('canonical', 'alt'):
        o, w = dict(np.load(W / 'gal_smooth_main' / f'gal_{f}.npz')), dict(np.load(W / 'gal_smooth_main' / f'refill_{f}.npz')); z, run = np.load(W / 'more_smooth_main.npz'), np.load(W / 'runs_smooth_main.npz')
        for x in X:
            k = f'{f} 5.41 {x:.3f} 02'; q = z[k]; new = np.array([np.interp(o['r'], np.append(0, q[:, 0]), np.append(0, np.maximum.accumulate(q[:, j] * q[:, 0]**2 / G))) for j in (1, 2)]); old = o.get(f'{x:g} 300'); o[f'{x:g} 300'], o[f'{x:g} 300 edge'] = new, float(run[k][0, 5]); at = lambda y: ' '.join(f'{np.interp(s, o["r"], y) / 10**x:.2f}' for s in (5, 10, 30, 100))
            for t in ('t', 'c'): w.setdefault(f'{x:g} {t}', w[f'9.5 {t}'])
            o.setdefault(f'{x:g} 0', o['9.5 0']); print(f'{f}, 10^{x:g} Msun: zone {o[f"{x:g} 300 edge"]:.0f} kpc; ordinary, cold mass over 10^{x:g} inside 5, 10, 30, 100 kpc {at(new[0])}; {at(new[1])}' + (f' (as on the last page: {np.allclose(old, new)})' if x >= 10 else ''))
        np.savez_compressed(D / f'gal_{f}.npz', **o); np.savez_compressed(D / f'refill_{f}.npz', **w)
    sys.exit()
p, f, r, x = MY[0], MY[1], MY[2], float(MY[3]); l, reach, cl = ROWS[r]; t = (L / 'clusters_local.py').read_text(); a = "m = types.ModuleType(name);"; assert t.count(a) == 1
t = t.replace(a, "t = t.replace('np.array([Z.SIZE[x], 10., 20., 30.])', 'np.array(C.O.RAD(x), float)'); " + a); a = "SET = list(ROWS[ME[2]][:2]) if len(ME) > 2 else [5., 200.];"; assert t.count(a) == 1; t = t.replace(a, f"SET = [{l}, {reach}];")
m = {'__name__': 'loc', '__file__': str(L / 'clusters_local.py')}; sys.argv = ['x']; exec(compile(t, 'clusters_local', 'exec'), m); C, D2 = m['C'], m['D2']; Z = D2.Z
if p == 'old':
    import importlib.util as I; s = I.spec_from_file_location('old_one', L.parent / 'smooth' / 'clusters_one.py'); C = I.module_from_spec(s); sys.argv = ['x', 'none']; s.loader.exec_module(C)
C.O.RE.update(RE); Z.SIZE.update(RE); C.O.RAD = lambda x: RAD; C.O.OUT = Z.KZ = W / 'gal_virgo'; C.DS = np.array(DS); C.AT[:] = [(.5, 0.), (0., .5)]; t0 = time.time()      # the push has no vote here: two places only
def go(f, x):
    fn, al = (D2.still, D2.alone) if p == 'two' else (C.still, C.alone); ref = al(f, x)[0]; g = C.O.Galaxy(f, x, 'none'); b = C.O.Round(g.r, g.mb, g.on); y = np.array([b.g(np.array(q), 0) for q in RAD]); a0 = C.A0[f]; law = y / 2 + np.sqrt(y * y / 4 + a0 * y); o = []
    for D in DS:
        try: o.append(fn(f, x, D, cl=cl))
        except AssertionError as e: print('left out:', e); o.append(dict(got=np.full(len(RAD), np.nan), neck=np.nan, side=np.nan))
    return dict(each=np.log10(np.array([q['got'] for q in o]) / law), lone=np.log10(ref / law), neck=np.array([q['neck'] for q in o]), side=np.array([q['side'] for q in o]))
o = go(f, x); np.savez(W / f'vir_{p}_{f}_{r}_{x:g}.npz', **o)
print(f'== {p}, {f}, {r}, 10^{x:g} [{time.time() - t0:.0f} s]; alone over the law, worst {np.abs(o["lone"]).max():.3f} dex'); [print(f'   {D:5.0f} kpc: neck {n:+5.0f}, side {s:4.0f} | change of log pull at ' + ' '.join(f'{q:g}' for q in RAD) + ' kpc: ' + ' '.join(f'{v:+.3f}' for v in e)) for D, n, s, e in zip(DS, o['neck'], o['side'], o['each'])]
