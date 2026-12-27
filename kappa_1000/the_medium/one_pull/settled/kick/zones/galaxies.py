"""What losing the zone would do to the measured cluster galaxies of DHC1, one by one (LINE_ZONES.md, Z2 beside). python3 galaxies.py [hot] -> galaxies.out, galaxies_hot.out (hot: only those that also lie in a cluster whose hot gas is seen, true_clusters.py)
Lone: the law, so the measured pull g inside the half-light radius hides ordinary matter of g^2/(g + a0). Zone lost: that ordinary matter by ordinary gravity, and the cold dark energy that has come back since (refill of refill.py), or all of it as if the law had never been there."""
import os, sys, pathlib
HOT = 'hot' in sys.argv; sys.argv = sys.argv[:1]
import numpy as np
H = pathlib.Path(__file__).resolve().parent; R0 = H.parents[5]; D = R0 / 'closure_2026_12_24' / 'DHC1_denser_halos_in_clusters'; sys.path.insert(0, str(D)); os.chdir(D); import dhc1_read as Q; os.chdir(H)
G = 4.49850e-6; ACC = 3.0857e19 / 3.15576e16**2; A0 = {'canonical': 9.3603e-11 / ACC, 'alt': 1.1312e-10 / ACC}; LM = np.array([9.5, 10., 10.5, 11., 11.5, 12.])
T = Q.table(); K = Q.K; ins = np.flatnonzero(K['inside'] & T['ok'])
if HOT: import true_clusters as TC; P = TC.xyz(np.asarray(Q.a['obj_ra'], float), np.asarray(Q.a['obj_dec'], float)); near, w = TC.place(P, np.asarray(Q.a['z'], float) * TC.C, TC.clusters(), 3); all_ = len(ins); ins = ins[near[ins] < 1]; print(f'{len(ins)} of the {all_} lie within r200 of a cluster with hot gas, in {len(np.unique(w[ins]))} clusters')
lon = np.flatnonzero(K['lone'] & T['ok']); b, s = Q.fit(T, lon); A = Q.design(T, ins); d = T['y'][ins] - A @ b; k = abs(d) < 1
r = 10**T['R'][ins][k]; M = 10**(A @ b)[k]; g = G * M / r**2
print(f'{len(ins)} cluster galaxies, {len(lon)} lone ones; measured inside less lone {np.mean(d[k]):+.4f} +- {np.std(d[k]) / np.sqrt(k.sum()):.4f} dex (DHC1, all 291: +0.011 +- 0.009)')
print('half-light radius kpc, tenth, middle, ninetieth of a hundred:', np.round(np.quantile(r, [.1, .5, .9]), 1), ' log mass inside it:', np.round(np.quantile(np.log10(M), [.1, .5, .9]), 2))
for f in A0:
    a = A0[f]; z = np.load(R0 / '_external_data' / 'kick_zones' / f'refill_{f}.npz'); p = np.load(R0 / '_external_data' / 'kick_zones' / f'gal_{f}.npz'); lr = np.log(z['r']); gb = g * g / (g + a); mb = 2 * gb * r**2 / G; lm = np.clip(np.log10(mb), 9.5, 12)      # half the ordinary mass sits inside the half-light radius
    def cold(get):
        t = np.array([np.interp(np.log(r), lr, get(x) / 10**x) for x in LM]); i = np.clip(np.searchsorted(LM, lm) - 1, 0, 4); w = (lm - LM[i]) / (LM[i + 1] - LM[i]); n = np.arange(len(r)); return ((1 - w) * t[i, n] + w * t[i + 1, n]) * mb
    print(f'{f}: pull over a0 inside the half-light radius, middle {np.median(g / a):.2f}; ordinary mass, middle 10^{np.median(np.log10(mb)):.2f}')
    row = lambda lab, c: (lambda e: print(f'   {lab:52s} {e.mean():+.3f} dex (tenth {np.quantile(e, .1):+.3f}, ninetieth {np.quantile(e, .9):+.3f}); from the measured +0.005: {abs(e.mean() - .005) / .03:.1f} errors of 0.03'))(np.log10((gb + G * c / r**2) / g))
    row('zone lost, no cold matter back', 0 * r)
    for t0, t1 in ((.5, 1.5), (1.5, 2.5), (2.5, 4.)): row(f'zone lost, {t0:g} to {t1:g} billion years ago', cold(lambda x: z[f'{x:g} c'][(z[f'{x:g} t'] > t0) & (z[f'{x:g} t'] < t1)].mean(0)))
    row('as much cold matter as if the law had never been on', cold(lambda x: p[f'{x:g} 0'][1]))
