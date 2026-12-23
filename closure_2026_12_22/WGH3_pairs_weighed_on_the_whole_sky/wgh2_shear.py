"""WGH2 step 1: the pairs, and shear sums round their members and round random points. Prints counts only, no signal.
python3 -W ignore -B wgh2_shear.py decade -> _external_data/wgh2/{pairs,sums}.npz, wgh2_shear_decade.out;   ... kids -> the same program on KiDS with WGH1's pairs (known answer), sums_kids.npz"""
from wgh2_core import *; mode = sys.argv[1]; L = loop(); rng = np.random.default_rng(41); out = {}
if mode == "decade":
    x = sources(); ns = x.shape[1]; M, F, D0, A = N.sky(x); near = N.con; P(f"{len(open(HD + '/blocks.txt').read().split())} blocks, {ns:,} shapes, usable sky outside KiDS {A:.0f} square degrees ({time.time() - T0:.0f} s)")
    c = findpairs(lambda ra, de: N.on(M, D0, ra, de), lambda cc, a, b: N.edge(cc, a) & N.edge(cc, b)); np.savez(ST + "/pairs.npz", **c); Gs = N.split(x); del x; pts = N.points(F, D0, rng, 4000000)
    sums = lambda ra, de, z, pl=None: N.allbins(L, Gs, ra, de, z, pl)
else:
    c = np.load(X + "/wgh1/pairs.npz"); near = lambda r: r; G = SH.kids(); pts = SH.kids_points(rng, 4000000); sums = lambda ra, de, z, pl=None: SH.run(L, G, ra, de, z, .2, pl)[None]; P(f"KiDS: {G[0].shape[1]:,} shapes, WGH1's own pairs")
q = np.quantile(np.concatenate([near(c[g + "_ra"][:, 0]) for g in G3]), np.linspace(0, 1, NP + 1)); q[0], q[-1] = -1, 999; strip = lambda r: np.clip(np.searchsorted(q, r, "right") - 1, 0, NP - 1); sp = strip(pts[0]); pool = [np.flatnonzero(sp == p) for p in range(NP)]
for g in G3:
    ra, de, z = near(c[g + "_ra"]), c[g + "_de"], c[g + "_z"]; n = len(z); pt = strip(ra[:, 0]); r2, d2, z2, p2 = ra.T.ravel(), de.T.ravel(), np.tile(z, 2), np.tile(pt, 2); add = lambda o: o.reshape(o.shape[0], 2, n, *o.shape[2:]).sum(1)
    T = template({k: c[f"{g}_{k}"] for k in ("R", "l1", "l2")}); a, b, y = table(T[0]); O = add(sums(r2, d2, z2, (a, b, np.tile(y, (2 * n, 1))))); R = np.zeros((2,) + O[:, :, :5].shape)
    for i in range(NRAND):
        t = np.zeros(2 * n, int)
        for p in range(NP): w = np.flatnonzero(p2 == p); t[w] = rng.choice(pool[p], len(w))
        R[i % 2] += add(sums(pts[0][t], pts[1][t], z2))
    out.update({g + "_O": O, g + "_R": R, g + "_pt": pt, g + "_T": T}); P(f"{g}: {n} pairs, median z {np.median(z):.3f}, median total log star mass {np.median(np.log10(10 ** c[g + '_l1'] + 10 ** c[g + '_l2'])):.2f}, both red {np.mean(c[g + '_red'] == 2):.2f}; sources per member within 250 kpc, all bins {O[:, :, 3, :9].sum((0, 2)).mean() / 2:.0f} ({time.time() - T0:.0f} s)")
np.savez(ST + ("/sums.npz" if mode == "decade" else "/sums_kids.npz"), **out); done("shear_" + mode)
