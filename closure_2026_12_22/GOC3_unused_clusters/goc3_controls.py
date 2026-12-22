#!/usr/bin/env python3
"""GOC3, controls added while the blind program ran (after the word, not in A2's plan; they change no word). (1) the neighbours' signal held at fixed levels instead of fitted;
(2) light and medium clusters against heavy ones of the same apparent size, the direct control on blur; (3) near clusters with few and with many X-ray counts, in GOC1's clusters too;
(4) how many near clusters the cuts keep that change the word; (5) a common mass error; (6) faded holes of the ACT map; (7) the innermost shell. Reads only what goc3.py, goc2.py and goc2_both.py saved. Adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import sys; sys.argv = [sys.argv[0], "none"]
import goc3 as m; from goc3 import *; import goc2_both; from goc2 import design, solve2, COMBO
from colossus.lss import bias
OUT_ = []
def say(t=""): OUT_.append(t); print(t, flush=True)
goc2.P = say; NEAR = lambda i: C["z"][i] < .35
LEVEL = lambda a, z: a * 1e-6 / (6.6524587e-25 / 510998.95 * 3.0856776e24) * (1 + z) * 1e3          # neighbours: bias times <b P_e> in meV cm^-3, as GOC1
def held(D, amp, seed, n=600):
    """goc2.fit2 with the neighbours' term held at amp (meV cm^-3) instead of fitted"""
    w = D.w; N = len(w); K = np.random.default_rng(seed).integers(N, size=(n, N)); W = np.array([np.bincount(k, minlength=N) for k in K]) * w; W /= W.sum(1)[:, None]; w1 = w / w.sum()
    X = design(D.X); T = D.T - (amp / LEVEL(1.0, C["z"][D.i]))[:, None] * X[..., -1]; Y = X[..., :-1]; Ci = weigh(D.V, w)
    q = solve2(w1 @ T, Ci, np.tensordot(w1, Y, 1)); b = solve2(W @ T, Ci, np.tensordot(W, Y, 1)); k = 2                 # shells 0-.3, .3-1, 1-2, 2-4: the third is s_out
    return q[k], b[:, k].std(), q[k] - w1 @ D.x, (b[:, k] - W @ D.x).std()
def comb(r): w = np.array([1 / x[1] ** 2 for x in r]); w /= w.sum(); return w @ [x[0] for x in r], w @ [x[2] for x in r], math.sqrt(w ** 2 @ np.square([x[3] for x in r]))
def pick(parts, f): return [(d.take(f(d.i)), s) for d, s in parts if f(d.i).sum() > 20]
def fits_(p): return join([fit2(d, seed=s) for d, s in p]) if len(p) > 1 else fit2(p[0][0], seed=p[0][1])
def main():
    G2 = real(); sd = [7] + [SEED[n] for n in NAMES]; gr = list(zip([G2.take(gm(G2.i))] + [m.stack(n, True) for n in NAMES], sd)); hv = list(zip([G2.take(~gm(G2.i))] + [m.stack(n, False) for n in NAMES], sd))
    say("GOC3 controls, after the word; they change no word"); say("1. Neighbours' signal held fixed (bias times <b P_e>, meV cm^-3) instead of fitted")
    for lab, L, f in (("graded, z below 0.35", gr, NEAR), ("graded, z 0.35 and more", gr, lambda i: ~NEAR(i)), ("heavy, z below 0.35", hv, NEAR), ("heavy, z 0.35 and more", hv, lambda i: ~NEAR(i))):
        p = pick(L, f); g = [fit2(d, seed=s) for d, s in p]; o = join(g); I = np.concatenate([d.i for d, _ in p]); w = np.concatenate([d.w for d, _ in p]); z, M = (w @ C["z"][I]) / w.sum(), (w @ C["M5"][I]) / w.sum(); v = np.array([x["b"][:, 3].var() for x in g]); a = ([x["q"][3] for x in g] / v).sum() / (1 / v).sum()
        say(f"  {lab}: N {o['N']}, z {z:.2f}, M500 {M / 1e14:.2f}e14, bias {bias.haloBias(M * .7, z, '500c', model='tinker10'):.1f}; fitted level {LEVEL(a, z):+.1f} +- {LEVEL((1 / v).sum() ** -.5, z):.1f}, S {o['S']:+.3f} +- {o['eS']:.3f}")
        say("     held at " + "; ".join(f"{t:g}: S {q[1]:+.3f} +- {q[2]:.3f}" for t, q in ((t, comb([held(d, t, s) for d, s in p])) for t in (0, .5, 1, 2, 4))))
    say("2. Same apparent size, light and medium against heavy clusters (a beam or pixel fault would show in both)")
    for a, b in ((1.5, 2.0), (2.0, 2.5), (2.5, 3.5), (3.5, 60)):
        f = lambda i: (C["th"][i] >= a) & (C["th"][i] < b); x, y = fits_(pick(gr, f)), fits_(pick(hv, f)); say(f"  theta500 {a:g} to {b:g} arcmin: graded {x['N']}, s_out {x['q'][1]:.2f}, S {x['S']:+.3f} +- {x['eS']:.3f} | heavy {y['N']}, s_out {y['q'][1]:.2f}, S {y['S']:+.3f} +- {y['eS']:.3f} | apart {x['S'] - y['S']:+.3f} +- {math.hypot(x['eS'], y['eS']):.3f} ({(x['S'] - y['S']) / math.hypot(x['eS'], y['eS']):+.1f} sigma)")
    say("3. Near graded clusters (z below 0.35) with fewer and with more X-ray counts than the median of their set"); A_, _ = goc2_both.actdata(); A_ = A_.take(gm(A_.i) & ~np.isin(A_.i, G2.i)); near = [(d, s) for d, s in pick(gr, NEAR) if len(d.w) > 40]; med = lambda d: np.median(C["cts"][d.i])
    for lab, L in (("clusters that did not give the idea", near), ("GOC1's own", [(A_, 8)]), ("both", near + [(A_, 8)])):
        x, y = (fits_([(d.take((C["cts"][d.i] > med(d)) == up), s) for d, s in L]) for up in (False, True)); say(f"  {lab}: fewer ({x['N']}) s_out {x['q'][1]:.2f}, S {x['S']:+.3f} +- {x['eS']:.3f}; more ({y['N']}) s_out {y['q'][1]:.2f}, S {y['S']:+.3f} +- {y['eS']:.3f}; apart {y['S'] - x['S']:+.3f} +- {math.hypot(x['eS'], y['eS']):.3f} ({(y['S'] - x['S']) / math.hypot(x['eS'], y['eS']):+.1f} sigma)")
    say("4. Near clusters (z below 0.35) in the cuts that change the word"); cm = [50] + [float(np.median(C["cts"][m.pictures(n, True)[0]])) for n in NAMES]
    for lab, f in (("all graded", lambda i, k: i > -1), ("PCONT below 0.02", lambda i, k: C["pc"][i] < .02), ("counts above 50 / the median", lambda i, k: C["cts"][i] > cm[k])):
        I = np.concatenate([d.i[f(d.i, k)] for k, (d, _) in enumerate(gr)]); say(f"  {lab}: {len(I)} clusters, {100 * NEAR(I).mean():.0f} % near")
    say("5. Weighed gas over X-ray gas inside R500 if every true mass were 0.75 or 1.1 times the catalogue's (a mass error moves both alike)")
    for lab, L, f in (("graded near", gr, NEAR), ("graded far", gr, lambda i: ~NEAR(i)), ("heavy near", hv, NEAR), ("heavy far", hv, lambda i: ~NEAR(i))):
        r = [join([fit2(d, seed=s, prof=q) for d, s in pick(L, f)]) for q in ("base", "mass 0.75", "mass 1.1")]; say(f"  {lab}: " + "; ".join(f"{q} {o['q'][0] / o['x']:.2f} +- {(o['b'][:, 0] / o['xb']).std():.2f}" for q, o in zip(("as catalogued", "x 0.75", "x 1.1"), r)))
    say("6. The ACT map fades out in eight round holes (warning of the blind program's agent); a cluster in one would take far too much weight. Pixel scatter (1e-6) at clusters and empty places, and the largest weight of one cluster")
    for (d, _), (h, _), n in zip(gr[1:], hv[1:], NAMES): say(f"  {n}: " + "; ".join(f"{lab} {(C['A'][D.i] * C['th'][D.i] / np.sqrt(D.w)).min():.1f} at least, median {np.median(C['A'][D.i] * C['th'][D.i] / np.sqrt(D.w)):.1f}, largest weight {100 * (D.w / D.w.sum()).max():.1f} %" for lab, D in (("graded", d), ("heavy", h))) + "; empty places " + ", ".join(f"{np.nanmin(e) / np.nanmedian(e):.2f}" for e in (m.pictures(n, g)[2][:, :, 4 * NB] for g in (True, False))) + " of the median at least")
    say("7. The innermost gas shell (0 to 0.3 R500), which cannot be negative")
    for (d, s), n in zip(gr, ("GOC2",) + NAMES): w = d.w / d.w.sum(); K = np.random.default_rng(s).integers(len(w), size=(600, len(w))); W = np.array([np.bincount(k, minlength=len(w)) for k in K]) * d.w; W /= W.sum(1)[:, None]; X = design(d.X); Ci = weigh(d.V, d.w); say(f"  {n} graded: {solve2(w @ d.T, Ci, np.tensordot(w, X, 1))[0]:+.2f} +- {solve2(W @ d.T, Ci, np.tensordot(W, X, 1))[:, 0].std():.2f}")
    say(f"[{time.time() - T0:.0f} s]"); open(os.path.join(HERE, "goc3_controls.out"), "w").write("\n".join(OUT_) + "\n")
if __name__ == "__main__": main()
