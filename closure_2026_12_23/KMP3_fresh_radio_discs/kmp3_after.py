"""KMP3W, AFTER THE FACT: what ordinary thing could make the reading? Fresh discs, canonical, W20. python3 -B -W ignore kmp3_after.py dist|where|mass|scale -> kmp3_after_<part>.out"""
import sys; PART = sys.argv[1]; from kmp3_lib import *; OUT.clear(); F = fresh()
def cmb(ra, dec, cz): return cz + 369.8 * (B.unit(ra, dec) @ B.unit(np.array([167.94]), np.array([-6.93]))[0])
def P_(sel=None, mod=None, extra=(), big=None, cut=3.):
    o = []
    for s in SETS: d = mod(F[s]) if mod else F[s]; d = d[sel(d)].reset_index(drop=True) if sel else d; o.append(prep(d, s, extra=extra, big=big, cut=cut))
    return o
def put(k, r): say(f"{k:46s} " + "  ".join(f"{o['q']:+.3f} +- {o['err']:.3f}" for o in r[:-1]) + f"   TOGETHER {r[-1]['q']:+.4f} +- {r[-1]['err']:.4f} ({r[-1]['z']:+.1f})  n {r[-1]['n']}")
def remass(d, D): d = d.copy(); dl = 2 * np.log10(D / d.D.values); d["D"] = D; d["lms"] += dl; d["lmhi"] += dl; d["mb"], d["x"] = L.mbx(d.lms, d.lmhi); return d[(d.D >= 20) & (d.D <= 120) & (d.mb >= 9) & (d.mb <= 11.5)].reset_index(drop=True)
hub = lambda d: remass(d, np.maximum(cmb(d.ra, d.dec, d.cz) / 70, 5.))
if PART == "dist":
    put("as read", many(P_())); put("distance = own cz / 70, masses and counts too", many(P_(mod=hub)))
    M = P_()
    # counts round the disc's cz place, masses with the listed distance
    ys, us = [], []
    for p in M: D2 = np.maximum(cmb(p.d.ra, p.d.dec, p.d.cz) / 70, 5.); ok = p.use & (D2 > 12) & (D2 < 130); n, _ = L.overmean(BIG.count(B.unit(p.d.ra, p.d.dec), D2, p.own), D2, ok); ys.append(np.log10(1 + n)); us.append(ok)
    put("counts at cz / 70, listed distance for masses", many(M, us, ys)); say("listed distance less cz / 70, Mpc, middle and spread by set: " + str([(round(float(np.median(p.D - cmb(p.d.ra, p.d.dec, p.d.cz) / 70)), 1), round(float(np.std(p.D - cmb(p.d.ra, p.d.dec, p.d.cz) / 70)), 1)) for p in M]))
    H = P_(mod=hub)
    for sh in (-25., 25.):
        ys, us = [], []
        for p in H: D2 = p.D + sh; ok = p.use & (D2 > 10) & (D2 < 132); n, _ = L.overmean(BIG.count(B.unit(p.d.ra, p.d.dec), D2, None), D2, ok); ys.append(np.log10(1 + n)); us.append(ok)
        put(f"placebo {sh:+.0f} Mpc, distance = cz / 70", many(H, us, ys))
    for lo, hi in ((20, 60), (60, 85), (85, 105), (105, 120)): put(f"{lo} to {hi} Mpc", many(M, [p.use & (p.D >= lo) & (p.D < hi) for p in M]))
    # which way does distance push the reading?
    p = M[0]; q = L.forecast(remass(p.d, p.d.D.values), "F", FT["canonical"])[0]; d2 = p.d.copy(); d2["lms"] += .02; d2["lmhi"] += .02; q2 = L.forecast(d2, "F", FT["canonical"])[0]; say(f"a distance 0.01 dex too long lowers the reading by {np.median((q2 - p.ll) / p.S):.3f}; for the whole slope distances would have to be too long by {0.121 / np.median((q2 - p.ll) / p.S) * .01:.3f} dex per unit of y")
if PART == "where":
    M = P_(); q0 = many(M)[-1]["q"]; put("as read", many(M))
    for lab, f in (("north of dec 20", lambda p: p.d.dec.values >= 20), ("south of dec 20", lambda p: p.d.dec.values < 20), ("spring sky, ra 110 to 260", lambda p: (p.d.ra.values > 110) & (p.d.ra.values < 260)), ("autumn sky", lambda p: ~((p.d.ra.values > 110) & (p.d.ra.values < 260)))): put(lab, many(M, [p.use & f(p) for p in M]))
    pos = np.concatenate([p.pos[p.use] for p in M]); W = [1 / o["err"] ** 2 for o in many(M)[:-1]]; W = np.array(W) / sum(W); sh = np.concatenate([w * p.slope(boot=False).v * p.u_[p.use] for w, p in zip(W, M)]); c = np.floor(pos / 40.).astype(int); u, i = np.unique(c, axis=0, return_inverse=True); g = np.bincount(i.ravel(), sh); o = np.argsort(-abs(g))[:6]; say(f"{len(u)} cubes of 40 Mpc; the six that pull most: " + ", ".join(f"{g[k]:+.4f}" for k in o) + f"; all but those six {g.sum() - g[o].sum():+.4f}; cubes that pull down {np.mean(g < 0):.2f}, weight of the largest {abs(g).max() / abs(g).sum():.3f}")
    r = []
    for k in range(60): U = np.random.default_rng(k).normal(size=(3, 3)); Q, _ = np.linalg.qr(U); b2 = L.Big(); b2.u = b2.u @ Q; b2.tree = cKDTree(b2.u * b2.D[:, None]); ys = [np.log10(1 + L.overmean(b2.count(B.unit(p.d.ra, p.d.dec), p.D, None), p.D, p.use)[0]) for p in M]; r.append(sum(w * p.slope(y=y, boot=False).q() for w, p, y in zip(W, M, ys)))
    say(f"galaxy sky turned by 60 random angles: mean {np.mean(r):+.4f}, spread {np.std(r):.4f}, lowest {min(r):+.4f}; as read {q0:+.4f}")
if PART == "mass":
    M = P_(); mg = lambda p: p.d.lmhi.values + np.log10(1.33) - p.d.lms.values
    for lab, f in (("gas heavier than stars", lambda p: mg(p) > 0), ("stars heavier than gas", lambda p: mg(p) <= 0), ("gas twice the stars", lambda p: mg(p) > .3), ("light half, mb below 9.95", lambda p: p.d.mb.values < 9.95), ("heavy half", lambda p: p.d.mb.values >= 9.95), ("Sersic below 1.5", lambda p: p.d.sersic.values < 1.5), ("Sersic 1.5 and up", lambda p: p.d.sersic.values >= 1.5), ("radio centre within 20 arcsec", lambda p: p.d["off"].values < 20), ("blue half, g - r below 0.5", lambda p: p.d.gr.values < .5)): put(lab, many(M, [p.use & f(p) for p in M]))
    put("colour out too", many(P_(extra=("gr",)))); put("colour, size, Sersic, shape out", many(P_(extra=("gr", "size", "sersic", "shape"))))
    Y = lambda p: p.y - p.y[p.use].mean()
    def fake(ds, dg): return lambda d: d
    p = M[0]; d2 = p.d.copy(); d2["lms"] += .1; a = L.forecast(d2, "F", FT["canonical"])[0]; d3 = p.d.copy(); d3["lmhi"] += .1; b = L.forecast(d3, "F", FT["canonical"])[0]; say("reading per dex of star mass, by set: " + str([round(float(np.median((L.forecast(p.d.assign(lms=p.d.lms + .1), 'F', FT['canonical'])[0] - p.ll) / p.S) * 10), 2) for p in M]) + ", per dex of gas mass " + str([round(float(np.median((L.forecast(p.d.assign(lmhi=p.d.lmhi + .1), 'F', FT['canonical'])[0] - p.ll) / p.S) * 10), 2) for p in M]))
if PART == "scale":
    M = P_()
    for R_ in (2., 4., 8., 16., 24.): ys = [np.log10(1 + L.overmean(BIG.count(B.unit(p.d.ra, p.d.dec), p.D, p.own, R=R_), p.D, p.use)[0]) for p in M]; put(f"count within {R_:.0f} Mpc", many(M, ys=ys))
    a = [BIG.count(B.unit(p.d.ra, p.d.dec), p.D, p.own, R=2.) for p in M]; ys = [np.log10(1 + L.overmean(p.N - x, p.D, p.use)[0]) for p, x in zip(M, a)]; put("count from 2 to 8 Mpc only", many(M, ys=ys)); put("the same, no big galaxy within 2 Mpc", many(M, [p.use & (x == 0) for p, x in zip(M, a)], ys)); l2 = [p.use & lone(p, 2., 1000.) for p in M]; put("lone out to 2 Mpc across", many(M, l2)); l3 = [p.use & lone(p, 3., 1000.) for p in M]; put("lone out to 3 Mpc across", many(M, l3))
    for lab, k in (("reading by sixths of y", 6),):
        for p, s in zip(M, SETS): y = p.y[p.use]; z = p.u_[p.use] * p.s[p.use] / p.S[p.use]; w = (p.S / p.s)[p.use] ** 2; e = np.quantile(y, np.linspace(0, 1, k + 1)); j = np.clip(np.digitize(y, e[1:-1]), 0, k - 1); say(f"   {lab}, {s}: " + "  ".join(f"y {y[j == i].mean():.2f} {np.average(z[j == i], weights=w[j == i]):+.3f} +- {(w[j == i].sum()) ** -.5 * 1.1:.3f}" for i in range(k)))
open(HERE + f"/kmp3_after_{PART}.out", "w").write("\n".join(OUT) + "\n")
