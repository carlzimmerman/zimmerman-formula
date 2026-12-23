#!/usr/bin/env python3
"""BRK1 D9 (after the blind program came back, post hoc, no word): lighter halos made the blind program's second way. Not hosts reweighted inside one star mass, but every host's star mass raised by some amount and the lone ones found again, companions unchanged: the same galaxies in lighter halos, their scatter kept.
 python3 -W ignore -B brk1_again.py build | grid <um tag> | fit [row numbers] . Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled, none enters."""
import os, sys, json, pickle; sys.dont_write_bytecode = True; import numpy as np; from scipy.interpolate import PchipInterpolator; import brk1_box as b, brk1_model as B, brk1_fit as F, brk1_real as R, brk1_fine as Q
UPS = (-.10, 0., .10, .20, .30, .42, .55); X = B.X; NW = len(F.FG) + 2
def grid(up, tag="", fy=.63):
    """counts for every world at one raise, same shape as brk1_fit's grid without the halo axis, and the hosts' mean log halo mass by class"""
    box = B.Box(f"um_up{up:+.2f}", tag); box.fy = fy; S = R.load(); hw = {}; M = np.zeros((3, 3))
    for si, s in enumerate(B.SM):
        H = S[s]; mix = np.histogram(H["lm"][H["iso"]], R.LB, weights=H["wh"][H["iso"]])[0]; p = box.P[s]; i = np.clip(np.digitize(p["lm"], R.LB) - 1, 0, len(R.LB) - 2); n = np.bincount(i, minlength=len(R.LB) - 1); hw[s] = (mix / np.maximum(n, 1) * len(i) / mix.sum())[i]; M[si] = np.bincount(p["cl"], hw[s] * np.log10(p["M"]), 3) / np.bincount(p["cl"], hw[s], 3)
    h = list(F.HG); F.HG = np.array([0.]); T = F.grid(box, hw)[:, 0]; F.HG = np.array(h); return T, M, F.boxerr(box, hw)
if __name__ == "__main__" and sys.argv[1] == "build":
    S = b.L.cached("um", b.L.um); tn = b.W(); lh0 = S["host"]
    for up in [float(a) for a in sys.argv[2:]] or UPS:
        out = {}
        for s in b.SM: lm, _ = b.L.remap(S["lm"], S["V"], tn[s]); out[s] = b.boxpairs(S, lm, s, up=up); print(f"raised by {up:+.2f} {s}: lone hosts {len(out[s]['lm'])}, lightest host in the list {lm[lh0].min():.2f}", flush=True)
        pickle.dump(out, open(os.path.join(X, f"pairs_um_up{up:+.2f}.pkl"), "wb"), 4)
if __name__ == "__main__" and sys.argv[1] == "grid":
    up = float(sys.argv[2]); tag = sys.argv[3] if len(sys.argv) > 3 and sys.argv[3] != "-" else ""; fy = float(sys.argv[4]) if len(sys.argv) > 4 else .63; pickle.dump(grid(up, tag, fy), open(os.path.join(X, f"again{tag}_{fy:.2f}_{up:+.2f}.pkl"), "wb"), 4)
def table(tag="", fy=.63):
    """the grid of brk1_fit [world, halo factor, orphans?, sample, class, bin, ring], from the raises"""
    G = [pickle.load(open(os.path.join(X, f"again{tag}_{fy:.2f}_{u:+.2f}.pkl"), "rb")) for u in UPS]; M = np.array([g[1] for g in G]); h = M - M[UPS.index(0.)]; Y = np.array([g[0] for g in G]); T = np.zeros((NW, len(F.HG)) + Y.shape[2:])
    for s in range(3):
        for c in range(3): o = np.argsort(h[:, s, c]); T[:, :, :, s, c] = np.moveaxis(PchipInterpolator(h[o, s, c], Y[o][:, :, :, s, c], axis=0)(np.clip(F.HG, h[:, s, c].min(), h[:, s, c].max())), 0, 1)
    return T, h, G[UPS.index(0.)][2]
if __name__ == "__main__" and sys.argv[1] == "fit":
    for tag, fy, lab, ex, corr in [("", .63, "main", {}, .07), ("", .63, "from 100 kpc", dict(r0=2), .07), ("", .63, "inside 250 kpc", dict(r1=4), .07), ("", .63, "common errors 15 per cent", {}, .15), ("", .44, "model constant 0.44", {}, .07), ("", 1., "model constant 1.0", {}, .07), ("_A15", .63, "tides 1.5 times", {}, .07)] + [("", .63, f"(one class) hosts {a}", dict(cls=i), .07) for i, a in enumerate(("10.6-10.9", "10.9-11.2", "11.2-11.7"))]:
        if not os.path.exists(os.path.join(X, f"again{tag}_{fy:.2f}_{UPS[-1]:+.2f}.pkl")): continue
        T, h, eb = table(tag, fy); N, e, mix, nh = R.skycounts({}); use = np.ones(N.shape, bool)
        if "r0" in ex: use[..., :ex["r0"]] = False
        if "r1" in ex: use[..., ex["r1"]:] = False
        if "cls" in ex: use[:, [i for i in range(3) if i != ex["cls"]]] = False
        r = Q.fit(T, N, e, eb, use=use, corr=corr); l = Q.fit(T, N, e, eb, use=use, corr=corr, hfix=R.LIGHT); H1 = np.array(R.LIGHT); C = np.diag([.10, .073, .046]) ** 2 + .08 ** 2; print(f"again {lab}: {Q.line(r)}\n   no braking at its best: orphans, halos {np.round(r['p0'], 2).tolist()}, chi2 {r['chi0']:.0f}\n   light's halos as exact numbers: worse by {l['low'] - r['low']:.0f} at f {l['f']:.2f}, at f = 1 by {l['low'] + l['at1'] - r['low']:.0f}", flush=True)
        if "cls" not in ex: j = Q.fit(T, N, e, eb, use=use, corr=corr, light=(H1, C)); print(f"   light as data with its errors: {Q.line(j)}; of it light {j['prior']:.0f}; no braking then takes {np.round(j['p0'], 2).tolist()}, light {j['prior0']:.0f}", flush=True)
        if lab == "main":
            print("   halo factors reached by the raises " + "; ".join(" ".join(f"{x:+.2f}" for x in v) for v in h.mean(1))); f1 = list(F.FG).index(1.); z = list(F.HG).index(0.); n = lambda k: T[f1, k].sum(0)[..., :4].sum((0, 2, 3)); print("   companions fall as halo mass to the power, by class: " + " ".join(f"{np.log(a / c) / np.log(10) / -.3:.2f}" for a, c in zip(n(list(F.HG).index(-.3)), n(z))))
if __name__ == "__main__" and sys.argv[1] == "wide":                     # heavy hosts' halos may go down to -0.9 dex (the frozen limit is -0.5): does a world without braking then fit?
    F.HG = Q.HG = np.array([-.9, -.8, -.7, -.6, -.5, -.4, -.3, -.2, -.1, 0., .1, .2]); T, h, eb = table(); N, e, mix, nh = R.skycounts({})
    for lab, k in (("limits -0.9 to +0.2", {}), ("the same, light as data", dict(light=(np.array(R.LIGHT), np.diag([.10, .073, .046]) ** 2 + .08 ** 2)))): r = Q.fit(T, N, e, eb, hlim=(-.9, .2), **k); print(f"again {lab}: {Q.line(r)}\n   no braking at its best: orphans, halos {np.round(r['p0'], 2).tolist()}, chi2 {r['chi0']:.0f}; light {r['prior0']:.0f}", flush=True)
