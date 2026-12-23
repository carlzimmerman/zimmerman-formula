#!/usr/bin/env python3
"""BRK1 post hoc, no word: python3 -W ignore -B brk1_after.py sum | wide | pin | class. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled, none enters."""
import os, sys, json; sys.dont_write_bytecode = True; import numpy as np; import brk1_model as B, brk1_fit as F, brk1_real as R
def say(t): print(t, flush=True)
m = sys.argv[1]
if m == "sum":                                                           # D2: the bins add up to the library's own counts
    import brk1_box as b; S = R.load(); L = b.L
    for s in B.SM:
        H = S[s]; u = H["iso"]; n, _, _ = R.cells(H, u, H["wh"], nb=1); K = L.net(L.counts(H)); c = np.digitize(H["lm"], B.MB) - 1; w = H["wh"]
        for i in range(3): q = u & (c == i); a = (K[q] * w[q, None]).sum(0) / w[q].sum(); d = n[0, i][R.F.LCB[s]:].sum(0); say(f"sum {s} class {i}: library {np.round(a, 4).tolist()} bins {np.round(d, 4).tolist()} largest difference {np.abs(a - d).max():.1e}")
def setup(o):
    box = B.Box(o.get("box", "um"), o.get("tag", "")); box.fy = .63; N, e, mix, nh = R.skycounts(o); hw = {}
    for s in B.SM: i = np.clip(np.digitize(box.P[s]["lm"], R.LB) - 1, 0, len(R.LB) - 2); n = np.bincount(i, minlength=len(R.LB) - 1); hw[s] = (mix[s] / np.maximum(n, 1) * len(i) / max(mix[s].sum(), 1e-9))[i]
    return box, N, e, hw
if m == "wide":                                                          # halos from -0.8 to +0.5 dex, orphans 0 to 2: were the frozen limits what set f?
    F.HG = np.array([-.6, -.45, -.3, -.2, -.1, 0., .1, .2, .3, .4]); F.OG = np.linspace(0, 2, 11); box, N, e, hw = setup({}); T = F.grid(box, hw); eb = F.boxerr(box, hw); r, _ = F.fit(T, N, e, eb); F.show(r, "wide limits"); say("wide chi2 by f " + json.dumps(r["chi2_f"]))
    for S in B.SM: say(f"wide {S} hosts that carry the reweighting: " + "; ".join(f"{h:+.2f} dex " + " ".join(f"{(w[q].sum() ** 2 / (w[q] ** 2).sum()):.0f}" for q in [box.P[S]['cl'] == i for i in range(3)]) for h in (-.47, -.3, .1, .3) for w in [box.tilt(S, 10. ** h) * hw[S]]))
if m == "pin":                                                           # which cells pin f and which reject light's halos
    box, N, e, hw = setup({}); T = F.grid(box, hw); eb = F.boxerr(box, hw); f1 = list(F.FG).index(1.); f0 = 0; fh = list(F.FG).index(1.7); h0 = list(F.HG).index(0.)
    il = lambda w, o: np.stack([[[[np.interp(R.LIGHT[c], F.HG, T[w, :, 0, s, c, b, r] + o * T[w, :, 1, s, c, b, r]) for r in range(5)] for b in range(B.NC)] for c in range(3)] for s in range(3)])
    A = T[f1, h0].sum(0); ok = A > 4 * e; W = dict(nobrake=T[f0, h0].sum(0), hard=T[fh, h0].sum(0), light1=il(f1, 1.), light0=il(f0, 1.), sky=N); say("pin ln (count / simulation at f = 1), mean over samples and companion bins with weights 1/error^2; rings 30-60 60-100 100-150 150-250 250-500")
    for c in range(3):
        for k, V in W.items(): g = np.where(ok[:, c], 1 / ((e[:, c] / np.maximum(A[:, c], 1e-9)) ** 2 + .01), 0); x = np.log(np.maximum(V[:, c], 1e-3) / np.maximum(A[:, c], 1e-3)); say(f"pin hosts class {c} {k:8s} by ring " + " ".join(f"{a:+.2f}" for a in (g * x).sum((0, 1)) / g.sum((0, 1))) + "   by companion mass " + " ".join(f"{a:+.2f}" for a in (g * x).sum((0, 2)) / np.maximum(g.sum((0, 2)), 1e-9)))
if m == "zero":                                                          # what a world without braking needs to match the sky, and light's halos ring by ring
    import brk1_fine as Q; from scipy.stats import chi2
    for nm, ex in (("all rings", {}), ("inside 250 kpc", dict(r1=4)), ("inside 150 kpc", dict(r1=3))):
        T, N, e, eb, use = Q.data(ex)
        for amp in (False, True):
            r = Q.fit(T, N, e, eb, use=use, amp=amp); T0 = T[[0]]; l = Q.fit(T, N, e, eb, use=use, amp=amp, hfix=R.LIGHT); say(f"zero {nm}{', companions free' if amp else ''}: {Q.line(r)}\n     no braking at its best: orphans, halos{', ln companions' if amp else ''} {np.round(r['p0'], 2).tolist()}\n     light's halos worse by {l['low'] - r['low']:.0f}: {Q.line(l)}")
if m == "onecls":
    import brk1_fine as Q
    for c in range(3):
        for nm, ex in (("all rings", {}), ("inside 250 kpc", dict(r1=4))):
            T, N, e, eb, use = Q.data({**ex, "cls": c}); r = Q.fit(T, N, e, eb, use=use); l = Q.fit(T, N, e, eb, use=use, hfix=R.LIGHT); la = Q.fit(T, N, e, eb, use=use, hfix=R.LIGHT, amp=True); say(f"class {c} {nm}: {Q.line(r)}\n     light's halo ({R.LIGHT[c]}) worse by {l['low'] - r['low']:.0f}: {Q.line(l)}\n     the same, companions free, worse by {la['low'] - r['low']:.0f}: {Q.line(la)}")
if m == "light":                                                         # light's halo masses put in as data with their errors (WFI10: 0.62+-0.09, 0.74+-0.07, 0.60+-0.03; second program 0.52 0.68 0.51), common error 0.08 dex
    import brk1_fine as Q; from scipy.stats import chi2; H1 = np.array([-.33, -.23, -.47]); C = np.diag([.10, .073, .046]) ** 2 + .08 ** 2; C[np.diag_indices(3)] += 0
    for i in map(int, sys.argv[2:]):
        nm, o = R.ROWS[i]; T, N, e, eb, use = Q.data(o); a = Q.fit(T, N, e, eb, use=use, corr=o.get("corr", .07), ofix=o.get("o")); b = Q.fit(T, N, e, eb, use=use, corr=o.get("corr", .07), ofix=o.get("o"), light=(H1, C))
        say(f"light {i} {nm}\n   counts alone: {Q.line(a)}\n      no braking: chi2 {a['chi0']:.0f}/{a['cells']} (chance {chi2.sf(a['chi0'], a['cells'] - 4):.3f}), orphans and halos {np.round(a['p0'], 2).tolist()}\n   with light:   {Q.line(b)}; of it light {b['prior']:.0f}\n      no braking: chi2 {b['chi0']:.0f} + light {b['prior0']:.1f}, orphans and halos {np.round(b['p0'], 2).tolist()}\n      curve {json.dumps(b['curve'])}")
