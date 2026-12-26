"""WKS1, second program, after the word, no votes: where do ordinary halos by star mass lose against the best scale, once levels and common errors are at their best; and how large is the own spread of discs in each survey of the curves
python3 -W ignore -B wks1b_after3.py FOOT
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os
foot = sys.argv[1]; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.argv = ["x", "none"]
import numpy as np, wks1b as W
say0 = W.say; W.say = lambda *a: say0(' '.join(str(q) for q in a))
I = W.load(); T = W.tab("base", foot); g = T["grid"]; Y = W.sealed(); k = W.masks(I)
R, G = W.run(foot, Y); th = R["th"]; W.say("== %s: %s" % (foot, R["word"]))
for wit in ("wid", "cur"):
    f = dict(wid=W.widths, cur=W.curves)[wit]; yw, h, kk, L, C, note = f(I, T, Y[wit], k[wit]); w = (lambda Z: Z * h) if wit == "wid" else (lambda Z: W.L_w(Z, h[1], h[2]) * h[0][:, None])
    N = w(T[wit + "_N"]); P = w(np.c_[T[wit + "_B"] @ T[wit + "_A"][th], T[wit + "_H"]]); X = np.r_[np.c_[L, N], np.c_[np.zeros((N.shape[1], L.shape[1])), np.eye(N.shape[1])]]
    res = []
    for j in range(4): y = np.r_[yw[:, 0] - P[:, j], np.zeros(N.shape[1])]; b = np.linalg.lstsq(X, y, rcond=1e-10)[0]; res.append((y - X @ b)[:len(yw)])
    res = np.array(res); W.say(wit, "chi-square, best scale, Moster, lensing, Behroozi, less the first:", np.round((res ** 2).sum(1) - (res[0] ** 2).sum(), 1))
    if wit == "wid":
        x, mb, s = I["wid_x"], I["wid_mb"], I["wid_src"]; q = np.clip(np.digitize(mb, W.WE) - 1, 0, 5); d = res ** 2 - res[0] ** 2
        for a, name in enumerate(("FASHI", "ALFALFA")): W.say("  ", name, "by mass step, Moster:", [round(float(d[1][(s == a) & (q == j)].sum()), 1) for j in range(6)], "lensing:", [round(float(d[2][(s == a) & (q == j)].sum()), 1) for j in range(6)])
        e = np.percentile(x, [0, 2, 10, 30, 50, 70, 90, 98, 100]); W.say("   x edges", np.round(e, 2), "Moster by x:", [round(float(d[1][(x >= a) & (x <= b)].sum()), 1) for a, b in zip(e[:-1], e[1:])], "lensing:", [round(float(d[2][(x >= a) & (x <= b)].sum()), 1) for a, b in zip(e[:-1], e[1:])])
        z = Y["wid"] - T["wid_ref"]; H = T["wid_H"]; W.say("   middle halo less scale forecast by x (dex):", [np.round(np.median((H[:, :3] - (T["wid_B"] @ T["wid_A"][th])[:, None])[(x >= a) & (x <= b)], 0), 3).tolist() for a, b in zip(e[:-1], e[1:])])
        for m in np.arange(8, 11.5, .5): j = (mb >= m) & (mb < m + .5); W.say("   mass %.1f: n %d, Moster %.1f lensing %.1f Behroozi %.1f" % (m, j.sum(), *[d[i][j].sum() for i in (1, 2, 3)]))
    else:
        i = I["cur_id"]; d = res ** 2 - res[0] ** 2; src = I["curd_src"][i]; per = np.array([np.bincount(i, d[j]) for j in range(4)]); q = np.clip(np.digitize(I["cur_mb"], W.CE) - 1, 0, 3)
        for c, name in enumerate(("SPARC", "Apertif", "WALLABY")): W.say("  ", name, "by mass step, Moster", [round(float(per[1][(I["curd_src"] == c) & (q == j)].sum()), 1) for j in range(4)], "lensing", [round(float(per[2][(I["curd_src"] == c) & (q == j)].sum()), 1) for j in range(4)])
        o = np.sort(per[1])[::-1]; W.say("   ten discs that speak most against Moster:", np.round(o[:10], 1), "for it:", np.round(o[-10:], 1))
        u = np.clip(np.digitize(I["cur_u"], W.UE) - 1, 0, 4); xx = I["cur_x"]; W.say("   by gas share third, Moster:", [round(float(per[1][(xx >= a) & (xx < b)].sum()), 1) for a, b in ((-9, -.15), (-.15, .15), (.15, 9))])
src = I["curd_src"][I["cur_id"]]; G0 = {w: G[w] for w in ("wid", "com")}
for name, m in (("SPARC", src == 0), ("Apertif", src == 1), ("WALLABY", src == 2), ("Apertif and WALLABY", src > 0)):
    q = W.gram(I, T, "cur", Y["cur"], m); S = W.judge(T, dict(cur=q)); r = W.judge(T, dict(G0, cur=q)); lo = r["S"].min(); W.say("  curves of", name, "alone among curves: spread of slopes between discs over the listed", round(q["note"]["own"], 2), "| with widths and companions:", r["word"], "speed", round(r["S"][3] - lo, 1), "length", round(r["S"][0] - lo, 1), "time", round(r["S"][1] - lo, 1), "constant", round(r["S"][-1] - lo, 1), "Moster", round(r["hal"][0] - lo, 1), "lensing", round(r["hal"][1] - lo, 1), "| w at the ends, speed:", np.round(W.expit(g[r["best"][3]][1:]), 2).tolist(), "time:", np.round(W.expit(g[r["best"][1]][1:]), 2).tolist())
W.fin("after3_%s" % foot)
