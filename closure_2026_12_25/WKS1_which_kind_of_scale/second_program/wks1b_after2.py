"""WKS1, second program, after the word, no votes: attacks on its own answer. The sealed program is used as it stands; nothing here changes the word
python3 -W ignore -B wks1b_after2.py PART FOOT      PART: bends | curves | leave | chance | errors
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, glob
PART, FOOT = sys.argv[1:3]; sys.argv = ["x", "none"]; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, wks1b as W
from scipy.special import expit
I = W.load(); T = W.tab("base", FOOT); g = T["grid"]; Y = W.sealed(); nk = len(W.KINDS)
def line(n, R): lo = R["S"].min(); W.say("  %-46s %-31s above the best: " % (n, R["word"]) + " ".join("%s %.1f" % (k, s - lo) for (k, _), s in zip(W.KINDS, R["S"])) + " constant %.1f (w %.2f) | Moster %+.1f lensing %+.1f Behroozi %+.1f" % (R["S"][-1] - lo, expit(g[R["con"]][1]), *(R["hal"] - lo)))
def grams(k, wits=W.WIT, T_=None): return {w: W.gram(I, T_ or T, w, Y[w], k[w]) for w in wits}
def extra(cols):
    """more common errors: {witness: columns}, each one's size already in; the same number of columns for each witness"""
    n = max(c.shape[1] for c in cols.values()); T2 = dict(T)
    for w in W.WIT: T2[w + "_N"] = np.c_[T[w + "_N"], cols.get(w, np.zeros((len(T[w + "_N"]), n)))]
    return T2, n
W.say("== %s, %s" % (FOOT, PART)); k0 = W.masks(I); d = I["cur_id"]; src = I["curd_src"]; mb = I["cur_mb"]; x_c = I["cur_x"][d]; q_c = np.clip(np.digitize(mb, W.CE) - 1, 0, 3)[d]; p_c = np.clip(np.digitize(I["cur_u"], W.UE) - 1, 0, 4)
if PART == "bends":      # does the lead of the best scale over halos, and of speed over length, rest on bends in gas share?
    x, s = I["wid_x"], I["wid_src"]; j = np.clip(np.digitize(I["wid_mb"], W.WE) - 1, 0, 5) + 6 * s; xh = I["comh_x"][I["com_h"]]; big = 1.
    for name, f in (("bends free in every cell", lambda z: [z ** 2]), ("bends and s-shapes free in every cell", lambda z: [z ** 2, z ** 3])):
        a = np.concatenate([W.cellx(j, z, 12) for z in f(x)], 1); b = np.concatenate([W.cellx(q_c * 5 + p_c, z, 20) for z in f(x_c)], 1); c = np.concatenate([W.cellx(2 * (I["comh_mb"][I["com_h"]] >= 10.5) + (I["com_R"] >= 150), z, 4) for z in f(xh)], 1); na, nb, nc = a.shape[1], b.shape[1], c.shape[1]; Z = lambda q, l, n: np.c_[np.zeros((len(q), l)), q, np.zeros((len(q), n - l - q.shape[1]))]; n = na + nb + nc; T2, m = extra(dict(wid=Z(a, 0, n), cur=Z(b, na, n), com=Z(c, na + nb, n))); keep = list(W.NUI); W.NUI.extend(["free"] * m); G = grams(k0, T_=T2); line(name, W.judge(T2, G)); line("   the same, straight slopes only", W.judge(T2, G, None, True)); W.NUI[:] = keep
if PART == "curves":     # who among the measured curves decides?
    n = np.bincount(src * 4 + np.clip(np.digitize(mb, W.CE) - 1, 0, 3), minlength=12).reshape(3, 4); W.say("  discs by survey (SPARC, Apertif, WALLABY) and mass step 8, 9, 9.7, 10.3 to 11.6: " + str(n.tolist()))
    r = I["cur_r"]; lv = np.array([1.5, 1.8, 2.0, 2.2, 2.6]); base = {w: W.gram(I, T, w, Y[w], k0[w]) for w in ("wid", "com")}
    def go(name, m): G = dict(wid=base["wid"], cur=W.gram(I, T, "cur", Y["cur"], m), com=base["com"]); line(name, W.judge(T, G))
    for c, name in enumerate(("SPARC", "Apertif", "WALLABY")): go("curves of %s out" % name, src[d] != c)
    for c, name in enumerate(("8 to 9", "9 to 9.7", "9.7 to 10.3", "10.3 to 11.6")): go("curves of mass %s out" % name, q_c != c)
    for name, m in (("only SPARC's light discs out (8 to 9)", ~((src[d] == 0) & (q_c == 0))), ("tilt 45 to 75 only", (I["curd_inc"][d] >= 45) & (I["curd_inc"][d] <= 75)), ("last ring only", I["cur_u"] >= .93), ("rings beyond 0.77", I["cur_u"] >= .77)): go(name, m)
if PART == "leave":      # a tenth of the measured discs out at a time, and one common error that hits small discs
    base = {w: W.gram(I, T, w, Y[w], k0[w]) for w in ("wid", "com")}; rg = np.random.default_rng(3); f = rg.permutation(np.arange(len(src)) % 20)[d]; o = []; wd = []
    for j in range(20): R = W.judge(T, dict(wid=base["wid"], cur=W.gram(I, T, "cur", Y["cur"], f != j), com=base["com"])); o.append([R["GR"]["PLACE"] - R["GR"]["GALAXY"], R["GR"]["PULL"] - R["GR"]["GALAXY"], R["S"][-1] - R["GR"]["GALAXY"], R["hal"][1] - R["S"].min()]); wd.append(R["word"])
    o = np.array(o); e = np.sqrt(19 / 20 * ((o - o.mean(0)) ** 2).sum(0)); W.say("  a twentieth of the 403 discs out, 20 times: words " + str({a: wd.count(a) for a in set(wd)})); W.say("  lead of GALAXY over " + "; ".join("%s %.1f to %.1f (error by leaving out %.1f)" % (a, o[:, i].min(), o[:, i].max(), e[i]) for i, a in enumerate(("place", "pull", "constant", "lensing halos"))))
if PART == "chance":     # made-up skies beside the reading
    R = json.load(open(os.path.join(W.MY, "wks1b_read_%s.json" % FOOT))); S = np.array(R["S"]); gr = lambda S: np.stack([S[..., :3].min(-1), S[..., 3:5].min(-1), S[..., 5]], -1); r = gr(S); lead, lc, lh = r[0] - r[1], S[-1] - S[:-1].min(), R["hal"][1] - S.min(); O = {}
    for p in sorted(glob.glob(os.path.join(W.EXT, "wks1b_skies_%s_*.json" % FOOT))):
        for t, v in json.load(open(p)).items(): O.setdefault(t, []).extend(v)
    W.say("  read: GALAXY ahead of PLACE by %.1f, of a constant by %.1f, of lensing halos by %.1f, of Moster by %.1f" % (lead, lc, lh, R["hal"][0] - S.min()))
    for t, v in O.items(): s = np.array([q["S"] for q in v]); z = gr(s); a, b = z[:, 0] - z[:, 1], s[:, -1] - s[:, :-1].min(1); h = np.array([q["hal"] for q in v]) - s.min(1)[:, None]; W.say("  %-16s %d skies: galaxy ahead of place by as much %3.0f%%, best scale ahead of a constant by as much %3.0f%%, lensing halos and Moster above the best scale, 5th, 50th, 95th per cent: %s, %s" % (t, len(v), 100 * np.mean(a >= lead), 100 * np.mean(b >= lc), np.percentile(h[:, 1], (5, 50, 95)).round().tolist(), np.percentile(h[:, 0], (5, 50, 95)).round().tolist()))
if PART == "errors":     # errors the sealed list does not have
    G0 = grams(k0); line("as sealed", W.judge(T, G0)); keep = list(W.NUI)
    for name, z in (("curves lean on gas share 0.03, each mass step", .03 * W.cellx(q_c, x_c, 4)), ("curves lean 0.05, each mass step", .05 * W.cellx(q_c, x_c, 4)), ("curves lean 0.03, each survey", .03 * W.cellx(src[d], x_c, 3)), ("curves lean 0.03, each survey and mass step", .03 * W.cellx(src[d] * 4 + q_c, x_c, 12))): T2, m = extra(dict(cur=z)); W.NUI.extend(["lean"] * m); line(name, W.judge(T2, dict(G0, **{w: W.gram(I, T2, w, Y[w], k0[w]) for w in W.WIT}))); W.NUI[:] = keep
    q = W.judge(T, G0); b = g[q["best"][3]]; lo, hi = T["ends"][3]; W.say("  speed kind: w is one half at log V %.2f (%.0f km/s)" % ((lo + (hi - lo) * b[1] / (b[1] - b[2]),) + (10 ** (lo + (hi - lo) * b[1] / (b[1] - b[2])),))); chi = q["chi"]; kd = g[:, 0].astype(int); m = (kd == 3) & (chi < chi[q["best"][3]] + 4); W.say("  within 4 of it: w at the low end %.2f to %.2f, at the high end %.2f to %.2f" % (*expit([g[m, 1].min(), g[m, 1].max()]), *expit([g[m, 2].min(), g[m, 2].max()])))
W.fin("after2_%s_%s" % (PART, FOOT))
