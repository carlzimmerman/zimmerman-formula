"""PRH1 blind second program, part 3: looks taken AFTER the one reading, to find a slip or a cause. They vote on nothing."""
import sys; sys.argv = ["x", "none"]; from blind_read import *
s = Sky(signal=True); S, T = s.stack(); t = S.tot(); er = errors(t); bx = {n: Box(BOX[n]) for n in BOX}; r3 = lambda x: np.round(x, 3)
f0 = [one(t, c, er[c], OPT, full=True, **KW) for c in range(5)]; tb = {n: bx[n].stack(T).tot() for n in bx}; fb = {n: [one(tb[n], c, er[c], OPT, z=.2, full=True, **KW) for c in range(5)] for n in bx}
def amp(c, d, m): k = use(c, OPT); w = 1 / er[c][k] ** 2; return (w * d[k] * m[k]).sum() / (w * m[k] ** 2).sum(), (w * m[k] ** 2).sum() ** -.5
hs = np.bincount(cell(s.lm, s.q), s.ok * 1., NCELL); nsky = np.bincount(cell(s.lm, s.q), s.ok * s.n, NCELL)
for n in bx:
    P(n, "light of the sky over light of the box, same weights:", [tuple(r3(amp(c, f0[c]["ds"], fb[n][c]["ds"]))) for c in range(5)]); P("   mean-square speed of the companions, sky over box:", r3([np.mean((f0[c]["sj"] / fb[n][c]["sj"]) ** 2) * np.exp(f0[c]["lnS"] - fb[n][c]["lnS"]) for c in range(5)]))
    C, Hc = np.zeros(NCELL), np.zeros(NCELL); U = np.zeros((5, 11)); Uw = np.zeros(5)
    for lm, p, ds, I, R, V, lc in bx[n].ax:
        for q in range(5): k = lc > LIM[q]; x = cell(lm, q); C += np.bincount(x, host_n(I[k], R[k], V[k], cls(lm), len(lm)), NCELL); Hc += np.bincount(x, minlength=NCELL)
    P("   companions per host, sky over box, same star masses and shells:", r3([nsky[k].sum() / (hs * C / np.maximum(Hc, 1))[k].sum() for k in ((SUB[:-1].repeat(5) >= EB[c] - .01) & (SUB[:-1].repeat(5) < EB[c + 1] - .01) for c in range(5))]))
    g = s.ok * s.w; tw = np.bincount(cell(s.lm, s.q), g, NCELL).reshape(-1, 5).sum(1); out = []                                        # every host counted once
    for c in range(5):
        i = s.ok & (s.c == c); a = s.T[i].sum(0) / s.O2[i].sum(0) - s.rt[i].sum(0) / s.r2[i].sum(0); e1 = np.sqrt(1.04 / s.O2[i].sum(0)); num = den = 0
        for lm, p, ds, I, R, V, lc in bx[n].ax: m = (cls(lm) == c) & (lm < EB[-1]); b = np.digitize(lm[m], SUB) - 1; cnt = sum(np.bincount(np.digitize(y[0], SUB)[(y[0] < 12.6) & (y[0] >= 10.6)] - 1, minlength=len(SUB) - 1) for y in bx[n].ax); w = tw[b] / cnt[b]; num = num + (w[:, None] * ds[m]).sum(0); den += w.sum()
        k = use(c, OPT); m = num / den; w = 1 / e1[k] ** 2; out.append((round((w * a[k] * m[k]).sum() / (w * m[k] ** 2).sum(), 3), round((w * m[k] ** 2).sum() ** -.5, 3)))
    P("   light with every host counted once, sky over box:", out)
P("S' with the middle of the mixture in place of its mean square:", r3([np.exp(one(t, c, er[c], OPT, rms=False) - np.mean([one(tb[n], c, er[c], OPT, z=.2, rms=False) for n in bx])) for c in range(5)]))
import blind_core as bc; bc.comp = lambda R: np.ones_like(R); S2, _ = s.stack(); t2 = S2.tot(); P("S' without the fibre correction of the profile:", r3([np.exp(one(t2, c, er[c], OPT, **KW) - np.mean([fb[n][c]["lnS"] for n in bx])) for c in range(5)]))
for nm, sel in (("blue hosts", False), ("red hosts", True)):
    red = np.load(os.path.join(W, "hosts_sky.npz"))["red"]; S3, _ = s.stack(red == sel); t3 = S3.tot(); e3 = errors(t3); P(nm, "S sky (boxes have no colours, so no zero point):", r3([np.exp(one(t3, c, e3[c], OPT, **KW)) for c in range(1, 4)]))
# false centres: in the boxes the truth is known, so split hosts into true centres and satellites taken for hosts
import copy
def sone(*a, **k):
    try: return np.exp(one(*a, **k))
    except Exception: return np.nan                              # too few such hosts in the class
for n in bx:
    d = np.load(os.path.join(W, BOX[n])); fr = []; out = {}
    for tag, want in (("true centres only", True), ("satellites taken for hosts only", False)):
        b = copy.copy(bx[n]); b.ax = []
        for a, (lm, p, ds, I, R, V, lc) in enumerate(bx[n].ax): cen = d[f"cen{a}"].astype(bool) == want; k = cen[I]; b.ax.append((lm, p, ds, I[k], R[k], V[k], lc[k]))
        tt = b.stack(T).tot(); out[tag] = r3([sone(tt, c, er[c], OPT, z=.2, **KW) for c in range(5)])
    num, den = np.zeros(5), np.zeros(5)
    for a, (lm, p, ds, I, R, V, lc) in enumerate(bx[n].ax):
        nh = host_n(I, R, V, cls(lm), len(lm)); cen = d[f"cen{a}"].astype(bool); num += np.bincount(cls(lm), nh * ~cen, 5); den += np.bincount(cls(lm), nh, 5)
    P(n, "share of companion weight on satellites taken for hosts:", r3(num / den), "| S:", out)
for q in range(5): Sq, _ = s.stack(s.q == q); tq = Sq.tot(); eq = errors(tq); P("shell", q, "S sky, classes 10.9 to 11.8:", r3([sone(tq, c, eq[c], OPT, **KW) if eq[c][3] < 60 else np.nan for c in (1, 2, 3)]))
