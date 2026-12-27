"""WBM28, afterwards, no vote: the whole reading again on pairs without a hot star (both BP-RP over 0.6; found from where.out, after the reading), same program, same rows, same grids.
argv: row I ...   the rows of wbm28_read.py on the cool pairs -> _external_data/wbm28/cool_XX.json     plant X FIRST LAST   made-up skies on them     sum
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; MY = sys.argv[1:]; sys.argv[1:] = []
from wbm28_read import *
cool = np.minimum(K["bp_rp1"], K["bp_rp2"]) > .6; mc = m0 & cool; hd, hg = np.median(K["d"][mc]), np.median(gm[mc])
C_ = [(n, l, k & cool, kw) for n, l, k, kw in ROWS[:17]] + [("half: near", "old", mc & (K["d"] < hd), {}), ("half: far", "old", mc & (K["d"] >= hd), {}), ("half: bright", "old", mc & (gm < hg), {}), ("half: faint", "old", mc & (gm >= hg), {})]
if MY[0] == "row":
    for i in map(int, MY[1:]):
        nm, law, k, kw = C_[i]; F = Fit(law, K, k, **kw); dv = DV[k]; L, P = F.curve(dv, PG); Lt, Pt = F.curve(dv, PT, True); p = P[int(L.argmax())]; o = dict(row=nm, n=int(k.sum()), phi=answer(L, PG), T=answer(Lt, PT), T0=float((F.O[0] / (1 + F.O.sum(0) + F.Ot)).mean()), S0=float((F.O.sum(0) / (1 + F.O.sum(0) + F.Ot)).mean()), p=p.tolist())
        if i == 0:
            x = float(PG[L.argmax()]); q = lambda v: [int((np.abs(v) > 3 * e[k]).sum()), int((np.abs(v) > 5 * e[k]).sum()), float(np.diff(np.quantile(v / e[k], (.16, .84)))[0] / 2)]; o["c2"] = dict(real=q(dv), made=[q(np.clip(F.fake(x, x, np.random.default_rng([28, 3, j]), p), -LIM, LIM)) for j in range(40)]); g = np.random.default_rng(4); od = np.argsort(e[k]); O_ = F.O.copy(); sh = []; true = max(F.lnl(p, f, f, dv) for f in PG)
            for _ in range(40):
                pm = np.arange(len(od))
                for c in range(0, len(od), 200): pm[od[c:c + 200]] = g.permutation(od[c:c + 200])
                F.O = O_[:, pm]; sh.append(max(F.lnl(p, f, f, dv) for f in PG))
            o["c4"] = [float(true - np.mean(sh)), float(np.std(sh)), int((np.array(sh) >= true).sum())]
        json.dump(o, open(O28 / ("cool_%02d.json" % i), "w"))
if MY[0] == "plant":
    A = Fit("old", K, mc, seed=77); F = Fit("old", K, mc); x = float(MY[1]); pf = json.load(open(O28 / "cool_00.json"))["p"]
    for i in range(int(MY[2]), int(MY[3])): dv = np.clip(A.fake(x, x, np.random.default_rng([28, 19, i, int(10 * x)]), np.array(pf)), -LIM, LIM); a = answer(F.curve(dv, PG)[0], PG); t = answer(F.curve(dv, PT, True)[0], PT); print("cool planted %.1f sky %d: phi %.2f +- %.2f over 0 %.1f over 1 %.1f T %.2f +- %.2f" % (x, i, *a, *t[:2]), flush=True)
if MY[0] == "sum":
    R = [json.load(open(O28 / ("cool_%02d.json" % i))) for i in range(len(C_))]; M = R[0]; st = [r for r in R if r["row"].endswith("*")]; rg = lambda k: (max([M[k][0]] + [r[k][0] for r in st]) - min([M[k][0]] + [r[k][0] for r in st])) / 2; sy = rg("phi"); E, ET = float(np.hypot(M["phi"][1], sy)), float(np.hypot(M["T"][1], rg("T")))
    def word(r): p, d, l0, l1 = r["phi"]; x = np.hypot(d, sy); return ("THERE ARE FEWER" if p < 1 else "THERE ARE MORE") if abs(p - 1) >= 3 * x else "THEY PUSH ALONG THE LINE OF SIGHT TOO" if l0 >= 4.5 and abs(p - 1) < 2 * x else "CANNOT TELL"
    c = M["c2"]; A = np.array(c["made"], float); p = M["p"]; print("phi %.2f +- %.2f (fit %.2f, rows %.2f) over 0 %.1f over 1 %.1f | T %.2f +- %.2f (rows %.2f); A1 has %.4f tight, %.4f in all | would be: %s" % (M["phi"][0], E, M["phi"][1], sy, *M["phi"][2:], M["T"][0], ET, rg("T"), M["T0"], M["S0"], word(M))); print("C2 beyond 3, 5 errors: real", c["real"][:2], "made %.0f+-%.0f, %.0f+-%.0f | middle spread %.3f made %.3f+-%.3f" % (A[:, 0].mean(), A[:, 0].std(), A[:, 1].mean(), A[:, 1].std(), c["real"][2], A[:, 2].mean(), A[:, 2].std())); print("C4 true chances over shuffled: %.1f +- %.1f, %d of 40 shuffles as good" % tuple(M["c4"])); print("error scale %.2f, extra scatter %.2f, closest companions x %.2f, unrelated %.4f, shifts by colour %s, brightness %s" % (np.exp(p[0]), np.exp(p[1]), np.exp(p[10]), 1 / (1 + np.exp(-p[11])), np.round(p[2:6], 2).tolist(), np.round(p[6:10], 2).tolist()))
    for r in R: print("%-46s %5d pairs  phi %.2f +- %.2f  over 0: %4.1f  over 1: %4.1f | T %.2f +- %.2f | %s" % (r["row"], r["n"], *r["phi"], *r["T"][:2], word(r)))
