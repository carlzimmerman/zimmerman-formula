"""Second program, part A: strong pairs, which red pairs are fast?   python3 -B partA.py foretell | real"""
from readings import *
from stats import keeps
WHAT = sys.argv[1]; PM = np.load(os.path.join(TMP, "sign.npz")); g = np.random.default_rng(77); R = {}
SIGN = ("mirror", "weights")                                             # my sign; and the rule's wording taken from the weights of my skies
DEF = ("R1", "R2", "R0", "rest"); lnm = lambda V: np.log(np.median(V, -1))
for l in WIDE:
    L = List(l); _, q, s = keeps(L); x = PM[l + "|x"]; st = (L.y["canonical"] > 4) & (L.p["MG"] > 4).all(0); red, calm = (x > .1).any(0), (x < .05).all(0)
    for nm, c in zip(SIGN, (q, s)): R[l, nm] = dict(R1=st & red & (c > .8), R2=st & red & (c < .2), R0=st & calm & (c < .2), rest=st)
    R[l, "base"] = (np.load(os.path.join(EXT, "wbm13", "new_nohidden_N.npy"), mmap_mode="r") if l == "N" else np.load(os.path.join(EXT, "wbm5", "sky_nohidden.npz"))[l + "|N"])[:96].astype(float)
    R[l, "V"] = [real(l)[None]] if WHAT == "real" else [np.load(os.path.join(TMP, "sky_%s_%s_N.npy" % (c, l))).astype(float) for c in ("main", "blind")]
for k, case in enumerate(("REAL PAIRS",) if WHAT == "real" else ("made-up, hidden stars as the colours allow", "made-up, hidden stars blind to colour")):
    for nm in SIGN:
        print("\n%s; sign of a double: %s" % (case, nm)); tab = {}
        for l in WIDE:
            for d in DEF:
                m = np.flatnonzero(R[l, nm][d]); b = lnm(R[l, "base"][:, m]).mean(); V = R[l, "V"][k][:, m]; v = lnm(V); y = V[0]; boot = np.std([np.log(np.median(y[g.integers(0, len(m), len(m))])) for _ in range(400)], ddof=1) if len(m) > 5 else np.nan; tab[l, d] = (v.mean() - b, boot, len(m))
            print("   %-11s" % NAME[l], "  ".join("%s n %5d %+.3f +- %.3f" % (d, tab[l, d][2], tab[l, d][0], tab[l, d][1]) for d in DEF))
        D = {}
        for a, c in (("R1", "R0"), ("R2", "R0"), ("R1", "R2")):
            z = np.array([tab[l, a][0] - tab[l, c][0] for l in WIDE]); e = np.array([np.hypot(tab[l, a][1], tab[l, c][1]) for l in WIDE]); w = e ** -2 / (e ** -2).sum(); D[a, c] = (w @ z, (e ** -2).sum() ** -.5); print("   %s - %s: " % (a, c) + "  ".join("%s %+.3f +- %.3f" % (NAME[l], u, v) for l, u, v in zip(WIDE, z, e)), " ALL %+.3f +- %.3f  (%.1f errors; lists apart: chi2 %.1f of 2)" % (*D[a, c], D[a, c][0] / D[a, c][1], (((z - w @ z) / e) ** 2).sum()))
        # all three lists as one heap
        o = {}
        for d in DEF[:3]:
            yy = [R[l, "V"][k][:, R[l, nm][d]] for l in WIDE]; bb = [R[l, "base"][:, R[l, nm][d]] for l in WIDE]; y, b = np.concatenate(yy, 1), np.concatenate(bb, 1); o[d] = (lnm(y).mean() - lnm(b).mean(), np.std([np.log(np.median(y[0][g.integers(0, y.shape[1], y.shape[1])])) for _ in range(300)], ddof=1), y.shape[1])
        print("   one heap:", {d: "%+.3f +- %.3f (n %d)" % v for d, v in o.items()}, " R1-R0 %+.3f  R2-R0 %+.3f" % (o["R1"][0] - o["R0"][0], o["R2"][0] - o["R0"][0]))
        z = {k_: v[0] / v[1] for k_, v in D.items()}; w = "THE DOUBLES ARE THE FAST ONES" if z["R1", "R0"] >= 2.5 and z["R1", "R2"] >= 2.5 else "REDNESS ITSELF" if z["R2", "R0"] >= 2.5 and z["R1", "R2"] < 2 else "CANNOT TELL"
        if WHAT == "real": print("   WORD:", w)
