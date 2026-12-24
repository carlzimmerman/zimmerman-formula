#!/usr/bin/env python3
"""WBM12 part C: the weak pairs read again with measured masses, on WBM11's skies `main` (hidden stars as let through, errors a little larger than stated).
python3 -B wbm12_C.py read FOOT KIND     KIND: none main on speeds shape colour, or known (a made-up law sky whose masses were spoilt by 1 / r, read with r: must come back near 1)
python3 -B wbm12_C.py words"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); FO = ("canonical", "alt"); KINDS = ("main", "colour", "on", "speeds", "shape"); F1, M7 = "1 frozen fit", "7 three nearest, WBM5"
if sys.argv[1] == "read":
    f, kind = sys.argv[2:4]
    from wbm12_corr import *
    tr = track(); SS = np.load(os.path.join(EXT, "wbm11/stars.npz")); q = "main" if kind in ("none", "known") else kind; dl = {z: pair_lnr(pairs(tr, z, SS), "main" if q == "colour" else q, colour=.48 if q == "colour" else 0.) * (kind != "none") for z in "UR"}
    W10 = os.path.join(ROOT, "closure_2026_12_24/WBM10_why_the_readings_differ"); sys.path.insert(0, W10); os.chdir(W10); O11 = os.path.join(ROOT, "_external_data/wbm11")
    import wbm10 as T, wbm10_read as Q
    L9 = Q.L9; X = Q.Foot(f); D = Q.Data(); B = "B_" + f; Y = {h: {z: np.load(os.path.join(O11, "dress_main_%s_%s.npy" % (z, g))).astype(float) for z in "UR"} for h, g in (("N", "N"), ("B", B))}
    fit = lambda v, z, d=None: float(D.fit(z, v, np.zeros(len(v)) if d is None else d, f)[0]); W = {h: T.walk(X.S, Y[h]) for h in "NB"}; F = {h: {z: np.array([fit(v, z) for v in Y[h][z]]) for z in "UR"} for h in "NB"}; STEPS = ("3 all strong", "4 all, balanced", "5 ten nearest", "6 three nearest, balanced", M7)

    def all_(real, d):
        w = T.walk(X.S, {z: (real[z] * np.exp(-d[z] / 2))[None] for z in "UR"}); r = {F1: L9.share(f, {z: fit(real[z], z, d[z]) for z in "UR"}, F["N"], F["B"], "fit")}
        for s in STEPS: r[s] = L9.share(f, {z: float(w[s, z][0]) for z in "UR"}, {z: W["N"][s, z] for z in "UR"}, {z: W["B"][s, z] for z in "UR"}, "match")
        return r
    if kind == "known":
        for h in "NB":
            o = [[r[s]["all"]["A"] for s in (F1, M7)] for r in (all_({z: Y[h][z][i] * np.exp(dl[z] / 2) for z in "UR"}, dl) for i in range(12))]; p = [[r[s]["all"]["A"] for s in (F1, M7)] for r in (all_({z: Y[h][z][i] * np.exp(dl[z] / 2) for z in "UR"}, {z: 0 * dl[z] for z in "UR"}) for i in range(12))]; print("made-up", h, f, "with the masses put right: fit, matched", np.mean(o, 0).round(2), " with ours, spoilt:", np.mean(p, 0).round(2))
        sys.exit()
    real = {z: D.real(z, "all") for z in "UR"}; sh = all_(real, dl); J = lambda s, h: sum(sh[s]["all"]["w"][z] * (W[h][s, z] if s != F1 else F[h][z]) for z in "UR") / sh[s]["all"]["D"]; out = {}
    for s, r in sh.items():
        a = r["all"]; e = 0. if s == F1 else float(np.std(J(s, "N") - J(F1, "N"), ddof=1)); out[s] = dict(share=a["A"], err=a["err"], stat=a["stat"], zN=a["zN"], zB=a["zB"], near=r["near"]["A"], far=r["far"]["A"], from_fit=round(a["A"] - sh[F1]["all"]["A"], 3), its_error=round(e, 3))
        print("%-7s %-9s %-26s share %+.3f +- %.3f (from Newton %+.1f, from the law %+.1f)  near %+.2f far %+.2f   from the fit %+.2f +- %.2f" % (kind, f, s, a["A"], a["err"], a["zN"], a["zB"], r["near"]["A"], r["far"]["A"], out[s]["from_fit"], e))
    json.dump(out, open(os.path.join(HERE, "wbm12_C_%s_%s.json" % (kind, f)), "w"), indent=1)
else:
    J = {(k, f): json.load(open(os.path.join(HERE, "wbm12_C_%s_%s.json" % (k, f)))) for k in KINDS + ("none",) for f in FO}; J11 = {f: [json.load(open(os.path.join(ROOT, "closure_2026_12_24/WBM11_what_makes_them_fast/wbm11_weak_%s_%s.json" % (r, f))))[F1]["share"] for r in ("main", "directions", "speeds", "more", "fewer", "nohidden")] for f in FO}

    def clash(k): z = [J[k, f][M7]["from_fit"] / J[k, f][M7]["its_error"] for f in FO]; return "GONE" if max(map(abs, z)) < 2 else "IT STAYS" if min(map(abs, z)) >= 2.5 else "CANNOT TELL"

    def share(k, extra):
        N, B = [], []
        for f in FO:
            q = J[k, f][F1]; h11 = (max(J11[f]) - min(J11[f])) / 2; A = [J[r, f][F1]["share"] for r in KINDS]; h = ((max(A) - min(A)) ** 2 / 4 + h11 ** 2) ** .5 if extra else 0.
            for z, x, o in ((q["zN"], q["share"], N), (q["zB"], q["share"] - 1, B)): e = abs(x / z); o.append(abs(x) / (e * e + h * h) ** .5)
        for near, far, nm in ((N, B, "NEWTON"), (B, N, "THE BOOST")):
            if max(near) < 2 and min(far) >= 2: return ("FAVOURS " if min(far) >= 3 else "LEANS ") + nm, N, B, h
        return "CANNOT TELL", N, B, h
    for k in ("none",) + KINDS:
        s, N, B, h = share(k, k == "main"); print("%-7s matched minus fit %s: %s | fit %s: %s (from Newton %s, from the law %s) | matched %s" % (k, " / ".join("%.2f +- %.2f" % (J[k, f][M7]["from_fit"], J[k, f][M7]["its_error"]) for f in FO), clash(k), " / ".join("%.2f +- %.2f" % (J[k, f][F1]["share"], J[k, f][F1]["err"]) for f in FO), s, " ".join("%.2f" % x for x in N), " ".join("%.2f" % x for x in B), " / ".join("%.2f +- %.2f" % (J[k, f][M7]["share"], J[k, f][M7]["err"]) for f in FO)))
    c, s = clash("main"), share("main", True)[0]; print("PART C: clash:", c, "(FRAGILE)" if any(clash(k) != c for k in KINDS) else "(no row changes it)", "| the fit, spread of the rows counted:", s)
