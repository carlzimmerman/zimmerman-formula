#!/usr/bin/env python3
"""WBM11 part C: the old pairs read again on skies that hold the found causes. WBM5's skies without hidden stars (errors as stated) get, pair by pair, hidden stars as Gaia lets them through and extra noise (errors times k), and must pass the cuts again.
  python3 -B wbm11_weak.py dress CASE K2 POP ZONE GRAV N    one zone, one law -> _external_data/wbm11/dress_CASE_ZONE_GRAV.npy
  python3 -B wbm11_weak.py test CASE FOOT                   made-up skies read as if real
  python3 -B wbm11_weak.py read CASE FOOT                   the real pairs"""
import sys, os, json
A = sys.argv
from wbm11_need import *
if A[1] == "dress":
    case, K2, which, z, grav, n = A[2], float(A[3]), A[4], A[5], A[6], int(A[7]); V = np.load(os.path.join(EXT, "wbm5/sky_nohidden.npz"))["%s|%s" % (z, grav)][:n].astype(float); S = np.load(os.path.join(OUT, "stars.npz")); p = load(z, S); sl = track(); c = np.concatenate([p["st"]["ruwe" + m] for m in "12"]); cores = np.minimum(c[np.isfinite(c)], 1.05)
    k = np.sqrt(max(K2 - 1., 0.)); o = np.empty(V.shape, np.float32); bad = 0
    for i in range(n):
        g = np.random.default_rng([17, i, "UR".index(z)]); s = make_slip(p, k, V[i], g, RC1.pop_of(POP[which] or "C"), sl, cores, which != "none", fixed=True)["s"]; m = np.isnan(s); bad += m.sum(); s[m] = V[i][m]; o[i] = s
    np.save(os.path.join(OUT, "dress_%s_%s_%s.npy" % (case, z, grav)), o); print(case, z, grav, "pairs per sky that never passed %.1f of %d" % (bad / n, V.shape[1]))
else:
    W10 = os.path.join(ROOT, "closure_2026_12_24/WBM10_why_the_readings_differ"); KEEP = (OUT, EXT); sys.path.insert(0, W10); os.chdir(W10)
    import wbm10 as T, wbm10_read as Q
    OUT, EXT = KEEP; L9 = Q.L9; what, case, f = A[1:4]; X = Q.Foot(f); D = Q.Data(); B = "B_" + f; Y = {h: {z: np.load(os.path.join(OUT, "dress_%s_%s_%s.npy" % (case, z, g))).astype(float) for z in "UR"} for h, g in (("N", "N"), ("B", B))}; n = len(Y["N"]["U"]); STEPS = ("3 all strong", "4 all, balanced", "5 ten nearest", "6 three nearest, balanced", "7 three nearest, WBM5")
    fit = lambda v, z: float(D.fit(z, v, np.zeros(len(v)), f)[0]); W = {h: T.walk(X.S, Y[h]) for h in "NB"}; F = {h: {z: np.array([fit(v, z) for v in Y[h][z]]) for z in "UR"} for h in "NB"}

    def all_(real, N, B_, FN, FB):
        w = T.walk(X.S, {z: real[z][None] for z in "UR"}); r = {"1 frozen fit": L9.share(f, {z: fit(real[z], z) for z in "UR"}, FN, FB, "fit")}
        for s in STEPS: r[s] = L9.share(f, {z: float(w[s, z][0]) for z in "UR"}, {z: N[s, z] for z in "UR"}, {z: B_[s, z] for z in "UR"}, "match")
        return r
    J = lambda s, h: sum(sh[s]["all"]["w"][z] * (W[h][s, z] if s[0] != "1" else F[h][z]) for z in "UR") / sh[s]["all"]["D"]
    if what == "test":
        half = n // 2; o = {h: [] for h in "NB"}; cut = lambda d, k: {a: b[k] for a, b in d.items()}; rest = np.arange(half, n)
        for h in "NB":
            for i in range(min(half, 16)): r = all_({z: Y[h][z][i] for z in "UR"}, cut(W["N"], rest), cut(W["B"], rest), cut(F["N"], rest), cut(F["B"], rest)); o[h].append([r[s]["all"]["A"] for s in ("1 frozen fit", "3 all strong", "7 three nearest, WBM5")])
        for h in "NB": print(case, f, "made-up", h, "read as", np.mean(o[h], 0).round(2), "+-", np.std(o[h], 0, ddof=1).round(2), "(fit, all strong, 3 nearest)")
    else:
        real = {z: D.real(z, "all") for z in "UR"}; sh = all_(real, W["N"], W["B"], F["N"], F["B"]); out = {}
        for s, r in sh.items():
            a = r["all"]; e = 0. if s[0] == "1" else float(np.std(J(s, "N") - J("1 frozen fit", "N"), ddof=1)); out[s] = dict(share=a["A"], err=a["err"], stat=a["stat"], zN=a["zN"], zB=a["zB"], near=r["near"]["A"], far=r["far"]["A"], from_fit=round(a["A"] - sh["1 frozen fit"]["all"]["A"], 3), its_error=round(e, 3)); print("%-10s %-9s %-26s share %+.3f +- %.3f (statistics %.3f; from Newton %+.1f, from the law %+.1f)  near %+.2f far %+.2f   from the fit %+.2f +- %.2f" % (case, f, s, a["A"], a["err"], a["stat"], a["zN"], a["zB"], r["near"]["A"], r["far"]["A"], out[s]["from_fit"], e))
        json.dump(out, open(os.path.join(HERE, "wbm11_weak_%s_%s.json" % (case, f)), "w"), indent=1)
