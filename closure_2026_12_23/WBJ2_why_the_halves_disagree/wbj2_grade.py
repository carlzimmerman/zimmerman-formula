#!/usr/bin/env python3
"""WBJ2 grading (rules: FROZEN_CRITERIA.md, 150addeaee). Written before any real gap was seen.
  python3 -B wbj2_grade.py collect OUT      gathers the parts into wbj2_skies.json
  python3 -B wbj2_grade.py                  words, wbj2_grade.json
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import glob, json, os
import numpy as np
from scipy.stats import chi2 as CHI
HERE = os.path.dirname(os.path.abspath(__file__)); W1 = os.path.join(HERE, "..", "WBJ1_two_samples_ordinary_causes"); FOOTS = ("canonical", "alt")
SPLITS = ["distance", "G bright", "G faint", "colour", "total mass", "mass ratio", "|b|", "to the centre", "declination", "|ecl. latitude|", "RUWE", "motion error", "sideways speed", "position angle"]
SYS = {"U": {"canonical": .0412, "alt": .0300}, "R": {"canonical": .0200, "alt": .0279}}; SHARES = [0.0, .179, .373, .65, 1.0]
S = {}


def gaps(job, f):
    a = np.array(S[job][f]["splits"]); return a[:, :, 0, 0] - a[:, :, 1, 0]


def chance(real, job, f):
    """real: 14 gaps. Share of skies whose largest |z| of 14 reaches the real |z| of the distance split."""
    G = gaps(job, f); m, s = G.mean(0), G.std(0, ddof=1); Z = abs((G - m) / s); z = (real - m) / s
    return dict(p=float((Z.max(1) >= abs(z[0])).mean()), p_alone=float((Z[:, 0] >= abs(z[0])).mean()), z=[round(float(x), 2) for x in z], rms=round(float(np.sqrt((z ** 2).mean())), 2),
                rms_share=float((np.sqrt((Z ** 2).mean(1)) >= np.sqrt((z ** 2).mean())).mean()), expected_gap=round(float(m[0]), 4), scatter=round(float(s[0]), 4))


def w1(p):
    return "CHANCE IS ENOUGH" if p >= .05 else "CHANCE IS STRAINED" if p >= .01 else "NOT CHANCE"


def hidden(D, sky, f):
    """one share for each half, one common factor on kappa_fit; one degree of freedom."""
    A = np.array([S["h%s_%g" % (sky, s)][f]["splits"] for s in SHARES])[:, :, 0]                                      # share, sky, half, (value, kappa_fit)
    mean = A.mean(1); C = np.array([[np.cov(A[i, :, h].T) for h in (0, 1)] for i in range(len(SHARES))]); F = np.linspace(0, 1, 101); K = np.linspace(.80, 1.20, 161); X = np.zeros((2, len(F), len(K)))
    for h in (0, 1):
        g, k = D[0][h][0], D[0][h][2]
        for i, x in enumerate(F):
            mu = [np.interp(x, SHARES, mean[:, h, q]) for q in (0, 1)]; c = np.array([[np.interp(x, SHARES, C[:, h, a, b]) for b in (0, 1)] for a in (0, 1)]); I = np.linalg.inv(c)
            r = np.stack([np.full(len(K), g - mu[0]), k - K * mu[1]]); X[h, i] = np.einsum("aj,ab,bj->j", r, I, r)
    t = X.min(1).sum(0); j = int(t.argmin()); p = float(CHI.sf(t[j], 1))
    return dict(word="HIDDEN STARS CAN DO IT" if p >= .05 else "STRAINED" if p >= .01 else "CANNOT", p=p, chi2=round(float(t[j]), 2), share_near=round(float(F[X[0, :, j].argmin()]), 2),
                share_far=round(float(F[X[1, :, j].argmin()]), 2), factor=round(float(K[j]), 3), at_factor_1=round(float(t[abs(K - 1).argmin()]), 2),
                means={str(s): np.round(mean[i], 3).tolist() for i, s in enumerate(SHARES)})


def main():
    global S
    D = json.load(open(os.path.join(HERE, "wbj2_data.json"))); S = json.load(open(os.path.join(HERE, "wbj2_skies.json"))); S1 = json.load(open(os.path.join(W1, "wbj1_skies_A.json"))); D1 = json.load(open(os.path.join(W1, "wbj1_data.json")))
    J = {}
    for f in FOOTS:
        cor = D["splits"][f]["cor"]; g = lambda k: np.array([a[0] - b[0] for a, b in D["splits"][f][k]]); real = g("cor"); q = J[f] = {}
        c1 = (round(cor[0][0][0], 4), round(cor[0][1][0], 4)) == {"canonical": (1.16, .98), "alt": (1.175, .985)}[f]
        A = np.array(S["main"][f]["splits"])[:, 0]; new = A[:, :, 0].mean(0); old = [np.mean([r[0] for r in S1["R|f179|N"][f][h]]) for h in ("near", "far")]
        c2 = bool(np.all(abs(new - old) <= .015)); G = gaps("main", f); m, s = G.mean(0), G.std(0, ddof=1); Z = abs((G - m) / s).max(1)
        pl = np.array(S["main"][f]["planted"]); far = A[:, 1, 0]
        c3 = [float(np.mean([(Z >= abs(x)).mean() < .01 for x in (pl[:, i] - far - m[0]) / s[0]])) for i in (0, 1)]
        q["checks"] = dict(C1=c1, C2=c2, C2_values=[np.round(new, 4).tolist(), np.round(old, 4).tolist()], C3=c3[1] >= .9, C3_shares=[round(x, 3) for x in c3])
        t1 = chance(real, "main", f); b = "Bcan" if f == "canonical" else "Balt"
        rows = {"no hidden stars": chance(real, "f0", f), "share 0.373": chance(real, "f373", f), "no parallax correction": chance(g("raw"), "nocor", f), "boosted sky": chance(real, b, f)}
        word = w1(t1["p"]) if c1 and c2 and c3[1] >= .9 else "NO WORD (a check failed)"
        q["T1"] = dict(word=word, main=t1, rows={n: dict(word=w1(r["p"]), **r) for n, r in rows.items()}, fragile=[n for n, r in rows.items() if w1(r["p"]) != word])
        ratio = float(np.std(D["random"][f], ddof=1) / np.std(S["main"][f]["random"], ddof=1)); q["T2"] = dict(word="ERRORS TOO SMALL" if ratio >= 1.25 else "ERRORS FINE", ratio=round(ratio, 3), real=round(float(np.std(D["random"][f], ddof=1)), 4))
        q["T3"] = dict(newton=hidden(cor, "N", f), boosted=hidden(cor, "can" if f == "canonical" else "alt", f))
        d = D["dr3"][f]; e = np.array(d["expected"]); e = e[:, 0] - e[:, 1]; mu, sd = float(e.mean()), float(e.std(ddof=1)); gp = {k: round(d[k][0][0] - d[k][1][0], 4) for k in ("dr4", "dr3", "dr3_no_frame", "unchanged")}
        z = (gp["dr3"] - mu) / sd; q["T4"] = dict(word="CANNOT TELL" if abs(mu) < 3 * sd else "SAME IN DR3" if abs(z) < 2 else "GONE IN DR3" if np.sign(mu) * z <= -3 else "CANNOT TELL", gaps=gp, expected=round(mu, 4), scatter=round(sd, 4), z=round(z, 2),
                                                  halves={k: [round(x[0], 4) for x in d[k]] for k in ("dr4", "dr3", "dr3_no_frame", "unchanged")})
        # shown
        B = np.log(np.array(S["main"][f]["bins"])); B = B[:, 0] - B[:, 1]; bd = np.log(np.array(D["bins"][f])); bd = bd[0] - bd[1]
        q["bins"] = [[round(float(x), 3) for x in (bd[i], B[:, i].mean(), B[:, i].std(ddof=1))] for i in range(len(bd)) if np.isfinite(bd[i])]
        sl = np.hstack([np.array(S["Uslices"][f]["slices"]), np.roll(np.array(S["main"][f]["slices"]), 1, 0)]); dv = np.array(D["slices"][f]["U"] + D["slices"][f]["R"]); mm, ss = sl.mean(0), sl.std(0, ddof=1)
        ch = lambda x: float((((x - mm) / ss) ** 2).sum() - ((x - mm) / ss ** 2).sum() ** 2 / (1 / ss ** 2).sum()); cs = np.array([ch(x) for x in sl])
        q["slices"] = dict(excess=np.round(dv - mm, 3).tolist(), scatter=np.round(ss, 3).tolist(), chi2=round(ch(dv), 1), share_of_skies=round(float((cs >= ch(dv)).mean()), 4))
        q["joint"] = {}
        for tag, key, hs in (("N", "N", "hN_0.179"), ("B", "B_" + f, "hcan_0.179" if f == "canonical" else "halt_0.179")):
            u = np.array(S1["U|f179|" + key][f]["all"])[:, 0]; h = np.array(S[hs][f]["splits"])[:, 0, :, 0]; mean = np.array([u.mean(), h[:, 0].mean(), h[:, 1].mean()]); sc = np.array([u.std(ddof=1), h[:, 0].std(ddof=1), h[:, 1].std(ddof=1)])
            y = np.array([SYS["U"][f], SYS["R"][f], SYS["R"][f]]); val = np.array([D1["fits"]["U_cor"][f]["g"], cor[0][0][0], cor[0][1][0]]); w = 1 / (sc ** 2 + y ** 2); w /= w.sum(); r = float(w @ (val - mean))
            v = 1 / sc ** 2; x2 = float((v * (val - mean) ** 2).sum() - (v * (val - mean)).sum() ** 2 / v.sum()); k = max(1.0, np.sqrt(x2 / 2)); st, sy = float(np.sqrt(((w * sc) ** 2).sum())), float(w @ y)
            q["joint"][tag] = dict(residual=round(r, 4), chi2=round(x2, 1), widened_by=round(float(k), 2), z=round(r / np.hypot(st, sy), 2), z_widened=round(r / np.hypot(k * st, sy), 2))
        print("\n" + f.upper()); print("checks", q["checks"])
        print("T1 %s%s  p %.4f, distance alone %.4f, gap %.3f against %.3f +- %.3f" % (word, " FRAGILE by " + ", ".join(q["T1"]["fragile"]) if q["T1"]["fragile"] else "", t1["p"], t1["p_alone"], real[0], t1["expected_gap"], t1["scatter"]))
        print("   z of the splits:", dict(zip(SPLITS, t1["z"])), " rms %.2f (share of skies as rough: %.3f)" % (t1["rms"], t1["rms_share"]))
        for n, r in q["T1"]["rows"].items():
            print("   row %-24s %-20s p %.4f, alone %.4f, z %.2f" % (n, r["word"], r["p"], r["p_alone"], r["z"][0]))
        print("T2", q["T2"])
        for n in ("newton", "boosted"):
            print("T3", n, {k: v for k, v in q["T3"][n].items() if k != "means"})
        print("   Newton, by share: [value, kappa_fit] near, far", q["T3"]["newton"]["means"]); print("T4", q["T4"]); print("   DR3 file:", {k: v for k, v in D["dr3"].items() if k not in FOOTS})
        print("shown: ln(near / far) speed by bin, slow end first [real, skies, scatter]", q["bins"]); print("shown: slices", q["slices"]); print("shown: joint number with three parts", q["joint"])
    json.dump(J, open(os.path.join(HERE, "wbj2_grade.json"), "w"), indent=1)


if __name__ == "__main__":
    if sys.argv[1:2] == ["collect"]:
        P = {os.path.basename(p)[5:-5]: json.load(open(p)) for p in sorted(glob.glob(os.path.join(sys.argv[2], "part_*.json")))}
        json.dump(P, open(os.path.join(HERE, "wbj2_skies.json"), "w"), separators=(",", ":")); print(len(P), "parts")
    else:
        main()
