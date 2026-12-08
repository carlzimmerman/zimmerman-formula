#!/usr/bin/env python3
"""VKZ2 stage 3 grader (VKZ2_STAGE3_CRITERIA.md): S1 sigma table, S2 dispersion readings (S0, S_int, S_ext),
S3 smooth-reference error scales, S4 recovery with widened inclination mocks, S5 words, S6 C4' + MUTATE.
  python3 -I vkz2s3_grade.py --cache DIR [--mutate]
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing."""
import os, sys, json, math, argparse
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import vkz2s2_kz as K     # noqa: E402
import vkz2s2_run as R    # noqa: E402

GALS = R.GALS
FOOTS = ("canonical", "alt")
LINE = 9.0
SNT = np.arange(0.0, 8.01, 0.5)


def mad(a):
    return 1.4826 * np.median(np.abs(a - np.median(a, 0)), 0)


def ratios(cache, g, tag):
    rh, rs, inc = [], [], []
    for P in ("A", "H"):
        pl = json.load(open(os.path.join(cache, "kz", f"{g}_planted_{P}.json")))
        for j in range(6):
            f = R.load_fit(cache, f"{tag}{P}{j}", g)
            if f is None:
                continue
            rh.append(f["h"] / np.array(pl["h"])); rs.append(f["s"] / np.array(pl["sigma"])); inc.append(f["inc"])
    return np.array(rh), np.array(rs), np.array(inc)


def m3(rh, rs):
    return (np.abs(np.median(rh, 0) - 1) <= 0.20) & (mad(rh) <= 0.35) & (np.abs(np.median(rs, 0) - 1) <= 0.15) & (mad(rs) <= 0.25)


def recovery3(cache, g):
    a = ratios(cache, g, "mock"); b = ratios(cache, g, "wide")
    if len(a[0]) < 12 or len(b[0]) < 12:
        return None
    ok_a, ok_b = m3(a[0], a[1]), m3(b[0], b[1])
    rh = np.vstack([a[0], b[0]]); rs = np.vstack([a[1], b[1]])
    f1 = R.load_fit(cache, "pass1", g)
    # wide mocks: physical planted i = pass-1 i - 2 (j < 3) or - 4 (j >= 3), order A0..A5, H0..H5
    dinc = np.array([2.0 if j < 3 else 4.0 for P in "AH" for j in range(6)])
    ibias = b[2] - (f1["inc"] - dinc)
    ok = ok_a & ok_b
    return dict(resolved=ok, resolved_stage2=ok_a, resolved_wide=ok_b, scat_h=mad(rh), scat_s=mad(rs),
                bias_h=np.median(rh, 0) - 1, bias_s=np.median(rs, 0) - 1, inc_bias_wide_median=float(np.median(ibias)),
                inc_bias_wide_max=float(np.max(np.abs(ibias))), passes=bool(ok.sum() >= 4))


def smooth_f(Rk, y, e, log=False):
    if len(Rk) <= 3:
        return 1.0
    yy = np.log(y) if log else y; ee = e / y if log else e
    c = np.polyfit(Rk, yy, 2, w=1.0 / ee)
    chi2 = float(np.sum(((yy - np.polyval(c, Rk)) / ee) ** 2))
    return math.sqrt(chi2 / (len(Rk) - 3))


def s_low(s, ok):
    free = ok & (s > 2.05) & (s < 29.95)
    return float(np.percentile(s[free], 25)) if free.sum() else float(np.min(s[ok]))


def reading(name, s, ok):
    if name == "S0":
        return s.copy()
    if name == "S_int":
        return np.minimum(s, s_low(s, ok))
    cap = {"S_ext": 8.0, "S_ext7": 7.0, "S_ext9": 9.0}[name]
    return np.minimum(s, cap)


def chi2s(kzs, names, Rk, h, su, eh, es, snt):
    return {n: K.chi2_model(kzs[n], Rk, h, su, eh, es, snt)[0] for n in names}


def grade_one(kzs, foot, Rk, h, su, eh, es, both=True):
    halos = [n for n in kzs if n.startswith(("NFW", "ISO"))]
    names = [foot] + halos
    cA = chi2s(kzs, names, Rk, h, su, eh, es, 0.0)
    out = dict(A=dict(chi2=cA, Delta={n: cA[n] - cA[foot] for n in halos}))
    if both:
        cB = {n: min(K.chi2_model(kzs[n], Rk, h, su, eh, es, sn)[0] for sn in SNT) for n in names}
        out["B"] = dict(chi2=cB, Delta={n: cB[n] - cB[foot] for n in halos})
    return out


def word(Dmin, Dsph):
    if Dmin >= LINE:
        return "AQUAL PREFERRED"
    if Dmin <= -LINE:
        return "HALO PREFERRED"
    return "DEGENERATE (WITH OBLATE HALOS)" if Dsph >= LINE else "NOT DISTINGUISHED"


def mins(D):
    return min(D.values()), min(v for n, v in D.items() if n.endswith("q1.0"))


def final(DA, DB):
    wA, wB = word(*mins(DA)), word(*mins(DB))
    b = lambda w: w if w in ("AQUAL PREFERRED", "HALO PREFERRED") else "NEITHER PREFERRED"   # as stage 2: degenerate forms share a base
    w = wA if b(wA) == b(wB) else "DEGENERATE (NON-THERMAL PRESSURE)"
    return dict(word=w, word_A=wA, word_B=wB, Dmin_A=mins(DA)[0], Dsph_A=mins(DA)[1], Dmin_B=mins(DB)[0], Dsph_B=mins(DB)[1])


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--cache", required=True); ap.add_argument("--mutate", action="store_true")
    a = ap.parse_args(); C = a.cache
    READ = ("S_int", "S_ext") if a.mutate else ("S0", "S_int", "S_ext", "S_ext7", "S_ext9")
    rep = dict(galaxies={})
    rec = {g: recovery3(C, g) for g in GALS}
    n_pass = sum(1 for g in GALS if rec[g] is not None and rec[g]["passes"])
    rep["gate"] = dict(n_pass=n_pass, n_strict=n_pass - int(bool(rec["UGC01281"] and rec["UGC01281"]["passes"])), passes=n_pass >= 5)
    for g in GALS:
        r = rec[g]
        rep["galaxies"][g] = dict(recovery=None if r is None else {k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in r.items()})
    if n_pass < 5:
        rep["word"] = "NOT EVALUABLE (%d of 5 pass recovery)" % n_pass
        return rep, a.mutate
    gate = [g for g in GALS if rec[g]["passes"]]
    per, c4 = {}, {rd: {P: [dict() for _ in range(12)] for P in "AH"} for rd in ("S0", "S_int", "S_ext")}
    for g in gate:
        q = K.galaxy(g); Rk, _ = R.rings(q); r = rec[g]; ok = r["resolved"]
        f = R.load_fit(C, "pass2", g)
        h = f["h"] * (1.5 if a.mutate else 1.0); s = f["s"]
        eh = h * r["scat_h"]; es = s * r["scat_s"]
        fh = smooth_f(Rk[ok], h[ok], eh[ok], log=True); fs = smooth_f(Rk[ok], s[ok], es[ok])
        eh2 = eh * max(1.0, fh); es2 = es * max(1.0, fs)
        F = K.fields(q, R.hfun(Rk, np.maximum(f["h"], 0.02)), foots=FOOTS)
        kzs, _ = K.model_kzs(q, F, FOOTS)
        gg = rep["galaxies"][g]
        bound = (s <= 2.05) | (s >= 29.95)
        gg.update(R=Rk.tolist(), h_obs=h.tolist(), sigma_fit=s.tolist(), resolved=ok.tolist(), on_bound=bound.tolist(),
                  s_low=s_low(s, ok), f_h=fh, f_s=fs, e_h=eh2.tolist(), e_s=es2.tolist(), n_res=int(ok.sum()))
        per[g] = {}
        for rd in READ:
            su = reading(rd, s, ok)
            per[g][rd] = {}
            for ft in FOOTS:
                t = grade_one(kzs, ft, Rk[ok], h[ok], su[ok], eh2[ok], es2[ok], both=rd in ("S0", "S_int", "S_ext"))
                per[g][rd][ft] = t
                cA = t["A"]["chi2"]; best = min(cA, key=cA.get)
                row = dict(chi2N_aqual=cA[ft] / ok.sum(), best=best, chi2N_best=cA[best] / ok.sum(), flag=cA[best] / ok.sum() > 2)
                if "B" in t:
                    row.update(final(t["A"]["Delta"], t["B"]["Delta"]))
                else:
                    row.update(word_A=word(*mins(t["A"]["Delta"])), Dmin_A=mins(t["A"]["Delta"])[0])
                # sensitivity: best-model chi2/N = 1 (stage-2 post rule), reading A
                sc = cA[best] / ok.sum()
                row["Dmin_A_bestscaled"] = mins(t["A"]["Delta"])[0] / sc
                gg.setdefault(rd, {})[ft] = row
        if a.mutate:
            continue
        for P in "AH":                                                           # C4' mocks, canonical, reading A
            pl = json.load(open(os.path.join(C, "kz", f"{g}_planted_{P}.json")))
            Fp = K.fields(q, R.hfun(Rk, np.array(pl["h"])), foots=("canonical",))
            kp, _ = K.model_kzs(q, Fp, ("canonical",))
            for j, (tag, jj) in enumerate([("mock", i) for i in range(6)] + [("wide", i) for i in range(6)]):
                m = R.load_fit(C, f"{tag}{P}{jj}", g)
                ehm = m["h"] * r["scat_h"]; esm = m["s"] * r["scat_s"]
                ehm = ehm * max(1.0, smooth_f(Rk[ok], m["h"][ok], ehm[ok], log=True)); esm = esm * max(1.0, smooth_f(Rk[ok], m["s"][ok], esm[ok]))
                for rd in c4:
                    su = reading(rd, m["s"], ok)
                    c4[rd][P][j][g] = grade_one(kp, "canonical", Rk[ok], m["h"][ok], su[ok], ehm[ok], esm[ok], both=False)["A"]["Delta"]
    for rd in READ:
        for ft in FOOTS:
            SA = {n: sum(per[g][rd][ft]["A"]["Delta"][n] for g in gate) for n in per[gate[0]][rd][ft]["A"]["Delta"]}
            NA = sum(rep["galaxies"][g]["n_res"] for g in gate)
            cbest = {n: sum(per[g][rd][ft]["A"]["chi2"][n] for g in gate) for n in per[gate[0]][rd][ft]["A"]["chi2"]}
            row = dict(S_A=SA, chi2N_best=min(cbest.values()) / NA, best=min(cbest, key=cbest.get), flag=min(cbest.values()) / NA > 2)
            if "B" in per[gate[0]][rd][ft]:
                SB = {n: sum(per[g][rd][ft]["B"]["Delta"][n] for g in gate) for n in SA}
                row.update(S_B=SB, **final(SA, SB))
            else:
                row.update(word_A=word(*mins(SA)), Dmin_A=mins(SA)[0])
            rep.setdefault("sample", {}).setdefault(rd, {})[ft] = row
    if not a.mutate:
        out = {}
        for rd in c4:
            o = {}
            for P, want in (("A", "AQUAL PREFERRED"), ("H", "HALO PREFERRED")):
                ws = []
                for j in range(12):
                    S = {n: sum(c4[rd][P][j][g][n] for g in gate) for n in c4[rd][P][j][gate[0]]}
                    ws.append(word(*mins(S)))
                o[P] = dict(words=ws, n_ok=sum(w == want for w in ws), ok=sum(w == want for w in ws) >= 8)
            o["power"] = o["A"]["ok"] and o["H"]["ok"]
            out[rd] = o
        rep["C4p"] = out
    for ft in FOOTS:
        wi = rep["sample"]["S_int"][ft]["word"]; we = rep["sample"]["S_ext"][ft]["word"]
        if not a.mutate:
            if not rep["C4p"]["S_int"]["power"]:
                wi = "NOT EVALUABLE (NO POWER)"
            if not rep["C4p"]["S_ext"]["power"]:
                we = "NOT EVALUABLE (NO POWER)"
        rep.setdefault("stage3_word", {})[ft] = wi if wi == we else "DEPENDS ON THE DISPERSION CORRECTION (S_int: %s; S_ext: %s)" % (wi, we)
    return rep, a.mutate


if __name__ == "__main__":
    rep, mut = main()
    name = "vkz2s3_grade_MUTATE.json" if mut else "vkz2s3_grade.json"
    json.dump(rep, open(os.path.join(HERE, name), "w"), indent=1, default=lambda x: x.tolist() if hasattr(x, "tolist") else float(x))
    print("gate", rep["gate"])
    for g, v in rep["galaxies"].items():
        r = v["recovery"]
        if r is None:
            print(g, "no recovery"); continue
        print("\n%s resolved %d (stage2 %d, wide %d) pass %s  inc bias wide med %.2f max %.2f" % (
            g, sum(r["resolved"]), sum(r["resolved_stage2"]), sum(r["resolved_wide"]), r["passes"], r["inc_bias_wide_median"], r["inc_bias_wide_max"]))
        if "sigma_fit" not in v:
            continue
        print("  R      ", np.round(v["R"], 1).tolist())
        print("  sigma  ", ["%.1f%s%s" % (x, "*" if b else "", "" if o else "u") for x, b, o in zip(v["sigma_fit"], v["on_bound"], v["resolved"])], " (* bound, u unresolved)")
        print("  s_low %.2f  f_h %.2f  f_s %.2f" % (v["s_low"], v["f_h"], v["f_s"]))
        for rd in [k for k in ("S0", "S_int", "S_ext", "S_ext7", "S_ext9") if k in v]:
            for ft in FOOTS:
                x = v[rd][ft]
                print("  %-6s %-9s %-34s Dmin_A %8.1f Dmin_B %8s  chi2/N AQUAL %6.2f best %s %6.2f%s  [best-scaled Dmin_A %.1f]" % (
                    rd, ft, x.get("word", x.get("word_A")), x["Dmin_A"], ("%.1f" % x["Dmin_B"]) if "Dmin_B" in x else "-",
                    x["chi2N_aqual"], x["best"], x["chi2N_best"], " FLAG" if x["flag"] else "", x["Dmin_A_bestscaled"]))
    print()
    for rd, v in rep.get("sample", {}).items():
        for ft, x in v.items():
            print("SAMPLE %-6s %-9s %-34s Dmin_A %8.1f Dsph_A %8s Dmin_B %8s  chi2/N best %.2f (%s)%s" % (
                rd, ft, x.get("word", x.get("word_A")), x["Dmin_A"], ("%.1f" % x["Dsph_A"]) if "Dsph_A" in x else "-",
                ("%.1f" % x["Dmin_B"]) if "Dmin_B" in x else "-", x["chi2N_best"], x["best"], " FLAG" if x["flag"] else ""))
    if "C4p" in rep:
        for rd, o in rep["C4p"].items():
            print("C4'", rd, "P_A", o["A"]["n_ok"], "/12  P_H", o["H"]["n_ok"], "/12  power", o["power"])
    print("STAGE-3 WORD", rep.get("stage3_word"), rep.get("word", ""))
