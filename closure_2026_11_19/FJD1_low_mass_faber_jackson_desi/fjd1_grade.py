#!/usr/bin/env python3
"""FJD1 grade: fibre dispersions of low-mass quiescent BGS galaxies (FastSpecFit Iron v4.0) against the law's Jeans
prediction from the stars and against Newton (stars alone).  Rules: FROZEN_CRITERIA.md (sections 3, 5, 6).

  python3 -I fjd1_grade.py --repo <repo> --data <npy> --out <dir> [--count-only]
  FJD1_MUTATE=newton python3 -I fjd1_grade.py ...      (every law residual must move up; separate outputs)
"""
import argparse, json, math, os, sys, time
sys.dont_write_bytecode = True
import numpy as np

MUT = (os.environ.get("FJD1_MUTATE", "") or "").strip()
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(s)

SEED = 20261119
H_SHIFT = 0.338
LOW = ((9.0, 9.5), (9.5, 10.0), (10.0, 10.3)); CTRL = (10.3, 10.6); ANCH = (10.8, 11.2)
BINS = LOW + (CTRL, ANCH)
TOL = 0.05; STOL = 0.04; OFF = 15.9

def select(T, dn_cut=1.5):
    z = T["Z"].astype(float)
    base = ((T["BGS_TARGET"].astype(np.int64) & 2) > 0) & (np.char.strip(T["SPECTYPE"].astype(str)) == "GALAXY") & (T["ZWARN"] == 0) \
        & (T["DELTACHI2"] > 40) & (z >= 0.02) & (z <= 0.10) & (T["VDISP_IVAR"] > 0) & (T["SNR_B"] >= 3)
    lm = T["LOGMSTAR"].astype(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        ssfr = np.log10(np.maximum(T["SFR"].astype(float), 0.0)) - lm
    q = base & (T["DN4000"].astype(float) > dn_cut) & (ssfr < -11.0) & np.isfinite(lm) & (lm > 0)
    return q

def main():
    ap = argparse.ArgumentParser()
    for k in ("repo", "data", "out"): ap.add_argument("--" + k, required=True)
    ap.add_argument("--count-only", action="store_true"); a = ap.parse_args(); t0 = time.time()
    L12 = os.path.join(a.repo, "closure_2026_11_12")
    sys.path.insert(0, os.path.join(L12, "EUC5_dynamical_boost")); sys.path.insert(0, os.path.join(L12, "EUC1_eclipse_saturation_ceiling"))
    import euc5 as D
    E = D.E
    FOOT = dict(E.FOOT)
    if MUT == "newton": FOOT = {k: 1.0e-30 for k in FOOT}
    tag = "fjd1" + ("_MUTATE_" + MUT if MUT else "")
    T = np.load(a.data)
    P("FJD1 grade%s   rows %d   footings %s" % ("   *** MUTATE = %s ***" % MUT if MUT else "", len(T), FOOT))

    # ---------------------------------------------------------------- counts (no dispersion read)
    q = select(T); lmh = T["LOGMSTAR"].astype(float) + H_SHIFT
    P("\n[counts after cuts + quiescent selection (no VDISP read)]  total %d" % q.sum())
    cnt = {}
    for lo, hi in BINS:
        cnt[(lo, hi)] = int(np.sum(q & (lmh >= lo) & (lmh < hi))); P("  log M* %.1f-%.1f: %d" % (lo, hi, cnt[(lo, hi)]))
    expand = any(cnt[b] < 100 for b in LOW)
    P("  expansion rule (any low bin < 100): %s" % ("EXTEND to 400 files" if expand else "not triggered"))
    if a.count_only:
        os.makedirs(a.out, exist_ok=True); open(os.path.join(a.out, tag + "_counts.out"), "w").write("\n".join(OUT) + "\n"); return

    # ---------------------------------------------------------------- sizes from the fibre fraction
    RA_ = np.logspace(-2.5, 1.6, 80)  # arcsec, projected radius grid for the light integral
    W1 = D.ap_weight(RA_, 0.75, 1.0)
    reg = np.logspace(math.log10(0.05), math.log10(20.0), 120)
    def frac_table(n):
        b = float(E.b_ser(n)); out = []
        for re in reg:
            I = np.exp(-b * (RA_ / re) ** (1.0 / n))
            tot = n * math.gamma(2 * n) * re ** 2 / b ** (2 * n)      # int_0^inf I R dR
            out.append(np.trapz(I * W1 * RA_, RA_) / (tot))
        return np.array(out)
    FT = {n: frac_table(n) for n in (4.0, 1.5)}
    for n in FT: P("  fibre-fraction table n = %.1f: R_e 0.05\" -> %.3f, 1\" -> %.3f, 3\" -> %.3f, 20\" -> %.3f"
                   % (n, FT[n][0], np.interp(0.0, np.log(reg), FT[n]), np.interp(math.log(3.0), np.log(reg), FT[n]), FT[n][-1]))
    def re_from_frac(f, n):
        ft = FT[n]  # decreasing in R_e
        return np.exp(np.interp(-f, -ft, np.log(reg), left=np.log(reg[0]), right=np.log(reg[-1])))

    idx = np.where(q & (lmh >= 9.0) & (lmh < 11.2))[0]
    z = T["Z"][idx].astype(float); DA = E.EUCLID.DA(z)
    frac = np.clip(T["FIBERFLUX_R"][idx].astype(float) / np.maximum(T["FLUX_R"][idx].astype(float), 1e-9), 0.0, 1.0)
    P("  galaxies in 9.0-11.2: %d; fibre fraction median %.3f (min %.3f, max %.3f)" % (len(idx), np.median(frac), frac.min(), frac.max()))

    def predict(n, dm=0.0, fwhm=1.1):
        re_as = re_from_frac(frac, n); Re = re_as * E.ARCSEC * DA
        M = 10.0 ** (lmh[idx] + dm) * E.MSUN
        res = {}
        for nm, a0 in list(FOOT.items()) + [("newton", 1.0e-30)]:
            res[nm] = np.array([float(D.sig_of_B(M[i], Re[i], n, DA[i], a0, "S", 0.0, 0.75, fwhm, logB=np.array([0.0]))[0]) / 1e3 for i in range(len(idx))])
        res["Re_kpc"] = Re / E.KPC
        return res
    # every model variant, computed once
    VAR = {"head": dict(n=4.0), "n15": dict(n=1.5), "m025": dict(n=4.0, dm=-0.25), "see09": dict(n=4.0, fwhm=0.9), "see15": dict(n=4.0, fwhm=1.5)}
    PR = {}
    for k, kw in VAR.items():
        PR[k] = predict(**kw); P("  predictions %-5s done (%.0f s)" % (k, time.time() - t0))
    lmi = lmh[idx]
    P("  R_e (n = 4, from the fibre fraction), median kpc per bin: " + ", ".join("%.1f-%.1f: %.2f" % (lo, hi, np.median(PR["head"]["Re_kpc"][(lmi >= lo) & (lmi < hi)]))
                                                                       for lo, hi in BINS if np.any((lmi >= lo) & (lmi < hi))))

    # ---------------------------------------------------------------- graded dispersions read from here on
    vd = T["VDISP"][idx].astype(float); dn = T["DN4000"][idx].astype(float)
    rng = np.random.default_rng(SEED)
    def boot(x):
        bs = np.array([np.median(x[rng.integers(0, len(x), len(x))]) for _ in range(2000)]); return bs
    def analyse(var="head", scale=1.0, add=0.0, floor=60.0, dn_cut=1.5, verbose=False):
        v = vd / scale - add
        keep = dn > dn_cut
        out = {}
        for lo, hi in BINS:
            m = keep & (lmi >= lo) & (lmi < hi); N = int(m.sum())
            pin = float(np.mean(v[m] < floor + 10.0)) if N else float("nan")
            graded = N >= 20 and pin < 0.20
            d = dict(N=N, frac_below=pin, graded=graded, med_sig=float(np.median(v[m])) if N else float("nan"))
            for nm in list(FOOT) + ["newton"]:
                if N == 0: continue
                r = np.log10(np.maximum(v[m], 1.0) / PR[var][nm][m]); bs = boot(r)
                d[nm] = dict(med=float(np.median(r)), lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)), boot=bs,
                             pred=float(np.median(PR[var][nm][m])))
            out[(lo, hi)] = d
        return out
    def words(o):
        W = {}
        gl = [b for b in LOW if o[b]["graded"]]
        anch = o[ANCH]["graded"]
        for nm in list(FOOT) + ["newton"]:
            if not gl: W[nm] = ("NOT EVALUABLE", "NOT EVALUABLE"); continue
            def inside(d, t): return d["lo"] >= -t and d["hi"] <= t
            def outside(d, t): return d["lo"] > t or d["hi"] < -t
            law_in = all(inside(o[b][nm], TOL) for b in gl)
            twin = "newton" if nm != "newton" else list(FOOT)[0]
            twin_out = any(not inside(o[b][twin], TOL) for b in gl)
            if any(outside(o[b][nm], TOL) for b in gl): wa = "STILL FAILS"
            elif law_in and twin_out: wa = "PASSES"
            else: wa = "NO VERDICT"
            if not anch: ws = "NOT EVALUABLE"
            else:
                S = {b: o[b][nm]["boot"] - o[ANCH][nm]["boot"] for b in gl}
                Sn = {b: o[b][twin]["boot"] - o[ANCH][twin]["boot"] for b in gl}
                ci = {b: (np.percentile(S[b], 2.5), np.percentile(S[b], 97.5)) for b in gl}
                cn = {b: (np.percentile(Sn[b], 2.5), np.percentile(Sn[b], 97.5)) for b in gl}
                if any(c[0] > STOL or c[1] < -STOL for c in ci.values()): ws = "SLOPE STILL FAILS"
                elif all(c[0] >= -STOL and c[1] <= STOL for c in ci.values()) and any(c[0] > STOL for c in cn.values()): ws = "SLOPE PASSES"
                else: ws = "SLOPE NO VERDICT"
            W[nm] = (wa, ws)
        return W
    def show(o, label):
        P("\n[%s]" % label)
        for b in BINS:
            d = o[b]
            if d["N"] == 0: P("  %.1f-%.1f: N = 0" % b); continue
            s = "  %.1f-%.1f%s N=%4d  med sigma %5.1f  below floor+10: %4.0f%%  %s" % (b[0], b[1], " (ctrl)" if b == CTRL else (" (anch)" if b == ANCH else ""), d["N"], d["med_sig"], 100 * d["frac_below"], "GRADED" if d["graded"] else "not graded")
            P(s)
            for nm in list(FOOT) + ["newton"]:
                x = d[nm]; P("      %-9s pred %5.1f km/s  residual %+.3f [%+.3f, %+.3f]" % (nm, x["pred"], x["med"], x["lo"], x["hi"]))
        W = words(o)
        for nm, w in W.items(): P("  WORDS %-9s absolute: %-13s slope: %s" % (nm, w[0], w[1]))
        return W
    head = analyse(); W0 = show(head, "HEADLINE: catalogue scale, n = 4 sizes, seeing 1.1, floor 60, Dn4000 > 1.5")
    # slope readings printed
    if head[ANCH]["N"]:
        P("  slope readings (bin minus anchor), median [95%]:")
        for b in LOW + (CTRL,):
            if head[b]["N"] == 0: continue
            P("    %.1f-%.1f: " % b + "  ".join("%s %+.3f [%+.3f, %+.3f]" % ((nm,) + (float(np.median(head[b][nm]["boot"] - head[ANCH][nm]["boot"])),) +
                 tuple(np.percentile(head[b][nm]["boot"] - head[ANCH][nm]["boot"], [2.5, 97.5]))) for nm in list(FOOT) + ["newton"]))
    BR = {"scale 1.108": dict(scale=1.108), "scale 1.06": dict(scale=1.06), "mass -0.25 dex": dict(var="m025"), "n = 1.5 sizes": dict(var="n15"),
          "seeing 0.9": dict(var="see09"), "seeing 1.5": dict(var="see15"), "Dn4000 > 1.6": dict(dn_cut=1.6), "floor 50": dict(floor=50.0),
          "additive -15.9 km/s": dict(add=OFF)}
    allW = {"head": W0}
    for k, kw in BR.items():
        o = analyse(**kw); allW[k] = words(o)
        P("  bracket %-20s " % k + "  ".join("%s: %s / %s" % (nm, w[0], w[1]) for nm, w in allW[k].items())
          + "   graded low bins %d, anchor %s" % (sum(o[b]["graded"] for b in LOW), "yes" if o[ANCH]["graded"] else "no")
          + "   law(can) residuals " + ", ".join("%+.3f" % o[b]["canonical"]["med"] for b in BINS if o[b]["N"]))
    P("\n[final words, law S; FRAGILE -> NO VERDICT if any bracket changes the word]")
    FIN = {}
    for nm in list(FOOT) + ["newton"]:
        fa = W0[nm][0]; fs = W0[nm][1]
        abs_br = [k for k in BR if k != "additive -15.9 km/s" and allW[k][nm][0] != fa]
        slp_br = [k for k in BR if allW[k][nm][1] != fs]
        fa2 = fa if (not abs_br or fa.startswith("NOT")) else "NO VERDICT (FRAGILE: %s)" % ", ".join(abs_br)
        fs2 = fs if (not slp_br or fs.startswith("NOT")) else "SLOPE NO VERDICT (FRAGILE: %s)" % ", ".join(slp_br)
        FIN[nm] = (fa2, fs2); P("  %-9s absolute: %s\n  %-9s slope:    %s" % (nm, fa2, "", fs2))
    os.makedirs(a.out, exist_ok=True)
    def clean(o): return {"%.1f-%.1f" % b: {k: ({kk: vv for kk, vv in v.items() if kk != "boot"} if isinstance(v, dict) else v) for k, v in d.items()} for b, d in o.items()}
    json.dump(dict(lane="FJD1", mutate=MUT, footings=FOOT, counts={"%.1f-%.1f" % b: c for b, c in cnt.items()}, headline=clean(head),
                   words_head=W0, words_brackets=allW, final=FIN), open(os.path.join(a.out, tag + "_results.json"), "w"), indent=1, default=str)
    if MUT:
        mp = os.path.join(a.out, "fjd1_results.json")
        if os.path.exists(mp):
            M0 = json.load(open(mp))["headline"]; ok = True
            for b in BINS:
                kb = "%.1f-%.1f" % b
                for nm in FOOT:
                    if nm in M0[kb] and nm in head[b]:
                        up = head[b][nm]["med"] >= M0[kb][nm]["med"] - 1e-9; ok &= up
            P("\n  MUTATION CHECK (every law residual moves up under a0 -> 1e-30): %s" % ("PASS" if ok else "FAIL"))
    P("\n(%.0f s)" % (time.time() - t0))
    open(os.path.join(a.out, tag + ".out"), "w").write("\n".join(OUT) + "\n")

if __name__ == "__main__":
    main()
