#!/usr/bin/env python3
"""EUC22: EUC1's ceiling (R1) and EUC1-F (R3) re-graded on Euclid DR1 PHZ total-light stellar masses.
Frozen criteria: FROZEN_CRITERIA.md (written before any per-lens PHZ value was read).

  python3 -I euc22.py --data-dir <dir with the two ECLIPSE csv files> --raw-dir <dir with euc22_fetch.py output>
  EUC22_MUTATE=newton python3 -I euc22.py ...      (Newton twin; must exit 1)
"""
import argparse, csv, glob, importlib.util, json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
F_EUC1 = os.path.join(REPO, "closure_2026_11_12", "EUC1_eclipse_saturation_ceiling")
F_EUC16 = os.path.join(REPO, "closure_2026_11_13", "EUC16_better_arc_finder_source_redshifts")
F_EUC17 = os.path.join(REPO, "closure_2026_11_13", "EUC17_mask_aperture_mass_reread")
spec = importlib.util.spec_from_file_location("euc1", os.path.join(F_EUC1, "euc1.py"))
E = importlib.util.module_from_spec(spec); spec.loader.exec_module(E)

MUT = (os.environ.get("EUC22_MUTATE", "") or "").strip()
FOOT = dict(E.FOOT)
if MUT == "newton": FOOT = {k: 1e-30 for k in FOOT}
IMF0, IMF_BR = 0.24, {"IMF1": 0.20, "IMF2": 0.25}
H1 = 2.0 * math.log10(70.0 / 67.74)
K1 = -math.log10(0.90)
MATCH_ARCSEC = 0.5
G_HOLDS, G_FAILS = 0.15, 0.25
COMMITTED = {"R1": ("NO VERDICT", "NO VERDICT"), "R3": ("NO VERDICT", "NO VERDICT")}
EUC17A2 = {"R1": ("CEILING HOLDS", "CEILING HOLDS"), "R3": ("NO VERDICT", "NO VERDICT")}
OUT = []
def P(s=""): print(s); OUT.append(s)
def fl(v):
    try: return float(v)
    except Exception: return float("nan")
def word_gate(st):
    if st["N"] < 10: return "NOT EVALUABLE"
    if st["b_med_hi"] <= G_HOLDS: return "LENS GATE HOLDS"
    if st["b_med_lo"] >= G_FAILS: return "LENS GATE FAILS"
    return "NO VERDICT"
def med_ci(x, seed=E.SEED, nb=2000):
    x = np.asarray(x, float); rng = np.random.default_rng(seed)
    m = np.median(x[rng.integers(0, len(x), (nb, len(x)))], axis=1)
    return dict(N=int(len(x)), med=float(np.median(x)), p16=float(np.percentile(x, 16)), p84=float(np.percentile(x, 84)),
                lo=float(np.percentile(m, 2.5)), hi=float(np.percentile(m, 97.5)))
def fmo(d): return "N=%4d  median %+.3f [%+.3f, %+.3f]  16-84 %+.3f to %+.3f" % (d["N"], d["med"], d["lo"], d["hi"], d["p16"], d["p84"])


def read_raw(raw, key):
    out = {}
    for fn in sorted(glob.glob(os.path.join(raw, key + "_*.csv"))):
        for r in csv.DictReader(open(fn, newline="")):
            out[int(r["object_id"])] = r
    return out


def b_rows(sample, lm, zs, laws=("S",), z=None):
    eng, zz, RE, Re, n, _ = E.build(sample, lm=lm, z=z)
    return {(law, k): E.run_b(eng, zz, RE, zs, a0, law) for law in laws for k, a0 in FOOT.items()}, (eng, zz, RE, Re, n)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", required=True); ap.add_argument("--raw-dir", required=True)
    a = ap.parse_args()
    tag = "euc22" + ("_MUTATE_" + MUT if MUT else "")
    RES = dict(lane="EUC22", mutate=MUT, footings=FOOT, imf_shift=IMF0)
    P("EUC22 (PHZ TOTAL-LIGHT MASSES ON ECLIPSE LENSES)%s" % ("   *** MUTATE = %s ***" % MUT if MUT else ""))
    rows, _ = E.load(a.data_dir)
    Pm, _ = E.select(rows, {"A"})
    key = {r["unique_identifier"]: r for r in csv.DictReader(open(os.path.join(a.data_dir, "eclipse_dr1_catalogue_key_v20261103.csv"), newline=""))}
    obj = {r["Unique_Identifier"]: r for r in csv.DictReader(open(os.path.join(a.data_dir, "ECLIPSE_object_catalogue.csv"), newline=""))}
    phz, mer = read_raw(a.raw_dir, "phz"), read_raw(a.raw_dir, "mer")
    P("P = %d lenses; PHZ rows fetched %d, MER rows %d" % (len(Pm), len(phz), len(mer)))
    checks = {}

    # ---------------------------------------------------------------- K0
    ref1 = json.load(open(os.path.join(F_EUC1, "euc1_results.json")))
    if not MUT:
        bP, _ = b_rows(Pm, None, E.ZS_INF)
        dk0 = max(abs(float(np.mean(bP[("S", k)] > E.B_STAR)) - ref1["primary"]["S_" + k]["f25"]) for k in FOOT)
        checks["K0"] = dict(maxdiff=dk0, ok=dk0 < 1e-9)
        P("K0 ECLIPSE mass reproduces EUC1 R1 f25: max diff %.2e -> %s" % (dk0, "PASS" if dk0 < 1e-9 else "FAIL"))

    # ---------------------------------------------------------------- match and cuts
    cnt = dict(P=len(Pm), no_mer_id=0, not_in_phz=0, not_in_mer=0, sep_gt=0, ppflag=0, detq=0, spur=0, badmass=0)
    seps, Q = [], []
    for r in Pm:
        mid = obj[r["id"]]["MER_object_id"].strip()
        if not mid: cnt["no_mer_id"] += 1; continue
        mid = int(mid)
        if mid not in phz: cnt["not_in_phz"] += 1; continue
        if mid not in mer: cnt["not_in_mer"] += 1; continue
        p, m, k = phz[mid], mer[mid], key[r["id"]]
        ra0, de0 = fl(k["ra"]), fl(k["dec"])
        dra = (fl(m["right_ascension"]) - ra0) * math.cos(math.radians(de0)); dde = fl(m["declination"]) - de0
        sep = 3600.0 * math.hypot(dra, dde); seps.append(sep)
        if not sep <= MATCH_ARCSEC: cnt["sep_gt"] += 1; continue
        if fl(p["phys_param_flags"]) != 0: cnt["ppflag"] += 1; continue
        if not fl(m["det_quality_flag"]) < 4: cnt["detq"] += 1; continue
        if fl(m["spurious_flag"]) != 0: cnt["spur"] += 1; continue
        lmc = fl(p["phz_pp_median_stellarmass"])
        if not (lmc > 0): cnt["badmass"] += 1; continue
        Q.append(dict(r, lm_chab=lmc, z_phz=fl(p["phz_pp_median_redshift"]), ratio=fl(k["eclipse_vis_ratio_ls_l"]),
                      bprob=fl(m["blended_prob"]), sep=sep))
    with_id = len(Pm) - cnt["no_mer_id"]
    k2 = (with_id - cnt["not_in_phz"]) / with_id
    checks["K2"] = dict(frac_in_phz=k2, median_sep_arcsec=float(np.median(seps)), complete=k2 >= 0.9)
    P("match: %s; Q = %d" % (cnt, len(Q)))
    P("K2 P lenses with MER id found in PHZ: %.3f (%s); median MER-ECLIPSE separation %.3f arcsec" % (k2, "complete" if k2 >= 0.9 else "INCOMPLETE", np.median(seps)))
    RES["match"] = dict(cnt, Q=len(Q))

    z_e = np.array([q["z"] for q in Q]); z_p = np.array([q["z_phz"] for q in Q])
    lm_e = np.array([q["lm"] for q in Q]); lm_c = np.array([q["lm_chab"] for q in Q])
    dz = 2.0 * np.log10(E.EUCLID.DL(z_e) / E.EUCLID.DL(z_p))
    def lm_phz(imf=IMF0, zres=True, extra=0.0): return lm_c + imf + (dz if zres else 0.0) + extra
    m17 = {r["unique_identifier"]: fl(r["log10_f"]) for r in csv.DictReader(open(os.path.join(F_EUC17, "euc17_per_lens.csv"))) if r["row"] == "P"}
    logf = np.array([m17.get(q["id"], float("nan")) for q in Q])
    tE = np.array([q["tE"] for q in Q])

    # ---------------------------------------------------------------- R1
    P("\n[R1] EUC1 ceiling on Q, source at infinity (law S word; law B reported)")
    bQ, (eng, zz, RE, Re, n) = b_rows(Q, lm_phz(), E.ZS_INF, laws=("S", "B"))
    R1 = {}
    for (law, k), b in bQ.items():
        st = E.stats(b); st["word"] = E.word(st); R1["%s_%s" % (law, k)] = st
        P("  law %s %-9s %s  -> %s" % (law, k, E.fmt(st), st["word"]))
    bE, _ = b_rows(Q, lm_e, E.ZS_INF)
    k1 = max(float(np.max(np.abs(bQ[("S", k)] - (bE[("S", k)] + lm_e - lm_phz())))) for k in FOOT)
    checks["K1"] = dict(maxdiff=k1, ok=k1 < 1e-6)
    P("K1 shift identity on Q: max %.2e -> %s" % (k1, "PASS" if k1 < 1e-6 else "FAIL"))
    for k in FOOT:
        st = E.stats(bE[("S", k)]); P("  same Q with ECLIPSE mass, %s: %s -> %s" % (k, E.fmt(st), E.word(st)))
        ok = np.isfinite(logf); st = E.stats(bE[("S", k)][ok] + logf[ok])
        P("  same Q with EUC17 mask-corrected mass, %s: %s -> %s" % (k, E.fmt(st), E.word(st)))
    RES["R1"] = R1

    # ---------------------------------------------------------------- R3
    src = [r for r in csv.DictReader(open(os.path.join(F_EUC16, "euc16_sources.csv")))
           if r["in_P"] == "True" and r["class_TB"] == "SECURE" and r["b_S_canonical"].strip()]
    zsd = {r["unique_identifier"]: fl(r["z_s"]) for r in src}
    iF = [i for i, q in enumerate(Q) if q["id"] in zsd]
    QF = [Q[i] for i in iF]; zsF = np.array([zsd[q["id"]] for q in QF])
    P("\n[R3] EUC1-F: %d certified lenses, %d in Q" % (len(src), len(QF)))
    R3 = {}
    def r3(lm_arr, label, idx=iF, quiet=False):
        smp = [Q[i] for i in idx]; z_s = np.array([zsd[q["id"]] for q in smp])
        bb, _ = b_rows(smp, lm_arr[idx], z_s)
        res = {}
        for k in FOOT:
            st = E.stats(bb[("S", k)]); st["word"] = word_gate(st); res[k] = st
            if not quiet: P("  %-28s %-9s %s -> %s" % (label, k, E.fmt(st), st["word"]))
        return res, bb
    R3, bF = r3(lm_phz(), "PHZ (primary)")
    r3(lm_e, "ECLIPSE mass, same lenses")
    okF = np.isfinite(logf[iF])
    for k in FOOT:
        bF_e, _ = b_rows(QF, lm_e[iF], zsF)
        st = E.stats((bF_e[("S", k)] + logf[iF])[okF]); P("  %-28s %-9s %s -> %s" % ("EUC17 mask-corrected", k, E.fmt(st), word_gate(st)))
    RES["R3"] = R3

    # ---------------------------------------------------------------- brackets
    P("\n[brackets] R1 f25 / R3 b_med, law S, canonical | alt, with words")
    tert = np.nanpercentile(np.where(np.array([q["ratio"] for q in Q]) > -90, [q["ratio"] for q in Q], np.nan), [100 / 3, 200 / 3])
    ratio = np.array([q["ratio"] for q in Q]); bprob = np.array([q["bprob"] for q in Q])
    allidx = np.arange(len(Q))
    BR = {"BL1": (allidx[~(ratio >= tert[1])], lm_phz()),
          "BL3": (allidx[np.abs(z_p - z_e) <= 0.10 * (1 + z_e)], lm_phz()),
          "IMF1": (allidx, lm_phz(imf=IMF_BR["IMF1"])), "IMF2": (allidx, lm_phz(imf=IMF_BR["IMF2"])),
          "H1": (allidx, lm_phz(extra=H1)), "Z0": (allidx, lm_phz(zres=False)), "K1": (allidx, lm_phz(extra=K1))}
    if np.isfinite(bprob).any(): BR["BL2"] = (allidx[bprob <= 0.5], lm_phz())
    else: P("  BL2 not run: blended_prob all null")
    fragile = {"R1": [], "R3": []}; RES["brackets"] = {}
    for name, (idx, lmv) in BR.items():
        bb, _ = b_rows([Q[i] for i in idx], lmv[idx], E.ZS_INF)
        s1 = {k: E.stats(bb[("S", k)]) for k in FOOT}
        for k in FOOT: s1[k]["word"] = E.word(s1[k])
        idxF = [i for i in idx if i in set(iF)]
        s3, _ = r3(lmv, name, idx=idxF, quiet=True)
        for k in FOOT:
            if s1[k]["word"] != R1["S_" + k]["word"]: fragile["R1"].append("%s %s" % (name, k))
            if s3[k]["word"] != R3[k]["word"]: fragile["R3"].append("%s %s" % (name, k))
        P("  %-5s N=%4d R1 %.3f [%.3f, %.3f] %s | %.3f [%.3f, %.3f] %s ;  R3 N=%2d %+.3f [%+.3f, %+.3f] %s | %+.3f [%+.3f, %+.3f] %s" % (
            name, len(idx), *[x for k in FOOT for x in (s1[k]["f25"], s1[k]["f25_lo"], s1[k]["f25_hi"], s1[k]["word"])],
            len(idxF), *[x for k in FOOT for x in (s3[k]["b_med"], s3[k]["b_med_lo"], s3[k]["b_med_hi"], s3[k]["word"])]))
        RES["brackets"][name] = dict(R1=s1, R3=s3)
    RES["fragile"] = fragile

    # ---------------------------------------------------------------- offsets and blending
    P("\n[offsets] dex")
    d1 = lm_phz() - lm_e; d0 = lm_c - lm_e; ok = np.isfinite(logf); d2 = (lm_phz() - (lm_e - logf))[ok]
    OFF = dict(chabrier_minus_ecl=med_ci(d0), d1_phz_salp_minus_ecl=med_ci(d1), d2_phz_salp_minus_maskcorr=med_ci(d2),
               zphz_minus_zecl=med_ci(z_p - z_e))
    for k, v in OFF.items(): P("  %-28s %s" % (k, fmo(v)))
    for lo, hi in ((0, 1.0), (1.0, 1.3), (1.3, 1.7), (1.7, 99)):
        s = (tE >= lo) & (tE < hi)
        a1, a2 = med_ci(d1[s]), med_ci((lm_phz() - (lm_e - logf))[s & ok])
        OFF["thetaE_%.1f_%.1f" % (lo, hi)] = dict(d1=a1, d2=a2)
        P("  theta_E %.1f-%.1f: d1 %s | d2 %s" % (lo, hi, fmo(a1), fmo(a2)))
    RES["offsets"] = OFF
    P("\n[blending] terciles of eclipse_vis_ratio_ls_l: cuts %.3f, %.3f" % tuple(tert))
    good = ratio > -90
    top = np.where(good & (ratio >= tert[1]))[0]; bot = np.where(good & (ratio < tert[0]))[0]
    rng = np.random.default_rng(E.SEED)
    diffs = [np.median(d1[rng.choice(top, len(top))]) - np.median(d1[rng.choice(bot, len(bot))]) for _ in range(2000)]
    BLD = dict(N_top=len(top), N_bot=len(bot), diff=float(np.median(d1[top]) - np.median(d1[bot])),
               lo=float(np.percentile(diffs, 2.5)), hi=float(np.percentile(diffs, 97.5)),
               ratio_top_med=float(np.median(ratio[top])), ratio_bot_med=float(np.median(ratio[bot])))
    X = np.c_[lm_e, z_e]; sd = X[bot].std(0)
    nn = bot[np.argmin((((X[top][:, None, :] - X[bot][None, :, :]) / sd) ** 2).sum(-1), axis=1)]
    pdiff = d1[top] - d1[nn]
    md = [np.median(pdiff[rng.integers(0, len(pdiff), len(pdiff))]) for _ in range(2000)]
    BLD.update(matched=float(np.median(pdiff)), matched_lo=float(np.percentile(md, 2.5)), matched_hi=float(np.percentile(md, 97.5)),
               dz_top=float(np.median((z_p - z_e)[top])), dz_bot=float(np.median((z_p - z_e)[bot])))
    P("  top (median ratio %.3f, N %d) minus bottom (median ratio %.3f, N %d): d1 diff %+.3f [%+.3f, %+.3f]" % (
        BLD["ratio_top_med"], len(top), BLD["ratio_bot_med"], len(bot), BLD["diff"], BLD["lo"], BLD["hi"]))
    P("  matched in (log M_ECL, z_ECL): %+.3f [%+.3f, %+.3f];  median z_PHZ - z_ECL top %+.3f, bottom %+.3f" % (
        BLD["matched"], BLD["matched_lo"], BLD["matched_hi"], BLD["dz_top"], BLD["dz_bot"]))
    RES["blending"] = BLD

    # ---------------------------------------------------------------- power vs Newton
    P("\n[power vs Newton] at R_E, source at infinity, PHZ mass")
    M = 10.0 ** lm_phz() * E.MSUN
    gN = E.G * M * E.M3D_frac(RE, Re, n) / RE ** 2
    Mmin = math.pi * RE ** 2 * E.EUCLID.sigcr(zz, E.ZS_INF)
    greq = E.G * Mmin / RE ** 2
    PW = {}
    for k, a0 in E.FOOT.items():
        PW[k] = dict(gN_over_a0=float(np.median(gN / a0)), greq_over_a0=float(np.median(greq / a0)),
                     cold_pull_max_frac=float(np.median(a0 / greq)))
        P("  %s: median g_N(R_E)/a0 = %.1f, median G M_min/R_E^2 / a0 = %.1f, saturated cold pull <= a0 = %.3f of required"
          % (k, PW[k]["gN_over_a0"], PW[k]["greq_over_a0"], PW[k]["cold_pull_max_frac"]))
    bN, _ = b_rows(Q, lm_phz(), E.ZS_INF) if MUT else (None, None)
    RES["power"] = PW

    # ---------------------------------------------------------------- verdict
    words = {row: tuple((R1["S_" + k]["word"] if row == "R1" else R3[k]["word"]) for k in FOOT) for row in ("R1", "R3")}
    P("\n[VERDICT] law S, canonical / alt")
    for row in ("R1", "R3"):
        lab = "FRAGILE (%s)" % ", ".join(fragile[row]) if fragile[row] else "ROBUST"
        P("  %s: %s / %s   %s; vs committed %s; vs EUC17-A2 %s" % (row, words[row][0], words[row][1], lab,
          "UNCHANGED" if words[row] == COMMITTED[row] else "CHANGED", "UNCHANGED" if words[row] == EUC17A2[row] else "CHANGED"))
    RES["words"] = words; RES["checks"] = checks
    allok = all(v.get("ok", True) for v in checks.values())
    P("checks all pass: %s" % allok)
    ex = 0 if allok else 2
    if MUT == "newton":
        ref = json.load(open(os.path.join(HERE, "euc22_results.json")))
        rise = all(R1["S_" + k]["f25"] > ref["R1"]["S_" + k]["f25"] for k in FOOT)
        P("[MUTATE newton] R1 f25 rises on both footings: %s" % rise); ex = 1 if rise else 0
    json.dump(RES, open(os.path.join(HERE, tag + "_results.json"), "w"), indent=1, default=str)
    open(os.path.join(HERE, tag + ".out"), "w").write("\n".join(OUT) + "\n")
    if not MUT:
        with open(os.path.join(HERE, "euc22_per_lens.csv"), "w") as f:
            f.write("unique_identifier,z_ecl,z_phz,log_M_ecl_salp,log_M_phz_chab,log_M_phz_salp,log10_f_mask,vis_ratio_ls_l,b_S_canonical,b_S_alt\n")
            lp = lm_phz()
            for i, q in enumerate(Q):
                f.write("%s,%.3f,%.3f,%.3f,%.3f,%.3f,%.5f,%.4f,%.4f,%.4f\n" % (q["id"], z_e[i], z_p[i], lm_e[i], lm_c[i], lp[i], logf[i],
                        ratio[i], bQ[("S", "canonical")][i], bQ[("S", "alt")][i]))
    sys.exit(ex)


if __name__ == "__main__":
    main()
