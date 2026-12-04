#!/usr/bin/env python3
"""DR4TD2 calibration, power, twins and the second path's tolerance (criteria FROZEN_CRITERIA.md, 263c937920, section 7).
Mock skies only: the data's vtilde enters no number here (only the catalogues' non-velocity columns, the 64 reference
skies, DR4TD1's saved skies and td2_skies.py's new skies).
  caffeinate -i nice -n 17 python3 -I -B td2_twins.py
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import td2_lib as Z  # noqa: E402
from td2_second import Second  # noqa: E402
sys.path.pop(0)
L = Z.L
lines = []
FORMS = ("L1", "L2", "D")


def P(s=""):
    print(s, flush=True); lines.append(s)


def frac(xs):
    return float(np.mean(xs)) if len(xs) else float("nan")


def main():
    t0 = time.time()
    P("DR4TD2 calibration, power and twins (mock skies only). " + Z.HDR)
    ctx = Z.build(P)
    runs = ctx["runs"]
    OUT = dict(criteria="263c937920")
    # ---------------- structure (non-velocity)
    P("\nMatched ranges (pair counts only; common cells >= 20 pairs in every slice, >= 4 cells, >= 15 % kept):")
    OUT["runs"] = {}
    for key, r in runs.items():
        ks = Z.kstr(key)
        if r is None:
            P(f"  {ks}: no valid run"); OUT["runs"][ks] = None
            continue
        sl = [Z.SLICES9[j] for j in r["js"]]
        P(f"  {ks}: {sl[0][0]}-{sl[-1][1]} pc, {len(r['cells'])} common cells; kept per slice "
          + ", ".join(f"{a}-{b}: {k}/{n} ({f * 100:.0f} %)" for (a, b), k, n, f in zip(sl, r["kept"], r["npool"], r["frac"]))
          + "; fainter-star median mass of kept pairs " + ", ".join(f"{m:.2f}" for m in ctx["cache"][key]["mf"]))
        for j, why in r["reasons"].items():
            P(f"      cannot include {Z.SLICES9[j]}: {why}")
        OUT["runs"][ks] = dict(js=r["js"], cells=r["cells"].tolist(), p=r["p"].tolist(), kept=r["kept"].tolist(),
                               npool=r["npool"].tolist(), frac=r["frac"].tolist(), x=ctx["cache"][key]["x"].tolist(),
                               mf=ctx["cache"][key]["mf"].tolist(), reasons={str(k): v for k, v in r["reasons"].items()})
    sec = Second(ctx["smp"])
    P(f"  second path's own matched range: slices {sec.js}, {len(sec.cells)} cells (main path: {runs[('P', 'main')]['js']}, "
      f"{len(runs[('P', 'main')]['cells'])} cells)")

    # ---------------- load and analyse every family
    fams = ["N", "C", "HI", "LO", "HIt", "LOt"] + [f"{tp}_{p}" for tp in Z.TEMPLATES for p in Z.POPS]
    EV, SK = {}, {}
    for f in fams:
        ks = list(range(Z.NSKY_NEW[f])) if f in Z.NEWFAM else list(range({"N": 26, "C": 42, "HI": 16, "LO": 16}.get(f, 26)))
        vts, sks = Z.load_fam(f, ks)
        EV[f] = [Z.evaluate(ctx, vts[i], f"{f}{k}") for i, k in enumerate(ks)]
        if f == "N":
            NV, SK["N"] = vts, sks
        if f == "C":
            CV = vts
        P(f"  analysed {f}: {len(ks)} skies ({time.time() - t0:.0f} s)")

    # ---------------- Newton calibration SDs (N k 0-15)
    cal = Z.cal_ks("N")
    sd = {}
    keys_all = list(EV["N"][0]["fit"].keys())
    for key in keys_all:
        ks = Z.kstr(key)
        sd[ks] = {}
        for stat in ("B", "L1", "L2", "D", "S", "C4"):
            vals = [EV["N"][k]["fit"][key].get(stat, (np.nan,))[0] for k in cal]
            sd[ks][stat] = float(np.nanstd(vals, ddof=1)) if np.isfinite(vals).sum() > 2 else float("nan")
        sd[ks]["med_sig_L1"] = float(np.median([EV["N"][k]["fit"][key].get("L1", (0, np.nan))[1] for k in cal]))
    sd["q4"] = dict(bins=[float(np.std([EV["N"][k]["q4"]["bins"][i][0] for k in cal], ddof=1)) for i in range(6)],
                    low=float(np.std([EV["N"][k]["q4"]["low"][0] for k in cal], ddof=1)),
                    high=float(np.std([EV["N"][k]["q4"]["high"][0] for k in cal], ddof=1)),
                    LH=float(np.std([EV["N"][k]["q4"]["LH"][0] for k in cal], ddof=1)),
                    DUV=float(np.std([EV["N"][k]["q4"]["DUV"][0] for k in cal], ddof=1)))
    P("\nNewton calibration (N k 0-15): SD of B per 100 pc / own sigma_B median: " + "; ".join(
        f"{Z.kstr(k)} {sd[Z.kstr(k)]['B']:.4f} / {np.median([EV['N'][i]['fit'][k]['B'][1] for i in cal]):.4f}" for k in keys_all))
    P(f"  SD of S (P main) {sd['P_main']['S']:.4f}, own median {np.median([EV['N'][i]['fit'][('P', 'main')]['S'][1] for i in cal]):.4f}; "
      f"Q4 SDs bins {np.round(sd['q4']['bins'], 4).tolist()}, low {sd['q4']['low']:.4f}, high {sd['q4']['high']:.4f}, "
      f"LH {sd['q4']['LH']:.4f}, DUV {sd['q4']['DUV']:.4f}")
    # empirical covariance of the primary matched levels
    Lv = np.array([EV["N"][k]["prof"][("P", "main")]["l"] for k in cal])
    cov = np.cov(Lv.T); cor = cov / np.sqrt(np.outer(np.diag(cov), np.diag(cov)))
    offd = cor[~np.eye(len(cor), dtype=bool)]
    P(f"  primary matched levels over 16 Newton skies: SD per slice {np.round(np.sqrt(np.diag(cov)), 4).tolist()}, own sigma "
      f"(median) {np.round(np.median([EV['N'][k]['prof'][('P', 'main')]['s'] for k in cal], 0), 4).tolist()}; off-diagonal "
      f"correlations mean {offd.mean():+.2f}, range [{offd.min():+.2f}, {offd.max():+.2f}]")
    OUT["sd"] = sd
    OUT["cov_P_main"] = dict(cov=cov.tolist(), cor=cor.tolist())

    # ---------------- plants on the Newton twins (N k 16-25)
    tw = Z.twin_ks("N")
    plants = ["none", "trend", "trendW", "low", "tp6c", "tp6a", "boost", "step", "stepfull", "mix"]
    PE = {}
    for pk in plants:
        PE[pk] = []
        for k in tw:
            if pk == "none":
                PE[pk].append(Z.evaluate(ctx, NV[k], f"N{k}", own=True)); continue
            if pk in ("tp6c", "tp6a"):
                v = Z.plant(ctx, NV[k], "tp6", SK["N"][k], "canonical" if pk == "tp6c" else "alt")
            else:
                v = Z.plant(ctx, NV[k], pk)
            PE[pk].append(Z.evaluate(ctx, v, f"N{k}{pk}", own=(pk in ("mix", "none", "trend"))))
        P(f"  plant {pk}: 10 twins analysed ({time.time() - t0:.0f} s)")
    bref = {}
    for key in keys_all:
        ks = Z.kstr(key)
        src = "trendW" if key[0] == "rise" else "trend"
        bref[ks] = float(np.mean([e["fit"][key]["B"][0] for e in PE[src]]))
    C0 = dict(sd=sd, bref=bref)
    RD = {pk: [Z.readings(e, C0, ctx) for e in PE[pk]] for pk in plants}
    pow_ = {}
    for key in keys_all:
        ks = Z.kstr(key)
        lab = RD["trend"][0][ks]["raw"] if ks in RD["trend"][0] else None
        pos = {"RISES", "CLOSE POOL CLIMBS", "THE RISE CLIMBS"}
        src = "trendW" if key[0] == "rise" else "trend"
        if ks in RD[src][0]:
            pow_[ks] = frac([r[ks]["raw"] in pos for r in RD[src]])
    pow_["step"] = frac([r["step"]["seen"] for r in RD["step"]])
    pow_["stepfull"] = frac([r["step"]["seen"] for r in RD["stepfull"]])
    pow_["q4_same"] = frac([r["q4"]["word"] == "SAME AT EVERY ACCELERATION" for r in RD["trend"]])
    pow_["q4_low"] = frac([r["q4"]["word"] == "ONLY AT LOW ACCELERATION" for r in RD["low"]])
    P("\nB_ref (mean slope on trend twins, per 100 pc): " + "; ".join(f"{k} {v:+.4f}" for k, v in bref.items()))
    P("Power: " + "; ".join(f"{k} {v:.1f}" for k, v in pow_.items()))

    # ---------------- twin table and gates
    P("\nTwin readings (fraction of 10): RISES/CLIMBS (raw), IS FLAT/DOES NOT CLIMB (raw), step seen, Q4 words")
    TT = {}
    for pk in plants:
        r = RD[pk]
        row = {}
        for ks in ("P_main", "P_near", "A_main", "M_main", "C3_main", "rise_C3"):
            if ks not in r[0]:
                continue
            row[ks] = dict(pos=frac([x[ks]["raw"] in ("RISES", "CLOSE POOL CLIMBS", "THE RISE CLIMBS") for x in r]),
                           flat=frac([x[ks]["raw"] in ("IS FLAT", "CLOSE POOL DOES NOT CLIMB", "THE RISE DOES NOT CLIMB") for x in r]),
                           B=float(np.mean([x[ks]["B"] for x in r])))
        row["step"] = dict(seen=frac([x["step"]["seen"] for x in r]), S=float(np.mean([x["step"]["S"] for x in r])))
        row["q4"] = {w: frac([x["q4"]["word"] == w for x in r]) for w in ("SAME AT EVERY ACCELERATION", "ONLY AT LOW ACCELERATION")}
        row["q4_bins"] = np.mean([[b[0] for b in e["q4"]["bins"]] for e in PE[pk]], 0).tolist()
        row["DUV"] = float(np.mean([e["q4"]["DUV"][0] for e in PE[pk]]))
        if pk in ("mix", "none", "trend"):
            row["own_B"] = float(np.mean([e["own"]["B"][0] for e in PE[pk]]))
            row["own_rises"] = frac([e["own"]["B"][0] / max(e["own"]["B"][1], 1e-9) >= 2 for e in PE[pk]])
        TT[pk] = row
        P(f"  {pk:8s} " + "; ".join(f"{k} pos {v['pos']:.1f} flat {v['flat']:.1f} B {v['B']:+.4f}" for k, v in row.items()
                                     if isinstance(v, dict) and "pos" in v)
          + f"; step seen {row['step']['seen']:.1f} (mean S {row['step']['S']:+.4f}); Q4 SAME {row['q4']['SAME AT EVERY ACCELERATION']:.1f} "
          f"ONLY LOW {row['q4']['ONLY AT LOW ACCELERATION']:.1f}; D_UV {row['DUV']:+.4f}; D_i " + " ".join(f"{x:+.3f}" for x in row["q4_bins"])
          + (f"; own-mix B {row['own_B']:+.4f} (own-mix rises in {row['own_rises']:.1f})" if "own_B" in row else ""))
    OUT["twins"] = TT
    g = {}
    g["Q1_TN"] = TT["none"]["P_main"]["pos"] <= 0.1
    g["Q1_TB"] = all(1 - TT[p]["P_main"]["pos"] >= 0.9 for p in ("tp6c", "tp6a", "boost"))
    g["Q1_TMIX"] = 1 - TT["mix"]["P_main"]["pos"] >= 0.9
    g["Q1"] = g["Q1_TN"] and g["Q1_TB"] and g["Q1_TMIX"]
    g["Q3"] = all(TT[p]["step"]["seen"] <= 0.1 for p in ("none", "trend", "tp6c", "tp6a", "boost", "mix"))
    g["Q4"] = (TT["none"]["q4"]["SAME AT EVERY ACCELERATION"] + TT["none"]["q4"]["ONLY AT LOW ACCELERATION"] <= 0.1
               and TT["trend"]["q4"]["ONLY AT LOW ACCELERATION"] <= 0.1 and TT["low"]["q4"]["SAME AT EVERY ACCELERATION"] <= 0.1)
    g["Q5"] = (TT["none"].get("C3_main", {}).get("pos", 1) <= 0.1 and TT["none"].get("rise_C3", {}).get("pos", 1) <= 0.1
               and 1 - TT["mix"].get("C3_main", {}).get("pos", 1) >= 0.9 and 1 - TT["mix"].get("rise_C3", {}).get("pos", 1) >= 0.9)
    P("Gates: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in g.items()))

    # ---------------- Q2 calibration (P main and P near), separability, population twins
    CAL = {}
    for key in (("P", "main"), ("P", "near")):
        ks = Z.kstr(key)
        CAL[ks] = {}
        for f in ["N", "C", "HI", "LO"] + [f"{tp}_{p}" for tp in Z.TEMPLATES for p in Z.POPS]:
            ck = Z.cal_ks(f)
            CAL[ks][f] = {}
            for form in FORMS:
                x = np.array([EV[f][k]["fit"][key][form][0] for k in ck])
                s = np.array([EV[f][k]["fit"][key][form][1] for k in ck])
                CAL[ks][f][form] = dict(mu=float(x.mean()), sem=float(x.std(ddof=1) / math.sqrt(len(x))), sd=float(x.std(ddof=1)),
                                        med_sig=float(np.median(s)), R=len(x))
    TWS = {"N": [EV["N"][k] for k in Z.twin_ks("N")], "C": [EV["C"][k] for k in Z.twin_ks("C")], "HI": EV["HIt"], "LO": EV["LOt"]}
    G2 = {}
    P("\nQ2 calibration (matched profile, P main and near): mu +- SEM of the limit; sep = (mu_T+P - mu_P) / max(median own sigma, SD_P)")
    for ks in CAL:
        key = tuple(ks.split("_"))
        G2[ks] = {}
        for form in FORMS:
            P(f"  {ks} {form}: " + "; ".join(f"{f} {CAL[ks][f][form]['mu']:+.4f}+-{CAL[ks][f][form]['sem']:.4f}" for f in ("N", "C", "HI", "LO")))
            for tp in Z.TEMPLATES:
                row = {}
                for p in Z.POPS:
                    cP, cT = CAL[ks][p][form], CAL[ks][f"{tp}_{p}"][form]
                    se_pow = max(cP["med_sig"], cP["sd"])
                    sep = (cT["mu"] - cP["mu"]) / se_pow
                    # population twins: not AT; template twins: AT (where separable)
                    def wd(e):
                        l, s = e["fit"][key][form]
                        return Z.q3_word(l, max(s, cP["sd"]), cP["mu"], cP["sem"], cT["mu"], cT["sem"])[0]
                    notAT = frac([wd(e) != "AT THE ZERO-DISTANCE LIMIT" for e in TWS[p]])
                    tws = [EV[f"{tp}_{p}"][k] for k in Z.twin_ks(f"{tp}_{p}")]
                    AT = frac([wd(e) == "AT THE ZERO-DISTANCE LIMIT" for e in tws])
                    below = frac([wd(e) == "BELOW IT" for e in tws])
                    sepok = abs(sep) >= 3
                    gate = (not sepok) or (AT >= 0.6 and notAT >= (0.9 if p == "N" else 0.8))
                    row[p] = dict(shift=cT["mu"] - cP["mu"], sep=sep, separable=sepok, P_AT=AT, notAT_pop=notAT, P_BELOW=below, gate=gate)
                G2[ks][f"{tp}_{form}"] = row
                P(f"      {tp}: " + "; ".join(f"{p} shift {r['shift']:+.4f} sep {r['sep']:+.2f} AT {r['P_AT']:.1f} popnotAT {r['notAT_pop']:.1f} "
                                             f"{'gate ok' if r['gate'] else 'GATE FAIL'}" for p, r in row.items()))
        # TW-N (b)
    within = []
    for e in TWS["N"]:
        l, s = e["fit"][("P", "main")]["L1"]
        c = CAL["P_main"]["N"]["L1"]
        within.append(abs(l - c["mu"]) / math.hypot(max(s, c["sd"]), c["sem"]) < 2)
    g["Q2_TNb"] = frac(within) >= 0.8
    P(f"  TW-N (b): Newton twins' matched L1 limit within 2 sigma_eff of mu_N in {frac(within):.1f} -> {'PASS' if g['Q2_TNb'] else 'FAIL'}")
    OUT["CAL"], OUT["G2"] = CAL, G2

    # ---------------- companions-only readings (information) and the model's matched profiles
    P("\nCompanions only (twin skies; information): Q1 B, step S, Q4 words, close B; model matched profiles (calibration means)")
    COMP = {}
    for p, evs in (("C", TWS["C"]), ("HI", TWS["HI"]), ("LO", TWS["LO"])):
        rr = [Z.readings(e, C0, ctx) for e in evs]
        COMP[p] = dict(P_main_B=float(np.mean([r["P_main"]["B"] for r in rr])), rises=frac([r["P_main"]["raw"] == "RISES" for r in rr]),
                       S=float(np.mean([r["step"]["S"] for r in rr])), seen=frac([r["step"]["seen"] for r in rr]),
                       close_B=float(np.mean([r["C3_main"]["B"] for r in rr])) if "C3_main" in rr[0] else None,
                       q4=[r["q4"]["word"] for r in rr],
                       q4_bins=np.mean([[b[0] for b in e["q4"]["bins"]] for e in evs], 0).tolist())
        P(f"  {p}: matched B {COMP[p]['P_main_B']:+.4f} (RISES in {COMP[p]['rises']:.1f}); S {COMP[p]['S']:+.4f} (seen {COMP[p]['seen']:.1f}); "
          f"close B {COMP[p]['close_B']}; D_i " + " ".join(f"{x:+.3f}" for x in COMP[p]["q4_bins"]))
    MODP = {}
    for f in ("N", "C", "HI", "LO"):
        ck = Z.cal_ks(f)
        MODP[f] = {Z.kstr(k): np.mean([EV[f][i]["prof"][k]["l"] for i in ck], 0).tolist() for k in (("P", "main"), ("P", "near"), ("C3", "main"))
                   if k in EV[f][0]["prof"]}
        P(f"  {f} matched levels P main " + " ".join(f"{x:+.3f}" for x in MODP[f]["P_main"]))
    OUT["companions"] = COMP
    OUT["model_profiles"] = MODP

    # ---------------- second path tolerance (N k 0-15 and C k 0-31)
    dif = {"B": [], "L1": [], "S": []}
    for vt in [NV[k] for k in cal] + [CV[k] for k in Z.cal_ks("C")]:
        e1 = Z.evaluate(ctx, vt, "sp")
        e2 = sec.evaluate(vt)
        f1 = e1["fit"][("P", "main")]
        dif["B"].append(e2["B"] - f1["B"][0])
        dif["L1"].append(e2["L1"] - f1["L1"][0])
        dif["S"].append(e2["S"] - f1["S"][0])
    tol = {k: float(abs(np.mean(v)) + 3 * np.std(v, ddof=1)) for k, v in dif.items()}
    P(f"\nSecond path on 48 calibration skies (path 2 - path 1): " + "; ".join(
        f"{k} mean {np.mean(v):+.5f} SD {np.std(v, ddof=1):.5f} -> tolerance {tol[k]:.5f}" for k, v in dif.items()))
    OUT["second"] = dict(tol=tol, mean={k: float(np.mean(v)) for k, v in dif.items()}, sd={k: float(np.std(v, ddof=1)) for k, v in dif.items()},
                         js_second=sec.js, ncell_second=len(sec.cells), js_main=runs[("P", "main")]["js"])
    OUT.update(bref=bref, pow=pow_, gates=g)
    # reachability
    P(f"Reachability on Newton twins: IS FLAT {TT['none']['P_main']['flat']:.1f}; NO STEP (|S| < 2 sigma_eff) "
      f"{1 - TT['none']['step']['seen']:.1f}; CLOSE DOES NOT CLIMB {TT['none'].get('C3_main', {}).get('flat', float('nan')):.1f}")
    P(f"wall {time.time() - t0:.0f} s. " + Z.HDR)
    json.dump(OUT, open(os.path.join(Z.HERE, "td2_twins.json"), "w"), indent=1, default=Z.jdump)
    open(os.path.join(Z.HERE, "td2_twins.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
