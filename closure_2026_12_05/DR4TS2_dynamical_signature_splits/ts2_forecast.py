#!/usr/bin/env python3
"""DR4TS2 forecast (criteria FROZEN_CRITERIA.md, b49e8c18df, sections 4-6). Mock skies only: no data vtilde is read.
Per graded statistic and family: mean, SD, SEM per sample and combined (U / V weights fixed here from the N family's
scatter and the reference noise); the separation of every boost reading from the companion reading C (HI, LO printed);
the known answers KA1-KA3; the S5 lever arm and the sample size that would give power.
  caffeinate -i nice -n 17 python3 -I -B ts2_forecast.py
POST HOC, information only. Registered Gaia DR4 wide-binary label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os, signal, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ts2_lib as X  # noqa: E402
sys.path.pop(0)
lines = []
ALLK = X.GRADED + X.INFO


def P(s=""):
    print(s, flush=True); lines.append(s)


def main():
    signal.signal(signal.SIGTERM, X.on_sigterm)
    t0 = time.time()
    P("DR4TS2 forecast (mock skies only; no data vtilde). " + X.HDR)
    P(f"free disk {X.guard('forecast'):.1f} GB")
    smp, GL, Q = X.load_samples()
    del smp, GL
    per = {}        # per[t][fam] = list of stats dicts
    objs, sref, lever = {}, {}, {}
    for t in X.TAGS:
        Qt = Q[t]
        VR, ER, NR = X.load_family(t, "REF")
        CR = X.cos_psi(ER, NR, Qt["pa"][None, :])
        objs[t] = X.build_objs(Qt, VR, CR)
        per[t] = {}
        for f in X.ORDER:
            if f == "REF":
                continue
            VT, DE, DN = X.load_family(t, f)
            CP = X.cos_psi(DE, DN, Qt["pa"][None, :])
            per[t][f] = [X.stats_all(objs[t], VT[k], CP[k]) for k in range(VT.shape[0])]
            if f == "N":
                sref[t] = X.ref_noise(Qt, VR, CR, VT[0], CP[0])
        # S5 lever arm (non-velocity): halves of the wide pool at the median R
        w = Qt["wide"]
        lab = X.labels(Qt, "S5")
        g = X.gext_at(Qt["l"], Qt["b"], Qt["d"], X.GSUN) / X.GSUN
        labz = X.labels(Qt, "S3")
        lever[t] = dict(R0_over_R_inner=float(np.mean(X.R0_PC / Qt["R"][lab == 1])), R0_over_R_outer=float(np.mean(X.R0_PC / Qt["R"][lab == 0])),
                        gext_inner=float(np.mean(g[lab == 1])), gext_outer=float(np.mean(g[lab == 0])),
                        gext_lowZ=float(np.mean(g[labz == 0])), gext_highZ=float(np.mean(g[labz == 1])),
                        n_wide=int(w.sum()), R_median=float(np.median(Qt["R"][w])), absZ_median=float(np.median(Qt["absZ"][w])))
        P(f"[{t}] S5 lever arm: mean R0/R inner {lever[t]['R0_over_R_inner']:.4f}, outer {lever[t]['R0_over_R_outer']:.4f}; "
          f"mean g_ext/g_sun inner {lever[t]['gext_inner']:.4f}, outer {lever[t]['gext_outer']:.4f} "
          f"(low |Z| {lever[t]['gext_lowZ']:.4f}, high |Z| {lever[t]['gext_highZ']:.4f})")
    # sigma_fore and weights
    sfore, wts = {}, {}
    for k in ALLK:
        sfore[k] = {}
        for t in X.TAGS:
            sdN = float(np.std([s[k] for s in per[t]["N"]], ddof=1))
            sfore[k][t] = math.sqrt(sdN ** 2 + sref[t][k] ** 2)
        iv = {t: 1 / sfore[k][t] ** 2 for t in X.TAGS}
        wts[k] = {t: iv[t] / sum(iv.values()) for t in X.TAGS}
        sfore[k]["comb"] = math.sqrt(sum((wts[k][t] * sfore[k][t]) ** 2 for t in X.TAGS))
    # family summaries
    fam = {}
    for f in X.ORDER:
        if f == "REF":
            continue
        fam[f] = {}
        nk = len(per["U"][f])
        for k in ALLK:
            d = {}
            for t in X.TAGS:
                v = np.array([s[k] for s in per[t][f]])
                d[t] = dict(mean=float(v.mean()), sd=float(v.std(ddof=1)), sem=float(v.std(ddof=1) / math.sqrt(len(v))))
            vc = np.array([wts[k]["U"] * per["U"][f][i][k] + wts[k]["V"] * per["V"][f][i][k] for i in range(nk)])
            d["comb"] = dict(mean=float(vc.mean()), sd=float(vc.std(ddof=1)), sem=float(vc.std(ddof=1) / math.sqrt(nk)),
                             half1=float(vc[: nk // 2].mean()), half2=float(vc[nk // 2:].mean()),
                             sem_half=float(math.hypot(vc[: nk // 2].std(ddof=1) / math.sqrt(nk // 2), vc[nk // 2:].std(ddof=1) / math.sqrt(nk - nk // 2))))
            fam[f][k] = d
    # known answers
    ka = {}
    ka1 = {}
    for k in X.GRADED:
        c = fam["N"][k]["comb"]
        ok = abs(c["mean"] - X.NULL[k]) <= 2.5 * c["sem"]
        ka1[k] = dict(mean=c["mean"], sem=c["sem"], null=X.NULL[k], pass_=bool(ok))
    ka["KA1"] = ka1
    k10 = fam["K10"]
    ka2 = dict(dmed=k10["dmed"]["comb"]["mean"], E_over_sqrt2=k10["E"]["comb"]["mean"] / math.sqrt(2), K=k10["K"]["comb"]["mean"],
               A4=k10["A4"]["comb"]["mean"], A4_sem=k10["A4"]["comb"]["sem"],
               T=[(kk, k10[kk]["comb"]["mean"], k10[kk]["comb"]["sem"]) for kk in ("T1", "T3", "T5")])
    ka2_pass = {"dmed": abs(ka2["dmed"] - 0.10) < 0.01, "E": abs(ka2["E_over_sqrt2"] - 1.10) < 0.025, "K": abs(ka2["K"]) < 0.03,
                "A4": abs(ka2["A4"]) <= 2.5 * ka2["A4_sem"] and abs(ka2["A4"]) < 0.02}
    for kk, m, se in ka2["T"]:
        ka2_pass[kk] = abs(m) <= 2.5 * se
    ka2["pass"] = {k: bool(v) for k, v in ka2_pass.items()}
    ka["KA2"] = ka2
    ka3 = {}
    for f in ("BLc", "BLa"):
        e = fam[f]["E"]["comb"]
        agree = abs(e["half1"] - e["half2"]) <= 2.5 * e["sem_half"]
        sign = np.sign(e["mean"] - fam["N"]["E"]["comb"]["mean"]) == np.sign(fam[f]["dmed"]["comb"]["mean"] - fam["N"]["dmed"]["comb"]["mean"])
        ka3[f] = dict(half1=e["half1"], half2=e["half2"], sem_half=e["sem_half"], agree=bool(agree), sign=bool(sign),
                      E_shift=e["mean"] - fam["N"]["E"]["comb"]["mean"], dmed_shift=fam[f]["dmed"]["comb"]["mean"] - fam["N"]["dmed"]["comb"]["mean"])
    ka["KA3"] = ka3
    # gating per test
    gate = {}
    for k in X.GRADED:
        ok = ka1[k]["pass_"]
        kk = {"T1": "T1", "T3": "T3", "T5": "T5", "E": "E", "K": "K", "A4": "A4"}[k]
        ok = ok and ka2["pass"][kk]
        if k == "E":
            ok = ok and ka2["pass"]["dmed"] and all(ka3[f]["agree"] and ka3[f]["sign"] for f in ka3)
        gate[k] = bool(ok)
    # separations
    sep = {}
    for k in X.GRADED:
        sep[k] = {}
        for B in X.READINGS[k] + ((X.READ_POS_ALT) if k in ("T3", "T5") else ()):
            row = {}
            for Cn in ("C", "HI", "LO"):
                row[Cn] = abs(fam[B][k]["comb"]["mean"] - fam[Cn][k]["comb"]["mean"]) / sfore[k]["comb"]
            row["power"] = bool(row["C"] >= 2.0)
            sep[k][B] = row
    # S5 / S3 sample size for power
    need = {}
    for k in ("T5", "T3"):
        need[k] = {}
        ntot = sum(lever[t]["n_wide"] for t in X.TAGS)
        for B in X.READINGS[k] + X.READ_POS_ALT:
            dmu = abs(fam[B][k]["comb"]["mean"] - fam["C"][k]["comb"]["mean"])
            s = sfore[k]["comb"]
            n2, n3 = ntot * (2 * s / dmu) ** 2, ntot * (3 * s / dmu) ** 2
            need[k][B] = dict(dmu=dmu, n_now=ntot, n_2sigma=n2, n_3sigma=n3, dmax_pc_2sigma_crude=500 * (n2 / ntot) ** (1 / 3),
                              dmax_pc_3sigma_crude=500 * (n3 / ntot) ** (1 / 3))
    # print
    P("")
    P("sigma_fore per sample (N skies' SD with the reference noise) and the fixed U / V weights:")
    for k in ALLK:
        P(f"  {k:8s} sigma U {sfore[k]['U']:.4f}  V {sfore[k]['V']:.4f}  comb {sfore[k]['comb']:.4f}   w_U {wts[k]['U']:.3f}  w_V {wts[k]['V']:.3f}")
    P("")
    P("family means (combined; U, V), SEM of the combined mean:")
    for k in ALLK:
        P(f"  [{k}]")
        for f in X.ORDER:
            if f == "REF":
                continue
            d = fam[f][k]
            P(f"    {f:5s} {d['comb']['mean']:+.4f} +- {d['comb']['sem']:.4f} (SD {d['comb']['sd']:.4f})   U {d['U']['mean']:+.4f}  V {d['V']['mean']:+.4f}")
    P("")
    P("KNOWN ANSWERS")
    for k in X.GRADED:
        P(f"  KA1 {k}: N mean {ka1[k]['mean']:+.4f} +- {ka1[k]['sem']:.4f} vs null {ka1[k]['null']:.4f}: {'PASS' if ka1[k]['pass_'] else 'FAIL'}")
    P(f"  KA2 (factor 1.10): dmed {ka2['dmed']:+.4f}; E/sqrt2 {ka2['E_over_sqrt2']:.4f}; K {ka2['K']:+.4f}; A4 {ka2['A4']:+.4f} +- {ka2['A4_sem']:.4f}; "
      + "; ".join(f"{kk} {m:+.4f} +- {se:.4f}" for kk, m, se in ka2["T"]) + f"; pass {ka2['pass']}")
    for f, r in ka3.items():
        P(f"  KA3 {f}: E halves {r['half1']:.4f} / {r['half2']:.4f} (SEM {r['sem_half']:.4f}) agree {r['agree']}; E shift {r['E_shift']:+.4f}, "
          f"median shift {r['dmed_shift']:+.4f}, same sign {r['sign']}")
    P(f"  gate per test: {gate}")
    P("")
    P("FORECAST SEPARATIONS |mu_B - mu_C| / sigma_fore (combined); power iff >= 2 against C:")
    for k in X.GRADED:
        for B, r in sep[k].items():
            tag = "" if B in X.READINGS[k] else "  (information: field at the Sun 2.078e-10)"
            P(f"  {k:3s} {B:5s} vs C {r['C']:6.2f}  HI {r['HI']:6.2f}  LO {r['LO']:6.2f}  -> {'POWER' if r['power'] else 'NO POWER'}{tag}")
    P("")
    P("SAMPLE SIZE FOR POWER (S5 and S3; wide pairs, U + V; crude volume at the present density, ignoring completeness):")
    for k in ("T5", "T3"):
        for B, r in need[k].items():
            P(f"  {k} {B:5s} |dmu| {r['dmu']:.4f}: 2 sigma at {r['n_2sigma']:.3g} pairs (d_max ~ {r['dmax_pc_2sigma_crude']:.0f} pc), "
              f"3 sigma at {r['n_3sigma']:.3g} (~ {r['dmax_pc_3sigma_crude']:.0f} pc); now {r['n_now']}")
    out = dict(header=X.HDR, sfore=sfore, weights=wts, sref=sref, fam=fam, ka=ka, gate=gate, sep=sep, need=need, lever=lever,
               nsky={f: X.FAMS[f][3] for f in X.ORDER})
    json.dump(out, open(os.path.join(X.HERE, "ts2_forecast.json"), "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    P(f"wall {time.time() - t0:.0f} s. " + X.HDR)
    open(os.path.join(X.HERE, "ts2_forecast.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
