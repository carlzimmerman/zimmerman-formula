#!/usr/bin/env python3
"""DR4TD1 data run (criteria FROZEN_CRITERIA.md, 4efa3a75d1).  One run, after td1_twins.py's and td1_second.py's outputs are
committed.  Q1 (model against data, words), Q2 (residual tables by slice), Q3 (calibrated zero-distance limits, words).
POST HOC, information only.  The data statistics do not depend on the footing; templates are per footing, never pooled.
  caffeinate -i nice -n 17 python3 -I -B td1_run.py
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import td1_lib as D  # noqa: E402
sys.path.pop(0)
L = D.L
lines = []
POPS = ["C", "HI", "LO", "F_lo", "F_hi", "P_lo", "P_hi", "Q_lo", "Q_hi", "E_lo", "E_hi", "NV", "NR", "DF"]


def P(s=""):
    print(s, flush=True); lines.append(s)


def main():
    t0 = time.time()
    P("DR4TD1 data run (POST HOC, information only). " + D.HDR)
    TW = json.load(open(os.path.join(D.HERE, "td1_twins.json")))
    SP = json.load(open(os.path.join(D.HERE, "td1_second.json")))
    S = L.setup(P)
    ccells, close = D.close_cells(S)
    GR = D.Groups(S, ccells)
    X = D.slice_x(S, close)
    vt = {t: S["R0"][t]["o"]["vt"] for t in D.TAGS}

    def bkeys(pool, g):
        if pool == "wide":
            if g == "allU":
                return ("U", "P0")
            if g == "allV":
                return ("V", "P0")
            return (GR.g[(pool, g)]["t"], "Q5n", "slc9", g)
        t = GR.g[(pool, g)]["t"] if not isinstance(g, str) else g[-1]
        return (t, "TD1data", pool, g)

    ev = D.evaluate(GR, vt, "data", True, bkeys)
    # K4: DR4FA2's printed nine wide levels and D_UV reproduced
    fa2 = json.load(open(os.path.join(L.HERE, "fa2_results.json")))
    l9 = np.array([x[0] for x in fa2["Q5"]["levels9"]])
    dk = float(np.max(np.abs(l9 - ev["lev"]["wide"]))); dd = abs(fa2["Q1"]["D1"] - ev["DUV"][0])
    k4 = dk < 1e-4 and dd < 1e-4
    P(f"K4 DR4FA2's nine wide levels (max diff {dk:.1e}) and D_UV (diff {dd:.1e}) reproduced: {'PASS' if k4 else 'FAIL'}")
    if not k4:
        raise SystemExit("K4 failed")
    Dd, sd = ev["DUV"][0], ev["DUV"][1]
    P(f"Data D_UV {Dd:+.4f} +- {sd:.4f} ({ev['DUV'][2]} cells); the data statistics do not depend on the footing.")
    lim_d = D.all_limits(ev, X)

    # ---------------- model values for every population (data weights)
    MOD = {}
    for f in POPS:
        vts = D.load_family(f)
        if f == "C":
            vts = [vts[k] for k in D.CAL["C"]]
        lev, duv = D.model_values(GR, ev, vts)
        R = len(vts)
        fits = [D.all_limits(dict(lev={p: lev[p][i] for p in D.STATS}, sig=ev["sig"]), X) for i in range(R)]
        MOD[f] = dict(R=R, duv=(float(np.mean(duv)), float(np.std(duv, ddof=1) / math.sqrt(R))),
                      lev={p: (np.nanmean(lev[p], 0), np.nanstd(lev[p], 0, ddof=1) / math.sqrt(R)) for p in D.STATS},
                      B={p: (float(np.mean([x[p]["B"][0] for x in fits])), float(np.std([x[p]["B"][0] for x in fits], ddof=1) / math.sqrt(R)))
                         for p in D.STATS},
                      lim={p: {form: (float(np.mean([x[p][form][0] for x in fits])), float(np.std([x[p][form][0] for x in fits], ddof=1) / math.sqrt(R)))
                               for form in D.FORMS} for p in D.STATS})

    # ---------------- second path gate
    D1n = TW["DUV_nweighted_main"]; D2n = SP["DUV_nweighted"]
    sp_ok = abs(D2n - D1n) <= 0.010 + 0.25 * abs(D1n)
    gq1 = TW["TWN"]["passed"] and TW["TWC"]["passed"] and TW["TWQ"]["passed"] and sp_ok
    gq3 = TW["TWN"]["passed"] and TW["TWC"]["passed"]
    P(f"Gates: TW-N {TW['TWN']['passed']}, TW-C {TW['TWC']['passed']}, TW-Q1t {TW['TWQ']['passed']}, second path "
      f"{'PASS' if sp_ok else 'FAIL'} (n-weighted central D_UV main {D1n:+.4f}, second {D2n:+.4f} +- {SP['DUV_sem']:.4f}; "
      f"tolerance {0.010 + 0.25 * abs(D1n):.4f}); TW-T " + ", ".join(f"{k} {v['passed']}" for k, v in TW["TWT"].items()))

    # ================= Q1
    P("\nQ1: D_UV, data against the companion model (data cells and weights; model = mean over its skies +- SEM)")
    Q1 = {}
    for f in POPS:
        Dm, sem = MOD[f]["duv"]
        w, fr, sfr = D.q1_word(Dd, sd, Dm, sem)
        if f in ("C", "HI", "LO") and not gq1:
            w = "NO WORD (a gating twin or the second path failed); the rule alone gives " + w
        Q1[f] = dict(Dm=Dm, sem=sem, f=fr, sf=sfr, word=w, z=(Dd - Dm) / math.hypot(sd, sem))
        tag = "" if f in ("C", "HI", "LO") else " (information)"
        P(f"  {f:5s}: model D_UV {Dm:+.4f} +- {sem:.4f}; data - model {Dd - Dm:+.4f} (z {Q1[f]['z']:+.2f}); f = {fr:.2f} +- {sfr:.2f}; {w}{tag}")
    Bd, sBd = lim_d["wide"]["B"]
    P(f"  slope B (L1, wide level per 100 pc): data {Bd:+.4f} +- {sBd:.4f}")
    Q1B = {}
    for f in POPS:
        Bm, sBm = MOD[f]["B"]["wide"]
        w, fr, sfr = D.q1_word(Bd, sBd, Bm, sBm)
        Q1B[f] = dict(Bm=Bm, sem=sBm, f=fr, word=w)
        P(f"    {f:5s}: model B {Bm:+.4f} +- {sBm:.4f}; f = {fr:.2f}; rule on the slope (information): {w}")
    P("  which distance dependence dominates (central minus ablation; information):")
    for f in ("NV", "NR", "DF"):
        P(f"    {f}: D_UV {MOD[f]['duv'][0]:+.4f} (change {MOD[f]['duv'][0] - MOD['C']['duv'][0]:+.4f}); slope B {MOD[f]['B']['wide'][0]:+.4f} "
          f"(change {MOD[f]['B']['wide'][0] - MOD['C']['B']['wide'][0]:+.4f})")

    # ================= Q1 slices and Q2 residuals
    P("\nQ1 / Q2: by slice (level = data; model C / HI / LO; residual data - model with z)")
    Q2 = {}
    for p in D.STATS:
        P(f"  pool: {p}")
        Q2[p] = {}
        for f in ("C", "HI", "LO"):
            m, se = MOD[f]["lev"][p]
            r = ev["lev"][p] - m
            s = np.hypot(ev["sig"][p], se)
            w = 1 / s ** 2
            ov = (float(np.nansum(w * r) / np.nansum(w)), float(1 / math.sqrt(np.nansum(w))))
            Q2[p][f] = dict(model=m.tolist(), model_sem=se.tolist(), resid=r.tolist(), sig=s.tolist(), overall=ov)
        for j in range(9):
            P(f"    {str(D.SLICES9[j]):10s} data {ev['lev'][p][j]:+.4f} +- {ev['sig'][p][j]:.4f} | " + " | ".join(
                f"{f} {Q2[p][f]['model'][j]:+.4f} resid {Q2[p][f]['resid'][j]:+.4f} (z {Q2[p][f]['resid'][j] / Q2[p][f]['sig'][j]:+.2f})"
                for f in ("C", "HI", "LO")))
        P("    overall (weighted over slices): " + " | ".join(f"{f} {Q2[p][f]['overall'][0]:+.4f} +- {Q2[p][f]['overall'][1]:.4f}"
                                                          for f in ("C", "HI", "LO")))
    Q2["DUV"] = {f: dict(resid=Dd - MOD[f]["duv"][0], sig=math.hypot(sd, MOD[f]["duv"][1])) for f in ("C", "HI", "LO")}
    P("  D_UV residual: " + " | ".join(f"{f} {Q2['DUV'][f]['resid']:+.4f} +- {Q2['DUV'][f]['sig']:.4f}" for f in ("C", "HI", "LO")))

    # ================= Q3
    P("\nQ3: zero-distance limits (data) against calibrated limits; sigma_eff = max(data sigma, SD over 32 C skies)")
    CAL, SDC = TW["CAL"], TW["SDC"]
    Q3 = {}
    for p in D.STATS:
        Q3[p] = {}
        for form in D.FORMS:
            l, s = lim_d[p][form]
            se = max(s, SDC[p][form])
            row = dict(l=l, s=s, sig_eff=se, mu={f: (CAL[f][p][form]["mu"], CAL[f][p][form]["sem"]) for f in CAL}, words={})
            for tf in ("TP6c", "TP6a", "BLc", "BLa"):
                w, z = D.q3_word(l, se, CAL["C"][p][form]["mu"], CAL["C"][p][form]["sem"], CAL[tf][p][form]["mu"], CAL[tf][p][form]["sem"])
                tw = TW["TWT"][tf]
                own = tw["per_form"][f"{p}_{form}"]
                if not gq3:
                    w = "NO WORD (TW-N or TW-C failed); the rule alone gives " + w
                elif tw["passed"] is False:
                    w = "NO WORD (TW-T failed); the rule alone gives " + w
                elif own["passed"] is False:
                    w = w + " [own-form twin failed]"
                row["words"][tf] = dict(word=w, **z)
            row["zN"] = (l - CAL["N"][p][form]["mu"]) / math.hypot(se, CAL["N"][p][form]["sem"])
            row["zC"] = (l - CAL["C"][p][form]["mu"]) / math.hypot(se, CAL["C"][p][form]["sem"])
            Q3[p][form] = row
            P(f"  {p:5s} {form:2s}: data {l:+.4f} +- {s:.4f} (sigma_eff {se:.4f}); mu_N {CAL['N'][p][form]['mu']:+.4f} (z {row['zN']:+.2f}), "
              f"mu_C {CAL['C'][p][form]['mu']:+.4f} (z {row['zC']:+.2f})")
            for tf in ("TP6c", "TP6a", "BLc", "BLa"):
                r = row["words"][tf]
                P(f"      {tf}: mu_T+C {CAL[tf][p][form]['mu']:+.4f}; sep {r['sep']:+.2f}, z_T {r['zT']:+.2f}, z_C {r['zC']:+.2f} -> {r['word']}")
    P("  model (central) limits with the data's sigmas, information: " + "; ".join(
        f"{p} L1 {MOD['C']['lim'][p]['L1'][0]:+.4f}, L2 {MOD['C']['lim'][p]['L2'][0]:+.4f}" for p in D.STATS))

    P("\nWORDS (data statistics the same on both footings):")
    P(f"  Q1 (central, headline): {Q1['C']['word']}")
    P(f"  Q1 HI corner: {Q1['HI']['word']}; LO corner: {Q1['LO']['word']}")
    for tf in ("TP6c", "TP6a", "BLc", "BLa"):
        P(f"  Q3 {tf} (wide level, L1): {Q3['wide']['L1']['words'][tf]['word']}; L2: {Q3['wide']['L2']['words'][tf]['word']}")
    P(f"wall {time.time() - t0:.0f} s. No registered label changes. " + D.HDR)
    RES = dict(criteria="4efa3a75d1", K4=dict(max_level_diff=dk, duv_diff=dd), data=dict(DUV=ev["DUV"], lev={p: ev["lev"][p] for p in D.STATS},
               sig={p: ev["sig"][p] for p in D.STATS}, limits=lim_d), second_path=dict(main=D1n, second=D2n, passed=sp_ok),
               gates=dict(q1=gq1, q3=gq3), MOD=MOD, Q1=Q1, Q1B=Q1B, Q2=Q2, Q3=Q3)
    json.dump(RES, open(os.path.join(D.HERE, "td1_results.json"), "w"), indent=1, default=D.jdump)
    open(os.path.join(D.HERE, "td1_results.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
