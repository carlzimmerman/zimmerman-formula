#!/usr/bin/env python3
"""DR4TD1 calibration, power and twins (criteria FROZEN_CRITERIA.md, 4efa3a75d1, sections 5 and 6).  Mock skies only: the
data's vtilde enters no number here (only the catalogues' non-velocity columns, the reference skies and td1_skies.py's skies).
Also prints the main path's n-weighted central D_UV (for the second path) and the per-slice companion diagnostics.
  caffeinate -i nice -n 17 python3 -I -B td1_twins.py
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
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


def P(s=""):
    print(s, flush=True); lines.append(s)


def main():
    t0 = time.time()
    P("DR4TD1 calibration, power and twins (mock skies only). " + D.HDR)
    S = L.setup(P)
    ccells, close = D.close_cells(S)
    GR = D.Groups(S, ccells)
    X = D.slice_x(S, close)
    P(f"  slice distances (median of the data pairs), wide: {np.round(X['wide'], 1).tolist()}; close: {np.round(X['close'], 1).tolist()}")
    P(f"  close pools: U {close['U'].sum():,d}, V {close['V'].sum():,d} pairs")
    fams = ("C", "N", "TP6c", "TP6a", "BLc", "BLa")
    VTS = {f: D.load_family(f) for f in fams}
    dist = {t: S["R0"][t]["q"]["d"] for t in D.TAGS}

    # ---------------- every calibration and twin sky analysed as data
    EV, LIM = {}, {}
    for f in fams:
        EV[f], LIM[f] = [], []
        for k in range(D.NSKY[f]):
            ev = D.evaluate(GR, VTS[f][k], f"{f}{k}")
            EV[f].append(ev); LIM[f].append(D.all_limits(ev, X))
        P(f"  analysed {f}: {D.NSKY[f]} skies ({time.time() - t0:.0f} s)")

    def arr(f, ks, p, form, i=0):
        return np.array([LIM[f][k][p][form][i] for k in ks])

    CAL = {}
    for f in fams:
        CAL[f] = {}
        for p in D.STATS:
            CAL[f][p] = {}
            for form in D.FORMS + ("B",):
                x = arr(f, D.CAL[f], p, form)
                CAL[f][p][form] = dict(mu=float(x.mean()), sem=float(x.std(ddof=1) / math.sqrt(len(x))), sd=float(x.std(ddof=1)),
                                       med_sig=float(np.median(arr(f, D.CAL[f], p, form, 1))))
    # also slice levels and D_UV means per family (calibration skies), information
    LEVC = {f: {p: np.mean([EV[f][k]["lev"][p] for k in D.CAL[f]], 0).tolist() for p in D.STATS} for f in fams}
    DUVC = {f: (float(np.mean([EV[f][k]["DUV"][0] for k in D.CAL[f]])), float(np.std([EV[f][k]["DUV"][0] for k in D.CAL[f]], ddof=1))) for f in fams}
    SDC = {p: {form: CAL["C"][p][form]["sd"] for form in D.FORMS} for p in D.STATS}

    P("\nCalibrated limits (mean over calibration skies +- SEM; SD; median own sigma):")
    for p in D.STATS:
        for form in D.FORMS:
            P(f"  {p:5s} {form:2s}: " + "; ".join(f"{f} {CAL[f][p][form]['mu']:+.4f}+-{CAL[f][p][form]['sem']:.4f} (SD {CAL[f][p][form]['sd']:.4f}, "
                                                    f"sig {CAL[f][p][form]['med_sig']:.4f})" for f in fams))
    P("  slice levels per family (calibration-sky means; wide pool): ")
    for f in fams:
        P(f"    {f:5s} wide " + " ".join(f"{v:+.3f}" for v in LEVC[f]["wide"]) + " | close " + " ".join(f"{v:+.3f}" for v in LEVC[f]["close"])
          + f" | D_UV {DUVC[f][0]:+.4f} (SD {DUVC[f][1]:.4f})")

    def word_for(f, k, p, form, tf):
        l, s = LIM[f][k][p][form]
        se = max(s, SDC[p][form])
        c, cT = CAL["C"][p][form], CAL[tf][p][form]
        return D.q3_word(l, se, c["mu"], c["sem"], cT["mu"], cT["sem"])

    # ---------------- power for every template, footing, statistic and form
    POW = {}
    P("\nPower (sep in sigma_eff; P_AT on the 26 T + C skies; P_FA on the 42 C skies / 26 N skies; P_BELOW of T + C):")
    for tf in ("TP6c", "TP6a", "BLc", "BLa"):
        POW[tf] = {}
        for p in D.STATS:
            POW[tf][p] = {}
            for form in D.FORMS:
                se = max(CAL["C"][p][form]["med_sig"], SDC[p][form])
                sep = (CAL[tf][p][form]["mu"] - CAL["C"][p][form]["mu"]) / se
                wT = [word_for(tf, k, p, form, tf)[0] for k in range(D.NSKY[tf])]
                wC = [word_for("C", k, p, form, tf)[0] for k in range(D.NSKY["C"])]
                wN = [word_for("N", k, p, form, tf)[0] for k in range(D.NSKY["N"])]
                at = "AT THE ZERO-DISTANCE LIMIT"
                POW[tf][p][form] = dict(sep=sep, sigma_eff=se, shift=CAL[tf][p][form]["mu"] - CAL["C"][p][form]["mu"],
                                        P_AT=sum(w == at for w in wT) / len(wT), P_BELOW=sum(w == "BELOW IT" for w in wT) / len(wT),
                                        P_FA_C=sum(w == at for w in wC) / len(wC), P_FA_N=sum(w == at for w in wN) / len(wN),
                                        P_NS=sum(w.startswith("NOT SEPARABLE") for w in wT) / len(wT))
                q = POW[tf][p][form]
                P(f"  {tf:4s} {p:5s} {form:2s}: shift {q['shift']:+.4f}, sigma_eff {se:.4f}, sep {sep:+.2f}; P_AT {q['P_AT']:.2f}, "
                  f"P_BELOW {q['P_BELOW']:.2f}, P_FA C {q['P_FA_C']:.2f} / N {q['P_FA_N']:.2f}; NOT SEPARABLE share {q['P_NS']:.2f}")

    # ---------------- Q3 twins
    at = "AT THE ZERO-DISTANCE LIMIT"
    TWR = {}
    sepok = {tf: abs(POW[tf]["wide"]["L1"]["sep"]) >= 3 for tf in ("TP6c", "TP6a", "BLc", "BLa")}

    def within2(f, k, ref, p="wide", form="L1"):
        l, s = LIM[f][k][p][form]
        se = max(s, SDC[p][form])
        return abs(l - CAL[ref][p][form]["mu"]) / math.hypot(se, CAL[ref][p][form]["sem"]) < 2

    nb = sum(within2("N", k, "N") for k in D.TWIN["N"])
    nfa_N = {tf: sum(word_for("N", k, "wide", "L1", tf)[0] != at for k in D.TWIN["N"]) for tf in sepok if sepok[tf]}
    nc = sum(within2("C", k, "C") for k in D.TWIN["C"])
    nfa_C = {tf: sum(word_for("C", k, "wide", "L1", tf)[0] != at for k in D.TWIN["C"]) for tf in sepok if sepok[tf]}
    tw_t = {}
    for tf in ("TP6c", "TP6a", "BLc", "BLa"):
        nat = sum(word_for(tf, k, "wide", "L1", tf)[0] == at for k in D.TWIN[tf])
        tw_t[tf] = dict(separable=sepok[tf], n_at=nat, passed=(nat >= 6) if sepok[tf] else None,
                        words=[word_for(tf, k, "wide", "L1", tf)[0] for k in D.TWIN[tf]])
        # per statistic and form (information; flags a word whose own-form twin fails)
        tw_t[tf]["per_form"] = {}
        for p in D.STATS:
            for form in D.FORMS:
                sp = abs(POW[tf][p][form]["sep"]) >= 3
                na = sum(word_for(tf, k, p, form, tf)[0] == at for k in D.TWIN[tf])
                tw_t[tf]["per_form"][f"{p}_{form}"] = dict(separable=sp, n_at=na, passed=(na >= 6) if sp else None)

    # ---------------- Q1 twins (model = C skies 0-31 with each pseudo-data sky's own weights)
    vC = [VTS["C"][k] for k in D.CAL["C"]]

    def q1_read(ev):
        lev, duv = D.model_values(GR, ev, vC)
        Dm, sem = float(np.mean(duv)), float(np.std(duv, ddof=1) / math.sqrt(len(duv)))
        w, f, sf = D.q1_word(ev["DUV"][0], ev["DUV"][1], Dm, sem)
        return dict(D=ev["DUV"][0], sig=ev["DUV"][1], Dm=Dm, sem=sem, word=w)

    q1N = [q1_read(EV["N"][k]) for k in D.TWIN["N"]]
    q1C = [q1_read(EV["C"][k]) for k in D.TWIN["C"]]
    q1T = []
    for k in D.TWIN["C"]:
        vt = {t: VTS["C"][k][t] * (1 + D.TREND_K * dist[t]) for t in D.TAGS}
        q1T.append(q1_read(D.evaluate(GR, vt, f"Q1t{k}")))
    a_N = sum(x["word"] == "NO CLIMB TO PREDICT" for x in q1N)
    a_C = sum(x["word"] in ("THE COMPANION MODEL PREDICTS THE CLIMB", "NO CLIMB TO PREDICT") for x in q1C)
    a_T = sum(x["word"] != "THE COMPANION MODEL PREDICTS THE CLIMB" for x in q1T)
    TWN = dict(a=a_N, b=nb, c=nfa_N, passed=bool(a_N >= 9 and nb >= 8 and all(v >= 9 for v in nfa_N.values())))
    TWC = dict(a=a_C, b=nc, c=nfa_C, passed=bool(a_C >= 8 and nc >= 8 and all(v >= 8 for v in nfa_C.values())))
    TWQ = dict(n=a_T, passed=bool(a_T >= 8))
    P("\nTwins:")
    P(f"  TW-N: (a) NO CLIMB TO PREDICT {a_N}/10 (need >= 9); (b) wide L1 limit within 2 sigma of mu_N {nb}/10 (need >= 8); "
      f"(c) not AT for separable templates {nfa_N} (need >= 9 each): {'PASS' if TWN['passed'] else 'FAIL'}")
    for x in q1N:
        P(f"      N twin: D_UV {x['D']:+.4f} +- {x['sig']:.4f}; model {x['Dm']:+.4f} +- {x['sem']:.4f}; {x['word']}")
    P(f"  TW-C: (a) PREDICTS / NO CLIMB {a_C}/10 (need >= 8); (b) within 2 sigma of mu_C {nc}/10 (need >= 8); (c) not AT {nfa_C} "
      f"(need >= 8 each): {'PASS' if TWC['passed'] else 'FAIL'}")
    for x in q1C:
        P(f"      C twin: D_UV {x['D']:+.4f} +- {x['sig']:.4f}; model {x['Dm']:+.4f} +- {x['sem']:.4f}; {x['word']}")
    P(f"  TW-Q1t (C twins x (1 + {D.TREND_K} d)): not PREDICTS {a_T}/10 (need >= 8): {'PASS' if TWQ['passed'] else 'FAIL'}")
    for x in q1T:
        P(f"      trend twin: D_UV {x['D']:+.4f} +- {x['sig']:.4f}; model {x['Dm']:+.4f}; {x['word']}")
    for tf, r in tw_t.items():
        P(f"  TW-T {tf}: separable (wide L1) {r['separable']}; AT {r['n_at']}/10 (need >= 6 if separable): "
          f"{'PASS' if r['passed'] else ('not gating' if r['passed'] is None else 'FAIL')}; words {r['words']}")

    # ---------------- main path's n-weighted central D_UV (for the second path)
    gU, gV = GR.g[("wide", "allU")], GR.g[("wide", "allV")]
    DU = np.nanmean([GR.dvec(("wide", "allU"), v["U"]) for v in vC], 0)
    DV = np.nanmean([GR.dvec(("wide", "allV"), v["V"]) for v in vC], 0)
    nU, nV = gU["npair"], gV["npair"]
    ok = (nU >= 20) & (nV >= 20) & np.isfinite(DU) & np.isfinite(DV)
    w = np.where(ok, 1 / (1 / np.maximum(nU, 1) + 1 / np.maximum(nV, 1)), 0.0)
    duv_n = float(np.sum(w[ok] * (DV[ok] - DU[ok])) / w.sum())
    P(f"\nMain path's central D_UV with n-based weights (for the second path): {duv_n:+.4f} ({int(ok.sum())} cells)")

    # ---------------- diagnostics per slice (central, calibration skies; wide pool)
    DG = {t: np.load(os.path.join(D.WORK, f"sky_{t}_C.npz")) for t in D.TAGS}
    P("\nCompanion diagnostics per slice (central population, 32 skies; wide / close pool pairs):")
    P("  slice | pairs with companion (w / c) | stars | first-draw fail cut7 / cut8 / cut13 (w) | resolved share | median v_add km/s")
    DIAG = []
    for j, (t, msk) in S["slc9"].items():
        row = {}
        for pool, pm in (("wide", S["wide"][t]), ("close", close[t])):
            m = msk & pm
            z = DG[t]
            ks = D.CAL["C"]
            has = z["has"][ks][:, m]
            row[pool] = dict(pair=float(has.mean()), star=float(z["nstar"][ks][:, m].mean() / 2),
                             f7=float(z["f7_0"][ks][:, m].mean()), f8=float(z["f8_0"][ks][:, m].mean()), f13=float(z["f13_0"][ks][:, m].mean()),
                             first_has=float(z["has_0"][ks][:, m].mean()),
                             res=float(z["res"][ks][:, m][has].mean()) if has.any() else np.nan,
                             vadd=float(np.median(z["vadd"][ks][:, m][has])) if has.any() else np.nan)
        DIAG.append(row)
        a, b = row["wide"], row["close"]
        P(f"  {D.SLICES9[j]} | {a['pair']:.3f} / {b['pair']:.3f} (first draw {a['first_has']:.3f}) | {a['star']:.3f} | {a['f7']:.3f} / "
          f"{a['f8']:.3f} / {a['f13']:.3f} | {a['res']:.3f} | {a['vadd']:.3f} (close {b['vadd']:.3f})")

    RES = dict(criteria="4efa3a75d1", X={k: v.tolist() for k, v in X.items()}, CAL=CAL, SDC=SDC, LEVC=LEVC, DUVC=DUVC, POW=POW,
               TWN=TWN, TWC=TWC, TWQ=TWQ, TWT=tw_t, q1N=q1N, q1C=q1C, q1T=q1T, DUV_nweighted_main=duv_n, DIAG=DIAG,
               limits={f: LIM[f] for f in fams})
    json.dump(RES, open(os.path.join(D.HERE, "td1_twins.json"), "w"), indent=1, default=D.jdump)
    P(f"\nwall {time.time() - t0:.0f} s. " + D.HDR)
    open(os.path.join(D.HERE, "td1_twins.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
