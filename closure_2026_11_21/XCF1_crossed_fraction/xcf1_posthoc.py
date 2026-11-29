"""XCF1 POST HOC P1 (after the graded numbers; reported only, sets no word): (a) the supply this machinery gathers
(charge with >= 1 passage, charge inside R_ta at the end) against RRG1's reference supply C_R(<R_k); (b) Q_k / C_R;
(c) A1 counted on the k-th passage epoch instead of the first; (d) how far f_k sits below the 0.794 line.
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import json, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
g = json.load(open(os.path.join(HERE, "xcf1_grade.json")))
rrg = json.load(open(os.path.join(ROOT, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
res = {"note": "POST HOC, reported only. Adopts nothing. kappa = 1/2 FITTED; not theory closed."}
for arm in ("REC", "EX"):
    for fo in ("canonical", "alt"):
        rows = [c for c in g[arm][fo]["rows"] if c["logMb"] in (9.4, 10.45, 10.7, 10.9)]
        QoCR = [c["Q_k"] / rrg["%s|z%.1f|k%d|%s" % (fo, c["z"], c["k"], c["logMb"])]["C_R_k"] for c in rows]
        need = [0.794 / c["f_k"] for c in rows]
        a1k = sum(c["A1_ok_kth"] for c in rows)
        sup = {}
        for lM in (9.4, 10.45, 10.7, 10.9, 8.0, 9.0):
            d = json.load(open(os.path.join(HERE, "runs", f"xcf1_{arm}_{fo}_M{lM:g}.json")))
            dM = np.array(d["dM"]) / d["Mb"]; th = np.array(d["thit_cosmic_gyr"]); r = np.array(d["r_end"])
            S = np.array(d["series"]); Rta = S[-1, 3]; Rf = S[-1, 2]
            sup[str(lM)] = dict(Q1_z0=float(dM[np.isfinite(th[:, 0])].sum()), inside_Rta_z0=float(dM[r < Rta].sum()),
                                inside_Rfold_z0=float(dM[r < Rf].sum()), R_ta=Rta, R_fold=Rf)
        res[f"{arm}|{fo}"] = dict(Qk_over_CR=[min(QoCR), max(QoCR)], factor_short=[min(need), max(need)],
                                   A1_met_on_kth_epoch=f"{a1k}/16", supply=sup)
        print(arm, fo, json.dumps({k: v for k, v in res[f"{arm}|{fo}"].items() if k != "supply"}))
        for k, v in sup.items(): print("   lM", k, {a: round(b, 3) for a, b in v.items()})
json.dump(res, open(os.path.join(HERE, "xcf1_posthoc.json"), "w"), indent=1)
print(res["note"])
