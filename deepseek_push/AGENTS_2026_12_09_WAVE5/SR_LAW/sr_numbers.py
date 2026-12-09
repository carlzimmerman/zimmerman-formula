"""
SR_LAW / sr_numbers.py -- assemble numbers.json from the lane's own outputs.

Reads: front_all.csv (sr_law_eval.py), numbers_eval.json, ceiling.json, budget.json,
       srdata.py (baselines and features), checks.txt (if present).
Writes: numbers.json  (every number quoted in REPORT.md) and best50.csv.

Run:  python3 -B sr_numbers.py
"""
import os, sys, json
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import srdata as S


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, float) and (np.isnan(o) or np.isinf(o)):
        return None
    return o


def auc(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    gt = (a[:, None] > b[None, :]).sum() + 0.5 * (a[:, None] == b[None, :]).sum()
    return float(gt / (len(a) * len(b)))


def main():
    HUD, SP = S.load_table()
    faint = S.sub(SP, "faint")
    gas = S.sub(SP, "gasrich")
    base = dict(
        hud_can=float(np.median([x["D"] for x in HUD])),
        hud_alt=float(np.median([x["Dalt"] for x in HUD])),
        sparc_can={s: float(np.median([x["D"] for x in S.sub(SP, s)])) for s in S.SUBS},
        sparc_alt={s: float(np.median([x["Dalt"] for x in S.sub(SP, s)])) for s in S.SUBS},
        subset_n={s: len(S.sub(SP, s)) for s in S.SUBS},
        record={s: list(v) for s, v in S.RECORD.items()},
        rms_baseline_sparc=float(np.sqrt(np.mean([x["D"] ** 2 for x in SP]))),
        rms_g10a=0.0563, rms_g10a_line=0.0660,
    )
    feats = {}
    for f in list(S.FEATS) + ["lreff", "lv"]:
        feats[f] = dict(
            label=S.FEAT_LABEL[f],
            hud=[float(v) for v in np.percentile([x[f] for x in HUD], [5, 25, 50, 75, 95])],
            sparc_all=[float(v) for v in np.percentile([x[f] for x in SP], [5, 25, 50, 75, 95])],
            sparc_faint=[float(v) for v in np.percentile([x[f] for x in faint], [5, 25, 50, 75, 95])],
            auc_all=auc([x[f] for x in HUD], [x[f] for x in SP]),
            auc_faint=auc([x[f] for x in HUD], [x[f] for x in faint]),
            auc_gasrich=auc([x[f] for x in HUD], [x[f] for x in gas]),
        )

    d = pd.read_csv(os.path.join(HERE, "front_all.csv"))
    n_total = len(d)
    d = d[d.error.isna()].copy()
    for c in ("A1", "A2", "A3", "A3b", "A4", "A5", "A6", "A7", "PASS", "PASS_noA7"):
        d[c] = d[c].astype(bool)
    counts = {c: int(d[c].sum()) for c in ("A1", "A2", "A3", "A3b", "A4", "A5", "A6", "A7",
                                           "PASS_noA7", "PASS")}
    d = d.sort_values("test_auc", ascending=False)
    cols = ["run", "foot", "split", "complexity", "n_const", "n_feat_used", "test_auc",
            "train_auc", "sep", "sep_test", "after_hud", "after_all", "after_i60",
            "after_faint", "after_gasrich", "g10a", "rms_add", "rms_after_sparc",
            "width_min", "n_moved_10", "A1", "A2", "A3", "A3b", "A4", "A5", "A6", "A7",
            "equation"]
    best50 = d.head(50)[cols].to_dict("records")
    pd.DataFrame(best50).to_csv(os.path.join(HERE, "best50.csv"), index=False)

    runs = {}
    ev = json.load(open(os.path.join(HERE, "numbers_eval.json")))
    for r, v in ev.items():
        sub = d[d.run == r]
        adm = sub[(sub.n_const <= 4) & sub.A6]
        runs[r] = dict(meta=v["meta"], n_expr=v["n_expr"], n_error=v["n_error"],
                       best_test_auc=float(sub.test_auc.max()),
                       best_g10a=float(sub.g10a.min()),
                       best_rms_add=float(sub.rms_add.min()),
                       best_direct_rms=float(sub.rms_after_sparc.min()),
                       min_width=float(sub[sub.complexity > 1].width_min.min()) if (sub.complexity > 1).any() else None,
                       n_pass_A1A2A3A3b=int((sub.A1 & sub.A2 & sub.A3 & sub.A3b).sum()),
                       best_admissible=(None if adm.empty else
                                        adm.sort_values("test_auc", ascending=False).iloc[0][cols].to_dict()))

    num = dict(
        lane="SR_LAW",
        date="2026-12-09",
        question=("can any compact function of the recorded features reconcile the 105 HUDs with "
                  "SPARC's faint quartile, where every <= 2-parameter instantaneous key failed?"),
        word="NO-GO over the stated grammar",
        footings=["canonical", "alt"],
        baseline=base,
        features=feats,
        grammar=dict(operators=["+", "-", "*", "/"],
                     unary=["square", "exp", "log"],
                     unary_r7=["square", "exp", "log", "sigmoid"],
                     maxsize=25, max_constants=4, niterations=150, populations=28,
                     population_size=27, losses=["L1", "L2"], splits=[0, 1, 2],
                     physical_form="S = clip(exp(F),0,1); Delta_new = log10(nu/(1+S(nu-1)))",
                     target="Delta = log10(g_obs) - log10(g_bar nu(g_bar/a0))"),
        acceptance=dict(
            A1="hold-out test AUC >= 0.80 for is-a-105 vs SPARC faint (raw orientation)",
            A2="median separation >= 0.50 dex",
            A3="SPARC faint median after the correction inside its record CI",
            A3b="(reported, not in the brief) all four graded SPARC medians inside their CIs",
            A4="G10a: sqrt(0.0563^2 + rms_add^2) <= 0.0660",
            A5="<= 4 fitted constants",
            A6="no transition narrower than 0.20 dex in any continuous key",
            A7="(reported, not in the brief) the 105 median reaches -0.10",
        ),
        n_expressions_total=int(n_total),
        n_expressions_valid=int(len(d)),
        n_expressions_undefined=int(n_total - len(d)),
        counts=counts,
        best=dict(test_auc=float(d.test_auc.max()),
                  best_g10a=float(d.g10a.min()),
                  best_rms_add=float(d.rms_add.min()),
                  best_direct_rms=float(d.rms_after_sparc.min()),
                  best_sep=float(d.sep.max())),
        runs=runs,
        best50=clean(best50),
        ceiling=json.load(open(os.path.join(HERE, "ceiling.json"))),
        budget=json.load(open(os.path.join(HERE, "budget.json"))),
    )
    json.dump(clean(num), open(os.path.join(HERE, "numbers.json"), "w"), indent=1)
    print("expressions %d (%d valid); A1 %d A2 %d A3 %d A3b %d A4 %d A5 %d A6 %d A7 %d"
          % (num["n_expressions_total"], num["n_expressions_valid"],
             counts["A1"], counts["A2"], counts["A3"], counts["A3b"], counts["A4"],
             counts["A5"], counts["A6"], counts["A7"]))
    print("best test AUC %.3f | best quadrature g10a %.4f | best direct rms %.4f | line 0.0660"
          % (num["best"]["test_auc"], num["best"]["best_g10a"], num["best"]["best_direct_rms"]))
    print("wrote numbers.json, best50.csv")


if __name__ == "__main__":
    main()
