#!/usr/bin/env python3
"""RAW2 report: runs/*.json -> sigma_sys, labels (FROZEN_CRITERIA 5), per-assumption table (7), P1 words (2.9),
controls (6) -> raw2_result.json, raw2_words.out, RAW2.lean, RAW2_MUTATE.lean.  python3 -I -B raw2_report.py"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from raw2_fit import SWEEP, FLIP  # noqa: E402
import raw2_lib as L  # noqa: E402

GROUPS = {"S1": ["S1m", "S1p"], "S2": ["S2a", "S2b"], "S3": ["S3"], "S4": ["S4m", "S4p"], "S5": ["S5m", "S5p"],
          "S6": ["S6a", "S6b"], "S7": ["S7"], "S8": ["S8a", "S8b"], "S9": ["S9a", "S9b"], "S11": ["S11a", "S11b"]}
CODE = {"UNDECIDED": 0, "LAW_FIRST_EXCLUDED": 1, "SCREENED_EXCLUDED": 2, "BOTH_EXCLUDED": 3,
        "NO VERDICT (guard)": 4, "NO VERDICT (sub-Newton)": 5}


def label(g, sb, anchor):
    if g > 1.23:
        return "NO VERDICT (guard)"
    if g <= 1 - 3 * sb:
        return "NO VERDICT (sub-Newton)"
    lf = anchor - g >= 3 * sb
    sc = g - 1 >= 3 * sb
    return "BOTH_EXCLUDED" if lf and sc else "LAW_FIRST_EXCLUDED" if lf else "SCREENED_EXCLUDED" if sc else "UNDECIDED"


def p1_word(p):
    return "NEWTON-CONSISTENT" if abs(p["kappa_P1"] - 1) <= 3 * p["sigma_P1"] + 0.05 else "P1 OFF"


def load(fo, run):
    p = os.path.join(HERE, "runs", f"{fo}_{run}.json")
    return json.load(open(p)) if os.path.exists(p) else None


def main():
    out, lines, lean = {}, [], {}
    for fo in ("canonical", "alt"):
        anc = L.ANCHOR[fo]
        pr = load(fo, "primary")
        if pr is None:
            continue
        g0, ss = pr["G2"]["gamma_hat"], pr["G2"]["sigma_stat"]
        halves = {}
        for grp, runs in GROUPS.items():
            vals = [g0] + [load(fo, r)["G2"]["gamma_hat"] for r in runs if load(fo, r)]
            halves[grp] = 0.5 * (max(vals) - min(vals))
        ssys = sum(v ** 2 for v in halves.values()) ** 0.5
        sb = (ss ** 2 + ssys ** 2) ** 0.5
        lab = label(g0, sb, anc)
        # controls
        ctrl = {}
        for k, truth in (("K1", 1.0), ("K2", anc), ("K3", 1.0), ("K4", 1.0)):
            r = load(fo, k)
            if r:
                g, s = r["G2"]["gamma_hat"], r["G2"]["sigma_stat"]
                ctrl[k] = dict(gamma_hat=g, sigma=s, truth=truth,
                               PASS=bool(abs(g - truth) <= max(3 * s, 0.02)))
        r = load(fo, "K5")
        if r:
            ctrl["K5"] = dict(kappa_P1=r["P1"]["kappa_P1"], sigma=r["P1"]["sigma_P1"], truth=1.0,
                              PASS=bool(abs(r["P1"]["kappa_P1"] - 1) <= max(3 * r["P1"]["sigma_P1"], 0.02)))
        r = load(fo, "MUTATE")
        if r:
            ctrl["MUTATE"] = dict(gamma_hat=r["G2"]["gamma_hat"], sigma=r["G2"]["sigma_stat"],
                                  BITES=bool(r["G2"]["gamma_hat"] - 1 >= 3 * r["G2"]["sigma_stat"]))
        failed = [k for k in ("K1", "K2", "K4", "K5") if k in ctrl and not ctrl[k]["PASS"]]
        missing = [k for k in ("K1", "K2", "K4", "K5") if k not in ctrl]
        word = f"NOT EVALUABLE ({', '.join(failed)})" if failed else lab
        # per assumption
        table = []
        for run in list(SWEEP) + list(FLIP):
            r = load(fo, run)
            if not r:
                table.append(dict(run=run, missing=True))
                continue
            g = r["G2"]["gamma_hat"] if "G2" in r else None
            lb = label(g, sb, anc) if g is not None else None
            p1 = r.get("P1") or pr["P1"]
            row = dict(run=run, gamma_hat=g, sigma_stat=r["G2"]["sigma_stat"] if "G2" in r else None, label=lb,
                       moves=bool(lb != lab), kappa=r["G2"].get("kappa"), f_trip=r["G2"].get("f_trip"),
                       alpha=r["G2"].get("alpha"), at_edge=r["G2"].get("at_edge"), n_pairs=r["G2"].get("n_pairs"),
                       P1=p1_word(p1), kappa_P1=p1["kappa_P1"], sigma_P1=p1["sigma_P1"])
            if row["moves"]:
                row["credibility"] = "CREDIBLE" if row["P1"] == "NEWTON-CONSISTENT" else "NOT CREDIBLE"
            table.append(row)
        kP1, sP1 = pr["P1"]["kappa_P1"], pr["P1"]["sigma_P1"]
        kG2 = pr["G2"]["kappa"]
        out[fo] = dict(gamma_hat=g0, sigma_stat=ss, sigma_sys=ssys, sigma_b=sb, halves=halves, anchor=anc,
                       label=lab, word=word, controls=ctrl, controls_missing=missing, table=table,
                       primary=pr["G2"], P1=dict(pr["P1"], word=p1_word(pr["P1"])), lam=pr["lam"],
                       anchor_check="ANCHOR AGREES" if abs(kG2 - kP1) <= 3 * sP1 else "ANCHOR DISAGREES",
                       z_newton=(g0 - 1) / sb, z_anchor=(anc - g0) / sb)
        lean[fo] = dict(g=round(g0 * 1e4), s=round(sb * 1e4), a=round(anc * 1e4), code=CODE[lab])
        lines.append(f"[{fo}] gamma-hat {g0:.4f} sigma_stat {ss:.4f} sigma_sys {ssys:.4f} sigma_b {sb:.4f} "
                     f"(g-1)/s {(g0-1)/sb:+.2f} (anchor-g)/s {(anc-g0)/sb:+.2f} -> LABEL {lab}; WORD {word}")
        lines.append(f"[{fo}] P1 kappa {kP1:.4f} +- {sP1:.4f} {p1_word(pr['P1'])}; G2 kappa {kG2:.4f}; "
                     f"{out[fo]['anchor_check']}; alpha {pr['G2']['alpha']}, f_trip {pr['G2']['f_trip']:.3f}, "
                     f"lambda {pr['lam']:.3f}, pairs {pr['G2']['n_pairs']}")
        for k, v in ctrl.items():
            lines.append(f"[{fo}] control {k}: {v}")
        for row in table:
            if row.get("missing"):
                lines.append(f"[{fo}] {row['run']}: MISSING")
                continue
            lines.append(f"[{fo}] {row['run']:5s} gamma {row['gamma_hat']:.4f} +- {row['sigma_stat']:.4f} "
                         f"{row['label']}{' MOVES' if row['moves'] else ''} {row.get('credibility', '')} "
                         f"P1 {row['kappa_P1']:.4f} {row['P1']} kappa {row['kappa']:.3f} f {row['f_trip']:.3f} "
                         f"alpha {row['alpha']} edge {row['at_edge']} n {row['n_pairs']}")
    json.dump(out, open(os.path.join(HERE, "raw2_result.json"), "w"), indent=1)
    open(os.path.join(HERE, "raw2_words.out"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    body = lambda shift: "\n".join([
        "-- RAW2 certificate, generated by raw2_report.py from raw2_result.json (values x 1e-4, integers).",
        "-- label codes: 0 UNDECIDED, 1 LAW_FIRST_EXCLUDED, 2 SCREENED_EXCLUDED, 3 BOTH, 4 guard, 5 sub-Newton",
        "def lab (g s a : Int) : Nat :=",
        "  if g > 12300 then 4 else if g ≤ 10000 - 3 * s then 5 else",
        "  if a - g ≥ 3 * s ∧ g - 10000 ≥ 3 * s then 3 else if a - g ≥ 3 * s then 1 else",
        "  if g - 10000 ≥ 3 * s then 2 else 0"] + [
        f"theorem raw2_{fo} : lab ({v['g']}) ({v['s']}) ({v['a']}) = {(v['code'] + shift) % 6} := by decide"
        for fo, v in lean.items()]) + "\n"
    open(os.path.join(HERE, "RAW2.lean"), "w").write(body(0))
    open(os.path.join(HERE, "RAW2_MUTATE.lean"), "w").write(
        "-- RAW2_MUTATE: every theorem claims the next label code (mod 6); must fail (exit 1).\n" + body(1))


if __name__ == "__main__":
    main()
