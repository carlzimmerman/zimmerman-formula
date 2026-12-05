#!/usr/bin/env python3
"""KLP2 stage 3: the audit in the frozen order (FROZEN_CRITERIA section 2), per survivor and class, on its footing.
Gate 1 margin -> gate 2 AQUAL Q2 -> gate 3 G6 -> gate 4 G10a. The word stops at the first gate failed; every gate is still run
for information on the margin kernel M (when gate 1 yields one) and on the tabulated survivor S.
Run: OMP_NUM_THREADS=1 nice -n 10 python3 -B klp2_audit.py   (checkpoint per survivor in klp2_audit.json)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json
import os
import sys
import time
import warnings

import numpy as np

warnings.filterwarnings("ignore")
import klp2_common as K  # noqa: E402
import klp2_aqual as AQ  # noqa: E402
import klp2_g10a as GA  # noqa: E402
import klp2_g6 as G6  # noqa: E402
import klp2_margin as M  # noqa: E402

C = K.C
# optional: python3 klp2_audit.py KEY[,KEY...] SUFFIX  -> only those survivors, written to klp2_audit_SUFFIX.json / .out
KEYS = sys.argv[1].split(",") if len(sys.argv) > 1 else list(K.SURV)
SUF = ("_" + sys.argv[2]) if len(sys.argv) > 2 else ""
OUTJ = os.path.join(K.HERE, f"klp2_audit{SUF}.json")
RES = json.load(open(OUTJ)) if os.path.exists(OUTJ) else {}
LOG = []
AU = 1.495978707e11


def P(s=""):
    print(s, flush=True); LOG.append(str(s))


def outer_planets(v, foot):
    """information only (not a gate of the record): nu - 1 of the kernel at the Newtonian y of Jupiter-Neptune."""
    a0 = C.A0_ENG_SUN[foot]; nm1 = K.nm1_table(v)
    return {p: float(nm1(np.array([C.GM_SUN / (r * AU) ** 2 / a0]))[0]) for p, r in (("Jupiter", 5.2), ("Saturn", 9.5826), ("Uranus", 19.19), ("Neptune", 30.07))}


def gates_234(v, foot, F, label):
    out = {}
    t0 = time.time()
    out["AQUAL"] = AQ.q2_table_kernel(v, foot, "moved")
    a = out["AQUAL"]
    out["AQUAL"]["word"] = ("NOT RUN" if a["ratio"] is None else ("PASSES" if a["ratio"] <= 0.9 else "FAILS"))
    P(f"    [{label}] gate 2 AQUAL |Q2| = {a['ratio'] if a['ratio'] is None else round(a['ratio'], 4)} x Park "
      f"(line 0.9; {a.get('status')}; spread {a.get('spread', float('nan')):.1e}) -> {out['AQUAL']['word']} ({time.time() - t0:.0f} s)")
    t0 = time.time()
    Kn = G6.TabKernel(v, label)
    g = G6.grade(Kn, foot, variants=True)
    g["iso_B3"] = G6.iso_check(Kn)
    out["G6"] = g
    P(f"    [{label}] gate 3 G6: {g['label']}; dchi2_rec {g['dchi2_range'][0]:.2f}-{g['dchi2_range'][1]:.2f}; excluded {g['n_excluded']} of 9; "
      f"least cell {g.get('least_cell')}; isolated check B3 {g['iso_B3']:.1e}; worst residual {g['worst_residual']:.1e} ({time.time() - t0:.0f} s)")
    P("        cells: " + "; ".join(f"{k} {c['dchi2_rec']:.2f}" for k, c in g["cells"].items()))
    nm1 = K.nm1_table(v)
    s = GA.g10a(lambda y: 1.0 + nm1(y), foot)
    name = f"{label}"
    F.add(name, lambda y, nm1=nm1: 1.0 + nm1(np.asarray(y, float)))
    s["resampling"] = F.compare(name)
    out["G10a"] = s
    rs = s["resampling"]
    P(f"    [{label}] gate 4 G10a: rms {s['all']['rms']:.4f} (line {s['line']['rms']:.4f}), mean {s['all']['mean']:+.4f}, massive {s['massive']['rms']:.4f} "
      f"(line {s['line']['massive']:.4f}) mean {s['massive']['mean']:+.4f}, median U {s['U_median']:.2f} -> {s['word']}; resampling vs nu_RAR: "
      f"RMS {rs['rms']:.4f} at (Ups {rs['ups']:.2f}, a0 {rs['a0']:.3e}), dMSE 2.5/50/97.5 % {rs['dmse_pc'][0]:+.5f}/{rs['dmse_pc'][1]:+.5f}/{rs['dmse_pc'][2]:+.5f}, "
      f"fraction > 0 {rs['frac_gt0']:.3f} -> {rs['label']}")
    return out


def main():
    cal = json.load(open(os.path.join(K.HERE, "klp2_calibration.json")))
    tw = json.load(open(os.path.join(K.HERE, "klp2_twins.json")))
    calok = {g: bool(cal[s]["PASS"]) for g, s in (("margin", "margin"), ("AQUAL", "aqual"), ("G6", "g6"), ("G10a", "g10a"))}
    twin_ok = dict(G10a=all(tw[k]["bites"] for k in ("QB_can_B1", "QB_can_B2")) and all(tw[f"Newton_{f}"]["bites"] for f in ("canonical", "alt")),
                   G6=all(tw[f"nu_RAR_{f}"]["bites"] and tw[f"Newton_{f}"]["bites"] for f in ("canonical", "alt")))
    P(f"KLP2 audit. Scope: {K.SCOPE}. Calibration: {calok}; twins: {twin_ok}")
    F = GA.F25()
    for key, (col, foot, cls, t) in K.SURV.items():
        if key not in KEYS:
            continue
        if key in RES:
            P(f"\n[{key}] done earlier (checkpoint): {RES[key]['word']}"); continue
        P(f"\n[{key}] {col}: footing {foot}, class {cls}, t = {t}")
        r = {"col": col, "foot": foot, "cls": cls, "t": t}
        S = K.column(col)
        # ---------------- gate 1
        mg = M.solve_C(foot, cls, t, 0.9)
        base = cal["margin"][key]
        r["margin"] = mg
        if not mg["feasible"]:
            g1 = dict(word="FAILS", reason="no verified optimum with the lines at 0.9")
            Mv = None
            P(f"    gate 1 margin: no verified kernel at 0.9 of the lines ({mg['n_feasible']} feasible y_e, {mg['not_verified']} not verified) -> FAILS")
        else:
            Mv = np.array(mg["x"])
            e = M.engine_read(f"{key} margin kernel", Mv, foot)
            conds = dict(exists=True, G1_engine=e["G1_pass"], G3_engine=e["G3_pass"], gamma_v_ge_TP6=e["gamma_v"] >= C.TP6[foot])
            g1 = dict(word="PASSES" if all(conds.values()) else "FAILS", conditions=conds, engine=e)
            P(f"    gate 1 margin: max P {mg['maxP']:.5f} (untightened {base['maxP']:.5f}, drop {100 * (1 - mg['maxP'] / base['maxP']):.1f} %) at y_e {mg['ye']:.4f}; "
              f"lane |Q2| {mg['lane']['Q2']:.4f}, Saturn mono {mg['lane']['sat_mono']:.4f}; engine read: |Q2| band {e['Q2_band']:.4f} (KT7 {e['Q2_KT7']:.4f}), "
              f"Mars mono/tide {e['G3']['Mars']['mono']:.3g}/{e['G3']['Mars']['tide_band']:.3f}, Saturn mono/tide {e['G3']['Saturn']['mono']:.3g}/{e['G3']['Saturn']['tide_band']:.3f}; "
              f"pipeline gamma_v {e['gamma_v']:.4f} (spread {e['gamma_spread']:.4f}; TP6 {C.TP6[foot]}) -> {g1['word']} {conds}")
        r["gate1"] = g1
        r["outer_planets_nm1_S"] = outer_planets(S, foot)
        if Mv is not None:
            r["outer_planets_nm1_M"] = outer_planets(Mv, foot)
        # ---------------- gates 2-4 on M (when it exists), and on S for information
        r["M"] = gates_234(Mv, foot, F, f"{key} M") if Mv is not None else None
        r["S"] = gates_234(S, foot, F, f"{key} S")
        Gk = r["M"] if r["M"] is not None else r["S"]
        # ---------------- the word
        seq = [("gate 1 (margin)", g1["word"] if calok["margin"] else "NOT RUN (CALIBRATION)"),
               ("gate 2 (AQUAL Q2)", Gk["AQUAL"]["word"] if calok["AQUAL"] else "NOT RUN (CALIBRATION)"),
               ("gate 3 (G6)", (Gk["G6"]["word"] if calok["G6"] else "NOT RUN (CALIBRATION)") if twin_ok["G6"] else "NOT RUN (TWIN)"),
               ("gate 4 (G10a)", (Gk["G10a"]["word"] if calok["G10a"] else "NOT RUN (CALIBRATION)") if twin_ok["G10a"] else "NOT RUN (TWIN)")]
        word = None
        for gname, w in seq:
            if w == "FAILS":
                word = f"DIES AT {gname}"; break
            if w != "PASSES":
                word = f"NO WORD ({gname}: {w})"; break
        word = word or "SURVIVES THE AUDIT"
        r["sequence"] = seq; r["word"] = word
        P(f"  WORD [{key}, {foot}, {cls}]: {word}. Scope: {K.SCOPE}.")
        RES[key] = r
        json.dump(RES, open(OUTJ, "w"), indent=1, default=float)
    prev = open(os.path.join(K.HERE, f"klp2_audit{SUF}.out")).read() if os.path.exists(os.path.join(K.HERE, f"klp2_audit{SUF}.out")) else ""
    open(os.path.join(K.HERE, f"klp2_audit{SUF}.out"), "w").write(prev + "\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
