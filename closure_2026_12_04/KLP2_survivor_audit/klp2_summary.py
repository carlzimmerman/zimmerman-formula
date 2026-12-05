#!/usr/bin/env python3
"""KLP2: merge the audit checkpoints (klp2_audit.json for S1, S2; klp2_audit_S3.json for S3, run as a second process) and
print one table per survivor and class: every gate on the margin kernel M and on the tabulated survivor S, and the word.
Writes klp2_summary.json and klp2_summary.out. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay
ADOPTED. Adopts nothing."""
import json
import os

import klp2_common as K

R = {}
for f in ("klp2_audit.json", "klp2_audit_S3.json"):
    p = os.path.join(K.HERE, f)
    if os.path.exists(p):
        R.update(json.load(open(p)))
out, S = [], {}


def P(s=""):
    print(s); out.append(s)


P(f"KLP2 audit summary. Scope: {K.SCOPE}.")
for key in K.SURV:
    if key not in R:
        P(f"{key}: MISSING"); continue
    r = R[key]; g1 = r["gate1"]; mg = r["margin"]
    row = dict(word=r["word"], foot=r["foot"], cls=r["cls"], t=r["t"])
    P(f"\n{key} ({r['col']}, {r['foot']}, {r['cls']}, t = {r['t']}): {r['word']}")
    if mg["feasible"]:
        e = g1["engine"]
        row["gate1"] = dict(maxP=mg["maxP"], ye=mg["ye"], Q2_band=e["Q2_band"], sat_mono=e["G3"]["Saturn"]["mono"], mars_mono=e["G3"]["Mars"]["mono"],
                            sat_tide=e["G3"]["Saturn"]["tide_band"], gamma_v=e["gamma_v"], spread=e["gamma_spread"], TP6=K.C.TP6[r["foot"]],
                            conditions=g1["conditions"], word=g1["word"])
        P(f"  gate 1: max P {mg['maxP']:.5f}; engine |Q2| {e['Q2_band']:.4f}, Saturn mono {e['G3']['Saturn']['mono']:.3g}, gamma_v {e['gamma_v']:.4f} "
          f"(TP6 {K.C.TP6[r['foot']]}, margin {e['gamma_v'] - K.C.TP6[r['foot']]:+.4f}) -> {g1['word']} {g1['conditions']}")
    for lab in ("M", "S"):
        G = r.get(lab)
        if G is None:
            continue
        a, g, s = G["AQUAL"], G["G6"], G["G10a"]
        row[lab] = dict(AQUAL=a.get("ratio"), AQUAL_word=a["word"], G6=g["label"], G6_range=g["dchi2_range"], G6_excluded=g["n_excluded"],
                        G6_worst_residual=g["worst_residual"], G6_iso_B3=g["iso_B3"], G10a_rms=s["all"]["rms"], G10a_line=s["line"]["rms"],
                        G10a_mean=s["all"]["mean"], G10a_massive=s["massive"]["rms"], G10a_word=s["word"], resampling=s["resampling"])
        P(f"  {lab}: AQUAL {a.get('ratio'):.4f} x Park -> {a['word']}; G6 {g['label']} ({g['dchi2_range'][0]:.2f}-{g['dchi2_range'][1]:.2f}; "
          f"solver worst residual {g['worst_residual']:.1e}, B3 {g['iso_B3']:.1e}); G10a rms {s['all']['rms']:.4f} (line {s['line']['rms']:.4f}) -> {s['word']}; "
          f"resampling {s['resampling']['label']} (fraction > 0 {s['resampling']['frac_gt0']:.3f})")
    P(f"  outer planets nu - 1 (S): " + ", ".join(f"{k} {v:.3f}" for k, v in r["outer_planets_nm1_S"].items()))
    if "outer_planets_nm1_M" in r:
        P(f"  outer planets nu - 1 (M): " + ", ".join(f"{k} {v:.3f}" for k, v in r["outer_planets_nm1_M"].items()))
    row["outer_planets_S"] = r["outer_planets_nm1_S"]; row["outer_planets_M"] = r.get("outer_planets_nm1_M")
    S[key] = row
json.dump(S, open(os.path.join(K.HERE, "klp2_summary.json"), "w"), indent=1, default=float)
open(os.path.join(K.HERE, "klp2_summary.out"), "w").write("\n".join(out) + "\n")
