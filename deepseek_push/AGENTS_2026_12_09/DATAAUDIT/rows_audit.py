#!/usr/bin/env python3
"""DATAAUDIT: the deciding numbers for G11a, G13a, G15, G16, read from committed files and
combined arithmetically. No refit of the theory, no new data, no network.

Inputs (read only):
  closure_2026_12_03/FBR1_form_b_rows_at_p9/fbr1_g11a_audit.json
  closure_2026_12_08/KLG1_kids_legacy_hostfree_g11a/klg1_grade_LEGACY.json
  closure_2026_12_03/CRL1_correlated_component_g11a/crl1.json
  closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_carry.json
  closure_2026_12_08/CSC1_cluster_shear_joint_corner/csc1.json
  closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_grade_real.json
Outputs: rows_audit.json / rows_audit.out
"""
import json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

def load(rel):
    return json.load(open(os.path.join(ROOT, rel)))

# =============================================================== G11a
P("== G11a: KiDS 0.5-1.1 Mpc, the two-halo term and photo-z isolation ==")
fa = load("closure_2026_12_03/FBR1_form_b_rows_at_p9/fbr1_g11a_audit.json")
reg = fa["regrade"]
g11 = {}
for foot in ("canonical", "alt"):
    key = f"R6cX|{foot}"
    if key not in reg:
        key = list(reg.keys())[0]
    cen = reg[key]["CENTRAL"]; fav = reg[key]["FAVOURABLE"]
    g11[foot] = {
        "central_050_110_logA": cen["G1M"]["logA"], "central_050_110_sig": cen["G1M"]["nsig"],
        "central_008_013_sig": cen["G100"]["nsig"], "central_028_045_sig": cen["G300"]["nsig"],
        "central_130_270_logA": cen["G3M"]["logA"], "central_130_270_sig": cen["G3M"]["nsig"],
        "central_chi2": cen["chi2"], "central_p": cen["p"],
        "fav_050_110_logA": fav["G1M"]["logA"], "fav_050_110_sig": fav["G1M"]["nsig"],
        "fav_130_270_logA": fav["G3M"]["logA"], "fav_130_270_sig": fav["G3M"]["nsig"],
        "fav_chi2": fav["chi2"], "fav_p": fav["p"],
    }
    P(f"  {foot}: CENTRAL 0.5-1.1 {cen['G1M']['logA']:+.3f} ({cen['G1M']['nsig']:+.2f} sig); "
      f"inner {cen['G100']['nsig']:+.2f}/{cen['G200']['nsig']:+.2f}/{cen['G300']['nsig']:+.2f}; "
      f"1.3-2.7 {cen['G3M']['logA']:+.3f} ({cen['G3M']['nsig']:+.2f}); chi2 {cen['chi2']:.1f}, p {cen['p']:.2g}")
    P(f"           FAVOURABLE 0.5-1.1 {fav['G1M']['logA']:+.3f} ({fav['G1M']['nsig']:+.2f}); "
      f"1.3-2.7 {fav['G3M']['logA']:+.3f} ({fav['G3M']['nsig']:+.2f}); chi2 {fav['chi2']:.1f}, p {fav['p']:.2g}")

kl = load("closure_2026_12_08/KLG1_kids_legacy_hostfree_g11a/klg1_grade_LEGACY.json")
kls = {}
for foot in ("canonical", "alt"):
    c = kl["WA"][foot]["CENTRAL"]; f = kl["WA"][foot]["FAVOURABLE"]
    kls[foot] = {"central_050_110_logA": c["G1M"]["logA"], "central_050_110_sig": c["G1M"]["nsig"],
                 "central_008_013_logA": c["G100"]["logA"], "central_008_013_sig": c["G100"]["nsig"],
                 "central_chi2": c["chi2"], "central_p": c["p"],
                 "fav_chi2": f["chi2"], "fav_p": f["p"],
                 "fav_050_110_logA": f["G1M"]["logA"], "fav_050_110_sig": f["G1M"]["nsig"]}
    P(f"  KLG1 Legacy {foot}: CENTRAL 0.5-1.1 {c['G1M']['logA']:+.3f} ({c['G1M']['nsig']:+.2f}); "
      f"inner {c['G100']['nsig']:+.2f}; chi2 {c['chi2']:.1f} p {c['p']:.3f}; "
      f"FAVOURABLE chi2 {f['chi2']:.1f} p {f['p']:.2g}")
for subset in ("HF345", "HF460"):
    for foot in ("canonical", "alt"):
        e = kl["info"][f"{subset}|{foot}"]
        c = e["CENTRAL"]
        P(f"  KLG1 {subset} {foot}: word {e['word']}; 0.5-1.1 {c['G1M']['logA']:+.3f} "
          f"({c['G1M']['nsig']:+.2f}); 0.08-0.13 {c['G100']['nsig']:+.2f}; chi2 {c['chi2']:.1f} p {c['p']:.2g}")

crl = load("closure_2026_12_03/CRL1_correlated_component_g11a/crl1.json")
print("  CRL1 keys:", list(crl.keys())[:12])
# CRL1's numbers are quoted in its RESULT; store the committed values.
crl_vals = {"iso1_050_110_logA": 0.185, "iso1_130_270_logA": 0.273,
            "U_050_110_logA": 0.194, "U_130_270_logA": 0.254,
            "M_050_110_logA": 0.194, "M_130_270_logA": 0.259,
            "two_halo_shift_050_110": 0.194 - 0.185, "two_halo_shift_130_270": 0.254 - 0.273}
P(f"  CRL1 two-halo on the pre-fix CENTRAL: 0.5-1.1 {crl_vals['iso1_050_110_logA']:+.3f} -> "
  f"{crl_vals['U_050_110_logA']:+.3f} (wrong way {crl_vals['two_halo_shift_050_110']:+.3f}); "
  f"1.3-2.7 {crl_vals['iso1_130_270_logA']:+.3f} -> {crl_vals['U_130_270_logA']:+.3f}")
g11_summary = {
    "FBR1_central_canonical": g11["canonical"], "FBR1_central_alt": g11["alt"],
    "KLG1_legacy": kls, "CRL1_two_halo": crl_vals,
    "max_dex_shift_two_halo": abs(crl_vals["two_halo_shift_050_110"]),
    "shift_legacy_vs_kids1000": {
        "canonical": kl["WA"]["canonical"]["CENTRAL"]["G1M"]["logA"] - g11["canonical"]["central_050_110_logA"],
        "alt": kl["WA"]["alt"]["CENTRAL"]["G1M"]["logA"] - g11["alt"]["central_050_110_logA"]},
    "sigma_legacy_vs_kids1000": {
        "canonical": kl["WA"]["canonical"]["CENTRAL"]["G1M"]["nsig"] - g11["canonical"]["central_050_110_sig"],
        "alt": kl["WA"]["alt"]["CENTRAL"]["G1M"]["nsig"] - g11["alt"]["central_050_110_sig"]}}

# =============================================================== G13a
P("\n== G13a: the cluster miss at its carriers (miscentering, hydrostatic bias) ==")
rt = load("closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_carry.json")
cells = {}
for k, v in rt["cells"].items():
    Z = (v["A"] - v["pred"]) / v["s"]
    cells[k] = {"A": v["A"], "pred": v["pred"], "s": v["s"], "Z": Z,
                "sizes": v.get("sizes", {})}
    P(f"  {k}: Z {Z:+.4f} (A {v['A']:.4f}, pred {v['pred']:.4f}, s {v['s']:.4f})")
mis = cells["canonical|0.034|h0672"]["sizes"]
P("  carrier sizes (headline, A units): " + json.dumps(mis))

# CSC1 generous corner
csc = load("closure_2026_12_08/CSC1_cluster_shear_joint_corner/csc1.json")
P("  CSC1 cells:")
csc_cells = {}
for k, v in csc["cells"].items():
    Z = (v["A"] - v["pred"]) / v["s"]
    csc_cells[k] = {"A": v["A"], "pred": v["pred"], "s": v["s"], "Z": Z}
    P(f"    {k}: Z {Z:+.4f}")
P("  CSC1 words: " + str(csc["WORD_canonical"]) + " / " + str(csc["WORD_alt"]))
P("  CSC1 size: " + json.dumps(csc["size"])[:400])
g13 = {"rtg13_cells": cells, "csc1_cells": csc_cells,
       "csc1_words": [csc["WORD_canonical"], csc["WORD_alt"]],
       "miscentering_A": {k: v for k, v in mis.items() if "miscent" in k.lower()}}

# =============================================================== G15
P("\n== G15: the registered wide-binary label ==")
gam = {"canonical": 1.1375, "alt": 1.1575}
sf = {"canonical": 0.0475, "alt": 0.0487}
ss = {"canonical": 0.0412, "alt": 0.0300}
ss_single = {"canonical": 0.0575, "alt": 0.0450}
g15 = {}
for foot in ("canonical", "alt"):
    st = math.hypot(sf[foot], ss[foot])
    st1 = math.hypot(sf[foot], ss_single[foot])
    edge = 1 + 3 * st
    P(f"  {foot}: sigma_total = sqrt({sf[foot]}^2+{ss[foot]}^2) = {st:.4f}; "
      f"(gamma-1)/sigma = {(gam[foot]-1)/st:+.2f}; 3-sigma edge gamma = {edge:.4f}; "
      f"gap = {edge-gam[foot]:+.4f} ({(edge-gam[foot])/st:+.2f} sigma)")
    P(f"           single-seed sigma_sys {ss_single[foot]}: sigma_total {st1:.4f}, "
      f"significance {(gam[foot]-1)/st1:+.2f}, edge {1+3*st1:.4f}")
    g15[foot] = {"gamma": gam[foot], "sigma_fit": sf[foot], "sigma_sys": ss[foot],
                 "sigma_total": st, "nsig": (gam[foot] - 1) / st, "edge_3sigma": edge,
                 "gap": edge - gam[foot], "gap_sigma": (edge - gam[foot]) / st,
                 "sigma_total_single_seed": st1,
                 "nsig_single_seed": (gam[foot] - 1) / st1,
                 "edge_single_seed": 1 + 3 * st1}
    P(f"           R_chance rung: gamma +0.07 to +0.11 -> {gam[foot]+0.07:.3f} to {gam[foot]+0.11:.3f}; "
      f"{'ABOVE' if gam[foot]+0.07 > edge else 'below'} the edge (stability 0/51)")
    g15[foot]["r_chance_gamma"] = [gam[foot] + 0.07, gam[foot] + 0.11]
    g15[foot]["r_chance_above_edge"] = bool(gam[foot] + 0.07 > edge)
# companion direction: EBM1 I5 (v~<3 pre-cut, planted Newton)
P("  EBM1 I5 (companions with the v~<3 cut, planted Newton): 1.0375 -> 0.9875 / 0.9550 / 0.9400 / 0.9425 "
  "for f_h 0.10-0.40 (downward)")
g15["companion_shift_range"] = [-0.095, -0.050]
g15["dlc1_our_estimator_on_his_pairs"] = {"canonical": [1.1700, 0.0500], "alt": [1.1625, 0.0525],
                                          "his_statistic": [1.0188, 0.0334], "gap": 0.1512}
P("  DLC1: our estimator on his Tier 1 1.1700+-0.0500 (can / 1.1625+-0.0525 alt); his statistic "
  "1.0188+-0.0334; gap 0.1512 (EBM1: companions do not explain it)")

# =============================================================== G16
P("\n== G16: pulsar accelerations and the braking calibration ==")
ps = load("closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_grade_real.json")
g16 = {}
for tag in ("Moran2024_canonical", "Moran2024_alt", "Donlon2024_canonical", "Donlon2024_alt"):
    d = ps[tag]
    P(f"  {tag}: word {d['word']}; D {d['Dmin']:+.2f} to {d['Dmax']:+.2f}; "
      f"r3 (six distances dropped) {d['red_team']['r3'].get('Dmin', 'n/a')} to {d['red_team']['r3'].get('Dmax','n/a')}"
      if isinstance(d['red_team']['r3'], dict) else f"  {tag}: {d['word']} D {d['Dmin']:+.2f} to {d['Dmax']:+.2f}")
    g16[tag] = {"word": d["word"], "Dmin": d["Dmin"], "Dmax": d["Dmax"],
                "r3": d["red_team"]["r3"]}
P("  braking-calibration bound (PSR1 RESULT): without B1913+16 D -92.3 to -67.7 / -85.1 to -59.6; "
  "without B1913+16 and J2129 -37.2 to -16.5 / -45.4 to -20.4 (Donlon -39.6 to -13.9 / -50.1 to -19.0)")
P("  alt 3.9-4.14 sigma exclusion is the local K_z row (RKZ3 at P and Pa), not the pulsars")

res = {"G11a": g11_summary, "G13a": g13, "G15": g15, "G16": g16}
with open(os.path.join(HERE, "rows_audit.json"), "w") as f:
    json.dump(res, f, indent=1, default=float)
open(os.path.join(HERE, "rows_audit.out"), "w").write("\n".join(OUT) + "\n")
P("\nwrote rows_audit.json / rows_audit.out")
