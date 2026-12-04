#!/usr/bin/env python3
"""MWK1 calibration (criteria section 4): with nu_mono the lane's code must reproduce the sealed table (C0) and each
source lane's published numbers and words (C-row). Reads mwk1_tables_mono.json and mwk1_rows_mono.json (made by
`mwk1_score.py mono`). Writes mwk1_calib.json / .out. A row that fails is NOT RE-GRADED and is never swapped.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import os, sys, re, json
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import mwk1_core as C

ROOT = C.ROOT
LOG, RES = [], {}


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def chk(row, ok, msg):
    RES.setdefault(row, []).append(dict(ok=bool(ok), msg=msg)); P(f"  [{'PASS' if ok else 'FAIL'}] {row}: {msg}")


def r2(x, d):
    return round(float(x) + 0.0, d)


T = json.load(open(os.path.join(HERE, "mwk1_tables_mono.json")))
R = json.load(open(os.path.join(HERE, "mwk1_rows_mono.json")))
P("MWK1 calibration with nu_mono (criteria 8156301d95 section 4)")

# C0: sealed table and KZD1's frozen predictions
dev = 0.0; devb = 0.0
for foot in C.FOOTS:
    for kind in C.KINDS:
        for var in C.VARIANTS:
            a, b = T["sealed"]["predictions"][foot][kind][var], C.SEALED["predictions"][foot][kind][var]
            dev = max(dev, C.compare(a["P1"]["Kz_o2piG"], b["P1"]["Kz_o2piG"]), C.compare(a["P2"]["Vc"], b["P2"]["Vc"]),
                      C.compare(a["P5"]["Vc"], b["P5"]["Vc"]), C.compare(a["P2"]["Vc_R0"], b["P2"]["Vc_R0"]))
        devb = max(devb, C.compare(T["sealed"]["bands"][foot][kind], C.SEALED["bands"][foot][kind]))
chk("C0", dev < 1e-4, f"sealed RM-v / RM-phi / PD P1 K_z grid, P2 V_c, P5 V_c, V_c(R0), 8 variants, both footings: max rel dev {dev:.2e}")
chk("C0", devb < 1e-4, f"sealed bands of RM-v / RM-phi / PD (every scalar, at_s and envelope): max rel dev {devb:.2e}")
dk = C.compare(T["kzd1"]["predictions"], C.KZP["predictions"])
chk("C0", dk < 1e-4, f"KZD1's frozen predictions (all kinds, census s, LCDM and NFW carried): max rel dev {dk:.2e}")

# LFL1 and MWB1 on the frozen DR4 file
fz = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen")
lo = open(os.path.join(fz, "lfl1_score.out")).read()
for foot in C.FOOTS:
    m = re.search(rf"\[{foot}\] vector: N (\d+); chi2 form B ([\d.]+) \(s ([\d.]+)\); predicted halo ([\d. /]+) for M200.*?\(best ([\d.]+)\); Delta ([+-][\d.]+);.*?-> (\S+)", lo)
    x = R["LFL1"][foot]
    ok = (r2(x["chi2_F"], 2) == float(m.group(2)) and r2(x["s_F"], 3) == float(m.group(3)) and r2(x["chi2_L_best"], 2) == float(m.group(5))
          and r2(x["delta"], 2) == float(m.group(6)) and [r2(c, 2) for c in x["chi2_L"]] == [float(c) for c in m.group(4).split(" / ")])
    chk("R-LFL1", ok, f"[{foot}] chi2 F {x['chi2_F']:.4f} s {x['s_F']:.4f} halo {x['chi2_L_best']:.4f} Delta {x['delta']:+.4f} against printed "
        f"{m.group(2)} / {m.group(3)} / {m.group(5)} / {m.group(6)}")
    pub = json.loads(lo.split("COMMON: ")[1].splitlines()[0])[foot]
    chk("R-LFL1", pub == x["labels"], f"[{foot}] labels {x['labels']} against {pub}")
    for q, v in x["scalars"].items():
        mm = re.search(rf"\[{foot}\]   {q}: ([\d.]+) \+- ([\d.]+); form B ([\d.]+)\.\.([\d.]+) \(d ([\d.]+)\); predicted halo .*?\(d ([\d.]+)\)", lo)
        ok = r2(v["F_band"][0], 1) == float(mm.group(3)) and r2(v["F_band"][1], 1) == float(mm.group(4)) and r2(v["d_F"], 2) == float(mm.group(5))
        chk("R-LFL1", ok, f"[{foot}] {q} form B band {v['F_band'][0]:.2f}..{v['F_band'][1]:.2f}, d {v['d_F']:.3f} against {mm.group(3)}..{mm.group(4)}, {mm.group(5)}")
mo = open(os.path.join(fz, "mwb1_score.out")).read()
pubm = json.loads(mo.split("COMMON: ")[1].splitlines()[0])
for foot in C.FOOTS:
    chk("R-MWB1", pubm[foot] == R["MWB1"][foot]["labels"], f"[{foot}] labels {sorted(set(R['MWB1'][foot]['labels'].values()))} equal the published row by row")
    chk("R-G12", R["G12"][foot]["word"] == "PASSES", f"[{foot}] G12 by ARA3's rule: {R['G12'][foot]['word']} (TABLE: PASSES)")

# KDR4
kp = json.load(open(os.path.join(ROOT, "closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/kdr4_frozen.json")))["result"]
for foot in C.FOOTS:
    a, b = R["KDR4"][foot], kp[foot]
    ok = a["envelope68"] == b["envelope68"] and all(a["variants"][k]["kappa_best"] == b["variants"][k]["kappa_best"] and a["variants"][k]["ci68"] == b["variants"][k]["ci68"]
                                                   and abs(a["variants"][k]["chi2_min"] / b["variants"][k]["chi2_min"] - 1) < 1e-4 for k in b["variants"])
    chk("R-KDR4", ok, f"[{foot}] envelope {a['envelope68']} against {b['envelope68']}; every B1 mix's kappa_best, 68 % and chi2_min equal")

# KZD1
K = json.load(open(os.path.join(ROOT, "closure_2026_12_02/KZD1_vertical_force_self_built/kzd1_dr4.json")))
for foot in C.FOOTS:
    a, b = R["KZD1"]["primary"][foot], K["primary_detail"][foot]
    va, vb = a["vector"], b["vector"]
    ok = all(r2(va["chi2"][k], 1) == r2(vb["chi2"][k], 1) for k in vb["chi2"]) and r2(va["lfl_RMv_delta"], 1) == r2(vb["lfl_RMv_delta"], 1) \
        and r2(va["lfl_bracket_delta"], 1) == r2(vb["lfl_bracket_delta"], 1) and [r2(c, 1) for c in va["chi2_LCDM"]] == [r2(c, 1) for c in vb["chi2_LCDM"]]
    chk("R-KZD1", ok, f"[{foot}] vector chi2 RMv {va['chi2']['RMv']:.3f} (stored {vb['chi2']['RMv']:.3f}), Delta RM-v {va['lfl_RMv_delta']:+.3f} "
        f"(stored {vb['lfl_RMv_delta']:+.3f}), to the printed one decimal (covariance: DR4MJ1's route, criteria section 3)")
    dmax = max(abs(a["scalars"][q]["d"][k] - b["scalars"][q]["d"][k]) for q in b["scalars"] for k in ("RMv", "RMphi", "PD"))
    dmax = max(dmax, max(abs(a["scalars"][q]["d_LCDM"] - b["scalars"][q]["d_LCDM"]) for q in b["scalars"]))
    chk("R-KZD1", dmax < 1e-4, f"[{foot}] scalar distances d (RMv, RMphi, PD, LCDM; 4 scalars): max abs dev {dmax:.1e}")
    labs = all(a["scalars"][q][f] == K["labels"][foot][q][f] for q in b["scalars"] for f in ("formB_kill", "lfl_bracket", "lfl_RMv")) and \
        all(va[f] == K["labels"][foot]["MW12_vector"][f] for f in ("formB_kill", "lfl_bracket", "lfl_RMv"))
    chk("R-KZD1", labs, f"[{foot}] every label (kill-only, bracket, RM-v alone; vector and 4 scalars) equals the published")
    for w in ("H", "H2"):
        h, hb = R["KZD1"]["headline"][f"{w}|{foot}"], K["headline"][f"{w}|{foot}"]
        okh = h["label"] == hb["label"] and max(abs(h["d"][k] - hb["d"][k]) for k in hb["d"]) < 1e-4
        chk("R-KZD1", okh, f"[{foot}] headline {w}: label {h['label']}, d RMv {h['d']['RMv']:.4f} (stored {hb['d']['RMv']:.4f})")

# DR4MJ1
M = json.load(open(os.path.join(ROOT, "closure_2026_12_03/DR4MJ1_milky_way_joint_odds/dr4mj1.json")))
for foot in C.FOOTS:
    for j in ("J3", "J4"):
        a, b = R["DR4MJ1"][foot]["joint"][j], M["joint"][foot][j]
        ok = a["word"] == b["word"] and max(abs(x - y) for x, y in zip(a["delta"], b["delta"])) < 5e-3 and abs(a["lnBF"] - b["lnBF"]) < 5e-3
        chk(f"R-M{j[1]}", ok, f"[{foot}] {j} Delta " + " / ".join(f"{x:+.3f}" for x in a["delta"]) + " against " + " / ".join(f"{x:+.3f}" for x in b["delta"])
            + f"; lnBF {a['lnBF']:+.4f} against {b['lnBF']:+.4f}; word {a['word']}")

# MWD1
Sm = json.load(open(os.path.join(ROOT, "closure_2026_12_03/MWD1_milky_way_decision_design/run/score.json")))
for foot in C.FOOTS:
    a = R["MWD1"]["words"][foot]
    ok = a["final"] == Sm["words"][foot]["final"] and r2(a["delta"], 2) == Sm["words"][foot]["delta"] and r2(a["chi2_F"], 2) == Sm["lfl1"]["chi2"][foot]["form_B"]
    chk("R-MWD1", ok, f"[{foot}] '{a['final']}', Delta {a['delta']:+.4f}, chi2 F {a['chi2_F']:.4f} against '{Sm['words'][foot]['final']}', {Sm['words'][foot]['delta']}")
    bad = [k for k, v in Sm["fragile"].items() if r2(R["MWD1"]["fragile"][k]["delta"][foot], 2) != v["delta"][foot] or R["MWD1"]["fragile"][k]["words"][foot] != v["words"][foot]]
    chk("R-MWD1", not bad, f"[{foot}] 19 FRAGILE files: Delta to 2 decimals and word equal (mismatches: {bad})")
    chk("R-MWD1", R["MWD1"]["words"][foot]["random_only"] == Sm["random_only"][foot], f"[{foot}] random-only word {R['MWD1']['words'][foot]['random_only']}")

summary = {row: all(c["ok"] for c in v) for row, v in RES.items()}
P("SUMMARY: " + json.dumps(summary))
json.dump(dict(checks=RES, summary=summary), open(os.path.join(HERE, "mwk1_calib.json"), "w"), indent=1)
open(os.path.join(HERE, "mwk1_calib.out"), "w").write("\n".join(LOG) + "\n")
