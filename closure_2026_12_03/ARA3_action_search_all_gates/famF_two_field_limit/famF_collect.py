#!/usr/bin/env python3
"""ARA3 family F -- collect the lane's outputs into famF_numbers.json and print the gate table (both footings).

Reads only this folder's JSON files (written by famF_derive.py, famF_kernel.py, famF_q2_two_field.py, famF_gammav.py);
checks that every clean run passed its checks and that every planted twin was caught.
The Gaia DR4 wide-binary fit carried NO registered label when this was written. kappa = 1/2 FITTED. Footings never pooled.
Adopts nothing. Usage: python3 famF_collect.py
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
L = lambda n: json.load(open(os.path.join(HERE, n)))
ok = True
der, ker, q2, gv = L("famF_derive.json"), L("famF_kernel.json"), L("famF_q2_two_field.json"), L("famF_gammav.json")
clean = {"famF_derive": all(c["pass_"] for c in der["checks"]), "famF_kernel": all(c["pass_"] for c in ker["checks"]),
         "famF_q2_two_field": all(c["pass"] for c in q2["checks"]), "famF_gammav": not gv["checks_failed"]}
twins = {}
for name, key in (("famF_derive_TWIN_D1.json", "pass_"), ("famF_kernel_TWIN_K1.json", "pass_"),
                  ("famF_kernel_TWIN_K2.json", "pass_"), ("famF_q2_two_field_TWIN_F1.json", "pass"),
                  ("famF_q2_two_field_TWIN_F2.json", "pass")):
    p = os.path.join(HERE, name)
    twins[name] = (not all(c[key] for c in L(name)["checks"])) if os.path.exists(p) else None
pg = os.path.join(HERE, "famF_gammav_TWIN_G1_fG0.5.json")
twins["famF_gammav_TWIN_G1_fG0.5.json"] = bool(L("famF_gammav_TWIN_G1_fG0.5.json")["checks_failed"]) if os.path.exists(pg) else None
print("clean runs pass:", clean)
print("planted twins caught:", twins)
ok = all(clean.values()) and all(v is True for v in twins.values())

prim = [r for r in q2["rows"] if r["g_ext"] == 1.778e-10]
g1 = {}
for r in prim:
    g1.setdefault(str(r["fG"]), {})[r["footing"]] = dict(qzz=abs(r["qzz"]), Q2=r["Q2_abs_s-2"], over_park=r["over_park_2sigma"])
print("\nG1 (Park 2026 two sigma 5.2e-27 s^-2, primary field 1.778e-10), FV Newton solver; spectral second calculation beside:")
for fG, d in g1.items():
    sp = gv["rows"].get(fG) or gv["rows"].get(str(float(fG)))
    s2 = (f"  spectral |q_zz| {abs(sp['canonical']['qzz_spectral_Newtonian_split']):.4f} / "
          f"{abs(sp['alt']['qzz_spectral_Newtonian_split']):.4f}") if sp else ""
    print(f"  f_G = {float(fG):4.2f}: |q_zz| {d['canonical']['qzz']:.4f} / {d['alt']['qzz']:.4f};  {d['canonical']['over_park']:.2f}x / "
          f"{d['alt']['over_park']:.2f}x Park  -> {q2['G1_word_by_fG_primary'][fG]}" + s2)
print("\nG2 (registered band 1.1614-1.1814 canonical / 1.1917-1.2267 alt; member's [FLOOR, TOP] from the copied Amendment-10 "
      "mapping, pinned at f_G = 0):")
for fG, d in gv["rows"].items():
    print(f"  f_G = {float(fG):4.2f}: canonical [{d['canonical']['floor']:.4f}, {d['canonical']['top']:.4f}]  alt "
          f"[{d['alt']['floor']:.4f}, {d['alt']['top']:.4f}]  -> {d['G2']} (strict {d['G2_strict']})")
if gv.get("rb_posthoc"):
    print("\nPOST HOC r_b (ARA5's route; measured +0.031 +0.029 +0.081 +0.063 +0.073 +0.049 +0.104):")
    for k, v in gv["rb_posthoc"].items():
        print(f"  {k:16s} " + " ".join(f"{x:+.3f}" for x in v["rb"]) + f"  chi2_0 {v['chi2_0']:.1f}")
nums = dict(
    kernel=dict(y_star=ker["A"]["y_star"], z_star=ker["A"]["z_star"], s_star=ker["A"]["s_star"], D_min=ker["C"]["D_min"],
                y_m=ker["C"]["y_m"], nonelliptic_bands=ker["C"]["nonelliptic_bands"],
                TeVeS_k_over_Xi_min=ker["C"]["tev_es_k_over_Xi_min"], Bekenstein_k003_fG=ker["C"]["bekenstein_k003_fG"],
                envelope_solar_system=ker["D"]["solar_system"]),
    G1=g1, G1_words=q2["G1_word_by_fG_primary"], G1_all_rows=q2["rows"], G1_controls=q2["controls"],
    G2=gv["rows"], F_TM=gv.get("F_TM"), rb_posthoc=gv.get("rb_posthoc"), gates_from_sources=der["gates_from_sources"],
    clean_runs_pass=clean, twins_caught=twins)
json.dump(nums, open(os.path.join(HERE, "famF_numbers.json"), "w"), indent=1, default=float)
print("\nwrote famF_numbers.json;", "ALL CHECKS AND TWINS OK" if ok else "SOMETHING FAILED (see above)")
sys.exit(0 if ok else 1)
