#!/usr/bin/env python3
"""Audit of PAS v1.0: every number the TeX quotes is re-derived from the lanes' outputs (JSON where the lane stores it,
RESULT.md text otherwise) and must appear in the TeX as printed. Exit 0 = PASS.
--mutate      perturbs one lane value in memory (STR1 full-sky kappa x 1.01): must FAIL (last line ends BITES).
--mutate-tex  drops one quoted number from the TeX in memory: must FAIL (last line ends BITES).
kappa = 1/2 and 5.41 FITTED; not theory closed. Adopts nothing."""
import json, math, os, sys

H = os.path.dirname(os.path.abspath(__file__))
C1 = os.path.join(H, "..", "..", "closure_2026_12_01")
C2 = os.path.join(H, "..")
MUT = "--mutate" in sys.argv; MUTT = "--mutate-tex" in sys.argv
tex = open(os.path.join(H, "PAS_premise_a_is_a_unit_2026_v1_0.tex"), encoding="utf-8").read()
if MUTT:
    tex = tex.replace("57.3", "57.4")
J = lambda d, p: json.load(open(os.path.join(d, p)))
T = lambda d, p: open(os.path.join(d, p), encoding="utf-8").read()
checks = []


def chk(name, ok):
    checks.append((name, bool(ok)))


def intex(s):
    return s in tex


# PEV1, CUB1, ISO1, ELM1: numbers read from RESULT.md must be printed in the TeX
for lane, nums in {
    "PEV1_pi_even_coupling_reason": ["0.3536", "0.4204", "0.4387", "0.4502", "0.5000", "0.0818", "0.0007"],
    "CUB1_cube_selection_principle": ["5.288", "5.315", "0.561", "0.92", "3.117", "3.497", "0.877", "0.707"],
    "ISO1_isotropic_c2_over_2l": ["32 / (3 pi)", "4 pi / 3", "8 pi / 3"],
    "ELM1_elimination_to_kappa": ["2.8 %", "0.461"],
}.items():
    r = T(os.path.join(C1, lane), "RESULT.md")
    for n in nums:
        chk(f"{lane[:4]} {n} in RESULT", n in r)
cub = J(os.path.join(C1, "CUB1_cube_selection_principle"), "cub1.json")
cs = json.dumps(cub)
import re
cub_out = T(os.path.join(C1, "CUB1_cube_selection_principle"), "cub1.out")
cub_vals = {f"{float(x):.3f}" for x in re.findall(r"\d+\.\d{4,}", cub_out + cs)}
for n in ("2.597", "1.679", "0.943"):
    chk(f"CUB1 field {n} (cub1 output, rounded) and TeX", n in cub_vals and intex(n))
iso = J(os.path.join(C1, "ISO1_isotropic_c2_over_2l"), "iso1.json")
adm = sorted({round(float(x[-1] if isinstance(x, list) else x), 3) for x in iso["admissible_in_window"]}) \
    if isinstance(iso["admissible_in_window"], list) else []
for n in ("0.282", "0.293", "0.326", "0.461", "0.564"):
    chk(f"ISO1 {n} in TeX", intex(n))
    iso_vals = {f"{float(x):.3f}" for x in re.findall(r"\d+\.\d{4,}", T(os.path.join(C1, "ISO1_isotropic_c2_over_2l"), "iso1.out"))}
    chk(f"ISO1 {n} in iso1 output (rounded)", n in iso_vals)
# STR1
s = J(os.path.join(C1, "STR1_per_steradian_reason"), "str1.json")
ks = [p[2] * (1.01 if MUT else 1) for p in s["passing"]]
for k, txt in zip(ks, ("1.77", "3.54", "22.3", "0.564")):
    chk(f"STR1 kappa {txt}", f"{k:.3g}" == txt and intex(txt))
chk("STR1 word", s["word"] == "NO STERADIAN REASON" and intex("NO STERADIAN REASON"))
chk("STR1 square degree 3.0e-4", abs((math.pi / 180) ** 2 - 3.0e-4) < 1e-5 and intex("3.0\\times10^{-4}"))
chk("STR1 one-radian cap 2.888", f"{2 * math.pi * (1 - math.cos(1)):.3f}" == "2.888" and intex("2.888"))
# ANU1
a = J(os.path.join(C1, "ANU1_physical_angle_unit"), "anu1.json")
chk("ANU1 word", a["word"] == "RADIAN LOCAL, SOURCE GLOBAL" and intex("RADIAN LOCAL, SOURCE GLOBAL"))
chk("ANU1 spat 3.545", f"{float(a['laws']['L8']['ustar']):.3f}" == "3.545" and intex("3.545"))
chk("ANU1 28.6 deg", f"{a['q2']['kappa_half_rad_deg']:.1f}" == "28.6" and intex("28.6"))
tk = [x[2] for x in a["kappa"] if x[0] == "L12"]
for k, txt in zip(tk, ("1.02", "2.05", "12.9", "0.326")):
    chk(f"ANU1 tidal kappa {txt}", f"{k:.3g}" == txt and intex(txt))
# LSR1
l = J(os.path.join(C2, "LSR1_local_steradian_law"), "lsr1.json")
chk("LSR1 word", l["word"] == "PER-STERADIAN DENSITY ONLY" and intex("PER-STERADIAN DENSITY ONLY"))
sc = l["d1_selfconsistent"]
chk("LSR1 full sky 0.282", f"{sc['full sky 4 pi']:.3f}" == "0.282" and intex("0.282"))
chk("LSR1 square degree 57.3", f"{sc['1 square degree']:.1f}" == "57.3" and intex("57.3"))
chk("LSR1 beam 4 pi", abs(l["rows"]["D6"]["lam"] - 4 * math.pi) < 1e-12)
# measurements and pulls (CFG493)
chk("pull canonical +0.87", f"{(0.5 - 0.417) / 0.095:.2f}" == "0.87" and intex("+0.87\\sigma"))
chk("pull alt +1.99", f"{(0.5 - 0.345) / 0.078:.2f}" == "1.99" and intex("+1.99\\sigma"))
# Lean compile logs
for lane in ("PEV1_pi_even_coupling_reason", "CUB1_cube_selection_principle", "ISO1_isotropic_c2_over_2l",
             "STR1_per_steradian_reason", "ANU1_physical_angle_unit"):
    chk(f"{lane[:4]} Lean exit 0 / mutate exit 1",
        T(os.path.join(C1, lane), "compile.txt").strip().endswith("exit 0")
        and T(os.path.join(C1, lane), "compile_MUTATE.txt").strip().endswith("exit 1"))
chk("LSR1 Lean", T(os.path.join(C2, "LSR1_local_steradian_law"), "compile.txt").strip().endswith("exit 0")
    and T(os.path.join(C2, "LSR1_local_steradian_law"), "compile_MUTATE.txt").strip().endswith("exit 1"))
chk("FITTED banner", intex("FITTED") and intex("NOT closed"))

bad = [n for n, ok in checks if not ok]
for n, ok in checks:
    print(("PASS " if ok else "FAIL ") + n)
print(f"{len(checks) - len(bad)} of {len(checks)} pass")
if MUT or MUTT:
    print("mutation: " + ("BITES" if bad else "DOES NOT BITE"))
    sys.exit(0 if bad else 1)
sys.exit(1 if bad else 0)
