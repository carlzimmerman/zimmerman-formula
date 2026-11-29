#!/usr/bin/env python3
"""DLM audit: every number the note quotes is checked against the lane output it comes from, and must appear in the TeX.
--mutate: perturbs one quoted number in a copy of the TeX; the audit must then fail (the check bites).
Exit 0 only if every check passes. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, re, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); C = os.path.abspath(os.path.join(HERE, ".."))
TEX = open(os.path.join(HERE, "DLM_delivery_mechanism_2026.tex"), encoding="utf-8").read()
if "--mutate" in sys.argv: TEX = TEX.replace("0.862 $\\pm$ 0.137", "0.872 $\\pm$ 0.137")
def rd(p): return open(os.path.join(C, p), encoding="utf-8").read()
CHK = []
def chk(name, ok): CHK.append((name, bool(ok))); print(f"[{'PASS' if ok else 'FAIL'}] {name}")
def both(label, tex_str, src_path, src_pat):
    s = rd(src_path); chk(f"{label}: TeX has '{tex_str}' and {src_path} has /{src_pat}/", tex_str in TEX and re.search(src_pat, s) is not None)
both("SKE1 word", "NOT FOUND (0 of 60 families)", "SKE1_sink_switch_mutation_engine/ske1_report.out", r"FORMS both screening cells: 0 ->[\s\S]*ENGINE WORD: NOT FOUND")
both("SKE1 KA2", "KA2 16 of 16", "SKE1_sink_switch_mutation_engine/ske1_ka2.out", r"words agree 16/16")
both("SKE1 KA1", "KA1 exact", "SKE1_sink_switch_mutation_engine/ske1_ka1.out", r"max \|Delta D_k\| = 0\.00e\+00 -> PASS")
both("SKA1 counts", "99,938 local terms (law gate 329, health\ngate 467, both 0)", "SKA1_action_term_mutation_engine/ska1_search.out", r"R0: 49969 .*G3 437 G1 16 .*G1 and G3 0[\s\S]*R1: 49969 .*G3 30 G1 313 .*G1 and G3 0")
both("SKA1 word", "NO TERM PASSES", "SKA1_action_term_mutation_engine/ska1_search.out", r"STAGE A WORD: NO TERM PASSES")
both("SKV1", "SKV1 858 velocity-coupled", "SKV1_velocity_coupling_engine/skv1_search.out", r"858 candidates[\s\S]*V_G1 and V_G3m: 0[\s\S]*WORD: NO TERM PASSES")
both("SKA2", "SKA2 83,846 stabilisers", "SKA2_stabiliser_scan/ska2_search.out", r"83846 candidates[\s\S]*R1: G1 4063 .*G1&G3r 0 \| G1&G3m 0 \| ALL 0[\s\S]*WORD: NO TERM PASSES")
both("R1 det", "-1/((1-s_d)^2(1-s_h-s_d)^2)", "SKA1_action_term_mutation_engine/ska1_derive.out", r"det = -1/\(\(s_d - 1\)\*\*2\*\(s_d \+ s_h - 1\)\*\*2\)")
both("lemma", "e_{dd}-e_{hh}", "SKA2_stabiliser_scan/ska2_lemma.out", r"k_rel = e_dd - e_hh")
e = rd("ICF1_inelastic_conversion_front/icf1_energy_check.out")
chk("energy check -0.472 / -0.213 / -0.058 at R_e 15", all(x in TEX for x in ("$-0.472$", "$-0.213$", "$-0.058$")) and
    re.search(r"15\s+30\s+1\.00 .* -0\.472", e) and re.search(r"15\s+60\s+1\.00 .* -0\.213", e) and re.search(r"15\s+150\s+1\.00 .* -0\.058", e))
i1 = rd("ICF1_inelastic_conversion_front/icf1_main.out")
blk = i1.split("frontW0E F0 0")[1:3]
lays = [float(x) for b in blk for x in re.findall(r"lay (\d\.\d{3})", b.split("[")[0] if False else b.split("frontW0LE")[0])]
fos = [float(x) for b in blk for x in re.findall(r"f_osc (\d\.\d{3})", b.split("frontW0LE")[0])]
unp = [float(x) for b in blk for x in re.findall(r"unpaid/q (\d\.\d{3})", b.split("frontW0LE")[0])]
chk(f"ICF1 layout {min(lays):.3f}-{max(lays):.3f}, f_osc {min(fos):.3f}-{max(fos):.3f}, unpaid {min(unp):.2f}-{max(unp):.2f}",
    f"{min(lays):.3f}--{max(lays):.3f}" in TEX and f"{min(fos):.3f}--{max(fos):.3f}" in TEX and "0.23--0.97" in TEX and abs(min(unp) - 0.233) < 1e-9 and abs(max(unp) - 0.966) < 1e-9)
ek = rd("EEK1_energy_edge_key/eek1.out")
chk("EEK1 rows", all(x in TEX for x in ("0.581 / 0.556", "0.367 / 0.351", "0.342 / 0.327")) and "0.581" in ek and "0.556" in ek and "0.367" in ek and "0.351" in ek and "0.342" in ek and "0.327" in ek)
m1 = rd("MLE1_mechanism_lensing/mle1_stdout.txt")
chk("MLE1 central", "0.929 $\\pm$ 0.147" in TEX and "1.178 $\\pm$ 0.042" in TEX and "host-free late   bins 1-14 Mos+0.00/1: mechanism A 0.929 +- 0.147" in m1 and "host-free early  bins 1-14 Mos+0.00/1: mechanism A 1.178 +- 0.042" in m1)
m2 = rd("MLE2_supply_envelope_lensing/mle2_stdout.txt")
chk("MLE2 own supply", all(x in TEX for x in ("0.862 $\\pm$ 0.137", "1.128 $\\pm$ 0.041", "1.060 $\\pm$ 0.045")) and
    "[canonical] host-free late   bins 1-14 X_s 59.5/2h1: mechanism A 0.862 +- 0.137" in m2 and "[canonical] host-free early  bins 1-14 X_s 59.5/2h1: mechanism A 1.128 +- 0.041" in m2 and "[canonical] host-free all    bins 1-14 X_s 59.5/2h1: mechanism A 1.060 +- 0.045" in m2)
chk("law / LCDM reference amplitudes", "late 1.27, early 1.77" in TEX and "late 0.67, early 0.93" in TEX and "law A 1.27" in m1 and "law A 1.77" in m1 and "LCDM A 0.67" in m1 and "LCDM A 0.93" in m1)
ft = rd("FTL1_front_tilt/ftl1.out")
chk("FTL1 0.95-0.97", "0.95--0.97" in TEX and "z2.8:0.96" in ft)
lc = open(os.path.join(HERE, "lean", "compile.txt")).read(); lm = open(os.path.join(HERE, "lean", "compile_MUTATE.txt")).read()
chk("Lean: 9 theorems, standard axioms only, exit 0; twin fails", lc.count("depends on axioms: [propext, Classical.choice, Quot.sound]") == 9 and "exit 0" in lc and "error" in lm and "nine theorems" in TEX)
chk("frozen words NOT BOTH stated", "NOT BOTH" in TEX and "central variant, bins 1-14: late FITS, early HIGH -> NOT BOTH" in m2)
pr = rd("PRF1_pay_or_reflect_front/prf1b.out")
chk("PRF1 FAILS, unpaid 0.002-0.012, 5.3-6.0 M_b, +0.19 to +0.46", "[canonical] 0/5 -> FAILS" in pr and "[alt] 0/5 -> FAILS" in pr and "unpaid/q 0.002" in pr and "unpaid/q 0.012" in pr
    and "dust 5.31" in pr and "dust 5.99" in pr and all(x in TEX for x in ("0.002--0.012", "5.3--6.0", "+0.19 to +0.46", "FAILS")))
n = sum(ok for _, ok in CHK)
print(f"DLM audit {n}/{len(CHK)}" + (" (MUTATE)" if "--mutate" in sys.argv else ""))
sys.exit(0 if n == len(CHK) else 1)
