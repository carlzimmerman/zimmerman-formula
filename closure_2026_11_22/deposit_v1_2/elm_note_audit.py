#!/usr/bin/env python3
"""Quote audit for the 2026-11-21 elimination note: every number the TeX quotes is checked against the lane output
it comes from, and is checked to appear in the TeX. Exit 1 on any failure. --mutate checks that a changed source
value is caught. Version 1.1 (2026-11-22) adds GLR1's numbers (against its .json / .out / RESULT.md files), its criteria
sha256 and the Lean compile logs of lean/GLR1.lean and its failing twin; --mutate-glr1 checks that a changed GLR1 source
value is caught. CLA2 (clumpy assembly, folded in 2026-11-22): its criteria sha256, every CLA2 number the TeX quotes
against cla2_grade / cla2_posthoc_P1 / cla2_setup .out and .json and RESULT.md, and its words; --mutate-cla2 checks that a
changed CLA2 source value is caught. Version 1.2 (2026-11-22, folder closure_2026_11_22/deposit_v1_2; the v1.1 lanes are read
from closure_2026_11_21) adds RAD1, STP1, DSW1, SHK1, SHK2 and DTR1 (closure_2026_11_22): each lane's criteria sha256
against its FROZEN_SHA256.txt (and its own json), every quoted number against the lane's .json / .out / RESULT.md, the
lane words, and the Lean compile logs of RAD1, STP1, DSW1 and SHK1 (main exit 0, twin exit 1 with an error inside a
mutant); --mutate-rad1, --mutate-stp1, --mutate-dsw1, --mutate-shk1, --mutate-shk2 and --mutate-dtr1 each change one
source value of that lane and must be caught. SHK3 (heat-free held phase, added to the v1.2 kit on 2026-11-22): its criteria
sha256, every quoted number against shk3_grade.json / shk3_diag_*.json / the A1 run json files, its words and the lead's
re-run line; --mutate-shk3 changes one SHK3 source value and must be caught. kappa = 1/2 FITTED; not theory closed."""
import hashlib, json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__)); L = os.path.join(HERE, "..", "..", "closure_2026_11_21")
TEX = open(os.path.join(HERE, "ELM_halo_mechanism_elimination_2026.tex"), encoding="utf-8").read()
J = lambda p: json.load(open(os.path.join(L, p)))
T = lambda p: open(os.path.join(L, p), encoding="utf-8").read()
MUT = "--mutate" in sys.argv
MUTG = "--mutate-glr1" in sys.argv
MUTC = "--mutate-cla2" in sys.argv

cbk = J("SCR1_black_hole_bookkeeping_dwarf_checks/cbk1.json")
bh1 = J("SCR1_black_hole_bookkeeping_dwarf_checks/bhl1.json")
bh2 = J("SCR1_black_hole_bookkeeping_dwarf_checks/bhl2.json")
dwf = J("SCR1_black_hole_bookkeeping_dwarf_checks/dwf1.json")
rrg = T("RRG1_rearrangement_budget/rrg1_budget.out")
csk = T("CSK1_caustic_count_key/csk1_grade.out")
jnc = T("JNC1_which_junction/RESULT.md")
cpf = T("CPF1_clock_past_the_fold/cpf1_screen.out")
cpfr = T("CPF1_clock_past_the_fold/RESULT.md")
if MUT:
    cbk["primary"]["sigma"]["union3"] += 0.2

rows = []
def chk(label, value, fmt, tex_str=None):
    s = fmt.format(value)
    t = tex_str if tex_str is not None else s
    rows.append((label, s, t, t in TEX))
def has(label, src_text, s, tex_s=None):
    rows.append((label, s, tex_s or s, (s in src_text) and ((tex_s or s) in TEX)))

p = cbk["primary"]; sg = p["sigma"]; L0 = cbk["LCDM"]
chk("CBK1 primary PP/U3/DY5", (sg["pantheonplus"], sg["union3"], sg["desy5sn"]), "{0[0]:.1f} / {0[1]:.1f} / {0[2]:.1f}")
chk("CBK1 LCDM", (L0["pantheonplus"], L0["union3"], L0["desy5sn"]), "{0[0]:.2f} / {0[1]:.2f} / {0[2]:.2f}")
chk("CBK1 min over cases", min(min(c["sigma"].values()) for c in cbk["cases"]), "{:.2f}")
chk("CBK1 Omega_conv primary", p["Omega_conv"], "{:.3f}")
chk("CBK1 w0", p["w0"], "{:.3f}", "$-0.759$")
chk("CBK1 wa", p["wa"], "{:.3f}", "$+0.550$")
oc = [c["Omega_conv"] for c in cbk["cases"]]; om = [c["Om_today"] for c in cbk["cases"]]
chk("CBK1 Omega_conv range", (min(oc), max(oc)), "{0[0]:.3f}--{0[1]:.3f}")
chk("CBK1 matter today", (min(om), max(om)), "{0[0]:.2f}--{0[1]:.2f}")
rows.append(("CBK1 word", cbk["word"], "EXCLUDED BY DESI", cbk["word"] == "EXCLUDED BY DESI" and "EXCLUDED BY DESI" in TEX))
rows.append(("CBK1 36 cases", len(cbk["cases"]), "36", len(cbk["cases"]) == 36 and "36 cases" in TEX))
t = bh1["tests"]
chk("BHL1 rho canonical", t["canonical"]["T1_rho"], "{:+.3f}")
chk("BHL1 rho alt", t["alt"]["T1_rho"], "{:+.3f}", "$-0.095$")
chk("BHL1 noise", t["canonical"]["K3_mean_abs_rho_shuffled"], "{:.2f}")
rows.append(("BHL1 counts", (bh1["n_matched"], bh1["n_measured_used"], bh1["frac_E27_ge_1"]), "12, 8, 11 of 12",
             bh1["n_matched"] == 12 and bh1["n_measured_used"] == 8 and bh1["frac_E27_ge_1"] == [11, 12] and "11 of 12" in TEX))
rows.append(("BHL1 word", bh1["word_T1"], "NO BLACK-HOLE SIGNAL", bh1["word_T1"] == "NO BLACK-HOLE SIGNAL" and "NO BLACK-HOLE SIGNAL" in TEX))
b2 = {r["sparc"]: r for r in bh2["rows"]}
chk("BHL2 NGC300 firm", b2["NGC0300"]["E_firm_10.04"], "{:.2f}")
chk("BHL2 NGC7793 firm", b2["NGC7793"]["E_firm_10.04"], "{:.1f}")
chk("BHL2 NGC300 best", b2["NGC0300"]["E_best_10.04"], "{:.5f}")
chk("BHL2 NGC7793 best", b2["NGC7793"]["E_best_10.04"], "{:.3f}")
rows.append(("BHL2 word", bh2["word"], "CENTRAL HOLE CAN PAY ON PAPER", bh2["word"] == "CENTRAL HOLE CAN PAY ON PAPER" and bh2["word"] in TEX))
for f in ("canonical", "alt"):
    rows.append((f"DWF1 n {f}", dwf["footings"][f]["n"], "120", dwf["footings"][f]["n"] == 120 and "n = 120" in TEX))
k = {f: dwf["footings"][f]["keys"] for f in ("canonical", "alt")}
chk("DWF1 SB", (k["canonical"]["K1_outer"]["partial_rho"], k["alt"]["K1_outer"]["partial_rho"]), "${0[0]:+.2f}$ / ${0[1]:+.2f}$")
chk("DWF1 gas", (k["canonical"]["K2_outer"]["partial_rho"], k["alt"]["K2_outer"]["partial_rho"]), "${0[0]:+.2f}$ / ${0[1]:+.2f}$", "$-0.17$ / $-0.20$")
chk("DWF1 size", (k["canonical"]["K3_outer"]["partial_rho"], k["alt"]["K3_outer"]["partial_rho"]), "${0[0]:+.2f}$ / ${0[1]:+.2f}$", "$-0.14$ / $-0.16$")
ps = [v["p"] for f in k for kk, v in k[f].items() if kk.endswith("outer")]
chk("DWF1 p range", (min(ps), max(ps)), "{0[0]:.3f} to {0[1]:.2f}")
rows.append(("DWF1 words", "WEAK", "WEAK", all(v["word"] == "WEAK" for f in k for kk, v in k[f].items() if kk.endswith("outer"))))
has("RRG1 phi k2 top", rrg, "+0.4451", "$+0.4451$"); has("RRG1 phi k2 bottom", rrg, "-0.1019", "$-0.1019$")
has("RRG1 phi k3 top", rrg, "+0.3018", "$+0.3018$"); has("RRG1 phi k3 bottom", rrg, "-0.0786", "$-0.0786$")
has("RRG1 words", rrg, "[canonical] k 2: MIXED; k 3: REARRANGEMENT ALLOWED", "REARRANGEMENT ALLOWED")
has("RRG1 keys", rrg, "NO KEY PASSES")
has("CSK1 H9 k2", csk, "min 0.6778 vs E4 1.004", "0.678"); has("CSK1 H9 k3", csk, "min 0.5309 vs E4 1.004", "0.531")
has("CSK1 H7 k2", csk, "forest lenient max 0.6528", "0.653"); has("CSK1 H7 k3", csk, "forest lenient max 0.4918", "0.492")
has("CSK1 tilt k2", csk, "r_k = 1.0382", "1.038"); has("CSK1 tilt k3", csk, "r_k = 1.0794", "1.079")
has("CSK1 orbit key", csk, "K2-N ratio 0.8472", "0.847")
has("JNC1 FZS1 excluded", jnc, "EXCLUDED BY T2"); has("JNC1 lane word", jnc, "NOT DECIDABLE FROM THE ACTION")
has("JNC1 rows canonical", jnc, "1689 of 1690"); has("JNC1 rows alt", jnc, "1784 of 1790")
has("JNC1 conservation", jnc, "4e-16", "4\\times10^{-16}")

has("CPF1 Q_ta ramp/once", cpf, "Q_ta = 1.1208 (ramp) / 1.5835 (at once)", "1.1208")
has("CPF1 self-gravity", cpf, "self-gravity bracket 1.727", "1.727")
has("CPF1 law range canonical", cpfr, "7.4-21.4 M_b (canonical) / 8.2-23.6 (alt)", "7.4--21.4")
has("CPF1 D range", cpfr, "D = N / C_law <= 0.081-0.234", "0.081--0.234")
has("CPF1 line", cpf, "blocked(<0.794)", "0.794")
has("CPF1 all blocked", cpfr, "BLOCKED in all 16 KiDS cells per footing", "all 16 KiDS cells")
has("CPF1 word", cpfr, "NOT CONSTRUCTIBLE (charge)")
has("CPF1 mu range", cpf, "26.5 per Mpc", "26.5")
has("CPF1 pressure", cpf, "3.930e+04", "3.9\\times10^{4}")
has("CPF1 jump", cpfr, "jumps by 1.2657", "jumps by 1.27")
rows.append(("CPF1 inventory", "24", "24 completions", "24 completions" in TEX and "Size: 24 completions tried" in open(os.path.join(L, "CPF1_clock_past_the_fold/INVENTORY.md")).read()))
has("CPF1 retained", cpfr, "0.23-0.73", "0.23--0.73")

hyf = T("HYF1_hybrid_junction_forest/hyf1b_grade.out"); hym = T("HYF1_hybrid_junction_forest/hyf1b_grade_MUTATE.out")
for lab, src, tx in [("HYF1 H2 can", "H2  : D 0.17621  SE 0.0327", "0.17621 (0.0327)"), ("HYF1 H2 alt", "H2  : D 0.22184  SE 0.0306", "0.22184 (0.0306)"),
                     ("HYF1 H3 can", "H3  : D 0.063466  SE 0.0138", "0.063466 (0.0138)"), ("HYF1 H3 alt", "H3  : D 0.07499  SE 0.0108", "0.07499 (0.0108)"),
                     ("HYF1 Ec3 can", "Ec3 : D 0.51203  SE 0.0489", "0.51203 (0.0489)"), ("HYF1 Ec3 alt", "Ec3 : D 0.69096  SE 0.0516", "0.69096 (0.0516)"),
                     ("HYF1 word2", "lane word H2: HYBRID HOLDS THE FOREST AT CAUSTIC 2", "HYBRID HOLDS THE FOREST AT CAUSTIC 2"),
                     ("HYF1 word3", "lane word H3: HYBRID HOLDS THE FOREST AT CAUSTIC 3", "HYBRID HOLDS THE FOREST AT CAUSTIC 3"),
                     ("HYF1 lam can", "H2   brackets (12-bin est.): lam_x0.5 0.5992", "0.5992"), ("HYF1 lam alt", "H2   brackets (12-bin est.): lam_x0.5 0.4211", "0.4211")]:
    has(lab, hyf, src, tx)
rows.append(("HYF1 no failures", "failures none x6", "", hyf.count("failures none; missing brackets none") == 6))
rows.append(("HYF1 control exact", "rel_D 0.0", "", hyf.count('"rel_D": 0.0, "rel_SE": 0.0') == 2))
has("HYF1 MU can", hym, "rel -0.8761, -9.18 SE", "$-0.8761$"); has("HYF1 MU alt", hym, "rel -0.8915, -11.94 SE", "$-0.8915$")
rows.append(("abstract 4 to 14", "1/0.234..1/0.073", "4 to 14", round(1/0.234) == 4 and round(1/0.073) == 14 and "about 4 to 14 times" in TEX))
rows.append(("abstract D range", "0.063..0.222", "0.063--0.222", "0.063$--0.222" in TEX))

# ---- GLR1 (version 1.1) ----
TEX = " ".join(TEX.split())   # GLR1 checks read the TeX with line breaks folded to spaces (v1.0 checks ran above)
G = "GLR1_held_charge_gas_loss_response/"
gder = J(G + "glr1_derive.json"); gsh = J(G + "glr1_shells.json"); ggr = J(G + "glr1_grade.json"); gpb = J(G + "glr1_partB.json")
gdero = T(G + "glr1_derive.out"); gsho = T(G + "glr1_shells.out"); ggro = T(G + "glr1_grade.out"); gpbo = T(G + "glr1_partB.out")
gmuo = T(G + "glr1_grade_MUTATE.out"); gsmo = T(G + "glr1_shells_MUTATE.out"); gdmo = T(G + "glr1_derive_MUTATE.out")
gres = T(G + "RESULT.md")
if MUTG:
    ggr["footings"]["canonical"]["B"]["PF"]["G1"]["classes"]["MW ultra-faint"]["median"] += 0.01
crit = hashlib.sha256(open(os.path.join(L, G + "FROZEN_CRITERIA.md"), "rb").read()).hexdigest()
frz = T(G + "FROZEN_SHA256.txt").split()[0]
rows.append(("GLR1 criteria sha256", crit, frz, crit == frz == ggr["criteria_sha256"] and crit[:8] in TEX and crit[-7:] in TEX))
rows.append(("GLR1 derivation all pass", gder["all_pass"], "D1-D7 PASS", gder["all_pass"] is True and all(c["ok"] for c in gder["checks"].values())))
has("GLR1 unique root", gdero, "one positive root s = sqrt(y)*sqrt(y + 4)/2 - y/2", "positive root: the law, uniquely")
has("GLR1 r_eq", gdero, "r_eq = sqrt(X (1 + X)) r_M", "r_{\\rm eq} = r_M\\sqrt{X(1+X)}")
has("GLR1 ratio", gdero, "r_eq'/r_eq = sqrt((X + f)/(f (1 + X))) (residual 0)", "\\sqrt{\\frac{X+f}{f\\,(1+X)}}")
has("GLR1 ratio limits", gdero, "X -> 0: 1; X -> oo: 1/sqrt(f)", "$1/\\sqrt f$")
has("GLR1 push", gdero, "A = a0 s/(1 - s): residual 0", "A = a_0\\,\\frac{s}{1-s}")
has("GLR1 ratchet", gdero, "[mu_out, mu_out, mu_in, mu_in", "\\mu_K(n) = \\mu_{\\rm in}")
has("GLR1 f_crit limit", gdero, "f_crit limits X -> 0: 0, X -> oo: 1/3", "runs from 0 to 1/3")
s3 = gsh["KA"]["KA-S3"]
for r, tx in zip(s3["rows"], ("$-0.0019$", "$-0.0041$", "$+0.0004$")):
    chk(f"GLR1 KA-S3 c0y {r['c0y']:g}", r["QPF_dev"], "${:+.4f}$", tx)
rows.append(("GLR1 KA-S3 within 0.4 %", max(abs(r["QPF_dev"]) for r in s3["rows"]), "0.4\\,\\%",
             round(100 * max(abs(r["QPF_dev"]) for r in s3["rows"]), 1) == 0.4 and "0.4\\,\\%" in TEX and s3["pass_"] is True))
for nr in ("+1.984", "+0.909", "+0.030"):
    has(f"GLR1 KA-S3 NR {nr}", gsho, f"(NR would be {nr})", f"${nr}$")
has("GLR1 ramp", gsho, "f 0.1, ramp 50 T_osc", "ramped over 50 oscillation times")
chk("GLR1 impulsive frac", (gsh["frac_outward"], gsh["frac_belowNR"]), "{0[0]:.3f} of cells, charge inside $R_{{12}}$ down in {0[1]:.3f}",
    "1.000 of cells, charge inside $R_{12}$ down in 1.000")
rows.append(("GLR1 impulsive word", gsh["impulsive_puff"], "PUFF IN THE MEAN", gsh["impulsive_puff"] is True and "-> PUFF IN THE MEAN" in gsho and "PUFF IN THE MEAN" in TEX))
has("GLR1 clip cells", gsho, "clip): 154 / 272", "154 of 272")
has("GLR1 first crossing", gsho, "first shell crossing at t/Tdyn: median 6.40", "6.40 dynamical times")
has("GLR1 Q at crossing", gsho, "Q12(cross)/Q_PF" if False else "/ Q_PF: median 0.239", "0.239 of the slow edge")
for ka in ("KA-S2", "KA-T2", "KA-T"):
    rows.append((f"GLR1 {ka} fails", gsh["KA"][ka]["pass_"], "FAIL", gsh["KA"][ka]["pass_"] is False and f"{ka} FAIL" in gsho and ka in TEX))
rows.append(("GLR1 KA-S1 passes", gsh["KA"]["KA-S1"]["pass_"], "PASS", gsh["KA"]["KA-S1"]["pass_"] is True))
has("GLR1 lane word", gres, "**NO VERDICT**: known answers KA-S2, KA-T and KA-T2 fail", "\\textbf{NO VERDICT}")
has("GLR1 derived word", gres, "**DERIVED: PUFF (EXACT)**", "\\textbf{DERIVED: PUFF (EXACT)}")
F = ggr["footings"]
cls = ("MW ultra-faint", "bright M31", "MW classical")
for edge in ("PF", "PI"):
    for c in cls:
        a, b = (F[f]["B"][edge]["G1"]["classes"][c] for f in ("canonical", "alt"))
        if a["label"] != b["label"]:
            rows.append((f"GLR1 G1 {edge} {c} label", (a["label"], b["label"]), "same", False)); continue
        chk(f"GLR1 G1 {edge} {c}", (a["median"], b["median"], a["label"]), "${0[0]:+.3f}$ / ${0[1]:+.3f}$ {0[2]}")
    for gk in ("G4a", "G4b", "G5"):
        rows.append((f"GLR1 {gk} {edge}", [F[f]["B"][edge][gk]["verdict"] for f in F], "", all(F[f]["B"][edge][gk]["verdict"] == {"G4a": "PASS"}.get(gk, "FAIL") for f in F)))
    rows.append((f"GLR1 state {edge}", [F[f]["edge_states"][edge] for f in F], "FAILS", all(F[f]["edge_states"][edge] == "FAILS" for f in F)))
rows.append(("GLR1 PF G2/G3 NOT EVALUABLE", "", "NOT EVALUABLE", all(F[f]["B"]["PF"][k]["verdict"] == "NOT EVALUABLE" for f in F for k in ("G2", "G3m", "G3r"))))
rows.append(("GLR1 PI G2/G3 FAIL", "", "FAIL", all(F[f]["B"]["PI"][k]["verdict"] == "FAIL" for f in F for k in ("G2", "G3m", "G3r"))))
pw = [v for f in F for v in F[f]["B"]["PI"]["power"]["rates"].values()]
chk("GLR1 PI power", (min(pw), max(pw)), "power {0[0]:.2f}--{0[1]:.2f}")
nr = F["canonical"]["B"]["NR"]["G1"]["classes"]
chk("GLR1 NR G1 canonical", tuple(nr[c]["median"] for c in cls), "${0[0]:+.3f}$ / ${0[1]:+.3f}$ / ${0[2]:+.3f}$")
rows.append(("GLR1 NR reproduced", "max |d| 0.0e+00 x2", "", ggro.count("over 57 rows: max |d| 0.0e+00") == 2))
rows.append(("GLR1 label", [F[f]["label"] for f in F], "HISTORY DOES NOT CLOSE THEM",
             all(F[f]["label"] == "HISTORY DOES NOT CLOSE THEM" for f in F) and "HISTORY DOES NOT CLOSE THEM" in TEX))
rows.append(("GLR1 consequence", "", "NR's CLASS-LEVEL SUCCESS IS LOST",
             all(v == "NR's CLASS-LEVEL SUCCESS IS LOST" for f in F for v in F[f]["consequence"].values()) and "NR's CLASS-LEVEL SUCCESS IS LOST" in TEX))
has("GLR1 hosted excess", gres, "+0.3 to +0.6 dex", "$+0.3$ to $+0.6$ dex excess")
rows.append(("GLR1 Part B words", gpb["words"] if len(str(gpb["words"])) < 200 else "words", "SIGN RIGHT / DEGENERATE WITH F_b",
             "SIGN RIGHT wherever e > 0 (True)" in gpbo and "'NO EFFECT'" in gpbo and "'HURTS'" in gpbo and "DEGENERATE WITH F_b" in gpbo
             and "degenerate with $F_b$" in TEX and "no effect to hurts" in TEX))
has("GLR1 M1", gsmo, "charge-weighted median radius moved out in 0.860; time-averaged charge inside R12 <= pre-loss in 0.566 -> NOT PUFF", "NOT PUFF, 0.860 / 0.566")
has("GLR1 M1 derive", gdmo, "no held equilibrium for charge that moves out", "removes the held equilibrium")
has("GLR1 M2", gmuo, "shift vs PF MW ultra-faint -0.629, bright M31 -0.329, MW classical -0.292", "$-0.629$ / $-0.329$ / $-0.292$")
has("GLR1 M2 word", gmuo, "derived word STALL -> BITES", "stalls the shells")
# Lean certificate (lean/GLR1.lean and its twin)
lc = open(os.path.join(HERE, "lean", "compile.txt"), encoding="utf-8").read()
lm = open(os.path.join(HERE, "lean", "compile_MUTATE.txt"), encoding="utf-8").read()
lsrc = open(os.path.join(HERE, "lean", "GLR1.lean"), encoding="utf-8").read()
nthm = len(re.findall(r"^theorem ", lsrc, re.M))
rows.append(("Lean main: exit 0, no error, no sorry", "", "exit 0",
             lc.strip().endswith("exit 0") and "error" not in lc and "sorry" not in lc and "sorry" not in lsrc
             and lc.count("depends on axioms: [propext, Classical.choice, Quot.sound]") == nthm == 8 and "GLR1.lean, 8 theorems" in TEX))
msrc = open(os.path.join(HERE, "lean", "GLR1_MUTATE.lean"), encoding="utf-8").read()
mut_names = re.findall(r"^theorem (M_\w+)", msrc, re.M)
starts = [i + 1 for i, l in enumerate(msrc.splitlines()) if l.startswith("theorem M_")] + [10 ** 9]
err_lines = [int(m) for m in re.findall(r"GLR1_MUTATE\.lean:(\d+):\d+: error", lm)]
each = all(any(starts[i] <= e < starts[i + 1] for e in err_lines) for i in range(len(mut_names)))
rows.append(("Lean twin: exit 1, every mutant fails", (len(mut_names), len(err_lines)), "ten mutants",
             lm.strip().endswith("exit 1") and len(mut_names) == 10 and each and min(err_lines) >= starts[0] and "all ten mutants" in TEX))

# ---- CLA2 (version 1.1, clumpy assembly) ----
C = "CLA2_clumpy_assembly_clean/"
cgr = J(C + "cla2_grade.json"); cp1 = J(C + "cla2_posthoc_P1.json"); cdr = J(C + "draws.json")
cgro = T(C + "cla2_grade.out"); cp1o = T(C + "cla2_posthoc_P1.out"); csuo = T(C + "cla2_setup.out")
cres = T(C + "RESULT.md"); camd = T(C + "AMENDMENTS.md"); c1res = T("CLA1_clumpy_assembly_inner_halo/RESULT.md")
if MUTC:
    cgr["cells"]["canonical|9.4|z0.0|k2"]["H"]["D"] += 0.01
ccrit = hashlib.sha256(open(os.path.join(L, C + "FROZEN_CRITERIA.md"), "rb").read()).hexdigest()
cfrz = T(C + "FROZEN_SHA256.txt").split()[0]
rows.append(("CLA2 criteria sha256", ccrit, cfrz, ccrit == cfrz == cgr["criteria_sha256"] and f"\\texttt{{{ccrit[:8]}...{ccrit[-7:]}}}" in TEX))
rows.append(("CLA2 amendments A1-A5 before numbers, P1 post hoc", "", "A1--A5; P1",
             all(f"## A{i} (before any graded number" in camd for i in range(1, 6)) and "## P1 (POST HOC" in camd
             and "amendments A1--A5" in TEX and "P1 is post hoc" in TEX))
rows.append(("CLA2 lane word", cgr["lane_word"], "NO VERDICT", all(cgr["lane_word"][f] == "NO VERDICT" for f in ("canonical", "alt"))
             and "\\textbf{The lane word as frozen is NO VERDICT on both footings.}" in TEX and "NO VERDICT on both footings" in TEX))
rows.append(("CLA2 KA6 / KA4 fail, KA1-3 pass", cgr["known_answers"], "", cgr["known_answers"] == {"KA1": True, "KA2": True, "KA3": True, "KA6": False, "KA4": False}
             and "KA6 (mass gate: >= 1 passing run at 9.0, 9.4, 10.45) FAIL" in cgro and cgr["passed"]["9.0"] == [] and "KA6" in TEX and "KA4" in TEX))
has("CLA2 KA4 9.4 slope", cgro, "KA4 mass 9.4: median c / Duffy 1.258, median slope -2.33 -> FAIL", "is $-2.33$, outside the window [$-2.3$, $-1.3$]")
has("CLA2 KA4 10.45 slope", cgro, "KA4 mass 10.45: median c / Duffy 0.862, median slope -2.09 -> PASS", "10.45 passes ($-2.09$)")
cv = cgr["convergence"]
nr_ = [cv[k]["mean_rF"] for k in cv if k.startswith("N x1.95")]; er_ = [cv[k]["mean_rF"] for k in cv if k.startswith("eps")]
chk("CLA2 N pair range", (100 * min(nr_), 100 * max(nr_)), "${0[0]:+.1f}$ to ${0[1]:+.1f}$\\,\\%", "by $-1.4$ to $+7.8$\\,\\%")
chk("CLA2 softening pair range", (100 * max(er_), 100 * min(er_)), "${0[0]:+.1f}$ to ${0[1]:+.1f}$\\,\\%", "by $-7.8$ to $-12.9$\\,\\%")
rows.append(("CLA2 N pair ok, softening fails at k 3 only", "", "",
             all(cv[k]["ok"] for k in cv if k.startswith("N x1.95")) and [k for k in cv if not cv[k]["ok"]] == ["eps / 1.5|z0.0|k3", "eps / 1.5|z0.3|k3"]
             and "fails at $k = 3$" in TEX))
rows.append(("CLA2 NOT RESOLVED", cgr["convergence_pass"], "NOT RESOLVED", cgr["convergence_pass"] is False and "convergence: FAIL -> NOT RESOLVED" in cgro and "\\textbf{NOT RESOLVED}" in TEX))
rows.append(("CLA2 amount words", cgr["words"], "", cgr["words"] == {"canonical": "HIERARCHICAL ASSEMBLY DELIVERS", "alt": "DELIVERS EXCEPT DWARFS"}
             and "\\textbf{HIERARCHICAL ASSEMBLY DELIVERS}" in TEX and "\\textbf{DELIVERS EXCEPT DWARFS}" in TEX))
rows.append(("CLA2 alt three 9.4 cells below 0.794", "", "three 9.4 cells", "[alt] H: D 0.766-0.924, f_k 0.813-0.957; cells < 0.794: [(9.4, 0.0, 2), (9.4, 0.0, 3), (9.4, 0.3, 2)]" in cgro
             and sorted(k for k, v in cgr["cells"].items() if k.startswith("alt") and v["H"]["D"] < 0.794) == ["alt|9.4|z0.0|k2", "alt|9.4|z0.0|k3", "alt|9.4|z0.3|k2"]
             and "three 9.4 cells below 0.794" in TEX))
rows.append(("CLA2 S control STILL SHORT", "", "STILL SHORT", all(f"[{f}] amount word (H): {cgr['words'][f]}; S control word: STILL SHORT" in cgro for f in ("canonical", "alt"))
             and "is \\textbf{STILL SHORT} on both footings" in TEX))
mu = cgr["mutate"]
rows.append(("CLA2 MUTATE bites", mu, "", mu["canonical"]["applicable"] == "MU2" and mu["canonical"]["MU2_S_for_H"] == "STILL SHORT" and mu["canonical"]["bites"] is True
             and mu["alt"]["applicable"] == "MU1" and mu["alt"]["MU1_supply_x2p5"] == "OVERSUPPLIED" and mu["alt"]["bites"] is True
             and "$S$ in place of $H$ gives STILL SHORT" in TEX and "supply times 2.5 gives OVERSUPPLIED" in TEX))
ce = cgr["cells"]
for f in ("canonical", "alt"):
    for m in ("9.4", "10.45"):
        for z in ("0.0", "0.3"):
            c2, c3 = ce[f"{f}|{m}|z{z}|k2"], ce[f"{f}|{m}|z{z}|k3"]
            if not (c2["H"]["n"] == {"9.4": 4, "10.45": 3}[m] == c3["H"]["n"]):
                rows.append((f"CLA2 n {f} {m} {z}", c2["H"]["n"], "", False))
            s = (f"{f} & {m} & {z.rstrip('0').rstrip('.') or '0'} & {c2['H']['D']:.3f} / {c2['S']['D']:.3f} / {c2['H']['D_ref']:.3f} & "
                 f"{c3['H']['D']:.3f} / {c3['S']['D']:.3f} / {c3['H']['D_ref']:.3f} & ")
            s += (f"{c2['H']['f']:.3f} / {c3['H']['f']:.3f} ({c2['S']['f']:.3f} / {c3['S']['f']:.3f}) \\\\" if f == "canonical" else "as canonical \\\\")
            rows.append((f"CLA2 table {f} {m} z {z}", s[:60], "row", s in TEX))
dfa = max(abs(ce[k.replace("canonical", "alt")]["H"]["f"] - ce[k]["H"]["f"]) for k in ce if k.startswith("canonical"))
dfs = max(abs(ce[k.replace("canonical", "alt")]["S"]["f"] - ce[k]["S"]["f"]) for k in ce if k.startswith("canonical"))
rows.append(("CLA2 alt f equal to canonical to 0.001", (dfa, dfs), "0.001", max(dfa, dfs) < 0.001 and "equal the canonical ones to 0.001" in TEX))
fH = [v["H"]["f"] for v in ce.values()]; fS = [v["S"]["f"] for v in ce.values()]
chk("CLA2 f_k H range", (min(fH), max(fH)), "{0[0]:.2f}--{0[1]:.2f} in every $H$ cell", "0.81--0.96 in every $H$ cell")
chk("CLA2 f_k S range", (min(fS), max(fS)), "($S$: {0[0]:.2f}--{0[1]:.2f})")
rows.append(("CLA2 abstract f range", "", "(0.81--0.96)", "(0.81--0.96) has crossed 2 or 3 times" in TEX))
rat = [v["H"]["D"] / v["S"]["D"] for v in ce.values()]
chk("CLA2 H over S", (min(rat), max(rat)), "{0[0]:.1f} to {0[1]:.1f} times", "1.3 to 2.6 times")
rows.append(("CLA2 H over S in abstract and section", "", "", TEX.count("1.3 to 2.6 times") == 2))
rows.append(("CLA2 gate-passing runs 4 / 3 of 16", cgr["passed"], "4 of 16 and 3 of 16",
             len(cgr["passed"]["9.4"]) == 4 and len(cgr["passed"]["10.45"]) == 3 and "only 4 / 16 (9.4) and 3 / 16 (10.45) runs passed the 0.10 dex gate" in cres
             and "only 4 of 16 and 3 of 16 production runs passed the 0.10 dex mass gate" in TEX and "rests on 4 gate-passing halos at 9.4 and 3 at 10.45" in TEX))
has("CLA2 halos above target", cres, "Production halos land\n0.1-0.3 dex above target", "0.1--0.3 dex above target")
rows.append(("CLA2 P1 all 32 runs", [v["n"] for v in cp1.values()], "32", all(v["n"] == 16 for v in cp1.values()) and "all 32 production runs" in TEX
             and "over all 32 runs" in TEX))
sl = [v["slope"] for v in cp1.values()]
chk("CLA2 P1 slope range", (min(sl), max(sl)), "$d\\log D/d\\log M_b = {0[0]:+.2f}$ to ${0[1]:+.2f}$", "$d\\log D/d\\log M_b = +0.44$ to $+0.73$")
def p1r(f, m, z):
    v = [cp1[f"{f}|{m}|z{z}|k{k}"]["D_at_target"] for k in (2, 3)]; return min(v), max(v)
chk("CLA2 P1 D(9.4) canonical z 0", p1r("canonical", "9.4", "0.0"), "$D = {0[0]:.2f}$--{0[1]:.2f} canonical", "$D = 0.73$--0.75 canonical")
chk("CLA2 P1 D(9.4) alt z 0", p1r("alt", "9.4", "0.0"), "({0[0]:.2f}--{0[1]:.2f} alt) at $z = 0$, short", "(0.66--0.68 alt) at $z = 0$, short")
chk("CLA2 P1 D(10.45) canonical / alt z 0", p1r("canonical", "10.45", "0.0") + p1r("alt", "10.45", "0.0"),
    "{0[0]:.2f}--{0[1]:.2f} ({0[2]:.2f}--{0[3]:.2f} alt), in the band", "1.16--1.18 (1.05--1.07 alt), in the band")
rows.append(("CLA2 P1 abstract 9.4", "", "0.73--0.75 (canonical)", "puts log $M_b$ 9.4 at 0.73--0.75 (canonical)" in TEX))
s0 = [v["sigma_1684"] for k, v in cp1.items() if "|z0.0|" in k]; s3 = [v["sigma_1684"] for k, v in cp1.items() if "|z0.3|" in k]
chk("CLA2 P1 scatter z 0", (min(s0), max(s0)), "{0[0]:.3f}--{0[1]:.3f} dex (16--84 half-width)")
chk("CLA2 P1 scatter z 0.3", (min(s3), max(s3)), "{0[0]:.2f}--{0[1]:.2f} dex", "0.09--0.11 dex")
has("CLA2 law's observed scatter", cres, "about the law's observed\n0.054 dex", "about the law's observed 0.054 dex")
rows.append(("CLA2 scatter word NOT MEASURED", "", "NOT MEASURED", cgr["scatter_word_canonical"] == cgr["scatter_word_alt"] == "NOT MEASURED" and "scatter word is NOT MEASURED" in TEX))
rp = cgr["replica"]
chk("CLA2 replica ratios", tuple(rp[k]["ratio"] for k in ("z0.0k2", "z0.0k3", "z0.3k2", "z0.3k3")), "({0[0]:.2f}, {0[1]:.2f}, {0[2]:.2f}, {0[3]:.2f})")
chk("CLA2 replica range", (min(rp[k]["ratio"] for k in rp if k != "source"), max(rp[k]["ratio"] for k in rp if k != "source")), "{0[0]:.1f}--{0[1]:.1f} times RTN1's")
rows.append(("CLA2 replica re-read", rp["source"], "re-read", rp["source"] == "CLA1 run re-read" and "re-read here" in TEX))
has("CLA1 KA2 failed", c1res, "z 0.3 8.520 vs 10.101: FAIL (the reference's interpolation", "(8.520 against\n10.101 at $z = 0.3$)".replace("\n", " "))
has("CLA2 KA2 own ODE", csuo, "z 0.3 8.5200 (CLA1 8.520) -> PASS", "8.520")
has("CLA2 particles", cres, "33,371 particles per patch", "33,371 particles per patch")
has("CLA2 softening", cres, "softening\n2.04 kpc (9.4) / 4.57 kpc (10.45) comoving", "softening 2.04 / 4.57 kpc comoving (9.4 / 10.45)")
has("CLA2 compute", cres, "about 10,200 s of active GPU wall", "About 10,200 s of GPU wall")
has("CLA2 runs size", cres, "runs/ (101 MB", "101 MB")
rows.append(("CLA2 lead verification sentence", "", "", "every output byte-identical" in TEX and "$H$ 9.4 seed 7, $N_g$ 44" in TEX and 7 in cgr["passed"]["9.4"]
             and "The other 31 production runs were not re-run." in TEX))
rows.append(("CLA2 no pending marker", "", "", "PENDING" not in TEX.split("\\begin{document}", 1)[1] and "\\pend{" not in TEX.split("\\begin{document}", 1)[1]))

# ---- version 1.2 lanes (closure_2026_11_22): RAD1, STP1, DSW1, SHK1, SHK2, DTR1 ----
L2 = os.path.join(HERE, "..")
J2 = lambda p: json.load(open(os.path.join(L2, p)))
T2 = lambda p: open(os.path.join(L2, p), encoding="utf-8").read()
M12 = {k: f"--mutate-{k}" in sys.argv for k in ("rad1", "stp1", "dsw1", "shk1", "shk2", "shk3", "dtr1")}

def te(x, d=1):
    """x as $m\\times10^{e}$ with d decimals in the mantissa (the TeX form of '{:.de}')."""
    m, e = f"{x:.{d}e}".split("e")
    return f"${m}\\times10^{{{int(e)}}}$"

def sha_row(lane, d, json_sha):
    crit = hashlib.sha256(open(os.path.join(L2, d, "FROZEN_CRITERIA.md"), "rb").read()).hexdigest()
    frz = T2(d + "/FROZEN_SHA256.txt").split()[0]
    rows.append((f"{lane} criteria sha256", crit, frz, crit == frz == json_sha and f"\\texttt{{{crit[:8]}...{crit[-7:]}}}" in TEX))

def lean_rows(lane, d, main, twin, nthm):
    lc, lm = T2(d + "/compile.txt"), T2(d + "/compile_MUTATE.txt")
    src, msrc = T2(d + f"/{main}"), T2(d + f"/{twin}")
    n = len(re.findall(r"^theorem ", src, re.M))
    rows.append((f"{lane} Lean main: exit 0, no error, no sorry, {nthm} theorems", n, "exit 0",
                 lc.strip().endswith("exit 0") and "error" not in lc and "sorry" not in src and n == nthm and main.replace("_", "\\_") in TEX))
    starts = [i + 1 for i, l in enumerate(msrc.splitlines()) if l.startswith("theorem ")]
    errs = [int(m) for m in re.findall(re.escape(twin) + r":(\d+):\d+: error", lm)]
    rows.append((f"{lane} Lean twin: exit 1, error inside a mutant", errs, "exit 1",
                 lm.strip().endswith("exit 1") and len(errs) >= 1 and starts and min(errs) >= starts[0] and "sorry" not in msrc))

def rng(v, f="{:.2f}"):
    return (f + "--" + f).format(min(v), max(v))

# --- RAD1 ---
R = "RAD1_slow_sink_window"
rp0 = J2(R + "/rad1_part0.json"); rwin = J2(R + "/rad1_window.json"); rrep = J2(R + "/rad1_report.json")
rres = T2(R + "/RESULT.md"); ramd = T2(R + "/AMENDMENTS.md"); rder = T2(R + "/rad1_derive.out"); rp0o = T2(R + "/rad1_part0.out")
rA3 = T2(R + "/rad1_window_A3.out")
if M12["rad1"]:
    rrep["i_f0.0001_cap0.999999_canonical"]["best_allowed"][3] += 0.01
sha_row("RAD1", R, rp0["criteria_sha256"])
rows.append(("RAD1 json shas agree", "", "", rwin["criteria_sha256"] == rp0["criteria_sha256"]))
lean_rows("RAD1", R, "RAD1.lean", "RAD1_MUTATE.lean", 6)
rows.append(("RAD1 Lean names", "L1-L6", "", all(f"theorem {n}" in T2(R + "/RAD1.lean") for n in ("L1_equilibrium_forever", "L2_never_arrives", "L3_no_asymptotic_approach", "L4_cusp_arrival", "L6_monopole_power"))
             and all(f"({n})" in TEX for n in ("L1", "L2", "L3", "L4"))))
has("RAD1 0(a) word", rres, "| Part 0(a) reversibility / uniqueness | **CERTIFIED** (RAD1.lean exit 0; twin fails) |", "\\textbf{Part 0(a) is CERTIFIED}")
has("RAD1 cusp", rres, "x' = -2 sqrt(x) has the solution (1 - t)^2", "$\\dot x = -2\\sqrt x$ has the solution $(1-t)^2$")
rows.append(("RAD1 amendments A1-A5, A3-A5 post hoc", "", "", all(f"## A{i} (2026-11-22, POST HOC" in ramd for i in (3, 4, 5)) and "## A1 (2026-11-22, before any" in ramd
             and "## A2 (2026-11-22, after the first S-PL run printed KA-PL, BEFORE any radiated-energy" in ramd and "A3--A5 post hoc" in TEX))
for f, lab in (("canonical", "canonical"), ("alt", "alt")):
    pass
cG = {f: [c["R_G"] for c in rp0["cells"] if c["footing"] == f] for f in ("canonical", "alt")}
cR1 = {f: [c["R_R1"] for c in rp0["cells"] if c["footing"] == f] for f in ("canonical", "alt")}
chk("RAD1 0(b) G (no tail)", (rng(cG["canonical"]), rng(cG["alt"])), "$KE_{{\\rm iso}}/E_W$ = {0[0]} (canonical) and {0[1]} (alt), \\textbf{{DOWNHILL}}")
chk("RAD1 0(b) R1 (tail)", (rng(cR1["canonical"]), rng(cR1["alt"])), "With the held field's tail it is {0[0]} / {0[1]}, \\textbf{{UPHILL}}")
rows.append(("RAD1 0(b) words", "", "DOWNHILL / UPHILL", all(f"[{f}] WORDS: G (no tail) DOWNHILL" in rp0o and "R1 (tail) UPHILL" in rp0o for f in ("canonical", "alt"))))
rows.append(("RAD1 deep limit", rp0["deep"], "v_f^2/2, 3v_f^2/4", rp0["deep"]["EW_per_charge"] == "v_f^2/2" and rp0["deep"]["KE_per_charge"] == "3 v_f^2/4"
             and rp0["deep"]["ok"] is True and "$3v_f^2/4$" in TEX and "$v_f^2/2$ per unit" in TEX))
has("RAD1 power", rder, "D4 far-zone power P = 2*G*Sdot**2*beta**2/(c**4*c_psi)", "$P = 2G\\beta^2\\dot S^2/(c^4 c_\\psi)$, so $n = 1$")
has("RAD1 power at c", rder, "D4 at c_psi = c: P - 2 G beta^2 Sdot^2/c^5 (STP1; MT1 reduction): residual 0 -> OK", "at $c_\\psi = c$ it is STP1's")
W = rwin["words"]
rows.append(("RAD1 as frozen (i) WINDOW OPENS, MT1 does not bite", "", "", all(W[f]["coupling_i"] == "WINDOW OPENS" and W[f]["MT1_bites"] is False for f in W)
             and W["canonical"]["range_i"] == W["alt"]["range_i"]))
chk("RAD1 frozen range", tuple(W["canonical"]["range_i"]), "WINDOW OPENS from {0[0]:.1f} to {0[1]:,.0f}\\,km\\,s$^{{-1}}$ on both footings")
chk("RAD1 frozen best margins", (W["canonical"]["best_margin_i"] / 1e6, W["alt"]["best_margin_i"] / 1e6), "(best margin ${0[0]:.2f}\\times10^{{6}}$ / ${0[1]:.2f}\\times10^{{6}}$)")
has("RAD1 artifact label", rres, "ARTIFACT-DOMINATED", "labels the frozen reading ARTIFACT-DOMINATED")
ba = {f: rrep[f"i_f0.0001_cap0.999999_{f}"]["best_allowed"] for f in ("canonical", "alt")}
rows.append(("RAD1 A3/A4 graded word NO WINDOW", "", "NO WINDOW", all(rrep[f"i_f0.0001_cap0.999999_{f}"]["word_graded"] == "NO WINDOW" for f in ba)
             and all(f"A3 reading A3_graded_linear_f1e-4 [{f}]: NO WINDOW" in rA3 for f in ba) and "| **Lane** | **NO WINDOW** (under A3/A4)." in rres))
chk("RAD1 (i) graded margins", (te(min(ba["canonical"])), te(max(ba["canonical"])), te(min(ba["alt"])), te(max(ba["alt"]))),
    "{0[0]} to\n{0[1]} (canonical) and {0[2]} to {0[3]} (alt): \\textbf{{NO WINDOW}}".replace("\n", " "))
both = ba["canonical"] + ba["alt"]
chk("RAD1 abstract percent", (100 * min(both), 100 * max(both)), "removes at most {0[0]:.1f} to {0[1]:.1f}\\,\\% of the held oscillation's energy in 2 Gyr")
fl = {f: [rrep[f"fl_base_{f}_{m}_p3"]["best_allowed"] for m in ("9.4", "10.45")] for f in ("canonical", "alt")}
chk("RAD1 (ii) graded", (te(min(fl["canonical"])), te(max(fl["canonical"])), te(min(fl["alt"])), te(max(fl["alt"]))),
    "gives {0[0]} to {0[1]} / {0[2]} to\n{0[3]}, NO WINDOW".replace("\n", " "))
rows.append(("RAD1 (ii) NO WINDOW as frozen", "", "", all(W[f]["coupling_ii"] == "NO WINDOW" for f in W)))
has("RAD1 C7", rres, "| C7 psi = DEX1's rolling DE | **kills the sink**", "the sink is killed outright")
has("RAD1 A5", rres, "at c_psi ~ 190-300 km/s", "190--300\\,km\\,s$^{-1}$")
has("RAD1 MT", rres, "MT1 bites under A3 (not as frozen: artifact); MT2 BITES; MT3 BITES; MT4 BITES", "Mutations MT2--MT4 bite, MT1 under A3 only")
has("RAD1 clusters wrong way", rres, "That is the wrong way for rule 5", "the wrong way for the record's cluster rule")

# --- STP1 ---
S = "STP1_stopping_term"
snum = J2(S + "/stp1_numbers.json"); sres = T2(S + "/RESULT.md"); sder = T2(S + "/stp1_derive.out"); snuo = T2(S + "/stp1_numbers.out")
if M12["stp1"]:
    snum["cells"][0]["dpsi_pay"] *= 0.9
sha_row("STP1", S, snum["criteria_sha256"])
lean_rows("STP1", S, "STP1.lean", "STP1_MUTATE.lean", 3)
has("STP1 lane word", sres, "| **Lane** | **NOT CONSTRUCTIBLE (payment)**", "\\textbf{NOT CONSTRUCTIBLE (payment)}")
rows.append(("STP1 amendments A1-A2 before T6, A3-A4 post hoc", "", "", all(s in T2(S + "/AMENDMENTS.md") for s in ("## A1 (2026-11-22, after stp1_derive and stp1_numbers outputs, BEFORE any T6",
             "## A2 (2026-11-22, after a KA-S diagnostic, BEFORE any T6 graded number)", "## A3 (2026-11-22, POST HOC", "## A4 (2026-11-22, POST HOC")) and "A3--A4 post hoc" in TEX))
has("STP1 step theorem", sder, "psi's energy share at the event = 0", "$\\psi$'s share is exactly 0")
has("STP1 costless window force", sder, "gate's extra force on psi inside a costless window (U = U' = 0, F_in' = F_out' = 0): 0", "the gate then exerts no force")
dp = [c["dpsi_pay"] for c in snum["cells"] if c["footing"] == "canonical"]
chk("STP1 dpsi_pay canonical", (te(min(dp), 2)[1:-1], te(max(dp), 2)[1:-1]), "$\\Delta\\psi_{{\\rm pay}} = {0[0]}$ to ${0[1]}$ (canonical)")
has("STP1 roll", snuo, "[canonical] C-B0: Delta psi_pay 4.12e-08-3.11e-07; psi(R_k)/psi(centre) for a light psi 0.258-0.323; cosmic roll at 1+w = 6.3e-5 over 0.1 / 1 Gyr >= 7.84e-05",
    "at least $7.84\\times10^{-5}$ per 0.1 Gyr at $1+w = 6.3\\times10^{-5}$")
has("STP1 beta_max can", snuo, "[canonical] T2' beta_max: local 3.432e+04, cosmic 2.529e+02", "$\\beta_{\\max}$ = 253 / 250")
has("STP1 beta_max alt", snuo, "[alt] T2' beta_max: local 3.121e+04, cosmic 2.504e+02", "253 / 250, set by the cosmic drift")
has("STP1 sink", T2(S + "/stp1_sink_estimate.out"), "smooth sink fraction over t0 at beta_max: 2.1e-15 - 3.9e-13", "$2.1\\times10^{-15}$ to $3.9\\times10^{-13}$")
has("STP1 neither pays nor stops", sres, "**NEITHER PAYS NOR STOPS**", "it neither pays nor stops")
pi = {f: [c["Pi_front"] for c in snum["cells"] if c["footing"] == f] for f in ("canonical", "alt")}
chk("STP1 Pi", (rng(pi["canonical"], "{:.3f}"), rng(pi["alt"], "{:.3f}")), "$\\Pi$ = {0[0]} (canonical) and {0[1]}\n(alt)".replace("\n", " "))
has("STP1 Pi word", snuo, "momentum part Pi = Delta L / (N g R_k) at R_k: 0.490-0.496 -> NOT NEGLIGIBLE", "(SIZED, NOT NEGLIGIBLE)")
rows.append(("STP1 class words", "", "", all(s in sres for s in ("| C-A mu_K(n)^2 F(psi) | **ALREADY CLOSED** (DEX1 (i))", "| C-B0 costless switch | **NOT CONSTRUCTIBLE**",
             "| C-D heavy new scalar | **ALREADY CLOSED** (MBS1 D5")) and "(C-B0) is NOT CONSTRUCTIBLE" in TEX and "(C-D) is ALREADY CLOSED" in TEX))
kac = [T2(S + f"/stp1_shells{a}_dust.out") for a in ("", "_A3")]
rows.append(("STP1 T6 KA-C fails as frozen and under A3", "", "NO VERDICT", all(o.count("KA-C") == 2 and o.count("-> FAIL") >= 2 for o in kac)
             and "T6 **NO VERDICT** as frozen (KA-C fails)" in sres and "T6 is \\textbf{NO VERDICT}" in TEX))
sterm = T2(S + "/stp1_shells_A3_term.out"); spc = T2(S + "/stp1_shells_A3_pc.out")
rows.append(("STP1 TERM does not stop", "", "0/8", all(f"[{f}] arm term: stops 0/8" in sterm for f in ("canonical", "alt")) and "(stops 0/8 per footing)" in TEX))
rows.append(("STP1 PC stops off the layout", "", "8/8, 2/8", all(f"[{f}] arm pc: stops 8/8, stops and holds 2/8 -> STOPS OFF THE LAYOUT" in spc for f in ("canonical", "alt"))
             and "stops\n8 of 8 cells per footing but holds only 2 of 8".replace("\n", " ") in TEX))
dk = [float(x) for x in re.findall(r"arm pc: .*?D_k [0-9.]+-([0-9.]+)", spc)]
chk("STP1 PC D_k max", max(dk), "with $D_k$ up to {:.3f} (STOPS OFF THE LAYOUT)")

# --- DSW1 ---
D = "DSW1_dynamical_switch"
dnum = J2(D + "/dsw1_numbers.json"); dcnt = J2(D + "/dsw1_counter.json"); dcm = J2(D + "/dsw1_counter_MUTATE.json")
dres = T2(D + "/RESULT.md"); dder = T2(D + "/dsw1_derive.out")
if M12["dsw1"]:
    dnum["per_footing"]["alt"]["latent_halfspread_vf2"][1] += 0.05
sha_row("DSW1", D, dnum["criteria_sha256"])
rows.append(("DSW1 json shas agree", "", "", dcnt["criteria_sha256"] == dcm["criteria_sha256"] == dnum["criteria_sha256"]))
lean_rows("DSW1", D, "DSW1.lean", "DSW1_MUTATE.lean", 5)
rows.append(("DSW1 Lean names in TeX", "", "", all(n.replace("_", "\\_") in TEX and f"theorem {n}" in T2(D + "/DSW1.lean") for n in ("P1_no_function", "P1_theta", "B1_bubble", "L1_mismatch"))))
rows.append(("DSW1 no amendments", "", "", not os.path.exists(os.path.join(L2, D, "AMENDMENTS.md")) and "No amendments." in dres and "no\namendments".replace("\n", " ") in TEX))
has("DSW1 lane word", dres, "| **Lane** | **NO-GO** for a switch carried by an order parameter alone", "\\textbf{NO-GO} for a switch carried by an order parameter alone")
has("DSW1 D6 not run", dres, "D6 **NOT RUN**", "its test D6 was\nnot run".replace("\n", " "))
has("DSW1 NG-P", dder, "sign changes of J over [0, 2pi] at q = 0.3, beta = 2: 2", "changes sign twice per\nperiod".replace("\n", " "))
has("DSW1 NG-P holds", dder, "-> NG-P HOLDS", "\\textbf{NG-P (parity")
PF = dnum["per_footing"]
rows.append(("DSW1 bubble 0/16 stable", [PF[f]["stable_cells"] for f in PF], "16 of 16", all(PF[f]["stable_cells"] == 0 and PF[f]["n"] == 16 for f in PF)
             and "$E''(R) < 0$ in 16 of 16 cells per footing" in TEX))
lh = PF["canonical"]["latent_halfspread_vf2"] + PF["alt"]["latent_halfspread_vf2"]
chk("DSW1 latent half-spread", rng(lh), "misses some elements by at least {}\\,$v_f^2$")
pa = [c["psiA_0p1xk_vf2"] for c in dnum["cells"]]
chk("DSW1 psi_A span", rng(pa), "it spans 0 to {}\\,$v_f^2$")
rows.append(("DSW1 counter 0/400", (dcnt["n_counts"], dcnt["n"]), "0/400", dcnt["n_counts"] == 0 and dcnt["n"] == 400 and dcnt["word"] == "DOES NOT COUNT" and dcnt["mutate_M3"] is False
             and "fidelity 0/400, DOES NOT\nCOUNT".replace("\n", " ") in TEX))
chk("DSW1 M3 fidelity", (dcm["n_counts"], dcm["n"], dcm["n_counts"] / dcm["n"]), "{0[0]}/{0[1]} = {0[2]:.3f}, still DOES NOT COUNT")
rows.append(("DSW1 M3 word", dcm["word"], "DOES NOT COUNT", dcm["word"] == "DOES NOT COUNT" and dcm["mutate_M3"] is True))
has("DSW1 escape", dres, "that takes at\n  least about 1.3 v_f^2 per unit charge at the switch", "at least about $1.3\\,v_f^2$ per unit charge at the switch")
has("DSW1 thick wall", dres, "a thick wall (width ~ R_k) is not covered", "a thick wall\n(width about $R_k$) is not covered".replace("\n", " "))
has("DSW1 mutate", dres, "M1 BITES (w -> -w: 16/16 stable per footing); M2 BITES", "Mutations M1, M2 and M4 bite")

# --- SHK1 ---
K = "SHK1_shock_heat_pays_switch"
kg = J2(K + "/shk1_grade_S1.json"); kres = T2(K + "/RESULT.md"); kgo = T2(K + "/shk1_grade_S1.out"); kgo2 = T2(K + "/shk1_grade_S2.out")
kpa = T2(K + "/partA_regrade.out"); kdi = T2(K + "/shk1_diag_S1.out"); kamd = T2(K + "/AMENDMENTS.md")
if M12["shk1"]:
    kg["C"]["main|alt|9.4|k3"]["f_held"] += 0.01
sha_row("SHK1", K, kg["criteria_sha256"])
lean_rows("SHK1", K, "SHK1.lean", "SHK1_MUTATE.lean", 5)
rows.append(("SHK1 six amendments", "", "", all(f"## A{i} (2026-11-22" in kamd for i in range(1, 7)) and "## A7" not in kamd and "six amendments" in TEX))
has("SHK1 as frozen", kres, "| **Lane, as frozen** | **NOT EVALUABLE** (KA-SUP fails; KA-S failed until A2) | **NOT EVALUABLE** |", "\\textbf{As frozen, the lane is NOT EVALUABLE}")
rows.append(("SHK1 S1 words", "", "", "WORD [main canonical]: SETTLES OFF THE LAYOUT" in kgo and "WORD [main alt]: HEAT SHORT" in kgo
             and "canonical \\textbf{SETTLES OFF THE LAYOUT} and alt \\textbf{HEAT SHORT}" in TEX))
mc = [v for k, v in kg["C"].items() if k.startswith("main|") and isinstance(v, dict)]
rows.append(("SHK1 words in json", "", "", kg["C"]["main|canonical|word"] == "SETTLES OFF THE LAYOUT" and kg["C"]["main|alt|word"] == "HEAT SHORT" and len(mc) == 8))
chk("SHK1 f_held main", rng([c["f_held"] for c in mc], "{:.3f}"), "{}\nagainst a 0.5 line".replace("\n", " "))
has("SHK1 checkerboard", kres, "**The 0.5 is a grid pattern.** It comes from a checkerboard", "grid checkerboard")
has("SHK1 part A", kpa, "largest relative difference from VSH1's record 0.0e+00 -> PART A WORD: CONFIRMED", "\\textbf{CONFIRMED}")
has("SHK1 part A labels", kpa, "canonical SETTLES BY SHOCK, alt SETTLES BY SHOCK", "(SETTLES BY SHOCK on both footings")
ev = [float(x) for x in re.findall(r"e/v_c\^2 ([0-9.]+)\)", kgo + kgo2)]
chk("SHK1 e/v_c^2 (S1 and S2)", (len(ev) == 16, rng(ev)), "{0[1]}\\,$v_c^2$ in\nevery run".replace("\n", " "))
rows.append(("SHK1 e/v_c^2 cells", len(ev), "16", len(ev) == 16))
e0 = [float(x) for x in re.findall(r"^\[main \w+ [0-9.]+\] .*?e at t0 ([0-9.]+);", kdi, re.M)]
chk("SHK1 reheated heat at t0 (MAIN)", (len(e0), rng(e0)), "{0[1]}\\,$v_f^2$ at $t_0$")
chk("SHK1 pressure share", rng([c["T2_fp"] for c in mc]), "carries {} of the held charge's weight")
chk("SHK1 layout", rng([c["layout_dex"] for c in mc], "{:.3f}"), "({} dex against 0.054)")
rs1 = [float(x) for x in re.findall(r"\(gamma-1\) e_res / \(v_f\^2/2\) ([-+0-9.]+) ->", kgo)]
rs2 = [float(x) for x in re.findall(r"\(gamma-1\) e_res / \(v_f\^2/2\) ([-+0-9.]+) ->", kgo2)]
chk("SHK1 residual S1", (len(rs1), min(rs1), max(rs1)), "$(\\gamma-1)e_{{\\rm res}}/(v_f^2/2)$ is ${0[1]:+.2f}$ to ${0[2]:+.2f}$ on S1 (DOES NOT MATCH)")
rows.append(("SHK1 residual S1 every cell DOES NOT MATCH", len(rs1), "8", len(rs1) == 8 and kgo.count("-> DOES NOT MATCH") == 8))
chk("SHK1 residual S2", (len(rs2), rng(rs2)), "it reaches {0[1]}\n(MATCHES IN SIZE)".replace("\n", " "))
rows.append(("SHK1 residual S2 every cell MATCHES IN SIZE", len(rs2), "8", len(rs2) == 8 and kgo2.count("-> MATCHES IN SIZE") == 8))
pp = [v for k, v in kg["C"].items() if k.startswith("pp|") and isinstance(v, dict)]
chk("SHK1 pooled", (rng([c["f_held"] for c in pp]), rng([c["D_k"] for c in pp])), "switches\n{0[0]} of the charge but over-fills $R_k$ ($D_k$ {0[1]})".replace("\n", " "))
rows.append(("SHK1 M1 / M2 bite", (kg["M1|canonical"], kg["M1|alt"], kg["M2"]["bites"]), "", kg["M1|canonical"] is True and kg["M1|alt"] is True and kg["M2"]["bites"] is True))

# --- SHK2 ---
H = "SHK2_shock_plus_cooling"
hg = J2(H + "/shk2_grade.json"); ha1 = J2(H + "/shk2_grade_a1.json"); ha3 = J2(H + "/shk2_grade_a3.json")
hres = T2(H + "/RESULT.md"); hamd = T2(H + "/AMENDMENTS.md"); hgo = T2(H + "/shk2_grade.out")
if M12["shk2"]:
    ha1["MAIN|alt|1|3"]["cells"][3]["D_k"] += 1.0
sha_row("SHK2", H, hg["criteria_sha256"])
rows.append(("SHK2 three amendments, all post hoc", "", "", all(f"## A{i} (2026-11-22 ~" in hamd for i in (1, 2, 3)) and hamd.count("POST HOC") >= 3 and "## A4" not in hamd
             and "three amendments, all post hoc and reported only" in TEX))
rows.append(("SHK2 lane word", hg["lane"], "OVER-CONCENTRATES", all(hg["lane"][f]["word"] == "OVER-CONCENTRATES (best point c_psi 10, n 5)" for f in ("canonical", "alt"))
             and "\\textbf{Lane word as frozen:\nOVER-CONCENTRATES} on both footings".replace("\n", " ") in TEX))
rows.append(("SHK2 known answers", hg["KA"], "all PASS", all(v is True for k, v in hg["KA"].items() if k != "KA_C1_maxrel") and hg["KA"]["KA_C1_maxrel"] == 0.0))
er = [c["E_rad"] for f in ("canonical", "alt") for c in hg["points"][f"MAIN|{f}|10|5"]["cells"]]
chk("SHK2 E_rad at best point", max(er), "cooling has removed\nonly {:.2f}\\,$M_b v_f^2$".replace("\n", " "))
ne = all(hg["points"][f"MAIN|{f}|{c}|{n}"]["word"] == "NOT EVALUABLE" for f in ("canonical", "alt") for c in ("0.3", "1", "3") for n in ("3", "5"))
rows.append(("SHK2 cooled points c_psi <= 3 NOT EVALUABLE as frozen", ne, "", ne and "is NOT EVALUABLE as frozen" in TEX))
c1 = [c for f in ("canonical", "alt") for n in ("3", "5") for c in ha1[f"MAIN|{f}|1|{n}"]["cells"]]
rows.append(("SHK2 A1 c_psi 1 runs all reach t0", len(c1), "16", len(c1) == 16 and all(c["status"] == "done" for c in c1)))
chk("SHK2 A1 f_held", rng([c["f_held"] for c in c1]), "the switched fraction falls to {}")
chk("SHK2 A1 cold unswitched", rng([c["f_cold_unswitched"] for c in c1]), "{} of the charge inside\n$R_k$ ends cold and unswitched".replace("\n", " "))
chk("SHK2 A1 D_k", rng([c["D_k"] for c in c1], "{:.1f}"), "over-fills $R_k$ ($D_k$ {})")
fh = [c["f_held"] for k, v in hg["points"].items() if k.startswith("MAIN") for c in v["cells"] if c["status"] == "done"]
chk("SHK2 finished MAIN f_held max", max(fh), "at most {:.2f} in every finished frozen run")
chk("SHK2 A3 pooled f_held", rng([c["f_held"] for v in ha3.values() for c in v["cells"]]), "{} with pooled payment (A3)")
has("SHK2 no window", hres, "**No window.** With t_cool / T_dyn = (c_psi / sigma)^n at a fixed physical c_psi, there is no window in which galaxy\n  charge cools while cluster charge stays hot.",
    "there is no\nwindow in which galaxy charge cools while cluster charge stays hot".replace("\n", " "))
has("SHK2 MZ", hgo, "MZ (cooling off = C1): SHK1 reproduced True, C1 words ['OVER-CONCENTRATES', 'OVER-CONCENTRATES'] -> BITES", "The cooling-off control reproduces SHK1 exactly")
has("SHK2 MU/MC", hres, "| MUTATE MZ / MU / MC | BITES / BITES / BITES (only at the reference point; see section 6) |", "bites weakly")
has("SHK2 cap", hres, "reach the 240 s cap", "240 s wall-clock cap")

# --- SHK3 ---
Q = "SHK3_heat_free_held_phase"
qg = J2(Q + "/shk3_grade.json"); qres = T2(Q + "/RESULT.md"); qamd = T2(Q + "/AMENDMENTS.md"); qgo = T2(Q + "/shk3_grade.out")
qcrit = T2(Q + "/FROZEN_CRITERIA.md")
qd1 = J2(Q + "/shk3_diag_runs_S1_main_N400.json"); qd2 = J2(Q + "/shk3_diag_runs_S1_main_N200.json")
qdA = J2(Q + "/shk3_diag_runs_A1_dtfac005_main_N400.json"); qdS2 = J2(Q + "/shk3_diag_runs_S2_main_N400.json")
qA = [J2(Q + f"/runs_A1_dtfac005/main_{f}_{m}_N400.json") for f in ("canonical", "alt") for m in ("9.4", "10.45")]
if M12["shk3"]:
    qd1["alt|10.45"]["t_over_t0"] += 0.004
sha_row("SHK3", Q, qg["criteria_sha256"])
rows.append(("SHK3 one amendment, A1 post hoc", "", "", "## A1 (2026-11-23" in qamd and "POST HOC" in qamd and "## A2" not in qamd
             and "one amendment,\nA1, post hoc (diagnostics only, no word changes)".replace("\n", " ") in TEX.replace("\n", " ")))
rows.append(("SHK3 lane word NOT EVALUABLE both footings, dwarf and N200 too", qg["lane"], "NOT EVALUABLE",
             all(qg["lane"][f][w] == "NOT EVALUABLE" for f in ("canonical", "alt") for w in ("word", "dwarf", "N200")) and all(qg["lane"][f]["known_answers_ok"] for f in ("canonical", "alt"))
             and "\\textbf{Lane word as frozen: NOT EVALUABLE} on both footings" in TEX and "WORD [S1 main canonical]: NOT EVALUABLE" in qgo and "WORD [S1 main alt]: NOT EVALUABLE" in qgo))
qm = {k: v for k, v in qg["C"].items() if k.startswith("S1|main|") and "|N400|" in k}
qm2 = {k: v for k, v in qm.items() if "|11.5|" not in k}
rows.append(("SHK3 every MAIN run stops on a zone inversion", len(qm), "12", len(qm) == 12 and all(v["status"] == "zone inverted" for k, v in qg["C"].items() if "|main|" in k) and "every MAIN run stops on a zone\ninversion during infall".replace("\n", " ") in TEX.replace("\n", " ")))
rows.append(("SHK3 KA-C1 bit for bit", qg["KA_C1"], "0, 8 runs", qg["KA_C1"]["max_rel_diff"] == 0.0 and qg["KA_C1"]["n"] == 8 and qg["KA_C1"]["pass_"] is True
             and "reproduce SHK1's final states bit for bit (8 runs, largest relative difference 0)" in TEX.replace("\n", " ")))
TQ = TEX.replace("\n", " ")
def chq(label, value, fmt):
    s = fmt.format(value); rows.append((label, s, s, s in TQ))
chq("SHK3 first switch", min(v["t_first_switch_over_t0"] for v in qd1.values()), "(switching from $t/t_0 = {:.3f}$)")
chq("SHK3 hot charge above", rng([v["charge_above"] for v in qd1.values()], "{:.1f}"), "({}\\,$M_b$) crushes them")
chq("SHK3 density ratio 9.4/10.45", rng([v["held_over_unheld_density_median"] for v in qm2.values()], "{:.0f}"), "held zones become {} times denser")
d15 = [v["held_over_unheld_density_median"] for k, v in qm.items() if "|11.5|" in k]
rows.append(("SHK3 density ratio 11.5: 1e5 to 1e16", d15, "", 1e5 <= min(d15) < 2e5 and 1e16 <= max(d15) < 1e17 and "(about\n$10^{5}$ to $10^{16}$ at log $M_b$ 11.5)".replace("\n", " ") in TQ))
rows.append(("SHK3 zero-width held zones", "", "", all(min(v["width_held"]) < 1e-12 for v in qd1.values()) and "some reach zero width" in TQ))
chq("SHK3 inversion t/t0 (S1 N400)", rng([v["t_over_t0"] for v in qd1.values()], "{:.3f}"), "the run stops at $t/t_0$ = {} with only")
chq("SHK3 zones switched", (min(len(v["held_idx"]) for v in qd1.values()), max(len(v["held_idx"]) for v in qd1.values())), "with only\n{0[0]}--{0[1]} of 400 zones switched".replace("\n", " "))
chq("SHK3 abstract inversion and zones", (rng([v["t_over_t0"] for v in qd1.values()], "{:.3f}"), min(len(v["held_idx"]) for v in qd1.values()), max(len(v["held_idx"]) for v in qd1.values())),
    "at $t/t_0$ = {0[0]}, with only {0[1]}--{0[2]} of 400 zones\nswitched".replace("\n", " "))
chq("SHK3 f_held at stop", rng([v["f_held"] for v in qm2.values()]), "the held fraction at the stop is {}, less than SHK1's")
nP = sum(v["a_pres_in_outer"] > v["a_push_outer"] for v in qd1.values())
chq("SHK3 hot pressure beats push", (nP, len(qd1)), "exceeds the law's push out in {0[0]} of {0[1]} cells")
chq("SHK3 pressure vs push ranges", (rng([v["a_pres_in_outer"] for v in qd1.values()]), rng([v["a_push_outer"] for v in qd1.values()])), "({0[0]} against\n{0[1]}, in units of $a_0$)".replace("\n", " "))
s0 = [v["s_held_nodes"][0] for k, v in qd1.items() if "11.5" not in k]; s15 = [v["s_held_nodes"][0] for k, v in qd1.items() if "11.5" in k]
chq("SHK3 s at innermost held node", (rng(s0, "{:.3f}"), rng(s15, "{:.0f}")), "$s$ is {0[0]}, at the solvability edge ({0[1]}, past\nit, at log $M_b$ 11.5)".replace("\n", " "))
rows.append(("SHK3 held heat 0 in every MAIN run", "", "", all(v["ledger"]["max_held_e"] == 0.0 and v["held_heat_per_held"] == 0.0 for k, v in qg["C"].items() if "|main|" in k)
             and "held heat 0 in every MAIN run" in TQ))
chq("SHK3 drift", rng([100 * v["drift_rel"] for v in qm.values()]), "energy drift {}\\,\\%\nagainst a 2\\,\\% line".replace("\n", " "))
S2stop = [v["t_over_t0"] for v in qdS2.values()]; C15 = [v["t_over_t0"] for k, v in qd1.items() if "11.5" in k]
rows.append(("SHK3 cluster cell and S2 stop too", (S2stop, C15), "", all(v["status"] == "zone inverted" for v in qdS2.values()) and len(S2stop) == 4 and len(C15) == 2
             and "The cluster cell and supply S2 stop the\nsame way (reported only)".replace("\n", " ") in TQ))
chq("SHK3 A1 dtfac inversion", (rng([v["t_over_t0"] for v in qdA.values()], "{:.3f}"), min(a["n_events"] for a in qA), max(a["n_events"] for a in qA)),
    "invert at\n$t/t_0$ = {0[0]} after {0[1]}--{0[2]} switches".replace("\n", " "))
rows.append(("SHK3 A1 runs all invert, 4 cells", [a["status"] for a in qA], "", len(qA) == 4 and all(a["status"] == "zone inverted" for a in qA) and len(qdA) == 4))
chq("SHK3 A1 drift", te(max(a["drift_rel"] for a in qA)), "(energy drift {})")
chq("SHK3 N200 inversion", rng([v["t_over_t0"] for v in qd2.values()], "{:.3f}"), "with 200 zones in place of 400 the runs\ninvert at {}".replace("\n", " "))
md = [v for k, v in qg["C"].items() if k.startswith("S1|md|")]
rows.append(("SHK3 MD bites (held cold fails every run)", (qg["MD|canonical"], qg["MD|alt"]), "BITES", qg["MD|canonical"]["bites"] is True and qg["MD|alt"]["bites"] is True
             and all(v["ledger"]["max_held_e"] > 0 for v in md) and len(md) == 8 and "MUTATE MD [canonical] q heat kept in held zones: held cold fails in every run True -> BITES" in qgo))
chq("SHK3 MD max held e", rng([v["ledger"]["max_held_e"] for v in md]), "largest held heat {}\\,$v_f^2$; BITES")
chq("SHK3 MD f_held / layout / pressure", (rng([v["f_held"] for v in md]), rng([v["layout_dex"] for v in md]), rng([v["T2_graded"] for v in md])),
    "held fraction {0[0]}, layout {0[1]} dex off the law, pressure carrying {0[2]} of the held\nweight".replace("\n", " "))
rows.append(("SHK3 MA / MU bite", "", "", all(qg[f"MA|{f}"]["bites"] is True and qg[f"MA|{f}"]["c1_held_hot"] is True and qg[f"MU|{f}"] is True for f in ("canonical", "alt"))))
chq("SHK3 MU event identity failure", rng([v["event_rel"] for k, v in qg["C"].items() if k.startswith("S1|mu|")]), "fails by {} of the energy scale")
has("SHK3 MD reproduces SHK1 (RESULT)", qres, "It reproduces SHK1: f_held 0.50-0.53, layout 0.09-0.26 dex, pressure share 0.72-0.75.", "reproduces SHK1: held fraction")
has("SHK3 compression heat (RESULT)", qres, "So the heat SHK1's held charge carried was compression heat from its hot neighbours.",
    "So the heat SHK1's held charge carried was compression heat from its hot neighbours")
has("SHK3 limit: no interpenetration (RESULT)", qres, "A held phase that interpenetrates the hot charge (no contact), or held charge collected into contiguous regions",
    "A held phase that passes through the hot charge without contact, or held charge gathered into connected")
has("SHK3 action's held phase (criteria)", qcrit, "in v3s P has no time-derivative", "in v3s $P$ is a constraint field with no time-derivative term")
for s in ("The lead re-ran SHK3 from a mirror (ka, BASE, k\\_th, run\\_all, grade, diag): all 51 re-run json outputs are identical apart from timing; the N$_z$ 200 diagnostic and the A1 runs were not re-run by the lead.",
          "The heat degree of freedom cuts both ways: with heat the held charge is pressure-supported off the law (SHK1); without heat it is crushed during infall (SHK3). That is the dilemma in its sharpened form.",
          "this is the dilemma in its sharpened form: with heat, the held charge is pressure-supported off the law (SHK1); without heat, as in the action, it is crushed during infall (SHK3).",
          "lane word NOT EVALUABLE on both footings, robust to 5 times smaller time steps and to 200 zones, post hoc",
          "Black Holes, Dark-Energy Conversion, Clock Completions and Energy Outlets Eliminated,\\\\ and the Problem Narrowed to a Dilemma}"):
    rows.append(("SHK3 sentence: " + s[:50], "", "", s in TQ))

# --- DTR1 ---
T_ = "DTR1_dwarf_truncation_sparc"
dt = J2(T_ + "/dtr1.json"); dto = T2(T_ + "/dtr1.out"); dtres = T2(T_ + "/RESULT.md"); dtamd = T2(T_ + "/AMENDMENTS.md")
if M12["dtr1"]:
    dt["canonical"]["R"]["dwarf|fit"]["k2"]["rt_over_Rlast_16_50_84"][1] += 0.02
sha_row("DTR1", T_, dt["criteria_sha256"])
rows.append(("DTR1 A1 before numbers, C1-C3, A2 post hoc", "", "", "## A1 (2026-11-22, written BEFORE any script" in dtamd and "## A2 (POST HOC" in dtamd
             and all(f"- C{i}:" in dtamd for i in (1, 2, 3)) and "code corrections C1--C3" in TEX))
rows.append(("DTR1 frozen NO VERDICT, A2 words", "", "", all(dt[f]["words"]["R"] == "NO VERDICT" and dt[f]["words"]["R_under_A2"] == "INVISIBLE IN ROTATION CURVES"
             and dt[f]["words"]["P_under_A2"] == "VISIBLE BUT CONSISTENT" for f in ("canonical", "alt"))
             and "\\textbf{Frozen word: NO VERDICT} on both footings" in TEX and "\\textbf{INVISIBLE IN ROTATION CURVES} on both footings" in TEX and "is VISIBLE BUT\nCONSISTENT".replace("\n", " ") in TEX))
KA = dt["known_answers"]
chk("DTR1 KA3 max dev", max(KA[f]["KA3"]["max_dev"] for f in KA), "because KA3 fails ({:.2f})")
rows.append(("DTR1 KA3 as frozen FAIL, A2 PASS", "", "", all(KA[f]["KA3"]["pass_"] is False and KA[f]["KA3"]["A2_posthoc_pass"] is True for f in KA)))
gn = max(KA[f]["KA3"]["max_dev_grid_nodes"] for f in KA)
rows.append(("DTR1 KA3 grid nodes ~1e-6", gn, "$10^{-6}$", 5e-7 < gn < 1.5e-6 and "the deviation is $10^{-6}$ at the grid nodes" in TEX))
chk("DTR1 KA3 samples", te(max(KA[f]["KA3"]["max_dev_samples"] for f in KA)), "{} over the graded samples")
RR = dt["canonical"]["R"]["dwarf|fit"]
chk("DTR1 R median r_t/R_last canonical", (RR["k2"]["rt_over_Rlast_16_50_84"][1], RR["k3"]["rt_over_Rlast_16_50_84"][1]), "at a median {0[0]:.2f} / {0[1]:.2f} times the last measured radius")
rows.append(("DTR1 R n 60, DDO170 only at k 3", "", "", RR["k2"]["n"] == 60 and RR["k2"]["n_trunc"] == 0 and RR["k3"]["n_trunc"] == 1
             and [g["name"] for g in RR["k3"]["truncated"]] == ["DDO170"] and RR["k3"]["truncated"][0]["d_rms"] < 0 and "Across 60 SPARC dwarfs" in TEX and "(DDO170,\n$k = 3$)".replace("\n", " ") in TEX))
ft = [dt[f]["P"]["dwarf|GP|x1.0"]["f_t"] for f in ("canonical", "alt")]
chk("DTR1 P cut inside data", (100 * min(ft), 100 * max(ft)), "for {0[0]:.0f}--{0[1]:.0f}\\,\\% of dwarfs")
cP = [dt[f]["P"]["control|GP|x1.0"] for f in ("canonical", "alt")]
rows.append(("DTR1 control 17 of 20 short", [c["n_trunc"] for c in cP], "17 of 20", all(c["n_trunc"] == 17 and c["n"] == 20 for c in cP) and "(17 of 20 short" in TEX))
chk("DTR1 control rms", tuple(c["delta_all"] for c in cP), "rms up by {0[0]:.3f} / {0[1]:.3f} dex")
rows.append(("DTR1 MUTATE bite", "", "", all(dt[f]["MUTATE"]["M1_bites"] and dt[f]["MUTATE"]["M2_bites"] for f in ("canonical", "alt")) and "Both\nmutations bite".replace("\n", " ") in TEX))
has("DTR1 not a clean test", dtres, "SPARC dwarfs are therefore not a clean test of the dwarf supply.", "SPARC dwarfs are therefore not a clean test of the dwarf supply")

# --- version 1.2 statements (lead verification, dilemma, abstract) ---
for s in ("STP1, DSW1, DTR1 and RAD1 were re-run from mirrors: every json file is identical apart from timing.",
          "its Part A and supply S2 were not re-run by the lead.",
          "cells stopped by its 240 s wall-clock cap depend on machine load; all of them read NOT EVALUABLE.",
          "That is a reproducibility defect of SHK2",
          "The lead recompiled \\texttt{STP1.lean}, \\texttt{DSW1.lean} and \\texttt{RAD1.lean}: each main file exits 0 and each twin fails.",
          "Gathering needs the dust phase", "Standing needs the held phase", "The transition needs an energy outlet",
          "Every outlet tried fails.", "The branch not closed is a halo of phase-mixed dust",
          "gathering needs the dust phase, standing needs the held phase, and the transition needs an energy outlet",
          "version 1.2 (version 1.1: 22 November 2026, DOI 10.5281/zenodo.24443975"):
    rows.append(("v1.2 sentence: " + s[:50], "", "", s in TEX))
rows.append(("v1.2 no 'solved', no favour claim", "", "", re.search(r"\bsolved\b", TEX.lower()) is None and "favour the framework" not in TEX and "favor the framework" not in TEX))

bad = [r for r in rows if not r[3]]
for r in rows:
    print(("PASS " if r[3] else "FAIL ") + f"{r[0]}: source {r[1]} | tex {r[2]}")
print(f"{len(rows) - len(bad)} of {len(rows)}")
if MUT or MUTG or MUTC or any(M12.values()):
    tag = "MUTATE-GLR1: " if MUTG else "MUTATE-CLA2: " if MUTC else next((f"MUTATE-{k.upper()}: " for k, v in M12.items() if v), "MUTATE: ")
    print(tag + ("BITES" if bad else "DOES NOT BITE")); sys.exit(0 if bad else 1)
sys.exit(1 if bad else 0)
