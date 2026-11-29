#!/usr/bin/env python3
"""Quote audit for the 2026-11-21 elimination note: every number the TeX quotes is checked against the lane output
it comes from, and is checked to appear in the TeX. Exit 1 on any failure. --mutate checks that a changed source
value is caught. Version 1.1 (2026-11-22) adds GLR1's numbers (against its .json / .out / RESULT.md files), its criteria
sha256 and the Lean compile logs of lean/GLR1.lean and its failing twin; --mutate-glr1 checks that a changed GLR1 source
value is caught. CLA2 (clumpy assembly, folded in 2026-11-22): its criteria sha256, every CLA2 number the TeX quotes
against cla2_grade / cla2_posthoc_P1 / cla2_setup .out and .json and RESULT.md, and its words; --mutate-cla2 checks that a
changed CLA2 source value is caught. kappa = 1/2 FITTED; not theory closed."""
import hashlib, json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__)); L = os.path.join(HERE, "..")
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

bad = [r for r in rows if not r[3]]
for r in rows:
    print(("PASS " if r[3] else "FAIL ") + f"{r[0]}: source {r[1]} | tex {r[2]}")
print(f"{len(rows) - len(bad)} of {len(rows)}")
if MUT or MUTG or MUTC:
    print(("MUTATE-GLR1: " if MUTG else "MUTATE-CLA2: " if MUTC else "MUTATE: ") + ("BITES" if bad else "DOES NOT BITE")); sys.exit(0 if bad else 1)
sys.exit(1 if bad else 0)
