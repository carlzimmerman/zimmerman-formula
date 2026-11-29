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
re-run line; --mutate-shk3 changes one SHK3 source value and must be caught. Version 1.3 (2026-11-23, folder closure_2026_11_23/deposit_v1_3; the v1.2 and
v1.3 lanes are read from closure_2026_11_22) adds HRE1, HRE2, NDT1, MDF1, PMX1 and SHK4: each lane's criteria sha256
against its FROZEN_SHA256.txt and its own json, its amendments, words, every quoted number against the lane's .json /
.out / RESULT.md, the Lean compile logs of HRE1, NDT1, MDF1 and PMX1 (main exit 0; twin exit 1, every mutated theorem
failing where the TeX says so), the lead's verification lines and the root-identity statements; --mutate-hre1,
--mutate-hre2, --mutate-ndt1, --mutate-mdf1, --mutate-pmx1 and --mutate-shk4 each change one source value of that lane
and must be caught. DEC1 (closure_2026_11_23, added to the v1.3 kit on 2026-11-23): its criteria sha256 against its
FROZEN_SHA256.txt and every json of the lane, its amendments, words, every quoted number against dec1_numbers.json /
dec1_grade.json / dec1_numbers_MUTATE.json / RESULT.md / AMENDMENTS.md / INVENTORY.md, the Lean compile logs (main exit 0,
9 theorems; twin exit 1 failing on all 4 theorems) and the lead's lines; --mutate-dec1 changes one DEC1 source value and
must be caught. kappa = 1/2 FITTED; not theory closed."""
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
L2 = os.path.join(HERE, "..", "..", "closure_2026_11_22")   # v1.3 kit lives in closure_2026_11_23; the v1.2 and v1.3 lanes are in closure_2026_11_22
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
          # v1.3: the date line now leads with version 1.3; the v1.2 / v1.1 record line is checked in its new form
          "version 1.2: 22 November 2026, DOI 10.5281/zenodo.24452275; version 1.1: 22 November 2026, DOI 10.5281/zenodo.24443975"):
    rows.append(("v1.2 sentence: " + s[:50], "", "", s in TEX))
rows.append(("v1.2 no 'solved', no favour claim", "", "", re.search(r"\bsolved\b", TEX.lower()) is None and "favour the framework" not in TEX and "favor the framework" not in TEX))

# ---- version 1.3 lanes (closure_2026_11_22): HRE1, HRE2, NDT1, MDF1, PMX1, SHK4 ----
# TEX is already folded to single spaces here. Each lane: criteria sha256 against FROZEN_SHA256.txt and the lane's own json,
# amendments, words, every quoted number against the lane's .json / .out / RESULT.md, Lean compile logs; --mutate-<lane>
# changes one source value of that lane and must be caught.
M13 = {k: f"--mutate-{k}" in sys.argv for k in ("hre1", "hre2", "ndt1", "mdf1", "pmx1", "shk4")}
FOLD = lambda x: " ".join(x.split())
def ok(label, cond, tex_s=None):
    rows.append((label, "", tex_s or "", bool(cond) and (tex_s is None or tex_s in TEX)))
def q(label, value, fmt):
    s_ = fmt.format(value); rows.append((label, s_, s_, s_ in TEX))
def hasf(label, src, s_, tex_s=None):
    rows.append((label, s_, tex_s or s_, FOLD(s_) in FOLD(src) and (tex_s or s_) in TEX))
def twin_all(lane, d, twin):
    """every theorem of the twin carries at least one compile error"""
    msrc, lm = T2(d + f"/{twin}"), T2(d + "/compile_MUTATE.txt")
    starts = [i + 1 for i, l in enumerate(msrc.splitlines()) if l.startswith("theorem ")]
    errs = [int(m) for m in re.findall(re.escape(twin) + r":(\d+):\d+: error", lm)]
    hit = {max(i for i, st in enumerate(starts) if st <= e) for e in errs if e >= starts[0]}
    rows.append((f"{lane} Lean twin fails on all {len(starts)} theorems", sorted(hit), len(starts), hit == set(range(len(starts)))))
def amd_heads(t):
    return re.findall(r"^## (A\d)", t, re.M)

# --- HRE1 ---
H1 = "HRE1_held_region_edge"
h1n = J2(H1 + "/hre1_numbers.json"); h1c = J2(H1 + "/hre1_check.json"); h1res = T2(H1 + "/RESULT.md"); h1amd = T2(H1 + "/AMENDMENTS.md")
h1d = T2(H1 + "/hre1_derive.out"); h1dm = T2(H1 + "/hre1_derive_MUTATE.out")
if M13["hre1"]:
    h1n["per_footing"]["canonical"]["Xlaw_xta"][1] += 1.0
pf = h1n["per_footing"]; C_, A_ = pf["canonical"], pf["alt"]
sha_row("HRE1", H1, h1n["criteria_sha256"])
ok("HRE1 one amendment A0, code fixes only", amd_heads(h1amd) == ["A0"] and "no criterion" in h1amd, "one amendment, A0, two code fixes, no criterion changed")
ok("HRE1 lane word DOES NOT EXIST both footings", all(pf[f]["E2"].startswith("DOES NOT EXIST") for f in pf) and "| **Lane** | **DOES NOT EXIST**" in h1res, "\\textbf{DOES NOT EXIST}")
ok("HRE1 negative branch", all(pf[f]["E2_negative_branch"].startswith("EXISTS ONLY WITH NEGATIVE CHARGE") for f in pf), "\\textbf{EXISTS ONLY WITH NEGATIVE CHARGE}")
ok("HRE1 E3 thick transition", all(pf[f]["E3"] == "DOES NOT HELP (STATIC)" for f in pf), "\\textbf{DOES NOT HELP (STATIC)}")
ok("HRE1 E4 DILEMMA STANDS", all(pf[f]["E4"] == "DILEMMA STANDS" for f in pf), "\\textbf{DILEMMA STANDS}")
ok("HRE1 sympy residuals zero", "all sympy residuals zero: True   TS implication holds: True" in h1d)
ok("HRE1 MT2 (tension flipped): T-S fails", "TS implication holds: False" in h1dm and "MT2 BITES (tension sign flipped" in h1res)
ok("HRE1 MT1 / MT3 bite", all(pf[f]["MT1"].startswith("BITES") and pf[f]["MT3"].startswith("BITES") for f in pf), "Mutations MT1 (exterior law-on), MT2 (tension sign flipped) and MT3 (negative charge allowed) bite")
lean_rows("HRE1", H1, "HRE1.lean", "HRE1_MUTATE.lean", 8)
twin_all("HRE1", H1, "HRE1_MUTATE.lean")
ok("HRE1 finite-difference check", h1c["violations"] == 0 and h1c["profiles"] == 400 and h1c["word"] == "T-S CONFIRMED", f"no violation at {h1c['points_divP_le0']} points on 400 profiles")
q("HRE1 F2 gravity on skin dust", (max(C_["F2"]), min(C_["F2"]), max(A_["F2"]), min(A_["F2"])), "gravity on the skin's dust part & ${0[0]:.2f}$ to ${0[1]:.2f}$ & ${0[2]:.2f}$ to ${0[3]:.2f}$")
q("HRE1 F4 coupled streams", (te(C_["F4"][0]), te(C_["F4"][1]), te(A_["F4"][0]), te(A_["F4"][1])), "coupled as in reading O & {0[0]} to {0[1]} & {0[2]} to {0[3]}")
q("HRE1 F5 conversion bound", (C_["F5"][0], C_["F5"][1], A_["F5"][0], A_["F5"][1]), "conversion events (bound) & {0[0]:.3f}--{0[1]:.3f} & {0[2]:.3f}--{0[3]:.3f}")
q("HRE1 F6 negative skin", (max(C_["F6_Mb"]), min(C_["F6_Mb"]), max(A_["F6_Mb"]), min(A_["F6_Mb"])), "($M_b$) & ${0[0]:.1f}$ to ${0[1]:.1f}$ & ${0[2]:.1f}$ to ${0[3]:.1f}$")
cm = max(C_["coupled_max"], A_["coupled_max"])
ok("HRE1 coupled sum at most 0.12", 0.115 <= cm < 0.125, "the coupled terms sum to at most 0.12 against a line of 1")
q("HRE1 reflected streams", (min(C_["F4p"] + A_["F4p"]), max(C_["F4p"] + A_["F4p"])), "would carry {0[0]:.0f}--{0[1]:.0f} times the need")
q("HRE1 shooting", max(C_["shoot_max"], A_["shoot_max"]), "negative within {:.3f}\\,$R_k$ in every cell")
qw = {c["quarter_wave_pc_real_mu"] for c in h1n["cells"]}
q("HRE1 quarter wavelength", max(qw), "within a quarter wavelength ({:.3f} pc)")
ok("HRE1 skin 0.11 pc", all(abs(c["delta_pc"] - 0.1125) < 1e-3 for c in h1n["cells"]), "across ACT2's 0.11 pc skin")
q("HRE1 skin fall time", tuple(x / 1e6 for x in C_["t_ff_yr"] + A_["t_ff_yr"]), "in {0[0]:.2f}--{0[1]:.2f} Myr (canonical) / {0[2]:.2f}--{0[3]:.2f} Myr (alt)")
q("HRE1 law tail at R_k", tuple(C_["Q_k"] + A_["Q_k"]), "{0[0]:.1f}--{0[1]:.1f} (canonical) / {0[2]:.1f}--{0[3]:.1f} (alt) visible masses at $R_k$")
q("HRE1 law tail to turnaround", tuple(C_["Xlaw_xta"] + A_["Xlaw_xta"]), "growing to {0[0]:.0f}--{0[1]:.0f} / {0[2]:.0f}--{0[3]:.0f} at turnaround")
has("HRE1 CPF1 gathering bound", cpf, "self-gravity bracket 1.727", "against at most 1.727 that a law-on clock gathers (CPF1)")
ok("HRE1 known answers KA1-KA4 pass", all(bool(v["ok"]) for v in h1n["known_answers"].values()) and len(h1n["known_answers"]) == 4)

# --- HRE2 ---
H2 = "HRE2_falling_edge_dynamics"
h2g = J2(H2 + "/hre2_grade.json"); h2go = T2(H2 + "/hre2_grade.out"); h2res = T2(H2 + "/RESULT.md"); h2amd = T2(H2 + "/AMENDMENTS.md")
h2crit = T2(H2 + "/FROZEN_CRITERIA.md"); h2e = T2(H2 + "/hre2_shells_A1_eta005.out")
if M13["hre2"]:
    h2g["per_footing"]["alt"]["MT_2x"]["median_tc_ratio"] += 0.02
sha_row("HRE2", H2, h2g["criteria_sha256"])
ok("HRE2 amendments A0, A1, A2 (A1/A2 post hoc)", amd_heads(h2amd) == ["A0", "A1", "A2"] and h2amd.count("POST HOC") >= 2, "amendments A0 (a code fix), A1 and A2 (post hoc)")
pf2 = h2g["per_footing"]
ok("HRE2 every frozen physics word NOT EVALUABLE", all("NOT EVALUABLE" in pf2[f][g]["word"] for f in pf2 for g in ("A1", "A1N400", "A2", "B1", "B1N400", "B0"))
   and all(w.startswith("NOT EVALUABLE") for f in pf2 for g in ("B1", "B1N400") for w in pf2[f][g]["words"]), "As frozen, every physics word is \\textbf{NOT EVALUABLE} on both footings")
ok("HRE2 KA-E fails, KA-R fails for B", all(pf2[f]["KA_E"]["pass_"] is False and pf2[f]["KA_R_B1"]["pass_"] is False for f in pf2))
grp = {}; cur = None
for line in h2go.splitlines():
    m = re.match(r"\[(\w+)\] group (\S+)", line)
    if m: cur = m.groups(); continue
    m = re.search(r"drift ([\d.e+-]+)$", line)
    if m and cur and ": NOT EVALUABLE" in line: grp.setdefault(cur, {}).setdefault("drift", []).append(float(m.group(1)))
    m = re.search(r"POST HOC: solvability edge at ([\d.]+) Gyr \(t/t0 ([\d.]+)\); edge speed to 0.75 R_e0 (\S+) v_f", line)
    if m and cur:
        g_ = grp.setdefault(cur, {}); g_.setdefault("t", []).append(float(m.group(1))); g_.setdefault("tt0", []).append(float(m.group(2)))
        if m.group(3) != "None": g_.setdefault("v", []).append(float(m.group(3)))
dA1 = grp[("canonical", "A1")]["drift"] + grp[("alt", "A1")]["drift"]
ok("HRE2 KA-E 12 A cells", len(dA1) == 12 and all(x > 1e-3 for x in dA1), "fails in all 12 (A) cells")
q("HRE2 KA-E drift range", (te(min(dA1)), te(max(dA1))), "the drift before the first clip is {0[0]} to\n{0[1]}, against a line of $10^{{-3}}$".replace("\n", " "))
tA = {f: grp[(f, "A1")]["t"] + grp[(f, "A1N400")]["t"] for f in ("canonical", "alt")}
ttA = sum((grp[(f, g)]["tt0"] for f in ("canonical", "alt") for g in ("A1", "A1N400")), [])
vA = sum((grp[(f, g)]["v"] for f in ("canonical", "alt") for g in ("A1", "A1N400")), [])
tB = sum((grp[(f, g)]["t"] for f in ("canonical", "alt") for g in ("B1", "B1N400")), [])
q("HRE2 post hoc edge speed", (min(vA), max(vA)), "the edge peels inward at {0[0]:.2f}--{0[1]:.2f}\\,$v_f$")
q("HRE2 post hoc solvability edge (A)", (min(tA["canonical"]), max(tA["canonical"]), min(tA["alt"]), max(tA["alt"]), min(ttA), max(ttA)),
  "at {0[0]:.2f}--{0[1]:.2f} Gyr canonical and {0[2]:.2f}--{0[3]:.2f} Gyr alt (200 and 400 shells; {0[4]:.3f}--{0[5]:.3f} of $t_0$)")
q("HRE2 post hoc solvability edge (B)", (min(tB), max(tB)), "$s \\to 1$ at {0[0]:.2f}--{0[1]:.2f} Gyr, earlier than without infall")
ok("HRE2 abstract 0.4-0.8 Gyr", round(min(tA["alt"]), 1) == 0.4 and round(max(tA["canonical"]), 1) == 0.8, "collapses onto the action's solvability edge within 0.4--0.8 Gyr")
hasf("HRE2 COLLAPSES / NOT STATIONARY words", h2res, "**NOT STATIONARY; COLLAPSES**", "\\textbf{NOT STATIONARY; COLLAPSES}")
hasf("HRE2 layout off the law", h2res, "D_g = 0.22-0.42 dex", "the layout is 0.22--0.42 dex off the law")
hasf("HRE2 momentum flux supplied", h2res, "supplies <= 2.3e-5 W (HRE1 F4)", "supplies at most $2.3\\times10^{-5}$ of it (HRE1)")
de = [float(x) for x in re.findall(r"drift pre-clip ([\d.e+-]+)", h2e)]
q("HRE2 finer step drift (A1 eta 0.005)", (te(min(de)), te(max(de))), "4 times finer steps bring the drift to {0[0]} to {0[1]}")
hasf("HRE2 finer step and N 400 shifts", h2res, "t_se by <= 5 %. N 400 moves it by <= 7 %.", "move the edge-reaching time by at most 5\\,\\%; 400 shells in place of 200 move it by at most 7\\,\\%")
hasf("HRE2 kinetic energy", h2res, "KE reaches 0.30-0.81 of |PE_0|", "(0.30--0.81 of the initial $|PE|$)")
ok("HRE2 no outlet", "**No outlet.**" in h2res, "Nothing in the action removes the energy the falling edge releases")
q("HRE2 KA-S = MT-off", te(max(pf2[f]["KA_S"]["maxdev"] for f in pf2)), "the halo stays static to {}, GLR1's law, so MT-off bites")
ok("HRE2 KA-S pass, MT-off bites", all(pf2[f]["KA_S"]["pass_"] and pf2[f]["MT_off"] == "BITES" for f in pf2))
q("HRE2 MT-2x medians", (pf2["canonical"]["MT_2x"]["median_tc_ratio"], pf2["alt"]["MT_2x"]["median_tc_ratio"]), "collapse time to a median {0[0]:.2f} / {0[1]:.2f} of the main run (MT-2x bites)")
ok("HRE2 MT-2x BITES", all(pf2[f]["MT_2x"]["word"] == "BITES" for f in pf2))
hasf("HRE2 reading O caustic", h2res, "falls onto the edge within 0.6-1.3 Myr, which is a caustic", "a caustic within 0.6--1.3 Myr")
hasf("HRE2 edge force = HRE1 gate (KA-D)", h2res, "the truncated functional's edge force = 4 pi R_e^2 W(P_X) = HRE1 E1(b) at N = 0", "$4\\pi R_e^2 W(P_X)$, with no free parameter (known answer KA-D, sympy)")
ok("HRE2 KA-D", h2g["KA_D"] is True)
nj2 = len([f for f in os.listdir(os.path.join(L2, H2)) if f.endswith(".json")])
ok("HRE2 10 json files (lead line)", nj2 == 10, "HRE2 was re-run: all 10 json files are identical")

# --- NDT1 ---
N1_ = "NDT1_negative_dust_tail"
ng = J2(N1_ + "/ndt1_grade.json"); nres = T2(N1_ + "/RESULT.md"); namd = T2(N1_ + "/AMENDMENTS.md"); nder = T2(N1_ + "/ndt1_derive.out")
if M13["ndt1"]:
    ng["canonical"]["KiDS_T0"][1][2] += 0.02
sha_row("NDT1", N1_, ng["criteria_sha256"])
ok("NDT1 one amendment A1 post hoc (KA6)", amd_heads(namd) == ["A1"] and "POST HOC" in namd and "KA6" in namd, "one amendment, A1, post hoc: the criteria named the wrong limit for known answer KA6")
ok("NDT1 KA6 frozen fails, corrected passes; KA1-5 pass", ng["KA"]["KA6_as_frozen"] is False and ng["KA"]["KA6_corrected_posthoc"] is True and all(ng["KA"][f"KA{i}"] for i in range(1, 6)))
FF = ("canonical", "alt")
ok("NDT1 lane word NOT STATIC", all(ng[f]["lane"] == "NOT STATIC" for f in FF), "Lane word: \\textbf{NOT STATIC}")
ok("NDT1 N1 words", ng["N1"]["word"] == "GRAVITATES AS THE TOTAL CHARGE N" and ng["N1"]["meaning"].startswith("NEGATIVE ENERGY DENSITY OF THE K SECTOR"),
   "\\textbf{GRAVITATES AS THE TOTAL CHARGE N}")
ok("NDT1 N1 meaning in TeX", True, "\\textbf{NEGATIVE ENERGY DENSITY OF THE K SECTOR}")
hasf("NDT1 Poisson source total charge", nres, "So the Poisson source is rho_b + N_tot. It is not div P alone", "the Poisson source is $\\rho_b + N_{\\rm tot}$, the total charge, and not $\\nabla\\cdot P$ alone")
ok("NDT1 sympy residuals zero", "all sympy residuals zero: True" in nder)
ok("NDT1 N2 R-A NOT STATIC", all(ng[f]["N2_RA"] == "NOT STATIC (ACTION AS WRITTEN)" for f in FF), "\\textbf{NOT STATIC (ACTION AS WRITTEN)}")
ok("NDT1 N3a WEC/NEC, DEC fails, K sector negative", all(ng[f]["N3a"] == "TOTAL PASSES WEC AND NEC" and ng[f]["DEC_all"] is False and ng[f]["K_sector_negative_energy"] for f in FF),
   "(\\textbf{TOTAL PASSES WEC AND NEC})")
q("NDT1 DEC worst", round(-100 * min(ng[f]["DEC_worst"] for f in FF)), "the dominant one fails by up\nto {}\\,\\%".replace("\n", " "))
ok("NDT1 N3b NO VERDICT, post hoc NEUTRAL", all(ng[f]["N3b"].startswith("NO VERDICT") and ng[f]["N3b_posthoc"].startswith("NEUTRAL") for f in FF), "The stability word is NO VERDICT as frozen; post hoc the tail is neutral")
ok("NDT1 N3d join", all(ng[f]["N3d"] == "JOIN IS AN HRE1 EDGE" for f in FF), "(\\textbf{JOIN IS AN HRE1 EDGE})")
ok("NDT1 D2 already closed by physics", all(ng[f]["D2"].startswith("ALREADY CLOSED (by physics") for f in FF), "\\textbf{ALREADY CLOSED, now by physics}")
td = [x for f in FF for x in ng[f]["tail_dust"]]
q("NDT1 tail dust", (-max(td), -min(td)), "The tail holds\n$-{0[0]:.3f}$ to $-{0[1]:.3f}\\,M_b$ of dust".replace("\n", " "))
mu_ = [x for f in FF for x in ng[f]["RT_mu_range_per_Mpc"]]
q("NDT1 tuned mu_K", (min(mu_), max(mu_)), "tuned $\\mu_K(r)$, {0[0]:.3f} to {0[1]:.0f} per Mpc")
jl = [x for f in FF for x in ng[f]["join_layers"]]
q("NDT1 join layer", (max(jl), min(jl)), "a static join needs a layer of ${0[0]:.1f}$ to ${0[1]:.1f}\\,M_b$")
hasf("NDT1 P killed within 0.11 pc", nres, "there P is killed within 0.11 pc", "with $P$ killed within 0.11 pc")
am = [float(re.search(r"min ([\d.]+)", ng[f]["amount"]).group(1)) for f in FF]
a3 = [float(re.search(r"min ([\d.]+)", ng[f]["amount_300"]).group(1)) for f in FF]
ok("NDT1 amount words STANDS", all("STANDS" in ng[f]["amount"] and ng[f]["amount_300"].startswith("STANDS") for f in FF))
q("NDT1 amount at 100 kpc", tuple(am), "at least {0[0]:.3f} (canonical)\n/ {0[1]:.3f} (alt) of the law against a line of 0.794".replace("\n", " "))
q("NDT1 amount at 300 kpc", tuple(a3), "at 300 kpc {0[0]:.3f} / {0[1]:.3f}")
kt = {f: [r[2] for r in ng[f]["KiDS_T0"]] for f in FF}
ok("NDT1 KiDS T0 FAIL", all(r[1] == "FAIL" for f in FF for r in ng[f]["KiDS_T0"]))
q("NDT1 KiDS T0 dex", (min(kt["canonical"]), max(kt["canonical"]), min(kt["alt"]), max(kt["alt"])), "fails by {0[0]:.2f}--{0[1]:.2f} dex (canonical) and {0[2]:.2f}--{0[3]:.2f} dex (alt)")
ok("NDT1 MT1 bites, MT2 does not as frozen, MT3 post hoc", all(ng[f]["MT1"] == "BITES" and ng[f]["MT2"].startswith("DOES NOT BITE AS FROZEN") and ng[f]["MT3"].startswith("BITES (POST HOC") for f in FF),
   "MT1 bites; MT3 bites (post hoc reading); MT2 (the supply times 0.3) does not bite as frozen")
lean_rows("NDT1", N1_, "NDT1.lean", "NDT1_MUTATE.lean", 9)
twin_all("NDT1", N1_, "NDT1_MUTATE.lean")

# --- MDF1 ---
MD = "MDF1_mass_defect_payment"
mn = J2(MD + "/mdf1_numbers.json"); mres = T2(MD + "/RESULT.md"); mamd = T2(MD + "/AMENDMENTS.md"); mder = T2(MD + "/mdf1_derive.out")
if M13["mdf1"]:
    next(c for c in mn["cells"] if c["footing"] == "alt" and c["z"] == 0.3 and c["k"] == 3 and c["logMb"] == 11.5)["d10_Mpc"] += 0.01
sha_row("MDF1", MD, mn["criteria_sha256"])
ok("MDF1 amendments A0, A1 post hoc", amd_heads(mamd) == ["A0", "A1"] and "A1 POST HOC" in mamd, "amendments A0 (a crash fix, no criterion changed) and A1 (post hoc")
pm1 = mn["per_footing"]
ok("MDF1 lane word", all(pm1[f]["lane"] == "CONSISTENT PAYMENT (ENERGY) BUT MOMENTUM UNPAID" for f in FF), "\\textbf{CONSISTENT PAYMENT (ENERGY) BUT MOMENTUM UNPAID}")
for k_, w_ in (("energy", "ENERGY PAID"), ("momentum", "MOMENTUM UNPAID"), ("recoil", "RECOIL BREAKS THE HELD LAW"), ("b0_net", "SELF-PROPELS"),
               ("M4", "NOT CONSTRUCTIBLE AS AN ACTION TERM"), ("M5", "HARMLESS")):
    ok(f"MDF1 word {k_}", all(pm1[f][k_] == w_ for f in FF), f"\\textbf{{{w_}}}")
ok("MDF1 M2 NO VERDICT as frozen", all(pm1[f]["M2"] == "NO VERDICT" for f in FF) and mn["known_answers"]["KA_W"]["ok"] is False, "The size word M2 is NO VERDICT as frozen")
ok("MDF1 sympy identities zero", "ALL sympy identities zero: True" in mder)
cl = mn["cells"]
q("MDF1 charge broken", (te(min(c["dN_N_held"] for c in cl)), te(max(c["dN_N_held"] for c in cl))), "the charge is broken by {0[0]} to\n{0[1]} of itself".replace("\n", " "))
q("MDF1 M5 masses", te(max(max(abs(c["dMdyn_over_M"]), abs(c["dMlens_over_M"])) for c in cl)), "move by at most {} (\\textbf{{HARMLESS}})")
q("MDF1 front speed", (min(c["V_kms"] for c in cl), max(c["V_kms"] for c in cl)), "The front moves at {0[0]:.1f}--{0[1]:.1f} km\\,s$^{{-1}}$")
q("MDF1 V/c", (te(min(c["V_over_c"] for c in cl)), te(max(c["V_over_c"] for c in cl))), "($V/c$ from {0[0]} to {0[1]})")
q("MDF1 Pi_W", (min(c["Pi_W"] for c in cl), max(c["Pi_W"] for c in cl)), "per unit area, {0[0]:.2f}--{0[1]:.2f} of the weight")
hasf("MDF1 BI1 line", mres, "against BI1's 1e-3 line", "against BI1's $10^{-3}$ line")
q("MDF1 recoil", (min(c["dv_over_vf"]["2"] for c in cl), max(c["dv_over_vf"]["2"] for c in cl)), "moves each switched element at {0[0]:.1f}--{0[1]:.1f}\\,$v_f$ even at the fastest growth tried")
q("MDF1 self-propulsion", (min(c["d10_Mpc"] for c in cl), max(c["d10_Mpc"] for c in cl)), "self-propels a galaxy by {0[0]:.3f}--{0[1]:.3f} Mpc in 10 Gyr")
ok("MDF1 1 of 12 cells per footing over 0.1 Mpc", all(sum(c["d10_Mpc"] > 0.1 for c in cl if c["footing"] == f) == 1 and sum(c["footing"] == f for c in cl) == 12 for f in FF),
   "1 of 12 cells per footing over BI1's 0.1 Mpc line")
hasf("MDF1 mutations bite", mres, "MT1 BITES (wrong sign: ledger residual 2 s); MT2 BITES (displaced decrement", "Mutations MT1--MT3 bite")
hasf("MDF1 MT3 bites", mres, "MT3 BITES (a superluminal switch surface flips the momentum word", "Mutations MT1--MT3 bite")
lean_rows("MDF1", MD, "MDF1.lean", "MDF1_MUTATE.lean", 7)
twin_all("MDF1", MD, "MDF1_MUTATE.lean")
ok("MDF1 P1-P3 in Lean", all(f"theorem P{i}_" in T2(MD + "/MDF1.lean") for i in (1, 2, 3)), "(Lean \\texttt{MDF1.lean}, P1--P3, exit 0")

# --- PMX1 ---
PX = "PMX1_phase_mixed_held_halo"
pg = J2(PX + "/pmx1_grade.json"); pgo = T2(PX + "/pmx1_grade.out"); pres = T2(PX + "/RESULT.md"); pamd = T2(PX + "/AMENDMENTS.md")
ptol = J2(PX + "/pmx1_tolerance.json"); pder = T2(PX + "/pmx1_derive.out"); pcrit = T2(PX + "/FROZEN_CRITERIA.md")
HARMS = ("Hcoh(0.03)", "Hcoh(0.1)", "Hcoh(0.3)", "Hinc(0.3)")
if M13["pmx1"]:
    pg["arms"]["Hcoh(0.03)|canonical"]["cells"][3]["D_k"] = 1.05
sha_row("PMX1", PX, pg["criteria_sha256"])
ah = re.findall(r"^## (A\d) \(([^)]*)\)", pamd, re.M)
ok("PMX1 six amendments, A1 before numbers, A2-A6 post hoc", [a for a, _ in ah] == ["A1", "A2", "A3", "A4", "A5", "A6"] and "BEFORE any physics number" in ah[0][1]
   and all("POST HOC" in t for _, t in ah[1:]), "six amendments, A1 before any number, A2--A6 post hoc")
pw = pg["words"]
ok("PMX1 lane word NOT EVALUABLE (KA), dwarf too", all(pw[f]["lane"] == "NOT EVALUABLE (KA)" and pw[f]["dwarf"] == "NOT EVALUABLE (KA)" for f in FF), "\\textbf{Lane word as frozen: NOT EVALUABLE} on both footings, the dwarf\nend included".replace("\n", " "))
ok("PMX1 KA-D fails, KA-S passes", all(pg["ka"][f"{f}|KAD"] is False and pg["ka"][f"{f}|KAS"] is True for f in FF))
r1 = [float(x) for x in re.findall(r"R1/x_ta ([\d.]+) \(line <= 0.5\)", pgo)]
q("PMX1 KA-D first-passage stream", (min(r1), max(r1)), "the first-passage stream reaches {0[0]:.3f}--{0[1]:.3f}\\,$x_{{\\rm ta}}$")
ok("PMX1 KA-D four cells", len(r1) == 4)
hasf("PMX1 halved steps 1.66", pamd, "with every step halved, R1/x_ta = 1.66", "Halving every step leaves it at 1.66")
ok("PMX1 held-only words PHASE MIXING SUFFICES (and dwarf)", all(pw[f]["held_only"][a] == "PHASE MIXING SUFFICES" and pw[f]["held_only_dwarf"][a] == "PHASE MIXING SUFFICES" for f in FF for a in HARMS)
   and all(pw[f]["held_only"]["Hinc(1)"].startswith("NOT EVALUABLE") for f in FF), "\\textbf{PHASE MIXING SUFFICES}")
hc = [c for f in FF for a in HARMS for c in pg["arms"][f"{a}|{f}"]["cells"] if not c.get("missing")]
ok("PMX1 16 H-arm cells per footing", len(hc) == 32 and all(c["stationary"] and c["layout_pass"] and c["D_k_in_band"] for c in hc))
q("PMX1 H layout", (min(c["L"] for c in hc), max(c["L"] for c in hc)), "layout {0[0]:.3f}--{0[1]:.3f} dex from the law")
q("PMX1 H D_k", (min(c["D_k"] for c in hc), max(c["D_k"] for c in hc)), "$D_k$ {0[0]:.2f}--{0[1]:.2f}, stationary")
fo = max(c["f_osc"] for c in hc)
ok("PMX1 runs only to f_osc <= 0.011", 0.0095 < fo <= 0.011 and "f_osc stays <= 0.011" in pres, "The runs reach only $f_{\\rm osc} \\le 0.011$")
hasf("PMX1 STP1 left 0.09-0.31", pres, "f_osc 0.09-0.31", "ten to thirty times below what STP1's switch left\n(0.09--0.31, ungraded there)".replace("\n", " "))
f1 = [c["fmax_F1_all"] for c in ptol["cells"]]
q("PMX1 tolerance F1", (min(f1), max(f1)), "the tolerance is $f_{{\\rm osc,max}}$ = {0[0]:.2f}--{0[1]:.2f}")
ok("PMX1 tolerance F2 at least 3", all(c["fmax_F2_all"] >= 3 for c in ptol["cells"]), "and at least 3 for an isothermal form")
hasf("PMX1 deep line delta/y <= 0.22", pder, "the 0.054 dex line is delta/y <= 1 - 10^-0.108 = 0.2202", "so the 0.054 dex line is $\\delta/y \\le 0.22$")
ok("PMX1 derive A1-A5 pass", all(f"A{i} PASS" in pder for i in range(1, 6)))
lean_rows("PMX1", PX, "PMX1.lean", "PMX1_MUTATE.lean", 3)
hasf("PMX1 no edge force: STP1's push (PMX1 criteria)", pcrit, "STP1's exact derivative of E_W", "The runs use GLR1's and STP1's\nuntruncated push, with no edge force".replace("\n", " "))
hasf("PMX1 no edge force: lambda 0 is the untruncated functional (HRE2 criteria)", h2crit, "lambda = 0 is GLR1/STP1's untruncated functional", "with no edge force (HRE2's MT-off)")
ok("PMX1 SHK1 C1 STATIONARY OFF THE LAYOUT", all("[%s] SHK1 C1 word: STATIONARY OFF THE LAYOUT; dwarf end STATIONARY OFF THE LAYOUT" % f in pgo for f in FF), "\\textbf{STATIONARY OFF THE LAYOUT}")
sl = [c["Delta_med_signed"] for f in FF for c in pg["shk1"][f]["cells"] if not c.get("missing")]
q("PMX1 SHK1 signed layout", (min(sl), max(sl)), "(+{0[0]:.2f} to +{0[1]:.2f} dex)")
ok("PMX1 MT1 / MT3 bite, MT2 does not", all(pg["mutate"][f]["MT1"] and pg["mutate"][f]["MT3"] and not pg["mutate"][f]["MT2"] for f in FF),
   "MT1 (one period for all shells) and MT3 (push off) bite; MT2 (three times the oscillation energy) does not bite")

# --- SHK4 ---
S4 = "SHK4_interpenetrating_phases"
sg4 = J2(S4 + "/shk4_grade.json"); s4res = T2(S4 + "/RESULT.md"); s4amd = T2(S4 + "/AMENDMENTS.md")
if M13["shk4"]:
    sg4["C"]["S1|main|canonical|10.45|N400|k2"]["t_over_t0"] += 0.01
sha_row("SHK4", S4, sg4["criteria_sha256"])
ok("SHK4 amendments A0, A1 and A2 post hoc, no word changes", amd_heads(s4amd) == ["A0", "A1", "A2"] and s4amd.count("POST HOC") >= 2 and "no word changes" in s4amd,
   "amendments A0 (a process note), A1 and A2 (post hoc: diagnostics, and a\ngrader fix before the final grade); no word changes".replace("\n", " "))
ok("SHK4 lane word NOT EVALUABLE (word, dwarf, N200) both, known answers ok", all(sg4["lane"][f][w] == "NOT EVALUABLE" for f in FF for w in ("word", "dwarf", "N200")) and all(sg4["lane"][f]["known_answers_ok"] for f in FF),
   "\\textbf{Lane word as frozen: NOT EVALUABLE} on both footings, and so are the dwarf end, 200 zones, the cluster cell and\nsupply S2".replace("\n", " "))
mains = {k: v for k, v in sg4["C"].items() if k.split("|")[1] == "main"}
ok("SHK4 every MAIN run stops at the step cap", len(mains) >= 32 and all(v["status"] == "stopped (step cap)" and v["steps"] == 4000000 for v in mains.values()), "Every MAIN run stops at the 4,000,000-step cap")
m4 = {k: v for k, v in mains.items() if k.startswith("S1|main|") and "|N400|" in k}
clip = {f: [v["clip_frac"] for k, v in m4.items() if f"|{f}|" in k] for f in FF}
q("SHK4 clip fractions", (100 * min(clip["canonical"]), 100 * max(clip["canonical"]), 100 * min(clip["alt"]), 100 * max(clip["alt"])),
  "the clip fraction is {0[0]:.1f}--{0[1]:.0f}\\,\\% (canonical) and\n{0[2]:.0f}--{0[3]:.0f}\\,\\% (alt) of held shell-steps, against a line of 1\\,\\%".replace("\n", " "))
ok("SHK4 controls reproduce SHK3 and SHK1 bit for bit; KA-B", sg4["KA_CTRL"]["pass_"] and sg4["KA_CTRL"]["contact_max_rel"] == 0.0 and sg4["KA_CTRL"]["contact_same_stop"] and sg4["KA_CTRL"]["shk1_max_rel"] == 0.0 and sg4["KA_B"]["max_rel"] == 0.0,
   "the controls reproduce SHK3's\nstop and SHK1's MAIN run bit for bit".replace("\n", " "))
runs = {}
for k, v in m4.items():
    runs[tuple(k.split("|")[2:4])] = v
fl = [v for v in runs.values() if v["reflect"] > 0]
ok("SHK4 5 of 6 MAIN runs at the reflection floor", len(runs) == 6 and len(fl) == 5, "In 5 of 6 MAIN runs at 400 zones a held half-shell sits\npast its edge at the reflection floor".replace("\n", " "))
q("SHK4 reflections", (min(v["reflect"] for v in fl), max(v["reflect"] for v in fl)), "({0[0]} to {0[1]} reflections per run)")
q("SHK4 floor runs stop", (min(v["t_over_t0"] for v in fl), max(v["t_over_t0"] for v in fl)), "those runs reach only $t/t_0$ =\n{0[0]:.3f}--{0[1]:.3f}".replace("\n", " "))
fr = [v for k, v in m4.items() if "|canonical|10.45|" in k]
q("SHK4 furthest run", fr[0]["t_over_t0"], "(canonical, log $M_b$ 10.45, $t/t_0$ = {:.3f})")
q("SHK4 furthest run held share", (100 * min(v["f_held"] for v in fr), 100 * max(v["f_held"] for v in fr)), "holds {0[0]:.0f}--{0[1]:.0f}\\,\\% of the charge inside\n$R_k$".replace("\n", " "))
q("SHK4 furthest run layout", fr[0]["layout_dex"], "the layout {:.2f} dex off the law")
q("SHK4 furthest run hot share", (100 * min(v["hot_share"] for v in fr), 100 * max(v["hot_share"] for v in fr)), "keeps a hot share of {0[0]:.0f}--{0[1]:.0f}\\,\\% inside $R_k$")
hasf("SHK4 SHP1 excludes the hot halo on held charge", s4res, "a hot halo on top of held charge, which is what SHP1 excludes", "a hot halo on\ntop of held charge, which SHP1 excludes".replace("\n", " "))
hasf("SHK4 no dissipation", s4res, "No dissipation in the held phase.", "nothing in the held\nphase dissipates".replace("\n", " "))
hasf("SHK4 lone shell at the centre", s4res, "a lone lumped shell at the centre always meets m/r^2 = 1", "a lone shell at the centre always meets $m/r^2 = 1$")
ok("SHK4 MU / MA / MP bite", all(sg4[f"MU|{f}"] is True and sg4[f"MA|{f}"]["bites"] and sg4[f"MP|{f}"]["bites"] for f in FF), "MU (unpaid) and\nMA (push off) bite; MP (held shells feel the hot pressure) bites weakly".replace("\n", " "))
hasf("SHK4 not decided: past the edge", s4res, "whether the action allows held charge past its solvability edge", "Not decided here: whether the action allows held\ncharge past its solvability edge".replace("\n", " "))
ok("SHK4 first switch ~0.008", all(0.0075 < v["t_first_over_t0"] < 0.0095 for v in m4.values()))


# ---- DEC1 (closure_2026_11_23): decoupling the phantom from the charge ----
L3 = os.path.join(HERE, "..")
J3 = lambda p: json.load(open(os.path.join(L3, p)))
T3_ = lambda p: open(os.path.join(L3, p), encoding="utf-8").read()
MDEC = "--mutate-dec1" in sys.argv
DE = "DEC1_decouple_phantom_from_charge"
dn = J3(DE + "/dec1_numbers.json"); dgr = J3(DE + "/dec1_grade.json"); dnm = J3(DE + "/dec1_numbers_MUTATE.json")
dres = T3_(DE + "/RESULT.md"); damd = T3_(DE + "/AMENDMENTS.md"); dder = T3_(DE + "/dec1_derive.out"); dinv = T3_(DE + "/INVENTORY.md")
dcrit = T3_(DE + "/FROZEN_CRITERIA.md"); dnout = T3_(DE + "/dec1_numbers.out"); dmout = T3_(DE + "/dec1_numbers_MUTATE.out")
if MDEC:
    dn["rows"]["alt"]["disformal"]["R_GW"]["min_delay_3Mpc_s"] *= 1.1
crit = hashlib.sha256(open(os.path.join(L3, DE, "FROZEN_CRITERIA.md"), "rb").read()).hexdigest()
frz = T3_(DE + "/FROZEN_SHA256.txt").split()[0]
rows.append(("DEC1 criteria sha256", crit, frz, crit == frz == dn["criteria_sha256"] == dgr["criteria_sha256"] == dnm["criteria_sha256"]
             and f"\\texttt{{{crit[:8]}...{crit[-7:]}}}" in TEX))
ok("DEC1 amendments A0 (code fix), A1 post hoc (KA3)", amd_heads(damd) == ["A0", "A1"] and "no criterion changed" in damd and "POST HOC" in damd and "KA3" in damd,
   "Amendments A0 (a code fix, no criterion changed) and A1 (post hoc: known answer KA3 named the wrong comparison set)")
ok("DEC1 not blind (disclosed)", "Disclosure (not blind)" in dcrit, "not blind (disclosed)")
gf = dgr["footings"]
ok("DEC1 lane word NOT CONSTRUCTIBLE both footings, D-c tie D-b", all(gf[f]["lane_word"].startswith("NOT CONSTRUCTIBLE") and gf[f]["best"].startswith("D-c (tie with D-b)") for f in FF),
   "Lane word: \\textbf{NOT CONSTRUCTIBLE} on both footings (the best class, D-c, tied with D-b)")
ok("DEC1 D-a ALREADY CLOSED (X6 C1b, MBS1 D4, HY1), FAILS AT R-SPARC", all(gf[f]["D-a"]["word"] == "ALREADY CLOSED (X6 C1b; MBS1 D4; HY1)" and gf[f]["D-a"]["rows_word"] == "FAILS AT R-SPARC" for f in FF),
   "ALREADY CLOSED} (X6 C1b, MBS1 D4, HY1)")
ok("DEC1 D-b / D-c NOT CONSTRUCTIBLE (C1 closed key; C2, C3)", all(gf[f][c]["word"] == "NOT CONSTRUCTIBLE (C1 CLOSED KEY; C2, C3 also fail)" for f in FF for c in ("D-b", "D-c")),
   "\\textbf{D-b and D-c: NOT CONSTRUCTIBLE.}")
ok("DEC1 construct C1-C3 fail", all(dgr["construct"][c].startswith("FAILS") for c in ("C1", "C2", "C3")))
ok("DEC1 Einstein-frame ALREADY CLOSED", all(gf[f]["Einstein-frame reading"]["word"] == "ALREADY CLOSED (MBS1 D1; CBK1 EXCLUDED BY DESI)" for f in FF),
   "is \\textbf{ALREADY CLOSED} (MBS1 D1; CBK1, EXCLUDED BY DESI)")
for f in FF:
    for c in ("D-b", "D-c"):
        br = gf[f][c]["branches"]
        ok(f"DEC1 {f} {c} disformal SPARC/KiDS PASS, GW FAIL", br["disformal"]["rows"] == {"R-SPARC": "PASS", "R-KiDS": "PASS", "R-GW": "FAIL"})
        ok(f"DEC1 {f} {c} conformal SPARC/GW PASS, KiDS NO VERDICT (A1: FAIL)", br["conformal"]["rows"] == {"R-SPARC": "PASS", "R-KiDS": "NO VERDICT (KA3)", "R-GW": "PASS"}
           and br["conformal"]["rows_word_A1_posthoc"] == "FAILS AT R-KiDS")
ok("DEC1 KA: 1, 2, 4, 5, 6 pass; KA3 fails as frozen, passes under A1", all(dgr["KA"][k] for k in ("KA1", "KA2", "KA4", "KA5", "KA6")) and dgr["KA"]["KA3"] is False and dgr["KA"]["KA3_A1_posthoc"] is True,
   "known answers KA1, KA2, KA4, KA5 and KA6 pass")
ok("DEC1 sympy residuals zero", "all residuals zero: True" in dder, "sympy residuals 0; Lean \\texttt{DEC1.lean}")
ok("DEC1 S3 stress", "S3 d/dx T^x_x + Theta' l (on shell): residual = 0" in dder, "$\\partial_x T^x{}_x = -\\Theta'\\,\\ell$ (sympy, residual 0)")
R_ = {f: dn["rows"][f] for f in FF}
q("DEC1 D-a beside SPARC", (R_["canonical"]["D-a"]["beside|k2"]["R_SPARC"]["worst"], R_["alt"]["D-a"]["beside|k2"]["R_SPARC"]["worst"]), "worst bin {0[0]:.3f} / {0[1]:.3f} dex (canonical / alt) with the dust beside the law")
q("DEC1 D-a total SPARC", (R_["canonical"]["D-a"]["total|k2"]["R_SPARC"]["worst"], R_["alt"]["D-a"]["total|k2"]["R_SPARC"]["worst"]), "{0[0]:.3f} / {0[1]:.3f} with the law of the total")
q("DEC1 abstract D-a beside", (R_["canonical"]["D-a"]["beside|k3"]["R_SPARC"]["worst"], R_["alt"]["D-a"]["beside|k3"]["R_SPARC"]["worst"]), "missed by {0[0]:.3f} / {0[1]:.3f} dex")
ok("DEC1 D-a k2 = k3, FAIL", all(R_[f]["D-a"][r + "|k2"] == R_[f]["D-a"][r + "|k3"] and R_[f]["D-a"][r + "|k2"]["R_SPARC"]["status"] == "FAIL" for f in FF for r in ("beside", "total")))
q("DEC1 fd_max", (R_["canonical"]["D-a"]["beside|k2"]["fd_max"], R_["alt"]["D-a"]["beside|k2"]["fd_max"], R_["canonical"]["D-a"]["total|k2"]["fd_max"], R_["alt"]["D-a"]["total|k2"]["fd_max"]),
  "is {0[0]:.3f} / {0[1]:.3f} of the law's phantom (beside) and {0[2]:.3f} / {0[3]:.3f} (law of the total)")
hasf("DEC1 CLA2 supply 0.77-1.02", dres, "CLA2's supply is 0.77-1.02", "against CLA2's supply of 0.77--1.02")
kb = [x for f in FF for x in R_[f]["D-a"]["beside|KiDS"]["max_abs_range"]]; kt_ = [x for f in FF for x in R_[f]["D-a"]["total|KiDS"]["max_abs_range"]]
ok("DEC1 D-a KiDS FAIL", all(R_[f]["D-a"][r]["word"] == "FAIL" for f in FF for r in ("beside|KiDS", "total|KiDS")))
q("DEC1 D-a KiDS", (min(kb), max(kb), min(kt_), max(kt_)), "On KiDS it fails by {0[0]:.2f}--{0[1]:.2f} dex (beside) and {0[2]:.2f}--{0[3]:.2f} (law of the\ntotal)".replace("\n", " "))
q("DEC1 law-only SPARC", (R_["canonical"]["disformal"]["R_SPARC"]["worst"], R_["alt"]["disformal"]["R_SPARC"]["worst"]), "the rotation curves pass ({0[0]:.3f} / {0[1]:.3f} dex)")
ok("DEC1 disformal KiDS law in every cell", all(R_[f]["disformal"]["R_KiDS"]["word"] == "PASS" and max(R_[f]["disformal"]["R_KiDS"]["max_abs_range"]) < 1e-9 for f in FF), "KiDS passes in every\ncell".replace("\n", " "))
gw3 = (R_["canonical"]["disformal"]["R_GW"]["min_delay_3Mpc_s"], R_["alt"]["disformal"]["R_GW"]["min_delay_3Mpc_s"])
ok("DEC1 GW min delay = min over k at 3 Mpc", all(abs(R_[f]["disformal"]["R_GW"]["min_delay_3Mpc_s"] - min(R_[f]["disformal"]["R_GW"]["cells"][f"k{k}|3Mpc"]["total_s"] for k in (2, 3))) < 1e-6 * R_[f]["disformal"]["R_GW"]["min_delay_3Mpc_s"]
   and R_[f]["disformal"]["R_GW"]["status"] == "FAIL" for f in FF))
q("DEC1 GW 3 Mpc delay", (te(gw3[0]), te(gw3[1])), "the delay is {0[0]}\\,s (canonical) / {0[1]}\\,s (alt), the smaller over $k$")
q("DEC1 GW abstract", (te(gw3[0]), te(gw3[1])), "behind gravitons by {0[0]}\\,s (canonical) / {0[1]}\\,s (alt) against a line of 10\\,s")
q("DEC1 GW times the 10 s line", te(min(gw3) / 10), "{} times the 10\\,s line")
gw2 = [min(R_[f]["disformal"]["R_GW"]["cells"][f"k{k}|2Rs"]["total_s"] for k in (2, 3)) for f in FF]
ok("DEC1 GW 2Rs both footings round to 4.5e6", all(te(x) == te(gw2[0]) for x in gw2) and all(abs(x - y) < 1 for x, y in zip(gw2, (gf[f]["D-c"]["branches"]["disformal"]["GW_min_delay_2Rs_s"] for f in FF))))
q("DEC1 GW 2Rs", te(gw2[0]), "it is still {}\\,s")
rs = [p_["R_s_kpc"] for f in FF for c in R_[f]["disformal"]["R_GW"]["cells"].values() for p_ in c["parts"].values()]
q("DEC1 R_s range", (min(rs), max(rs)), "$R_s$ = {0[0]:.0f}--{0[1]:.0f} kpc")
hasf("DEC1 GW hosts and path", dcrit, "host NGC 4993 (M_b 1e11 Msun) exit 2 kpc -> R_void, Milky Way (6e10)", "hosts NGC 4993, $10^{11}\\,M_\\odot$, and the Milky\nWay, $6\\times10^{10}\\,M_\\odot$".replace("\n", " "))
ok("DEC1 conformal GW 0", all(dnm["MUT"][f]["MT4"]["delay_s"] == 0.0 for f in FF), "the delay is 0 identically")
kc = {f: R_[f]["conformal"]["R_KiDS"] for f in FF}
ok("DEC1 conformal KiDS FAIL all 8 cells", all(kc[f]["word"] == "FAIL" and len(kc[f]["cells"]) == 4 and all(c["status"] == "FAIL" for c in kc[f]["cells"].values()) for f in FF), "KiDS fails in all 8 cells")
q("DEC1 conformal KiDS", tuple(kc["canonical"]["max_abs_range"] + kc["alt"]["max_abs_range"]), "{0[0]:.3f}--{0[1]:.3f} dex (canonical) / {0[2]:.3f}--{0[3]:.3f}\n(alt), NDT1's".replace("\n", " "))
q("DEC1 abstract conformal KiDS", tuple(kc["canonical"]["max_abs_range"] + kc["alt"]["max_abs_range"]), "{0[0]:.3f}--{0[1]:.3f} / {0[2]:.3f}--{0[3]:.3f} dex off")
ok("DEC1 conformal = NDT1 T0 counts (A1)", [c["n_over"] for c in kc["canonical"]["cells"].values()] == [41, 44, 44, 47] and [c["n_over"] for c in kc["alt"]["cells"].values()] == [43, 45, 45, 48]
   and "(41, 44, 44, 47 canonical; 43,\n45, 45, 48 alt)" in damd, "NDT1's truncated-profile numbers cell by cell")
hasf("DEC1 KA3 z 0.3 only", damd, "That range in NDT1's RESULT is for the z 0.3 cells only", "NDT1's $z = 0.3$ range only")
c3 = dn["C3"]
fm = {f: [v["fixed_mass_demand"] for k, v in c3.items() if k.startswith(f + "|")] for f in FF}
sc = {f: [v["self_consistent_demand"] for k, v in c3.items() if k.startswith(f + "|")] for f in FF}
q("DEC1 C3 fixed mass", (min(fm["canonical"]), max(fm["canonical"]), min(fm["alt"]), max(fm["alt"])), "{0[0]:.3f}--{0[1]:.3f}\\,$M_b$ (canonical) / {0[2]:.3f}--{0[3]:.3f} (alt) more out to turnaround")
q("DEC1 C3 law tail", (round(min(sc["canonical"])), round(max(sc["canonical"])), round(min(sc["alt"])), round(max(sc["alt"]))), "{0[0]}--{0[1]} / {0[2]}--{0[3]}\\,$M_b$ at the KiDS cells")
q("DEC1 KA4 record GW set-up", (te(dn["KA"]["KA4"]["delay_s"]["canonical"], 2), te(dn["KA"]["KA4"]["delay_s"]["alt"], 2)), "{0[0]} / {0[1]}\\,s")
hasf("DEC1 record GW170817 3.5e7 / 3.9e7 (inventory)", dinv, "Delta_t 3.5e7 s (canonical) / 3.9e7 s (alt)", "(\\texttt{prep\\_2026/gw170817\\_check}: 3.5e7 / 3.9e7\\,s)")
hasf("DEC1 new: D-b / D-c, GW beyond supply, keyless identity not on record", dinv, "No lane graded the GW170817 photon-graviton delay with the field effect restricted to beyond the supply radius.",
     "New here: D-b and D-c written and tested as actions, the keyless\ndouble-count identity, and the delay with the field part beyond the supply only".replace("\n", " "))
hasf("DEC1 action one line", dres, "S = S_v3s[g] + S_m[A(chi)^2 g + B(chi) n n]", "$S = S_{\\rm v3s}[g] + S_m[A(\\chi)^2 g + B(\\chi)\\,nn]$")
ok("DEC1 MT1-MT4 bite both footings; twin", all(dgr["MUTATE"][f][m] == "BITES" for f in FF for m in ("MT1", "MT2", "MT3", "MT4")) and dgr["MUTATE"]["MT5_lean_twin"].startswith("BITES"),
   "bite on both footings; known answers")
ok("DEC1 MUTATE flips", all(dnm["MUT"][f]["MT1"] == {"R_KiDS": "FAIL", "before": "PASS"} and dnm["MUT"][f]["MT2"]["k2"] == "FAIL" and dnm["MUT"][f]["MT3"]["k2"] == "PASS" and dnm["MUT"][f]["MT4"]["R_GW"] == "PASS" for f in FF))
# Lean: main 9 theorems exit 0; twin exit 1 with every theorem failing
dlc, dlm = T3_(DE + "/compile.txt"), T3_(DE + "/compile_MUTATE.txt"); dsrc, dmsrc = T3_(DE + "/DEC1.lean"), T3_(DE + "/DEC1_MUTATE.lean")
ndt = len(re.findall(r"^theorem ", dsrc, re.M))
ok("DEC1 Lean main: exit 0, no error, no sorry, 9 theorems", dlc.strip().endswith("exit 0") and "error" not in dlc and "sorry" not in dsrc and ndt == 9, "9 theorems, exit 0")
st = [i + 1 for i, l in enumerate(dmsrc.splitlines()) if l.startswith("theorem ")]
er = [int(m) for m in re.findall(r"DEC1_MUTATE\.lean:(\d+):\d+: error", dlm)]
hit = {max(i for i, s0 in enumerate(st) if s0 <= e) for e in er if e >= st[0]}
ok("DEC1 Lean twin: exit 1, fails on all 4 theorems", dlm.strip().endswith("exit 1") and len(st) == 4 and hit == set(range(4)) and "sorry" not in dmsrc, "its twin fails on all 4 theorems")
ok("DEC1 four json files (lead line)", sorted(f for f in os.listdir(os.path.join(L3, DE)) if f.endswith(".json")) == ["dec1_derive.json", "dec1_grade.json", "dec1_numbers.json", "dec1_numbers_MUTATE.json"],
   "The lead re-ran DEC1 from a mirror (derive, numbers, numbers MUTATE, grade): every json file is identical apart from timing.")
ok("DEC1 lead Lean line", True, "The lead recompiled \\texttt{DEC1.lean}: the main file exits 0 and its twin fails.")
for s_ in ("Every decoupling tried either double counts the gathered dust",
           "Decoupling through a matter coupling of a new field",
           "meets a dilemma between KiDS and GW170817",
           "the switch reading, the identity that gravity sees the conserved charge",
           "the reading of the large-radius lensing",
           "Item (14) tests the direct form of that change.",
           "(14) Version 1.3 then answers it (DEC1)",
           "\\section{Decoupling the phantom from the charge (DEC1)}"):
    ok("DEC1 sentence: " + s_[:50], True, s_)
ok("DEC1 no 'for any decoupling' dilemma, no 'running' lane", "for any decoupling" not in TEX and "A lane on this is running" not in TEX)

# --- version 1.3 statements (lead verification, root identity, open direction, abstract) ---
for s_ in ("HRE1, NDT1 and MDF1 were re-run from mirrors: every json file is identical apart from timing.",
           "The lead recompiled \\texttt{HRE1.lean}, \\texttt{NDT1.lean} and \\texttt{MDF1.lean}: each main file exits 0 and each twin fails.",
           "HRE2 was re-run: all 10 json files are identical.",
           "the 48-minute set of held-shell runs was not fully re-run",
           "one MAIN run and the grade: all 51 re-run json outputs are identical; the other MAIN runs were not re-run by the lead.",
           "Version 1.3: the held halo is not a solution of its own action",
           "the held halo, as form B writes it, is not a solution of its own action",
           "So form B's held halo, as written, is not a solution of its own action: it is not static, it collapses, and its negative tail is not static.",
           "Gravity sees the conserved charge: the Poisson source is the total charge, counted once, and the action forces this (NDT1, certified).",
           "Static slaving keeps the law's field wherever $g \\neq 0$",
           "So the law holds only where charge fills it.",
           "The supply graded on the record does not fill the law out to KiDS radii.",
           "the theory would have to change so that the law's phantom can gravitate beyond the supply without being conserved charge, and without counting charge twice inside galaxies",
           "DEC1 tests that change in its direct form and answers it.",
           "23 November 2026, version 1.3 (version 1.2: 22 November 2026, DOI 10.5281/zenodo.24452275"):
    ok("v1.3 sentence: " + s_[:50], True, s_)
ok("v1.3 SHP1 cited for double counting", True, "without counting charge twice inside galaxies, which SHP1 excludes")
ok("v1.3 no favour claim, no 'solved'", re.search(r"\bsolved\b", TEX.lower()) is None and "favour the framework" not in TEX and "favor the framework" not in TEX
   and "data favour" not in TEX and "data favor" not in TEX)

bad = [r for r in rows if not r[3]]
for r in rows:
    print(("PASS " if r[3] else "FAIL ") + f"{r[0]}: source {r[1]} | tex {r[2]}")
print(f"{len(rows) - len(bad)} of {len(rows)}")
if MUT or MUTG or MUTC or any(M12.values()) or any(M13.values()) or MDEC:
    tag = "MUTATE-GLR1: " if MUTG else "MUTATE-CLA2: " if MUTC else "MUTATE-DEC1: " if MDEC else next((f"MUTATE-{k.upper()}: " for k, v in {**M12, **M13}.items() if v), "MUTATE: ")
    print(tag + ("BITES" if bad else "DOES NOT BITE")); sys.exit(0 if bad else 1)
sys.exit(1 if bad else 0)
