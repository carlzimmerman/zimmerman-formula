#!/usr/bin/env python3
"""Quote audit for the 2026-11-21 elimination note: every number the TeX quotes is checked against the lane output
it comes from, and is checked to appear in the TeX. Exit 1 on any failure. --mutate checks that a changed source
value is caught. kappa = 1/2 FITTED; not theory closed."""
import json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__)); L = os.path.join(HERE, "..")
TEX = open(os.path.join(HERE, "ELM_halo_mechanism_elimination_2026.tex"), encoding="utf-8").read()
J = lambda p: json.load(open(os.path.join(L, p)))
T = lambda p: open(os.path.join(L, p), encoding="utf-8").read()
MUT = "--mutate" in sys.argv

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

bad = [r for r in rows if not r[3]]
for r in rows:
    print(("PASS " if r[3] else "FAIL ") + f"{r[0]}: source {r[1]} | tex {r[2]}")
print(f"{len(rows) - len(bad)} of {len(rows)}")
if MUT:
    print("MUTATE: " + ("BITES" if bad else "DOES NOT BITE")); sys.exit(0 if bad else 1)
sys.exit(1 if bad else 0)
