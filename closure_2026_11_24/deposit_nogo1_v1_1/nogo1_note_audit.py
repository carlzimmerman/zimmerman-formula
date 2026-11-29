#!/usr/bin/env python3
"""Quote audit for the NOGO1 note (A No-Go for the Counted-Once Halo of a Conserved Cold Field, 2026-11-24, version 1.1,
a new version of 10.5281/zenodo.24504173; kit closure_2026_11_24/deposit_nogo1_v1_1, PREPARED, NOT PUBLISHED). Version 1.0's
audit (deposit_nogo1) with the version 1.1 block added. Read-only outside this folder; writes nothing.

Checks, exit 1 on any failure:
  1. every number the TeX quotes is rebuilt from the lane file it comes from (the same files and fields as NOGO1's
     nogo1_check.py; a few extra strings of the note -- TDK1's smallest galaxy q and generous gap, the criteria lines of
     DEC1 and HRE2, GLC2's 5.41, the footings -- from the files named in each row) and appears in the TeX;
  2. COVERAGE: once the verified strings and the structural tokens (hypothesis / lane ids, equation exponents, dates,
     DOIs, column widths) are removed, no number is left in the TeX body (the note's numbers are a subset of the
     verified ones);
  3. the NOGO1 criteria sha256 (CRITERIA.md vs CRITERIA_SHA256.txt) and the criteria sha256 of every cited lane;
  4. NOGO1's own check outputs: main 62 / 62 PASS, MUTATE fails on N12;
  5. the Lean logs: NOGO1.lean exit 0, 12 theorems, no sorry, standard axioms only; NOGO1_MUTATE.lean exit 1, errors
     inside no_go, sorryAx in no_go / nogo1;
  6. the note's required statements (elimination-note DOI, scope, HRE2 post hoc, logic-only Lean, house caveats) and
     its must-drop table against THEOREM.md section 4 (every hypothesis H1-H12 has a row).
--mutate       perturbs one SOURCE value (TDK1 supply X_s canonical +0.10) and must be caught (exit 0 = BITES).
--mutate-tex   perturbs one number in the TeX (84.1 -> 84.7) and must be caught (exit 0 = BITES).
Version 1.1 adds (section 1b) TDK1, MSE1 and KRR1: every quoted number rebuilt from the lane's own output files, words,
criteria sha256, Lean logs (exit 0, twin fails with its error count), amendments (frozen vs post hoc), the KRR1 table and
the large-radius line on the data; the must-drop rows H4, H10 and H12 carry their version 1.1 words. New mutate modes:
--mutate-tdk1   TDK1 static P(r_W)/P(R_k) canonical x 1.1 (source)            must be caught (exit 0 = BITES)
--mutate-mse1   MSE1 sticking supply / need canonical +0.05 (source)          must be caught
--mutate-krr1   KRR1 favourable 0.5-1 Mpc sigma, canonical k 2, +0.5 (source) must be caught
--mutate-tex11  one number of the version 1.1 section in the TeX (1.65-3.17 -> 1.65-3.71) must be caught
Computes no physics number. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import hashlib, json, math, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
LANE = os.path.join(REPO, "closure_2026_11_24", "NOGO1_counted_once_halo_no_go")
C19, C20, C21, C22, C23, C24 = (os.path.join(REPO, f"closure_2026_11_{d}") for d in (19, 20, 21, 22, 23, 24))
TEXF = os.path.join(HERE, "NOGO1_counted_once_halo_no_go_2026.tex")
TEX = open(TEXF, encoding="utf-8").read()
MUT, MUTT = "--mutate" in sys.argv, "--mutate-tex" in sys.argv
MUT1, MUT2, MUT3, MUTT2 = ("--mutate-tdk1" in sys.argv, "--mutate-mse1" in sys.argv, "--mutate-krr1" in sys.argv, "--mutate-tex11" in sys.argv)
if MUTT:
    assert TEX.count("84.1") == 1
    TEX = TEX.replace("84.1", "84.7")
if MUTT2:
    assert TEX.count("1.65-3.17") == 1
    TEX = TEX.replace("1.65-3.17", "1.65-3.71")
BODY = TEX.split("\\begin{document}", 1)[1]
FLAT = re.sub(r"\s+", " ", BODY)            # line breaks in the TeX do not matter
THEOREM = open(os.path.join(LANE, "THEOREM.md"), encoding="utf-8").read()

J = lambda *p: json.load(open(os.path.join(*p)))
T = lambda *p: open(os.path.join(*p), encoding="utf-8").read()
rng = lambda lo, hi, f: f"{f.format(lo)}-{f.format(hi)}"
rows, VERIFIED = [], []


def num(label, tex_s, rebuilt, src):
    """tex_s: the string as the TeX writes it; rebuilt: the same string rebuilt from the source file."""
    t = re.sub(r"\s+", " ", tex_s)
    ok = (tex_s == rebuilt) and (t in FLAT)
    rows.append((label, ok, f"tex {tex_s!r} | source {rebuilt!r} [{src}]"))
    if ok:
        VERIFIED.append(t)


def txt(label, tex_s, path, needle):
    """a number a lane gives only in text: the needle must occur in the source and tex_s in the TeX."""
    src = T(path)
    t = re.sub(r"\s+", " ", tex_s)
    ok = needle in src and t in FLAT
    rows.append((label, ok, f"tex {tex_s!r} | needle {needle!r} [{os.path.relpath(path, REPO)}]"))
    if ok:
        VERIFIED.append(t)


def ok_(label, cond, note=""):
    rows.append((label, bool(cond), note))


# ---------------------------------------------------------------- 1. numbers
# NDT1
d = J(C22, "NDT1_negative_dust_tail", "ndt1_numbers.json")
v = {f: [c["tail_dust_charge"] for k, c in d["cells"].items() if c["footing"] == f and k.endswith("S1|T0")] for f in ("canonical", "alt")}
num("N01 NDT1 tail dust charge", "-0.990 to -0.996 (canonical) / -0.992 to -0.996 (alt)",
    f"{max(v['canonical']):.3f} to {min(v['canonical']):.3f} (canonical) / {max(v['alt']):.3f} to {min(v['alt']):.3f} (alt)", "NDT1 ndt1_numbers.json")
kd = {f: [c["max_abs"] for k, c in d["KiDS"].items() if k.startswith(f + "|z0.3|") and k.endswith("S1|T0")] for f in ("canonical", "alt")}
k28 = f"{rng(min(kd['canonical']), max(kd['canonical']), '{:.2f}')} / {rng(min(kd['alt']), max(kd['alt']), '{:.2f}')}"
num("N28 NDT1 truncated KiDS fail (H4)", "1.40-1.49 / 1.44-1.53 dex (NDT1)", k28 + " dex (NDT1)", "NDT1 KiDS z0.3 S1|T0")
num("N28 NDT1 truncated KiDS fail (table)", "FAIL as graded (1.40-1.49 / 1.44-1.53 dex)", f"FAIL as graded ({k28} dex)", "NDT1 KiDS z0.3 S1|T0")
txt("N32 KiDS reach 1-3 Mpc", "to 1-3 Mpc", os.path.join(C22, "NDT1_negative_dust_tail", "RESULT.md"), "short at 1-3 Mpc")
txt("N30 CLA2 delivery 0.77-1.02", "delivers 0.77-1.02", os.path.join(C22, "NDT1_negative_dust_tail", "RESULT.md"), "D 0.77-1.02")
# HRE1
h = J(C22, "HRE1_held_region_edge", "hre1_numbers.json"); pf = h["per_footing"]
qk = [rng(*pf[f]["Q_k"], "{:.1f}") for f in ("canonical", "alt")]
xt = [rng(*pf[f]["Xlaw_xta"], "{:.0f}") for f in ("canonical", "alt")]
xta = {f: min(c["x_ta"] for c in h["cells"] if c["footing"] == f) for f in ("canonical", "alt")}
num("N03 law's charge to turnaround (abstract)", "84--232 (canonical) / 92--255 (alt)", f"{xt[0].replace('-', '--')} (canonical) / {xt[1].replace('-', '--')} (alt)", "HRE1 Xlaw_xta")
num("N03 law's charge to turnaround (C2)", "84-232 (canonical) / 92-255 (alt) $M_b$", f"{xt[0]} (canonical) / {xt[1]} (alt) $M_b$", "HRE1 Xlaw_xta")
num("N02 law's charge inside R_k", "5.8-21.4 / 6.4-23.6", f"{qk[0]} / {qk[1]}", "HRE1 Q_k")
num("N04 smallest turnaround radius", "$x_{\\rm ta} \\ge 84.1$ (canonical) / 92.4 (alt)", f"$x_{{\\rm ta}} \\ge {xta['canonical']:.1f}$ (canonical) / {xta['alt']:.1f} (alt)", "HRE1 cells x_ta")
num("N05 gravity on the skin / edge tension", "-2.03 to -2.11 / -2.03 to -2.10",
    " / ".join(f"{pf[f]['F2'][1]:.2f} to {pf[f]['F2'][0]:.2f}" for f in ("canonical", "alt")), "HRE1 F2")
cm = {f"{pf[f]['coupled_max']:.2f}" for f in ("canonical", "alt")}
num("N06 coupled outward push", "at most 0.12 of it", f"at most {cm.pop()} of it" if len(cm) == 1 else "footings differ", "HRE1 coupled_max")
# MDF1
m = J(C22, "MDF1_mass_defect_payment", "mdf1_numbers.json")["per_footing"]
pw = {rng(*m[f]["Pi_W"], "{:.2f}") for f in ("canonical", "alt")}
num("N07 edge tension Pi_W, both footings", "0.44-0.48 (both footings)", f"{pw.pop()} (both footings)" if len(pw) == 1 else "footings differ", "MDF1 Pi_W")
vc = m["canonical"]["V_over_c"]
num("N08 front speed V/c", "V/c = 7.0e-6 to 4.9e-5", f"V/c = {vc[0]:.1e} to {vc[1]:.1e}".replace("e-06", "e-6").replace("e-05", "e-5"), "MDF1 V_over_c")
# HRE2
g = J(C22, "HRE2_falling_edge_dynamics", "hre2_grade.json")["per_footing"]
e3 = lambda x: f"{x:.1e}".replace("e-03", "e-3")
num("N09 HRE2 energy drift before first clip", "9.9e-3 canonical / 8.0e-3 alt",
    f"{e3(g['canonical']['KA_E']['max_drift_pre_clip'])} canonical / {e3(g['alt']['KA_E']['max_drift_pre_clip'])} alt", "HRE2 hre2_grade.json KA_E")
txt("HRE2 frozen KA-E line 1e-3", "against a $10^{-3}$ line", os.path.join(C22, "HRE2_falling_edge_dynamics", "FROZEN_CRITERIA.md"), "KA-E: energy drift <= 1e-3")
ok_("N09b HRE2 frozen word NOT EVALUABLE both footings", all(g[f]["A1"]["word"].startswith("NOT EVALUABLE") for f in ("canonical", "alt"))
    and "HRE2's frozen word is NOT EVALUABLE" in FLAT)
tse = {}
for f in ("canonical", "alt"):
    vv = []
    for grp in ("A1", "A1N400"):
        vv += [x["t_se"] * x["t_unit_Gyr"] for x in J(C22, "HRE2_falling_edge_dynamics", f"hre2_shells_{grp}.json")["rows"] if x["footing"] == f]
    tse[f] = rng(min(vv), max(vv), "{:.2f}")
num("N10 HRE2 POST HOC collapse time", "0.41-0.79 Gyr (canonical) / 0.39-0.75 Gyr (alt)", f"{tse['canonical']} Gyr (canonical) / {tse['alt']} Gyr (alt)", "HRE2 hre2_shells_A1/A1N400")
# CPF1
cp = sorted(set(re.findall(r"self-gravity bracket ([0-9.]+)", T(C21, "CPF1_clock_past_the_fold", "cpf1_screen.out"))))
num("N11 CPF1 law-on clock ceiling", "at most 1.727 $M_b$", f"at most {cp[0]} $M_b$" if len(cp) == 1 else "differ", "CPF1 cpf1_screen.out")
# TDK1
t = J(C24, "TDK1_tidal_keyed_stiffness", "tdk1_numbers_MAIN_A1.json")
cs = {f: list(t["T3"][f].values()) for f in ("canonical", "alt")}
if MUT:
    for c in cs["canonical"]:
        c["X_s"] += 0.10
xs = {f: f"{cs[f][0]['X_s']:.2f}" for f in cs}
ok_("TDK1 X_s same in every cell of a footing", all(len({f"{c['X_s']:.2f}" for c in cs[f]}) == 1 for f in cs))
num("N12 supply (abstract)", "supply of 59.49 / 59.50", f"supply of {xs['canonical']} / {xs['alt']}", "TDK1 T3 X_s")
num("N12 supply (H6)", "$X_s$ = 59.49 (canonical) / 59.50 (alt)", f"$X_s$ = {xs['canonical']} (canonical) / {xs['alt']} (alt)", "TDK1 T3 X_s")
num("N12 supply (C2)", "Against the supply 59.49 / 59.50", f"Against the supply {xs['canonical']} / {xs['alt']}", "TDK1 T3 X_s")
dm = {f: rng(min(c["C_req_to_min_rW_rta"] for c in cs[f]), max(c["C_req_to_min_rW_rta"] for c in cs[f]), "{:.1f}") for f in cs}
num("N12 demand to min(r_W, r_ta)", "83.6-231.8 / 91.9-254.9", f"{dm['canonical']} / {dm['alt']}", "TDK1 C_req_to_min_rW_rta")
nf = {f: f"{sum(c['supply_fails'] for c in cs[f])} / {len(cs[f])}" for f in cs}
num("N12b cells short of supply", "short in 12 / 12 cells on each footing", f"short in {nf['canonical']} cells on each footing" if nf["canonical"] == nf["alt"] else "differ", "TDK1 supply_fails")
dw = {f: rng(min(c["C_req_to_rW"] for c in cs[f]), max(c["C_req_to_rW"] for c in cs[f]), "{:.0f}") for f in cs}
num("N13 demand to r_W", "216-723 / 249-833", f"{dw['canonical']} / {dw['alt']}", "TDK1 C_req_to_rW")
w = t["T2"]; cw, aw = w["canonical_window"], w["alt_window"]
num("N14 window gap z 3400 and BBN", "+3.92 (canonical) / +3.88 (alt) dex at $z=3400$ and +24.62 / +24.58 dex at BBN",
    f"+{cw['z3400']['gap_dex']:.2f} (canonical) / +{aw['z3400']['gap_dex']:.2f} (alt) dex at $z=3400$ and +{cw['BBN']['gap_dex']:.2f} / +{aw['BBN']['gap_dex']:.2f} dex at BBN", "TDK1 T2 gap_dex")
num("TDK1 generous gap (largest galaxy q)", "+1.80 / +1.76 dex at $z = 3400$", f"+{cw['z3400']['gap_dex_generous']:.2f} / +{aw['z3400']['gap_dex_generous']:.2f} dex at $z = 3400$", "TDK1 T2 gap_dex_generous")
qe = min(cw["z3400"]["q01_lower_bound"], aw["z3400"]["q01_lower_bound"])
num("N15 early q", "early $q \\ge 1.80\\times10^{5}$", f"early $q \\ge {qe / 1e5:.2f}\\times10^{{5}}$", "TDK1 T2 q01_lower_bound")
num("TDK1 galaxy q range", "from 21.8 / 24.0 up to $q \\le$ 2844 / 3114",
    f"from {cw['z3400']['qlaw_min']:.1f} / {aw['z3400']['qlaw_min']:.1f} up to $q \\le$ {cw['z3400']['qlaw_max']:.0f} / {aw['z3400']['qlaw_max']:.0f}", "TDK1 T2 qlaw_min, qlaw_max")
ok_("TDK1 gap is measured from the smallest galaxy q", abs(cw["z3400"]["gap_dex"] - math.log10(cw["z3400"]["q01_lower_bound"] / cw["z3400"]["qlaw_min"])) < 1e-9)
# DEC1
dc = J(C23, "DEC1_decouple_phantom_from_charge", "dec1_numbers.json")["rows"]
dcr = T(C23, "DEC1_decouple_phantom_from_charge", "FROZEN_CRITERIA.md")
sp = f"{dc['canonical']['D-a']['beside|k2']['R_SPARC']['worst']:.3f} / {dc['alt']['D-a']['beside|k2']['R_SPARC']['worst']:.3f}"
num("N16 D-a SPARC shape (C4)", "0.263 / 0.310 dex against 0.10", f"{sp} dex against 0.10" if "worst abs <= 0.10 dex" in dcr else "line differs", "DEC1 D-a R_SPARC; FROZEN_CRITERIA R-SPARC")
num("N16 D-a SPARC shape (table)", "SPARC shape 0.263 / 0.310 dex", f"SPARC shape {sp} dex", "DEC1 D-a R_SPARC")
f17 = lambda x: f"{x:.1e}".replace("e+08", "e8")
num("N17 disformal GW delay", "at least 3.5e8 s (canonical) / 3.9e8 s (alt) against 10\\,s",
    f"at least {f17(dc['canonical']['disformal']['R_GW']['min_delay_3Mpc_s'])} s (canonical) / {f17(dc['alt']['disformal']['R_GW']['min_delay_3Mpc_s'])} s (alt) against 10\\,s"
    if "FAIL if Delta_t > 10 s" in dcr else "line differs", "DEC1 disformal R_GW; FROZEN_CRITERIA R-GW")
num("N18 conformal KiDS", "1.320-1.485 / 1.361-1.526 dex off against 0.05",
    " / ".join(rng(*dc[f]["conformal"]["R_KiDS"]["max_abs_range"], "{:.3f}") for f in ("canonical", "alt")) + " dex off against 0.05"
    if "all abs <= 0.05 in a cell" in dcr else "line differs", "DEC1 conformal R_KiDS; FROZEN_CRITERIA R-KiDS")
num("N19 D-a most dust beside the law", "below 0.345 / 0.215 of the phantom",
    f"below {dc['canonical']['D-a']['beside|k2']['fd_max']:.3f} / {dc['alt']['D-a']['beside|k2']['fd_max']:.3f} of the phantom", "DEC1 D-a fd_max")
# RRG1 / arithmetic
X = lambda x: (math.sqrt(1 + 4 * x * x) - 1) / 2
num("N23 X(60.00)", "$X(60.00) = 59.5021$", f"$X(60.00) = {X(60.0):.4f}$", "arithmetic")
txt("N23b RRG1 KA2", "$X(60.00) = 59.5021$", os.path.join(C21, "RRG1_rearrangement_budget", "RESULT.md"), "X(60.00) = 59.5021")
# RAD1
r0 = J(C22, "RAD1_slow_sink_window", "rad1_part0.json")["words"]
num("N24 RAD1 energy ratios", "1.71-1.86 / 1.69-1.83 without the tail, 0.83-0.89 / 0.83-0.88 with it",
    f"{rng(*r0['canonical']['ranges']['G'], '{:.2f}')} / {rng(*r0['alt']['ranges']['G'], '{:.2f}')} without the tail, "
    f"{rng(*r0['canonical']['ranges']['R1_tail'], '{:.2f}')} / {rng(*r0['alt']['ranges']['R1_tail'], '{:.2f}')} with it", "RAD1 rad1_part0.json")
txt("N25 STP1 sink", "removes 2e-15 to 4e-13 of the oscillation energy per Hubble time", os.path.join(C22, "STP1_stopping_term", "RESULT.md"),
    "sink 2e-15 to 4e-13 of the oscillation energy per Hubble time")
txt("N26 RAD1 slow field", "at most 0.5-3.1 \\% in 2 Gyr", os.path.join(C22, "RAD1_slow_sink_window", "RESULT.md"), "at most 0.5-3.1 % of its energy in 2 Gyr")
txt("N27 PMX1", "only for $f_{\\rm osc} \\le 0.011$, against 0.09-0.31", os.path.join(C22, "PMX1_phase_mixed_held_halo", "RESULT.md"),
    "f_osc <= 0.011, ten to thirty times below what STP1's switch left (0.09-0.31)")
txt("N31 SHK1 pressure share", "about 70 \\%", os.path.join(C22, "SHK1_shock_heat_pays_switch", "RESULT.md"), "about 70 % of the held charge's weight")
# SLR1 / GLC2 / MBS1
slr = os.path.join(C20, "SLR1_second_law_requirements")
txt("N20 W1 early", "W1 needs $\\mu_K \\ge 198$ per Mpc by $z = 3400$ and $\\ge 8.89\\times10^{6}$ per Mpc at BBN",
    os.path.join(slr, "REQUIREMENTS.md"), "mu_K >= 198 (cold by z 3400), >= 8.89e6 per Mpc (BBN")
txt("N20 W1 KiDS", "$\\le$ 1.00 / 0.77 per Mpc in KiDS wells", os.path.join(slr, "REQUIREMENTS.md"), "KiDS host-free <= 1.00 / 0.77")
txt("N21 retention F_b (H6)", "retention $F_b$ = 0.0909", os.path.join(slr, "census_B.md"), "59.5 needs Fb/Fc = 0.0909")
txt("N21 retention F_b (table)", "needs $F_b < 0.0909$", os.path.join(slr, "census_B.md"), "59.5 needs Fb/Fc = 0.0909")
ok_("N21/N22 supply 59.49 / 59.50 in census B and GLC2", "59.49 / 59.50 M_b to ~60 r_M" in T(slr, "census_B.md")
    and "Xsh (59.49 / 59.50 at z 0" in T(C19, "GLC2_charge_of_expelled_gas_rule", "RESULT.md"))
txt("GLC2 cosmic 5.41 per baryon brought", "the cosmic 5.41 per baryon brought", os.path.join(C19, "GLC2_charge_of_expelled_gas_rule", "RESULT.md"),
    "5.41 times the baryons that fell in")
txt("N29 MBS1 D2", "exterior 5-28 \\% of the law at 100 kpc", os.path.join(C21, "MBS1_what_the_mechanism_must_be", "RESULT.md"), "exterior 5-28 % of the law at 100 kpc")
txt("gamma_L below 1e-10 (QX17, via NDT1)", "below $10^{-10}$", os.path.join(C22, "NDT1_negative_dust_tail", "RESULT.md"), "gamma_L Pi_+ <= 1e-10, QX17")
txt("PMX1 / STP1 switch fraction (table)", "against 0.09-0.31 left by the switch", os.path.join(C22, "PMX1_phase_mixed_held_halo", "RESULT.md"), "(0.09-0.31)")
# footings (the record's constants, as every cited lane states them)
txt("footing canonical", "$a_0 = 9.3603\\times10^{-11}$", os.path.join(C24, "TDK1_tidal_keyed_stiffness", "FROZEN_CRITERIA.md"), "canonical a0 = 9.3603e-11")
txt("footing alt", "($1.1312\\times10^{-10}$)", os.path.join(C24, "TDK1_tidal_keyed_stiffness", "FROZEN_CRITERIA.md"), "alt a0 = 1.1312e-10")
ok_("KiDS z = 0.3 (PD1 P2) in NDT1's graded row", "(PD1 P2, $z = 0.3$)" in FLAT and any(k.startswith("canonical|z0.3|") for k in d["KiDS"]))
VERIFIED.append("(PD1 P2, $z = 0.3$)")
ok_("epoch z = 3400 is TDK1's and SLR1's early epoch", "z3400" in w["canonical_window"] and "z 3400" in T(slr, "REQUIREMENTS.md"))
VERIFIED += ["$z = 3400$", "$z=3400$"]
ok_("Lean instance constants: 180071 <= q_E and q_G <= 3115", qe >= 180071 and max(cw["z3400"]["qlaw_max"], aw["z3400"]["qlaw_max"]) <= 3115)
# every number the TeX quotes is also quoted (same string) in THEOREM.md where the theorem file carries it
for s_ in ("84-232", "92-255", "5.8-21.4", "6.4-23.6", "83.6-231.8", "91.9-254.9", "216-723", "249-833", "0.41-0.79", "0.39-0.75",
           "1.320-1.485", "1.361-1.526", "0.263 / 0.310", "0.345 / 0.215", "9.9e-3", "8.0e-3", "7.0e-6 to 4.9e-5", "1.727",
           "-0.990 to -0.996", "-0.992 to -0.996", "-2.03 to -2.11", "1.40-1.49", "1.44-1.53", "2e-15 to 4e-13", "0.5-3.1"):
    ok_(f"same string in THEOREM.md: {s_}", s_ in THEOREM and s_ in FLAT.replace("--", "-"))

# ---------------------------------------------------------------- 1b. version 1.1: TDK1, MSE1, KRR1 (numbers ONLY from their files)
TDK = os.path.join(C24, "TDK1_tidal_keyed_stiffness")
MSE = os.path.join(C24, "MSE1_multistream_held_edge")
KRR = os.path.join(C24, "KRR1_kids_large_radius_reread")
FT = ("canonical", "alt")
f2 = lambda lo, hi: f"{lo:.2f}-{hi:.2f}"
mm2 = lambda v: f2(min(v), max(v))


def sg(x):
    s = f"{x:+.2f}"
    return "0.00" if s in ("+0.00", "-0.00") else s


# TDK1 --------------------------------------------------------------------------------------------------------------
tg = J(TDK, "tdk1_grade.json")["words"]
ok_("TDK1 words: T2 FAILS COSMOLOGY, FAILS AT THE SUPPLY WALL, covariant form UNHEALTHY, both footings",
    all(tg[f]["T2"] == "FAILS COSMOLOGY" and "FAILS AT THE SUPPLY WALL" in tg[f]["LANE"] and tg[f]["T1b_C"].startswith("UNHEALTHY") for f in FT)
    and "\\textbf{FAILS COSMOLOGY} (decisive)" in FLAT and "also \\textbf{FAILS AT THE SUPPLY WALL}; the covariant form is \\textbf{UNHEALTHY}" in FLAT)
txt("TDK1 1 % volume quantile", "the 1 \\% volume quantile", os.path.join(TDK, "RESULT.md"), "1 % volume quantile")
num("TDK1 early q (v1.1 section)", "least $1.80\\times10^{5}$", f"least ${qe / 1e5:.2f}\\times10^{{5}}$", "TDK1 T2 q01_lower_bound")
txt("TDK1 key definition", "$q = |E|/(4\\pi G\\rho_{\\rm DE})$", os.path.join(TDK, "RESULT.md"), "/ (4 pi G rho_DE)")
t1 = t["T1"]
ell = {f"{t1[f]['ell_pc']:.3f}" for f in FT}
num("TDK1 ghost scale ell", "$\\ell = 0.062$ pc", f"$\\ell = {ell.pop()}$ pc" if len(ell) == 1 else "footings differ", "TDK1 T1 ell_pc")
txt("TDK1 complex frequencies above k = 1/(2 ell)", "$k > 1/(2\\ell)$", os.path.join(TDK, "RESULT.md"), "complex for k > 1/(2 ell)")
cT = t1["canonical"]["cT_minus_1_linear_100Hz"]
num("TDK1 |c_T - 1| at 100 Hz (canonical)", "$|c_T - 1| = 8\\times10^{18}$",
    "$|c_T - 1| = {}\\times10^{{{}}}$".format(*f"{cT:.0e}".split("e+")), "TDK1 T1 cT_minus_1_linear_100Hz")
txt("TDK1 100 Hz", "linear regime at 100 Hz", os.path.join(TDK, "RESULT.md"), "linear regime at 100 Hz")
txt("TDK1 n = 1", "($n = 1$)", os.path.join(TDK, "RESULT.md"), "(n = 1)")
nm = {re.search(r"n_min (\d+)-(\d+)", tg[f]["T3"]).groups() for f in FT}
num("TDK1 steepness n", "$n = 3$-6", "$n = {}$-{}".format(*nm.pop()) if len(nm) == 1 else "footings differ", "TDK1 grade T3 n_min")
rr = {f: mm2([c["rW_over_rta"] for c in cs[f]]) for f in FT}
num("TDK1 r_W / r_ta", "2.08-3.84 (canonical) / 2.18-4.03 (alt) turnaround radii", f"{rr['canonical']} (canonical) / {rr['alt']} (alt) turnaround radii", "TDK1 T3 rW_over_rta")
pp = {f: "{:.3f}-{:.3f}".format(min(c["P_rW_over_P_Rk"] for c in cs[f]), max(c["P_rW_over_P_Rk"] for c in cs[f])) for f in FT}
if MUT1:
    pp["canonical"] = "{:.3f}-{:.3f}".format(*(1.1 * x for x in (min(c["P_rW_over_P_Rk"] for c in cs["canonical"]), max(c["P_rW_over_P_Rk"] for c in cs["canonical"]))))
num("TDK1 static P(r_W)/P(R_k)", "0.020-0.048 / 0.019-0.045 of its value", f"{pp['canonical']} / {pp['alt']} of its value", "TDK1 T3 P_rW_over_P_Rk")
ok_("TDK1 P(r_W)/P(R_k) also in the grade word", all(pp[f] in tg[f]["T4"] for f in FT))
om = re.findall(r"\[alt\] KA4 Omega_DE ([0-9.]+)", T(TDK, "tdk1_numbers.out"))
num("TDK1 A1: Omega_DE as frozen on alt", "$\\Omega_{\\rm DE}$ = 1.0000", f"$\\Omega_{{\\rm DE}}$ = {om[0]}" if om else "missing", "TDK1 tdk1_numbers.out (as frozen)")
s8 = {f"{float(x):.3f}" for x in re.findall(r"KA5 sigma8 ([0-9.]+)", T(TDK, "tdk1_numbers_MAIN_A1.out"))}
num("TDK1 KA5 sigma8", "$\\sigma_8$ = 0.845", f"$\\sigma_8$ = {s8.pop()}" if len(s8) == 1 else "differ", "TDK1 MAIN_A1 KA5")
txt("TDK1 KA5 frozen line", "frozen line of 0.84", os.path.join(TDK, "RESULT.md"), "sigma8 = 0.845 against the line 0.84")
ok_("TDK1 A1 is POST HOC and changes no word", "## A1 (POST HOC" in T(TDK, "AMENDMENTS.md") and "No word changes" in T(TDK, "AMENDMENTS.md")
    and "Post hoc (A1)" in FLAT and "No word changes." in FLAT)
tl, tlm, tsrc = T(TDK, "compile.txt"), T(TDK, "compile_MUTATE.txt"), T(TDK, "TDK1.lean")
ne_t = len(re.findall(r"TDK1_MUTATE\.lean:\d+:\d+: error", tlm))
ok_("TDK1 Lean main: exit 0, no error, no sorry, W1 / W2 window lemma present", tl.strip().endswith("exit 0") and "error" not in tl and "sorry" not in tsrc
    and "theorem W1_window" in tsrc and "theorem W2_instance" in tsrc and "Antitone f" in tsrc)
num("TDK1 Lean twin errors", "compiles with exit 0; its twin fails with 3 errors", f"compiles with exit 0; its twin fails with {ne_t} errors"
    if tlm.strip().endswith("exit 1") else "twin did not fail", "TDK1 compile_MUTATE.txt")
nj_t = len([f for f in os.listdir(TDK) if f.endswith(".json")])
num("TDK1 json files re-run by the lead", "all 7 output json files", f"all {nj_t} output json files", "TDK1 folder listing")

# MSE1 --------------------------------------------------------------------------------------------------------------
mn = [r for r in J(MSE, "mse1_numbers.json")["rows"]]
mr = {f: [r for r in mn if r["footing"] == f] for f in FT}
if MUT2:
    for r in mr["canonical"]:
        r["avail_over_need_stick"] += 0.05
mg = J(MSE, "mse1_grade.json")["result"]["groups"]
mph = J(MSE, "mse1_grade_ph.json")["result"]["groups"]
w_m = {f: (mg["M"][f]["word"], len(mg["M"][f]["cells"])) for f in FT}
num("MSE1 lane word, arm M", "\\textbf{DOES NOT BALANCE}, 6 / 6 cells on each footing",
    f"\\textbf{{{w_m['canonical'][0]}}}, {w_m['canonical'][1]} / {w_m['canonical'][1]} cells on each footing" if w_m["canonical"] == w_m["alt"]
    and all(c["word"] == w_m["canonical"][0] for f in FT for c in mg["M"][f]["cells"]) else "differ", "MSE1 mse1_grade.json M")
ml, mlm, msrc = T(MSE, "compile.txt"), T(MSE, "compile_MUTATE.txt"), T(MSE, "MSE1.lean")
mth = re.findall(r"^theorem (M\d)_", msrc, re.M)
ne_m = len(re.findall(r"MSE1_MUTATE\.lean:\d+:\d+: error", mlm))
num("MSE1 Lean M1-M6 and twin", "\\texttt{MSE1.lean} M1-M6, exit 0; its twin fails with 2 errors",
    f"\\texttt{{MSE1.lean}} {mth[0]}-{mth[-1]}, exit 0; its twin fails with {ne_m} errors"
    if ml.strip().endswith("exit 0") and "error" not in ml and "sorry" not in msrc and mlm.strip().endswith("exit 1") else "Lean logs differ", "MSE1 compile logs")
ok_("MSE1 Lean: balance identity, inflow-only, required flux, dissipation present", all(s_ in msrc for s_ in
    ("theorem M1_balance_identity", "theorem M2_inflow_only_cannot_balance", "theorem M3_required_flux", "theorem M4_dissipation_one_stream")))
ok_("MSE1 sympy: all residuals zero", "ALL RESIDUALS ZERO: True" in T(MSE, "mse1_derive.out"))
txt("MSE1 dissipation T^2/(2 Phi)", "$T^2/(2\\Phi) > 0$", os.path.join(MSE, "RESULT.md"), "D >= T^2/(2 Phi) > 0")
st_ = {f: mm2([r["avail_over_need_stick"] for r in mr[f]]) for f in FT}
el_ = {f: mm2([r["avail_over_need_elastic"] for r in mr[f]]) for f in FT}
num("MSE1 supply / need, sticking", "0.13-0.24 (canonical) / 0.12-0.23 (alt) of the needed momentum", f"{st_['canonical']} (canonical) / {st_['alt']} (alt) of the needed momentum", "MSE1 avail_over_need_stick")
num("MSE1 supply / need, elastic", "0.26-0.49 / 0.25-0.46 if they rebound", f"{el_['canonical']} / {el_['alt']} if they rebound", "MSE1 avail_over_need_elastic")
fq = {f: mm2([r["f_req_Slaw"] for r in mr[f]]) for f in FT}
num("MSE1 fraction of the record flux needed", "1.65-3.17 / 1.74-3.33 of the inbound passes", f"{fq['canonical']} / {fq['alt']} of the inbound passes", "MSE1 f_req_Slaw")
ok_("MSE1 needed fraction > 1 >= 1/k in every cell", all(r["f_req_Slaw"] > 1 for r in mn))
txt("MSE1 at most 1/k", "at most $1/k$ possible", os.path.join(MSE, "RESULT.md"), "against at most 1/k possible")
lm_ = {f: "{:.1f}-{:.1f}".format(min(r["Lambda"] for r in mr[f]), max(r["Lambda"] for r in mr[f])) for f in FT}
num("MSE1 Lambda", "$\\Lambda$ = 4.1-7.7 / 4.3-8.1", f"$\\Lambda$ = {lm_['canonical']} / {lm_['alt']}", "MSE1 Lambda")
tf = {f: mm2([r["t_fill_Gyr"] for r in mr[f]]) for f in FT}
num("MSE1 t_fill", "tolerance in 0.24-0.49 / 0.22-0.46 Gyr", f"tolerance in {tf['canonical']} / {tf['alt']} Gyr", "MSE1 t_fill_Gyr")
cl = lambda grp, key, f, src=mg: [c[key] for c in src[grp][f]["cells"]]
num("MSE1 arm M Pi_sup", "delivers 0.14-0.25 / 0.13-0.23 of the tension impulse", f"delivers {mm2(cl('M', 'Pi_sup', 'canonical'))} / {mm2(cl('M', 'Pi_sup', 'alt'))} of the tension impulse", "MSE1 grade M Pi_sup")
num("MSE1 arm M t_se", "at 0.13-0.26 / 0.13-0.27 Gyr", f"at {mm2(cl('M', 't_se_Gyr', 'canonical'))} / {mm2(cl('M', 't_se_Gyr', 'alt'))} Gyr", "MSE1 grade M t_se_Gyr")
txt("MSE1 solvability edge max s >= 0.999", "($\\max s \\ge 0.999$)", os.path.join(MSE, "FROZEN_CRITERIA.md"), "until max s >= 0.999")
w_t = {f: (mg["T"][f]["word"], len(mg["T"][f]["cells"])) for f in FT}
num("MSE1 arm T word", "\\textbf{DOES NOT BALANCE} 6 / 6.", f"\\textbf{{{w_t['canonical'][0]}}} {w_t['canonical'][1]} / {w_t['canonical'][1]}." if w_t["canonical"] == w_t["alt"] else "differ", "MSE1 grade T")
num("MSE1 arm T edge", "runs to 1.75-1.83 / 1.76-1.84 $R_k$", f"runs to {mm2(cl('T', 'max_Re_Rk', 'canonical'))} / {mm2(cl('T', 'max_Re_Rk', 'alt'))} $R_k$", "MSE1 grade T max_Re_Rk")
num("MSE1 arm T layout", "the layout is 0.10-0.12 / 0.10-0.13 dex off the law", f"the layout is {mm2(cl('T', 'Dg_end', 'canonical'))} / {mm2(cl('T', 'Dg_end', 'alt'))} dex off the law", "MSE1 grade T Dg_end")
txt("MSE1 layout line 0.054", "against a line of 0.054", os.path.join(MSE, "FROZEN_CRITERIA.md"), "window-mean D_g <= 0.054")
num("MSE1 arm T t_se", "reached at 0.42-0.82 / 0.40-0.79 Gyr", f"reached at {mm2(cl('T', 't_se_Gyr', 'canonical'))} / {mm2(cl('T', 't_se_Gyr', 'alt'))} Gyr", "MSE1 grade T t_se_Gyr")
num("MSE1 TG over-fill D_k", "over-fills to 1.40-1.45 / 1.41-1.45 of the law's", f"over-fills to {mm2(cl('TG', 'Dk_end', 'canonical'))} / {mm2(cl('TG', 'Dk_end', 'alt'))} of the law's", "MSE1 grade TG Dk_end")
phw = {f: [c["word"] for c in mph["T"][f]["cells"]] for f in FT}
nd = {f: phw[f].count("DOES NOT BALANCE") for f in FT}; nr = {f: phw[f].count("EDGE RUNS OUT (OVERSUPPLIED)") for f in FT}
num("MSE1 A1 post hoc T words", "DOES NOT BALANCE in 4 and EDGE RUNS OUT in 2 cells per footing",
    f"DOES NOT BALANCE in {nd['canonical']} and EDGE RUNS OUT in {nr['canonical']} cells per footing" if nd["canonical"] == nd["alt"] and nr["canonical"] == nr["alt"] else "differ", "MSE1 grade_ph T")
tph = {f: mm2([c["t_se_Gyr"] for c in mph["T"][f]["cells"] if c["word"] == "DOES NOT BALANCE"]) for f in FT}
num("MSE1 A1 post hoc t_se", "reached at 0.48-1.55 / 0.47-0.83 Gyr", f"reached at {tph['canonical']} / {tph['alt']} Gyr", "MSE1 grade_ph T t_se_Gyr")
num("MSE1 A1 post hoc edge", "the edge reaches 1.96-4.03 / 1.85-4.20 $R_k$", f"the edge reaches {mm2(cl('T', 'max_Re_Rk', 'canonical', mph))} / {mm2(cl('T', 'max_Re_Rk', 'alt', mph))} $R_k$", "MSE1 grade_ph T max_Re_Rk")
num("MSE1 A1 post hoc layout", "the layout is 0.09-0.14 / 0.10-0.16 dex off the law", f"the layout is {mm2(cl('T', 'Dg_end', 'canonical', mph))} / {mm2(cl('T', 'Dg_end', 'alt', mph))} dex off the law", "MSE1 grade_ph T Dg_end")
ma = T(MSE, "AMENDMENTS.md")
ok_("MSE1 A1 POST HOC, A0 smoke-run fix, A2 one diagnostic cell (AMENDMENTS.md)", "A1 (POST HOC" in ma and "A0 (2026-11-24, after a one-cell smoke run" in ma and "A2 (POST HOC note on KA-E)" in ma
    and "A1 is POST HOC, reported and not graded" in FLAT and "The words above are the frozen ones." in FLAT)
txt("MSE1 streams by bookkeeping, CLA2's 3D runs", "not drawn from CLA2's 3D runs", os.path.join(MSE, "RESULT.md"), "not drawn from CLA2's 3D runs")
js = [f for f in os.listdir(MSE) if f.endswith(".json")]
ph_ = [f for f in js if f.startswith("mse1_diag_") or f.startswith("mse1_shellsPH_") or f == "mse1_grade_ph.json"]
num("MSE1 json files: frozen chain and post hoc", "its 14 output json files are identical apart from timing lines; the 8 post hoc (A1) files",
    f"its {len(js) - len(ph_)} output json files are identical apart from timing lines; the {len(ph_)} post hoc (A1) files", "MSE1 folder listing")

# KRR1 --------------------------------------------------------------------------------------------------------------
kj = J(KRR, "krr1.json"); kw = kj["words"]; KR = kj["runs"]
if MUT3:
    KR["B|canonical|k2|S1|x1.0"]["FAVOURABLE"]["grade"]["G1M"]["nsig"] += 0.5
ok_("KRR1 words: form B STILL FAILS, form A and LCDM FAIL, both footings",
    all(kw[f"formB|{f}"]["word"] == "STILL FAILS" and kw[f"formA|{f}"] == "FAILS" and kw[f"LCDM|{f}"] == "FAILS" for f in FT)
    and "Word: \\textbf{STILL FAILS} on both footings." in FLAT)
GR = ["G100", "G200", "G300", "G1M", "G3M"]
B = lambda f, k, c: KR[f"B|{f}|k{k}|S1|x1.0"][c]["grade"]
krow = []
for f in FT:
    for c, lab in (("UNCORRECTED", "no correction"), ("CENTRAL", "central"), ("FAVOURABLE", "most favourable")):
        cells = []
        for g in GR:
            v = [B(f, k, c)[g]["logA"] for k in (2, 3)]
            ps = [B(f, k, c)[g]["pass_"] for k in (2, 3)]
            s_ = (sg(min(v)) if sg(min(v)) == sg(max(v)) else f"{sg(min(v))} to {sg(max(v))}") + (" pass" if all(ps) else ("" if not any(ps) else " (mixed)"))
            cells.append(s_)
        krow.append(f"{f}, {lab} & " + " & ".join(cells) + " \\\\")
if os.environ.get("NOGO1_PRINT_KRR1_TABLE"):
    print("\n".join(krow)); sys.exit(0)
for i, r_ in enumerate(krow):
    num(f"KRR1 table row {i + 1}", r_, r_, "KRR1 krr1.json runs B|S1 logA, pass_")
ok_("KRR1 table holds all six rows", all(r_ in FLAT for r_ in krow) and BODY.count("\\\\") >= 6)
ok_("KRR1 48 graded points", all(B(f, k, c)["n"] == 48 for f in FT for k in (2, 3) for c in ("CENTRAL", "FAVOURABLE")))
VERIFIED.append("48 points")
txt("KRR1 header radii", "corner & 100 kpc & 200 kpc & 300 kpc & 0.5-1 Mpc & 1.4-2.6 Mpc", os.path.join(KRR, "RESULT.md"), "| corner | 100 kpc | 200 kpc | 300 kpc | 0.5-1 Mpc | 1.4-2.6 Mpc |")
for s_, nd_ in (("0.5-1 Mpc", "0.5-1 Mpc"), ("1.4-2.6 Mpc", "1.4-2.6 Mpc"), ("0.1-1 Mpc", "lowers form B's model at 0.1-1 Mpc"),
                ("0.1-0.4 Mpc", "too high at 0.1-0.4 Mpc"), ("0.5-2.6 Mpc", "too low at 0.5-2.6 Mpc"), ("0.09-2.6 Mpc", "0.09-2.6 Mpc"),
                ("SLS1's 3 Mpc histogram edge", "SLS1's 3 Mpc histogram edge"), ("KiDS-1000", "KiDS-1000 only"), ("rule-5 truncated halo", "rule-5 truncated halo"),
                ("projected from 3D mass", "projected from 3D mass"), ("$z = 0.3$, $k$ = 2 and 3", "z 0.3, k 2 and 3"),
                ("for $k$ = 2 to 3", "k 2 .. k 3"), ("below $10^{-20}$", "below 1e-20"), ("scaled by 1.25", "With errors x 1.25"),
                ("stay above 4 sigma at the central corner", "stay above 4 sigma at CENTRAL"),
                ("says nothing about LCDM in general", "This crude comparator says nothing about LCDM in general")):
    txt("KRR1 text: " + s_, s_, os.path.join(KRR, "RESULT.md"), nd_)
txt("KRR1 data: 4 stellar-mass bins", "4 stellar-mass bins", os.path.join(KRR, "FROZEN_CRITERIA.md"), "4 stellar-mass bins")
txt("KRR1 data: B21 Fig. 3", "Fig.~3", os.path.join(KRR, "FROZEN_CRITERIA.md"), "B21 Fig-3")
txt("KRR1 data: Brouwer et al. 2021", "Brouwer et al.\\ (2021)", os.path.join(KRR, "INVENTORY.md"), "brouwer2021_rar")
txt("KRR1 2 sigma group line", "within 2$\\sigma$", os.path.join(KRR, "FROZEN_CRITERIA.md"), "|A_g - 1| <= 2 sigma_g")
ok_("KRR1 neighbours are a deficit (every bin)", all(float(x) < 0 for x in re.search(r"neighbour excess per lens \(Msun of M_b, all s\): (.*)", T(KRR, "krr1.out")).group(1).split(", ")))
bmax = max(abs(B(f, k, "b only")[g]["logA"] - B(f, k, "UNCORRECTED")[g]["logA"]) for f in FT for k in (2, 3) for g in GR)
num("KRR1 hosted share", "at most 0.001 dex", f"at most {bmax:.3f} dex", "KRR1 b only vs UNCORRECTED")
cr = [B(f, k, "UNCORRECTED")[g]["logA"] - B(f, k, "c only")[g]["logA"] for f in FT for k in (2, 3) for g in GR]
num("KRR1 EMR1 masses raise form B", "raise form B by 0.10-0.17 dex", f"raise form B by {mm2(cr)} dex", "KRR1 c only vs UNCORRECTED")
fs = {f: "{:.1f}-{:.1f}".format(min(B(f, k, "FAVOURABLE")["G1M"]["nsig"] for k in (2, 3)), max(B(f, k, "FAVOURABLE")["G1M"]["nsig"] for k in (2, 3))) for f in FT}
num("KRR1 favourable 0.5-1 Mpc sigma", "by 6.5-7.0 / 6.4-6.9 $\\sigma$ at 0.5-1 Mpc", f"by {fs['canonical']} / {fs['alt']} $\\sigma$ at 0.5-1 Mpc", "KRR1 FAVOURABLE G1M nsig")
ok_("KRR1 favourable corner fails in every footing and k", all(not B(f, k, "FAVOURABLE")["pass_"] for f in FT for k in (2, 3)))
chi = {(f, c): "{:.0f}-{:.0f}".format(min(B(f, k, c)["chi2"] for k in (2, 3)), max(B(f, k, c)["chi2"] for k in (2, 3))) for f in FT for c in ("CENTRAL", "FAVOURABLE")}
num("KRR1 chi2", "729-810 / 736-812 at the central corner and 202-214 / 202-219 at the most favourable one",
    f"{chi[('canonical', 'CENTRAL')]} / {chi[('alt', 'CENTRAL')]} at the central corner and {chi[('canonical', 'FAVOURABLE')]} / {chi[('alt', 'FAVOURABLE')]} at the most favourable one", "KRR1 chi2")
ok_("KRR1 every p below 1e-20 (central, favourable)", max(B(f, k, c)["p"] for f in FT for k in (2, 3) for c in ("CENTRAL", "FAVOURABLE")) < 1e-20)
A_ = lambda m, c, g: KR[m][c]["grade"][g]["logA"]
fa = {f: mm2([A_(f"A|{f}", "UNCORRECTED", g) for g in GR[:4]]) for f in FT}
num("KRR1 form A uncorrected 0.1-1 Mpc", "form A sits 0.14-0.24 (canonical) / 0.10-0.20 (alt) dex below the data",
    f"form A sits {fa['canonical']} (canonical) / {fa['alt']} (alt) dex below the data" if all(A_(f"A|{f}", "UNCORRECTED", g) > 0 for f in FT for g in GR[:4]) else "sign differs", "KRR1 A UNCORRECTED")
ok_("KRR1 LCDM comparator uncorrected identical on both footings", all(A_("L|canonical", "UNCORRECTED", g) == A_("L|alt", "UNCORRECTED", g) for g in GR))
lw = [A_("L|canonical", "UNCORRECTED", g) for g in GR[:3]]
num("KRR1 LCDM comparator above the data at 0.1-0.4 Mpc", "The comparator sits 0.09-0.14 dex above the data",
    f"The comparator sits {mm2([-x for x in lw])} dex above the data" if all(x < 0 for x in lw) else "sign differs", "KRR1 L UNCORRECTED")
txt("KRR1 comparator: Moster + Duffy, unfitted", "unfitted Moster + Duffy halo", os.path.join(KRR, "RESULT.md"), "unfitted Moster + Duffy halo")
ok_("KRR1 KA1, KA2 pass", kj["KA"]["KA1"]["pass_"] and kj["KA"]["KA2"]["pass_"] and "(its known answers KA1 and KA2)" in FLAT)
kc = J(KRR, "krr1_check.json")
num("KRR1 independent point-mass check", "check agrees to 0.003 dex", f"check agrees to {max(abs(v['diff']) for k, v in kc.items() if isinstance(v, dict)):.3f} dex", "KRR1 krr1_check.json")
fb_ = mm2([B(f, k, "UNCORRECTED")[g]["logA"] for f in FT for k in (2, 3) for g in ("G1M", "G3M")])
ok_("KRR1 form B uncorrected 0.5-2.6 Mpc the same on both footings (2 decimals)", mm2([B("canonical", k, "UNCORRECTED")[g]["logA"] for k in (2, 3) for g in ("G1M", "G3M")])
    == mm2([B("alt", k, "UNCORRECTED")[g]["logA"] for k in (2, 3) for g in ("G1M", "G3M")]))
fA = {f: mm2([A_(f"A|{f}", "UNCORRECTED", g) for g in ("G1M", "G3M")]) for f in FT}
fL = mm2([A_("L|canonical", "UNCORRECTED", g) for g in ("G1M", "G3M")])
allpos = all(x > 0 for x in [B(f, k, "UNCORRECTED")[g]["logA"] for f in FT for k in (2, 3) for g in ("G1M", "G3M")]
             + [A_(m, "UNCORRECTED", g) for m in ("A|canonical", "A|alt", "L|canonical", "L|alt") for g in ("G1M", "G3M")])
num("KRR1 fact line: data above every model graded at 0.5-2.6 Mpc, uncorrected",
    "above form B by 0.95-1.33 dex (both footings), above form A by 0.11-0.24 (canonical) / 0.06-0.20 (alt) dex, and above the crude LCDM comparator by 0.20-0.49 dex (both footings)",
    f"above form B by {fb_} dex (both footings), above form A by {fA['canonical']} (canonical) / {fA['alt']} (alt) dex, and above the crude LCDM comparator by {fL} dex (both footings)"
    if allpos else "not above every model", "KRR1 UNCORRECTED G1M, G3M of B, A, L")
ok_("KRR1 A2 POST HOC: the central 1.4-2.6 Mpc pass is not robust", "not robust" in T(KRR, "AMENDMENTS.md") and "## A2 (POST HOC" in T(KRR, "AMENDMENTS.md")
    and "the central pass there is not robust (A2, POST HOC)" in FLAT)
ok_("fact line says 'not a verdict'", "A fact about the data, not a verdict" in FLAT)

# NOGO1 AMENDMENTS A1 (C5) ---------------------------------------------------------------------------------------
am = T(LANE, "AMENDMENTS.md")
ok_("NOGO1 AMENDMENTS A1 (C5 gap from the smallest galaxy q) cited in C5", "## A1" in am and "SMALLEST galaxy q" in am and "+1.80 / +1.76" in am
    and "NOGO1 \\texttt{AMENDMENTS.md} A1" in FLAT and "Either way the early value exceeds every galaxy value, so C5 stands" in FLAT)
ok_("version 1.1 line and previous DOI", "24 November 2026, version 1.1" in TEX and "Version 1.0 of this note is DOI 10.5281/zenodo.24504173" in FLAT)

# ---------------------------------------------------------------- 2. coverage: no unverified number left
rest = FLAT
for s_ in sorted(set(VERIFIED), key=len, reverse=True):
    rest = rest.replace(s_, " @ ")
STRUCT = [r"\$X\(x\) = \(\\sqrt\{1\+4x\^2\}-1\)/2\$",                                         # the law's X(x)
          r"K N_\{\\rm dust\}\\, r\^2 \(r\^2\+M\)\^2 = M'\\left\[\(r\^2\+M\)\^2 - r\^4\\right\] - 2M\^2 r",  # HRE1's identity
          r"\\path\{[^}]*\}", r"sha256", r"SHA256", r"SLR1 section 4", r"compiles with exit 0",  # the Lean exit is checked in part 5                                                               # folder path, hash name
          r"\b(?:H|C|W|D|P|N|T|K|L|S|A)\d+\b", r"\b[A-Z][A-Za-z]*\d+(?:--[A-Z]+\d+)?\b",          # hypothesis / lane / step ids
          r"p\{\d+(?:\.\d+)?cm\}", r"margin=\d+(?:\.\d+)?cm", r"\d+pt",                          # layout
          r"\^\{?-?\d+\}?", r"_\{?\d+\}?",                                                         # exponents, subscripts
          r"\(r\^2\+M\)\^2|r\^4|r\^2", r"\\sqrt\{1\+4x\^2\}-1\)/2", r"X\(x\)", r"m\\,s\$\^\{-2\}\$",
          r"10\.5281/zenodo\.24465082", r"10\.5281/zenodo\.24504173", r"\b(?:19|20|21|22|23|24) November(?: 2026)?", r"[Vv]ersion 1\.[013]", r"v1\.3",
          r"GW170817", r"\$k\$-th", r"\$\\kappa = 1/2\$", r"\b2 Gyr\b", r"per Hubble time",
          r"\\mu_K\^2", r"\\gamma_L = 0", r"\\mathbf\{g\}=0", r"\\mathbf\{v\}=0", r"\$M>0\$", r"Q<1", r"N_\{\\rm dust\}\\ge 0",
          r"N_\{\\rm dust\}<0", r"\\le0", r"<0", r"\\neq0", r"= 0", r"\b1-3 Mpc\b", r"Lean 4", r"\bpp\b",
          r"\bexit 0\b"]                                                                         # v1.1: Lean exits checked in 1b
for pat in STRUCT:
    rest = re.sub(pat, " ", rest)
left = re.findall(r"(?<![A-Za-z])[-+]?\d+(?:\.\d+)?(?:e[-+]?\d+)?", rest)
if os.environ.get("NOGO1_AUDIT_DEBUG"): [print("CTX", rest[max(0, mm.start() - 40):mm.end() + 20]) for mm in re.finditer(r"(?<![A-Za-z])[-+]?\d+(?:\.\d+)?(?:e[-+]?\d+)?", rest)]
ok_("COVERAGE: no unverified number left in the TeX body", not left, f"left: {left}")

# ---------------------------------------------------------------- 3. criteria sha256
own = re.findall(r"\b[0-9a-f]{64}\b", T(LANE, "CRITERIA_SHA256.txt"))
got = hashlib.sha256(open(os.path.join(LANE, "CRITERIA.md"), "rb").read()).hexdigest()
ok_("NOGO1 CRITERIA.md sha256 = CRITERIA_SHA256.txt", own and own[0] == got, got[:16])
LANES = [(C22, "NDT1_negative_dust_tail"), (C22, "HRE1_held_region_edge"), (C22, "HRE2_falling_edge_dynamics"),
         (C22, "MDF1_mass_defect_payment"), (C22, "RAD1_slow_sink_window"), (C22, "STP1_stopping_term"),
         (C22, "DSW1_dynamical_switch"), (C22, "SHK1_shock_heat_pays_switch"), (C22, "SHK2_shock_plus_cooling"),
         (C22, "SHK3_heat_free_held_phase"), (C22, "SHK4_interpenetrating_phases"), (C22, "PMX1_phase_mixed_held_halo"),
         (C23, "DEC1_decouple_phantom_from_charge"), (C24, "TDK1_tidal_keyed_stiffness"),
         (C24, "MSE1_multistream_held_edge"), (C24, "KRR1_kids_large_radius_reread"),
         (C21, "MBS1_what_the_mechanism_must_be"), (C21, "CPF1_clock_past_the_fold"), (C21, "RRG1_rearrangement_budget"),
         (C19, "GLC2_charge_of_expelled_gas_rule")]
for base, lane in LANES:
    p = os.path.join(base, lane)
    rec = re.findall(r"\b[0-9a-f]{64}\b", T(p, "FROZEN_SHA256.txt"))
    crit = "FROZEN_CRITERIA.md" if os.path.exists(os.path.join(p, "FROZEN_CRITERIA.md")) else "CANDIDATES_FROZEN.md"
    got = hashlib.sha256(open(os.path.join(p, crit), "rb").read()).hexdigest()
    ok_(f"criteria sha256 {lane.split('_')[0]} ({crit})", rec and rec[0] == got, got[:16])
seal = T(C20, "SLR1_second_law_requirements", "SEAL.md")
for fn in ("REQUIREMENTS.md", "census_A.md", "census_B.md"):
    r_ = re.search(re.escape(fn) + r" sha256 ([0-9a-f]{64})", seal)
    got = hashlib.sha256(open(os.path.join(C20, "SLR1_second_law_requirements", fn), "rb").read()).hexdigest()
    ok_(f"SLR1 sealed {fn}", r_ and r_.group(1) == got, got[:16])

# ---------------------------------------------------------------- 4. NOGO1's own check outputs
cj, cmj = J(LANE, "nogo1_check.json"), J(LANE, "nogo1_check_MUTATE.json")
ok_("nogo1_check main 62 / 62 ALL PASS", cj["n_pass"] == cj["n"] == 62 and cj["word"] == "ALL PASS"
    and "NOGO1 check (main): 62 / 62 PASS -> ALL PASS" in T(LANE, "nogo1_check.out"))
fails = [r["id"] for r in cmj["items"] if not r["pass_"]]
ok_("nogo1_check MUTATE fails on N12 only (BITES)", cmj["word"] == "FAIL" and fails == ["N12"]
    and "BITES (check fails)" in T(LANE, "nogo1_check_MUTATE.out"), f"fails {fails}")

# ---------------------------------------------------------------- 5. Lean logs
lc, lm = T(LANE, "compile.txt"), T(LANE, "compile_MUTATE.txt")
src, msrc = T(LANE, "NOGO1.lean"), T(LANE, "NOGO1_MUTATE.lean")
nthm = len(re.findall(r"^theorem ", src, re.M))
ax = re.findall(r"depends on axioms: \[([^\]]*)\]", lc)
ok_("Lean main: exit 0, no error, no sorry, 12 theorems", lc.strip().endswith("exit 0") and "error" not in lc and "sorry" not in src
    and nthm == 12, f"{nthm} theorems")
ok_("Lean main: axioms propext / Classical.choice / Quot.sound only", ax and all(set(x.replace(" ", "").split(",")) <= {"propext", "Classical.choice", "Quot.sound"} for x in ax))
ok_("Lean main imports Mathlib only (no lane file)", all(l.split()[1].startswith("Mathlib") for l in src.splitlines() if l.startswith("import ")))
st = [(i + 1, l.split()[1]) for i, l in enumerate(msrc.splitlines()) if l.startswith("theorem ")]
er = [int(x) for x in re.findall(r"NOGO1_MUTATE\.lean:(\d+):\d+: error", lm)]
hit = {max((s0 for s0 in st if s0[0] <= e), key=lambda s0: s0[0])[1] for e in er}
ok_("Lean twin: exit 1, errors inside no_go, sorryAx in no_go and nogo1", lm.strip().endswith("exit 1") and len(er) >= 1 and hit == {"no_go"}
    and "'NOGO1_MUTATE.no_go' depends on axioms: [propext, sorryAx" in lm and "'NOGO1_MUTATE.nogo1' depends on axioms: [propext, sorryAx" in lm, f"errors at {er} in {hit}")
ok_("Lean statements in the TeX", "compiles with exit 0" in FLAT and "\\texttt{propext}, \\texttt{Classical.choice} and \\texttt{Quot.sound} only" in FLAT
    and "fails to compile on both" in FLAT)

# ---------------------------------------------------------------- 6. statements, caveats, must-drop table
for s_ in ("DOI \\href{https://doi.org/10.5281/zenodo.24465082}{10.5281/zenodo.24465082}",
           "the elimination note v1.3, DOI 10.5281/zenodo.24465082",
           "Within Newtonian order, spherical symmetry and a single-stream static held state",
           "Newtonian order; spherical; single-stream static held state",
           "Its post hoc reading collapses onto the solvability edge",
           "HRE2's collapse is a post hoc reading; its frozen word is NOT EVALUABLE.",
           "The skeleton certifies the logic only",
           "The physics of each step is carried by its source lane's own certificates",
           "$\\kappa = 1/2$ FITTED; not theory closed.",
           "Cold dark energy is a gravitating field component, never a particle.",
           "are never pooled",
           "Adopts nothing.",
           "The data are not said to favour the framework over $\\Lambda$CDM.",
           "It does not say the data favour $\\Lambda$CDM or the framework.",
           "\\section{What a working theory must drop}",
           "A theory that works must drop at least one."):
    ok_("statement: " + s_[:60], s_ in FLAT)
fav = [mm.start() for mm in re.finditer(r"favou?r(?!able)", FLAT)]   # v1.1: KRR1's "most favourable corner" is a lane term
ok_("'favour' only in the two caveat sentences", len(fav) == 2)
ok_("no 'solved' / 'confirms' / 'proves the framework'", not re.search(r"\bsolved\b|\bconfirms\b|proves the framework", FLAT.lower()))
sec4 = THEOREM.split("## 4. What a working theory must drop", 1)[1].split("## 5.", 1)[0]
hyp4 = sorted(set(re.findall(r"^- \*\*(H\d+)", sec4, re.M)), key=lambda x: int(x[1:]))
tab = BODY.split("\\section{What a working theory must drop}", 1)[1].split("\\bottomrule", 1)[0]
tabh = set()
for l in tab.splitlines():
    mm = re.match(r"^(H\d+(?: / H\d+)?) &", l)
    if mm:
        tabh |= set(mm.group(1).split(" / "))
ok_("must-drop table has a row for every hypothesis of THEOREM.md section 4", hyp4 == [f"H{i}" for i in range(1, 13)] and tabh == set(hyp4),
    f"THEOREM {hyp4}; TeX {sorted(tabh, key=lambda x: int(x[1:]))}")
for hh, word in (("H1 / H3", "CLOSED at the record's delivery"), ("H2", "CLOSED"), ("H4", "CLOSED as re-read in version 1.1"), ("H4", "STILL FAILS"),
                 ("H4", "(KRR1)"), ("H5", "CLOSED"), ("H6", "OPEN but bounded by the share"),
                 ("H7", "not droppable"), ("H8", "OPEN for one not yet written"), ("H9", "NOT GRADED"), ("H10", "OPEN otherwise, not constructed"),
                 ("H10", "tidal (Weyl) key is CLOSED in version 1.1: FAILS COSMOLOGY"), ("H11", "A rule, not a data result"), ("H12", "OPEN, not computed"),
                 ("H12", "multi-stream held edge CLOSED in version 1.1: DOES NOT BALANCE"), ("H12", "(MSE1)")):
    line = next((l for l in tab.splitlines() if l.startswith(hh + " &")), "")
    ok_(f"must-drop row {hh}: {word}", word in line)
ok_("THEOREM.md section 4 words match (H7 not droppable, H11 a rule, H9 NOT GRADED)", "Not droppable without changing the law" in sec4
    and "This is a rule of the programme, not a data result" in sec4 and "NOT GRADED" in sec4)
ok_("no pending placeholder", "% PENDING" not in TEX and "\\pend{" not in BODY and "DRAFT" not in BODY.split("\\maketitle")[0] + TEX.split("\\begin{document}")[0])

# ---------------------------------------------------------------- report
bad = [r for r in rows if not r[1]]
for lab, ok, note in rows:
    print(("PASS " if ok else "FAIL ") + lab + (f": {note}" if note else ""))
print(f"{len(rows) - len(bad)} of {len(rows)}")
if MUT or MUTT or MUT1 or MUT2 or MUT3 or MUTT2:
    tag = [n for n, f in (("MUTATE", MUT), ("MUTATE-TEX", MUTT), ("MUTATE-TDK1", MUT1), ("MUTATE-MSE1", MUT2), ("MUTATE-KRR1", MUT3), ("MUTATE-TEX11", MUTT2)) if f]
    print(" + ".join(tag) + ": " + ("BITES" if bad else "DOES NOT BITE"))
    sys.exit(0 if bad else 1)
sys.exit(1 if bad else 0)
