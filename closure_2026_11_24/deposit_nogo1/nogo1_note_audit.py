#!/usr/bin/env python3
"""Quote audit for the NOGO1 note (A No-Go for the Counted-Once Halo of a Conserved Cold Field, 2026-11-24, version 1.0;
kit closure_2026_11_24/deposit_nogo1, PREPARED, NOT PUBLISHED). Read-only outside this folder; writes nothing.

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
Computes no physics number. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import hashlib, json, math, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
LANE = os.path.join(REPO, "closure_2026_11_24", "NOGO1_counted_once_halo_no_go")
C19, C20, C21, C22, C23, C24 = (os.path.join(REPO, f"closure_2026_11_{d}") for d in (19, 20, 21, 22, 23, 24))
TEXF = os.path.join(HERE, "NOGO1_counted_once_halo_no_go_2026.tex")
TEX = open(TEXF, encoding="utf-8").read()
MUT, MUTT = "--mutate" in sys.argv, "--mutate-tex" in sys.argv
if MUTT:
    assert TEX.count("84.1") == 1
    TEX = TEX.replace("84.1", "84.7")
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
          r"10\.5281/zenodo\.24465082", r"\b(?:19|20|21|22|23|24) November(?: 2026)?", r"version 1\.[03]", r"v1\.3",
          r"GW170817", r"\$k\$-th", r"\$\\kappa = 1/2\$", r"\b2 Gyr\b", r"per Hubble time",
          r"\\mu_K\^2", r"\\gamma_L = 0", r"\\mathbf\{g\}=0", r"\\mathbf\{v\}=0", r"\$M>0\$", r"Q<1", r"N_\{\\rm dust\}\\ge 0",
          r"N_\{\\rm dust\}<0", r"\\le0", r"<0", r"\\neq0", r"= 0", r"\b1-3 Mpc\b", r"Lean 4", r"\bpp\b"]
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
fav = [mm.start() for mm in re.finditer(r"favou?r", FLAT)]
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
for hh, word in (("H1 / H3", "CLOSED at the record's delivery"), ("H2", "CLOSED"), ("H4", "OPEN"), ("H5", "CLOSED"), ("H6", "OPEN but bounded by the share"),
                 ("H7", "not droppable"), ("H8", "OPEN for one not yet written"), ("H9", "NOT GRADED"), ("H10", "OPEN otherwise, not constructed"),
                 ("H11", "A rule, not a data result"), ("H12", "OPEN")):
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
if MUT or MUTT:
    print(("MUTATE-TEX: " if MUTT else "MUTATE: ") + ("BITES" if bad else "DOES NOT BITE"))
    sys.exit(0 if bad else 1)
sys.exit(1 if bad else 0)
