#!/usr/bin/env python3
"""NOGO1 check (CRITERIA.md, sha256 in CRITERIA_SHA256.txt). Re-reads the cited lane outputs and verifies every number
THEOREM.md quotes (item ids N01..N30), each cited lane's FROZEN_CRITERIA.md sha256 against its FROZEN_SHA256.txt (SLR1:
the sealed sheets against SEAL.md), and the Lean logs. Read-only outside this folder.
  nice -n 19 python3 -I -B nogo1_check.py            -> nogo1_check.out / .json
  nice -n 19 python3 -I -B nogo1_check.py MUTATE     -> nogo1_check_MUTATE.out / .json (one quoted number perturbed;
                                                        must FAIL)
Computes no new physics number. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, re, math, hashlib

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MODE = sys.argv[1] if len(sys.argv) > 1 else "main"
assert MODE in ("main", "MUTATE")
C19, C20, C21, C22, C23, C24 = (os.path.join(REPO, f"closure_2026_11_{d}") for d in (19, 20, 21, 22, 23, 24))
THEOREM = open(os.path.join(HERE, "THEOREM.md")).read()
OUT, RES = [], []


def P(s=""):
    print(s, flush=True); OUT.append(s)


def J(*p):
    return json.load(open(os.path.join(*p)))


def T(*p):
    return open(os.path.join(*p)).read()


def rng(lo, hi, fmt, sep="-"):
    return f"{fmt.format(lo)}{sep}{fmt.format(hi)}"


def item(iid, desc, quoted, actual, source):
    """quoted: the string(s) as THEOREM.md writes them; actual: the same strings rebuilt from the file.
    PASS needs quoted == actual and every quoted string present in THEOREM.md."""
    q = quoted if isinstance(quoted, (list, tuple)) else [quoted]
    a = actual if isinstance(actual, (list, tuple)) else [actual]
    if MODE == "MUTATE" and iid == MUT_ID:
        q = [MUT_FN(x) for x in q]
    in_text = all(x in THEOREM for x in q)
    ok = (list(q) == list(a)) and in_text
    RES.append(dict(id=iid, desc=desc, quoted=q, from_file=a, in_theorem=in_text, source=source, pass_=ok))
    P(f"{'PASS' if ok else 'FAIL'}  {iid:4s} {desc}: quoted {q} | file {a}{'' if in_text else ' | NOT IN THEOREM.md'}  [{source}]")


def text_item(iid, desc, quoted, path, needles):
    """for numbers a lane gives only in a .md/.out text: every needle must occur in the file, and the quoted strings in
    THEOREM.md."""
    txt = T(path)
    found = [n for n in needles if n in txt]
    q = quoted if isinstance(quoted, (list, tuple)) else [quoted]
    if MODE == "MUTATE" and iid == MUT_ID:
        q = [MUT_FN(x) for x in q]
    in_text = all(x in THEOREM for x in q)
    in_src = all(x in txt for x in q) or len(found) == len(needles)
    ok = len(found) == len(needles) and in_text and all(any(x in n for n in needles) or x in txt for x in q)
    RES.append(dict(id=iid, desc=desc, quoted=q, needles=needles, found=found, in_theorem=in_text,
                    source=os.path.relpath(path, REPO), pass_=ok))
    P(f"{'PASS' if ok else 'FAIL'}  {iid:4s} {desc}: quoted {q}; needles found {len(found)}/{len(needles)}"
      f"{'' if in_text else ' | NOT IN THEOREM.md'}  [{os.path.relpath(path, REPO)}] (text)")


# MUTATE: perturb one quoted number (the supply 59.49 -> 59.59); the check must FAIL on it.
MUT_ID = "N12"
MUT_FN = lambda s: s.replace("59.49", "59.59")

P(f"NOGO1 check, mode {MODE}. Repo-relative sources; read-only.")
P("")
P("== numbers quoted in THEOREM.md")

# N01 NDT1 tail dust charge (S1, T0 cells)
d = J(C22, "NDT1_negative_dust_tail", "ndt1_numbers.json")
a = []
for f in ("canonical", "alt"):
    v = [c["tail_dust_charge"] for k, c in d["cells"].items() if c["footing"] == f and k.endswith("S1|T0")]
    a.append(f"{max(v):.3f} to {min(v):.3f}")
item("N01", "NDT1 tail dust charge (M_b), canonical / alt", ["-0.990 to -0.996", "-0.992 to -0.996"], a,
     "c22/NDT1 ndt1_numbers.json cells *|S1|T0 tail_dust_charge")
# N28 NDT1 KiDS T0 fail (S1, T0)
a = []
for f in ("canonical", "alt"):
    v = [c["max_abs"] for k, c in d["KiDS"].items() if k.startswith(f + "|z0.3|") and k.endswith("S1|T0")]
    a.append(rng(min(v), max(v), "{:.2f}"))
item("N28", "NDT1 KiDS P2 truncated T0 offset at z 0.3 (dex; NDT1's graded N4 row)", ["1.40-1.49", "1.44-1.53"], a,
     "c22/NDT1 ndt1_numbers.json KiDS *|z0.3|*|S1|T0 max_abs")

# HRE1
h = J(C22, "HRE1_held_region_edge", "hre1_numbers.json")
pf = h["per_footing"]
item("N02", "HRE1 law's charge inside R_k X_law(R_k) (M_b)",
     ["5.8-21.4", "6.4-23.6"], [rng(*pf[f]["Q_k"], "{:.1f}") for f in ("canonical", "alt")], "c22/HRE1 hre1_numbers.json Q_k")
item("N03", "HRE1 law's charge to turnaround X_law(x_ta) (M_b)",
     ["84-232", "92-255"], [rng(*pf[f]["Xlaw_xta"], "{:.0f}") for f in ("canonical", "alt")], "c22/HRE1 Xlaw_xta")
a = []
for f in ("canonical", "alt"):
    xs = [c["x_ta"] for c in h["cells"] if c["footing"] == f]
    a.append(f"{min(xs):.1f}")
item("N04", "HRE1 smallest turnaround radius x_ta (r_M); >= 60 (Lean H4)", ["84.1", "92.4"], a, "c22/HRE1 cells x_ta")
okx = all(c["x_ta"] >= 60 for c in h["cells"])
RES.append(dict(id="N04b", desc="every cell x_ta >= 60", pass_=okx)); P(f"{'PASS' if okx else 'FAIL'}  N04b every cell x_ta >= 60 (24 cells)")
a = []
for f in ("canonical", "alt"):
    lo, hi = pf[f]["F2"]
    a.append(f"{hi:.2f} to {lo:.2f}")
item("N05", "HRE1 gravity on the skin / edge tension", ["-2.03 to -2.11", "-2.03 to -2.10"], a, "c22/HRE1 F2")
item("N06", "HRE1 coupled outward push max (F4 + F5)", ["at most 0.12"],
     [f"at most {max(pf['canonical']['coupled_max'], 0):.2f}"] if f"{pf['canonical']['coupled_max']:.2f}" == f"{pf['alt']['coupled_max']:.2f}" else ["footings differ"],
     "c22/HRE1 coupled_max (both footings)")

# MDF1
m = J(C22, "MDF1_mass_defect_payment", "mdf1_numbers.json")["per_footing"]
item("N07", "MDF1 edge tension Pi_W (column weights), both footings at 2 dp", ["0.44-0.48"],
     ["0.44-0.48"] if all(rng(*m[f]["Pi_W"], "{:.2f}") == "0.44-0.48" for f in ("canonical", "alt")) else
     [rng(*m[f]["Pi_W"], "{:.2f}") for f in ("canonical", "alt")], "c22/MDF1 mdf1_numbers.json Pi_W")
item("N08", "MDF1 front speed V/c (canonical)", ["V/c = 7.0e-6 to 4.9e-5"],
     [f"V/c = {m['canonical']['V_over_c'][0]:.1e} to {m['canonical']['V_over_c'][1]:.1e}".replace("e-06", "e-6").replace("e-05", "e-5")],
     "c22/MDF1 V_over_c")

# HRE2
g = J(C22, "HRE2_falling_edge_dynamics", "hre2_grade.json")["per_footing"]
fmt = lambda v: f"{v:.1e}".replace("e-03", "e-3")
item("N09", "HRE2 KA-E energy drift before first clip (frozen line 1e-3)",
     ["9.9e-3 canonical / 8.0e-3 alt"], [f"{fmt(g['canonical']['KA_E']['max_drift_pre_clip'])} canonical / {fmt(g['alt']['KA_E']['max_drift_pre_clip'])} alt"],
     "c22/HRE2 hre2_grade.json KA_E")
fw = all(g[f]["A1"]["word"].startswith("NOT EVALUABLE") for f in ("canonical", "alt"))
RES.append(dict(id="N09b", desc="HRE2 frozen A1 word NOT EVALUABLE both footings", pass_=fw))
P(f"{'PASS' if fw else 'FAIL'}  N09b HRE2 frozen word (group A1) NOT EVALUABLE on both footings")
a = []
for f in ("canonical", "alt"):
    v = []
    for grp in ("A1", "A1N400"):
        v += [x["t_se"] * x["t_unit_Gyr"] for x in J(C22, "HRE2_falling_edge_dynamics", f"hre2_shells_{grp}.json")["rows"] if x["footing"] == f]
    a.append(rng(min(v), max(v), "{:.2f}") + " Gyr")
item("N10", "HRE2 POST HOC solvability-edge time t_se (N 200 and 400)", ["0.41-0.79 Gyr", "0.39-0.75 Gyr"], a,
     "c22/HRE2 hre2_shells_A1/A1N400.json t_se x t_unit_Gyr")

# CPF1
cp = T(C21, "CPF1_clock_past_the_fold", "cpf1_screen.out")
v = sorted(set(re.findall(r"self-gravity bracket ([0-9.]+)", cp)))
item("N11", "CPF1 law-on clock ceiling (M_b)", ["1.727 M_b"], [f"{x} M_b" for x in v], "c21/CPF1 cpf1_screen.out")

# TDK1 (graded A1 run)
t = J(C24, "TDK1_tidal_keyed_stiffness", "tdk1_numbers_MAIN_A1.json")
a, a13, nf = [], [], []
for f in ("canonical", "alt"):
    cs = list(t["T3"][f].values())
    a.append(f"{cs[0]['X_s']:.2f}")
    a.append(rng(min(c["C_req_to_min_rW_rta"] for c in cs), max(c["C_req_to_min_rW_rta"] for c in cs), "{:.1f}"))
    a13.append(rng(min(c["C_req_to_rW"] for c in cs), max(c["C_req_to_rW"] for c in cs), "{:.0f}"))
    nf.append(f"{sum(c['supply_fails'] for c in cs)} / {len(cs)}")
item("N12", "TDK1 supply X_s and demand to min(r_W, r_ta) (M_b), canonical then alt",
     ["59.49", "83.6-231.8", "59.50", "91.9-254.9"], a, "c24/TDK1 tdk1_numbers_MAIN_A1.json T3 X_s, C_req_to_min_rW_rta")
item("N12b", "TDK1 cells where the supply fails", ["12 / 12", "12 / 12"], nf, "c24/TDK1 supply_fails")
item("N13", "TDK1 demand to r_W (M_b)", ["216-723", "249-833"], a13, "c24/TDK1 C_req_to_rW")
w = t["T2"]
item("N14", "TDK1 window gap (dex) z 3400 then BBN, canonical / alt",
     ["+3.92 (canonical) / +3.88 (alt)", "+24.62 / +24.58"],
     [f"+{w['canonical_window']['z3400']['gap_dex']:.2f} (canonical) / +{w['alt_window']['z3400']['gap_dex']:.2f} (alt)",
      f"+{w['canonical_window']['BBN']['gap_dex']:.2f} / +{w['alt_window']['BBN']['gap_dex']:.2f}"], "c24/TDK1 T2 *_window")
qe = [w[f + "_window"]["z3400"]["q01_lower_bound"] for f in ("canonical", "alt")]
qg = [w[f + "_window"]["z3400"]["qlaw_max"] for f in ("canonical", "alt")]
item("N15", "TDK1 early q lower bound (z 3400) and galaxy q max",
     ["early q >= 1.80e5", "galaxy q <= 2844 / 3114"],
     [f"early q >= {min(qe):.2e}".replace("e+05", "e5"), f"galaxy q <= {qg[0]:.0f} / {qg[1]:.0f}"], "c24/TDK1 T2 q01_lower_bound, qlaw_max")
okl = min(qe) >= 180071 and max(qg) <= 3115
RES.append(dict(id="N15b", desc="Lean instance constants 180071 <= q_E and q_G <= 3115 hold on each footing", pass_=okl))
P(f"{'PASS' if okl else 'FAIL'}  N15b Lean instance: 180071 <= q_E (min {min(qe):.1f}) and q_G <= 3115 (max {max(qg):.1f})")

# DEC1
dc = J(C23, "DEC1_decouple_phantom_from_charge", "dec1_numbers.json")["rows"]
item("N16", "DEC1 D-a SPARC worst bin (dex), line 0.10", ["0.263 / 0.310"],
     [f"{dc['canonical']['D-a']['beside|k2']['R_SPARC']['worst']:.3f} / {dc['alt']['D-a']['beside|k2']['R_SPARC']['worst']:.3f}"], "c23/DEC1 rows D-a beside R_SPARC")
item("N17", "DEC1 disformal GW delay to 3 Mpc (s), line 10 s", ["3.5e8 s (canonical) / 3.9e8 s (alt)"],
     [f"{dc['canonical']['disformal']['R_GW']['min_delay_3Mpc_s']:.1e} s (canonical) / {dc['alt']['disformal']['R_GW']['min_delay_3Mpc_s']:.1e} s (alt)".replace("e+08", "e8")],
     "c23/DEC1 disformal R_GW min_delay_3Mpc_s")
item("N18", "DEC1 conformal KiDS offset (dex), line 0.05", ["1.320-1.485 / 1.361-1.526"],
     [" / ".join(rng(*dc[f]["conformal"]["R_KiDS"]["max_abs_range"], "{:.3f}") for f in ("canonical", "alt"))], "c23/DEC1 conformal R_KiDS")
item("N19", "DEC1 D-a most dust allowed beside the law (fraction of the phantom)", ["0.345 / 0.215"],
     [f"{dc['canonical']['D-a']['beside|k2']['fd_max']:.3f} / {dc['alt']['D-a']['beside|k2']['fd_max']:.3f}"], "c23/DEC1 D-a beside fd_max")

# RRG1 KA2 / X(60)
X = lambda x: (math.sqrt(1 + 4 * x * x) - 1) / 2
item("N23", "X(60.00) (arithmetic) and RRG1 KA2", ["X(60.00) = 59.5021"], [f"X(60.00) = {X(60.0):.4f}"], "arithmetic")
text_item("N23b", "RRG1 KA2 line", ["X(60.00) = 59.5021"], os.path.join(C21, "RRG1_rearrangement_budget", "RESULT.md"), ["X(60.00) = 59.5021"])

# RAD1 part 0(b)
r0 = J(C22, "RAD1_slow_sink_window", "rad1_part0.json")["words"]
a = [rng(*r0["canonical"]["ranges"]["G"], "{:.2f}") + " / " + rng(*r0["alt"]["ranges"]["G"], "{:.2f}"),
     rng(*r0["canonical"]["ranges"]["R1_tail"], "{:.2f}") + " / " + rng(*r0["alt"]["ranges"]["R1_tail"], "{:.2f}")]
item("N24", "RAD1 KE_iso / E_W without tail; with tail", ["1.71-1.86 / 1.69-1.83", "0.83-0.89 / 0.83-0.88"], a, "c22/RAD1 rad1_part0.json words ranges")
never1 = all(not (lo <= 1 <= hi) for f in ("canonical", "alt") for kk in ("G", "R1_tail", "R2_truncated") for lo, hi in [r0[f]["ranges"][kk]])
RES.append(dict(id="N24b", desc="no RAD1 energy ratio range contains 1 (H8: energies differ)", pass_=never1))
P(f"{'PASS' if never1 else 'FAIL'}  N24b no RAD1 0(b) ratio range contains 1")

# text-only numbers
text_item("N25", "STP1 sink per Hubble time", ["2e-15 to 4e-13"], os.path.join(C22, "STP1_stopping_term", "RESULT.md"), ["sink 2e-15 to 4e-13 of the oscillation energy per Hubble time"])
text_item("N26", "RAD1 slow field energy loss in 2 Gyr", ["0.5-3.1 %"], os.path.join(C22, "RAD1_slow_sink_window", "RESULT.md"),
          ["at most 0.5-3.1 % of its energy in 2 Gyr", "5.0e-3 to 2.7e-2", "5.6e-3 to 3.1e-2"])
text_item("N27", "PMX1 oscillation range shown vs STP1's", ["f_osc <= 0.011", "0.09-0.31"], os.path.join(C22, "PMX1_phase_mixed_held_halo", "RESULT.md"),
          ["f_osc <= 0.011, ten to thirty times below what STP1's switch left (0.09-0.31)"])
text_item("N20", "SLR1 W1 numbers", ["198", "8.89e6", "1.00 / 0.77"], os.path.join(C20, "SLR1_second_law_requirements", "REQUIREMENTS.md"),
          ["mu_K >= 198 (cold by z 3400), >= 8.89e6 per Mpc (BBN", "KiDS host-free <= 1.00 / 0.77"])
text_item("N21", "census B R14 / R16", ["59.49 / 59.50", "0.0909"], os.path.join(C20, "SLR1_second_law_requirements", "census_B.md"),
          ["59.49 / 59.50 M_b to ~60 r_M", "59.5 needs Fb/Fc = 0.0909", "GAS1 excludes it"])
text_item("N22", "GLC2 Xsh per retained baryon", ["59.49 / 59.50"], os.path.join(C19, "GLC2_charge_of_expelled_gas_rule", "RESULT.md"),
          ["Xsh (59.49 / 59.50 at z 0", "written per retained baryon"])
text_item("N29", "MBS1 D2 exterior at 100 kpc", ["5-28 %"], os.path.join(C21, "MBS1_what_the_mechanism_must_be", "RESULT.md"),
          ["exterior 5-28 % of the law at 100 kpc"])
text_item("N30", "NDT1 CLA2 supply vs demand", ["0.77-1.02"], os.path.join(C22, "NDT1_negative_dust_tail", "RESULT.md"), ["D 0.77-1.02"])
text_item("N32", "NDT1 KiDS reach (truncated profile short at 1-3 Mpc)", ["1-3 Mpc"], os.path.join(C22, "NDT1_negative_dust_tail", "RESULT.md"), ["short at 1-3 Mpc"])
text_item("N31", "SHK1 pressure share", ["about 70 %"], os.path.join(C22, "SHK1_shock_heat_pays_switch", "RESULT.md"), ["about 70 % of the held charge's weight"])

P("")
P("== criteria sha256 of each cited lane (FROZEN_CRITERIA.md vs FROZEN_SHA256.txt)")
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
    crit = "FROZEN_CRITERIA.md" if os.path.exists(os.path.join(p, "FROZEN_CRITERIA.md")) else None
    if crit is None:
        cands = [x for x in os.listdir(p) if x.endswith(".md") and "FROZEN" in x or x == "CANDIDATES_FROZEN.md"]
        crit = cands[0] if cands else None
    got = hashlib.sha256(open(os.path.join(p, crit), "rb").read()).hexdigest() if crit else "missing"
    ok = bool(rec) and got == rec[0]
    RES.append(dict(id=f"SHA:{lane.split('_')[0]}", file=f"{lane}/{crit}", recorded=rec[0] if rec else None, computed=got, pass_=ok))
    P(f"{'PASS' if ok else 'FAIL'}  SHA  {lane.split('_')[0]:5s} {crit}: {got[:16]}... vs recorded {rec[0][:16] if rec else 'none'}...")
seal = T(C20, "SLR1_second_law_requirements", "SEAL.md")
for fn in ("REQUIREMENTS.md", "census_A.md", "census_B.md"):
    rec = re.search(re.escape(fn) + r" sha256 ([0-9a-f]{64})", seal)
    got = hashlib.sha256(open(os.path.join(C20, "SLR1_second_law_requirements", fn), "rb").read()).hexdigest()
    ok = bool(rec) and rec.group(1) == got
    RES.append(dict(id=f"SHA:SLR1:{fn}", recorded=rec.group(1) if rec else None, computed=got, pass_=ok))
    P(f"{'PASS' if ok else 'FAIL'}  SHA  SLR1  {fn}: {got[:16]}... vs SEAL.md")
own = re.findall(r"\b[0-9a-f]{64}\b", T(HERE, "CRITERIA_SHA256.txt"))
got = hashlib.sha256(open(os.path.join(HERE, "CRITERIA.md"), "rb").read()).hexdigest()
ok = bool(own) and own[0] == got
RES.append(dict(id="SHA:NOGO1", recorded=own[0] if own else None, computed=got, pass_=ok))
P(f"{'PASS' if ok else 'FAIL'}  SHA  NOGO1 CRITERIA.md: {got[:16]}... vs CRITERIA_SHA256.txt")

P("")
P("== Lean logs")
c = T(HERE, "compile.txt"); cm = T(HERE, "compile_MUTATE.txt")
ax = re.findall(r"depends on axioms: \[([^\]]*)\]", c)
std = {"propext", "Classical.choice", "Quot.sound"}
okc = c.strip().endswith("exit 0") and "error" not in c and "sorry" not in c.lower() and len(ax) >= 2 and all(set(x.replace(" ", "").split(",")) <= std for x in ax)
okm = cm.strip().endswith("exit 1") and cm.count("error:") >= 1
for iid, desc, ok in (("LEAN", f"NOGO1.lean exit 0, no sorry, axioms standard only ({len(ax)} #print axioms lines)", okc),
                      ("TWIN", f"NOGO1_MUTATE.lean fails to compile ({cm.count('error:')} errors, exit 1)", okm)):
    RES.append(dict(id=iid, desc=desc, pass_=ok)); P(f"{'PASS' if ok else 'FAIL'}  {iid} {desc}")

n_pass = sum(1 for r in RES if r["pass_"]); n = len(RES)
word = "ALL PASS" if n_pass == n else "FAIL"
P("")
P(f"NOGO1 check ({MODE}): {n_pass} / {n} PASS -> {word}")
if MODE == "MUTATE":
    P(f"MUTATE perturbed {MUT_ID} (59.49 -> 59.59): {'BITES (check fails)' if n_pass < n else 'DOES NOT BITE'}")
json.dump(dict(lane="NOGO1", mode=MODE, n_pass=n_pass, n=n, word=word, items=RES),
          open(os.path.join(HERE, "nogo1_check.json" if MODE == "main" else "nogo1_check_MUTATE.json"), "w"), indent=1)
