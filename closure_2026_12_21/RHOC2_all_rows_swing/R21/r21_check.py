#!/usr/bin/env python3
"""RHOC2 / R21 check (the Lyman-alpha forest at matter level, the older gate; scorecard row 21; NOT a card row).

What it checks, per footing, never pooled:
  P  every pinned excerpt is on its line of its committed file (exact substring);
  N  the deciding number: the record's stored value (XJ1 xj1_matter3_<foot>.json), the blind build's stored value
     (XJ1R xj1r_c0_<foot>.out) and this lane's re-run (r21_rerun_<foot>.json, from r21_rerun.py) agree to 1e-4 relative;
  G  the word from the number against the frozen line (Delta chi^2 <= 4 holds, > 4 fails) equals the record's word
     (canonical PASSES, alt FAILS), with the signed margin;
  C  commit order (read-only git): the frozen line and XJ1's reported-chain line are older than the Ec3 number; the
     decision that placed row 21's word is older than the scorecard line that carries it; the decided draft's sha256
     equals the one the decision cites and it carries the retirement alternative;
  S  status counts: no forest gate in ARA3's gate list, none in FINAL_CLOSURE, none in the 12-08 closure sheet's table;
  M  the mutation of frozen section 2 (the number moved past the line by its margin plus 10 %) flips the word, printed.
R21_MUTATE=1 plants three wrong facts (alt number past the line, canonical number past the line, a wrong frozen line
excerpt); each must be caught, and the script exits 1. Normal mode exits 0 only with 0 FAIL.
Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, hashlib, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
MUT = os.environ.get("R21_MUTATE", "0") == "1"
OUT, NFAIL = [], [0]
def P(s=""):
    print(s, flush=True); OUT.append(s)
def chk(ok, label):
    P(("PASS " if ok else "FAIL ") + label)
    if not ok: NFAIL[0] += 1
def rd(rel): return open(os.path.join(REPO, rel), encoding="utf-8").read()

FRZ1F = "closure_2026_11_10/FRZ1_forest_redistribution_at_z/FROZEN_CRITERIA.md"   # the FOREST lane FRZ1 (11-10), not the record freeze FRZ1 (12-08)
XJ1 = "closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/"
XJ1R = "closure_2026_11_14/XJ1R_blind_caustic_junction/"
SC = "closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md"
D29 = "closure_2026_11_29/OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC.md"
D29C = "closure_2026_11_29/OWNER_DECISION_2026-11-29c_SCORECARD_WORDS_ADOPTED_FORM.md"
SWA = "closure_2026_11_29/SWA1_scorecard_words_adopted_form/DRAFT_WORDS.md"
F6 = "closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md"
TAB = "closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md"
ARA3F = "closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md"
D1203 = "closure_2026_12_03/OWNER_DECISION_2026-12-03d_ADOPT_P9_STIFFNESS.md"
STF2 = "closure_2026_12_03/STF2_stiffness_head_to_head/"
RTS1 = "closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md"
SHEET = "closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md"
FINAL = "qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md"
SS1 = "closure_2026_11_09/SS1_self_shielded_conversion/ss1_cosmo.py"

PINS = [
    # the frozen line (the forest lane FRZ1, 2026-11-10/11) and the convention that carries it to XJ1's Ec3 number
    ("line.frz1.56", FRZ1F, 56, "gate **Delta chi^2 <= 4**"),
    ("line.frz1.60", FRZ1F, 60, "**FOREST ROW HOLDS:** Delta chi^2 <= 4 in reading L. **FOREST ROW FAILS:** > 4."),
    ("data.frz1.55", FRZ1F, 55, "DESI DR1 P1D, 755 points, md5 33d7fc21bfd3d745ed71a0bbe80ca433"),
    ("stat.frz1.54", FRZ1F, 54, "ratio on the pipeline's (KG, ZG) grid is sqrt(R_cold(k / h_B, z_i))"),
    ("line.jnt2.45", "closure_2026_11_13/JNT2_crossing_speed_joint/FROZEN_CRITERIA.md", 45, "(FRZ1's gate, FZS1 halo model, Delta chi^2 <= 4)"),
    ("line.xj1.154", XJ1 + "FROZEN_CRITERIA.md", 154, "**Matter level, the record's convention:** each E case through JNT2's G1 route"),
    ("line.xj1.155", XJ1 + "FROZEN_CRITERIA.md", 155, "`forest_eval`, gate 4), with the word PASS or FAIL beside the number"),
    ("why.xj1.156", XJ1 + "FROZEN_CRITERIA.md", 156, "Reason it is not the label: since FRZ4 the record grades the forest row at flux"),
    ("a5.xj1.48", XJ1 + "AMENDMENT_A5.md", 48, "Reported: matter level and lensing G4 for Ec2 and Ec3"),
    # the statistic, in the record's pipeline
    ("stat.ss1.236", SS1, 236, "r[s_] = (p1d_at(kp_ss, PL * Rk ** 2) * Hss) / (p1d_at(kp_ref, PL) * Href)"),
    ("stat.ss1.237", SS1, 237, 'd = (r - 1.0) * FD["Pd"]; dch = float(d @ cho_solve(FD["CF"], d))'),
    ("foot.cfg556.48", "campaign_fresh_gravity/CFG556_halo_model_matter_power/cfg556_halo_model.py", 48, 'A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}'),
    # the numbers
    ("num.xj1.79", XJ1 + "RESULT.md", 79, "| Ec3 | 2.87 PASS | 6.37 FAIL |"),
    ("num.xj1.88", XJ1 + "RESULT.md", 88, "So at matter level the third caustic passes on canonical only"),
    ("num.xj1.out.can", XJ1 + "xj1_matter3_canonical.out", 5, "Delta chi^2     2.8721 (1D ratio 0.98461-1.00000) -> PASS against the gate 4"),
    ("num.xj1.out.alt", XJ1 + "xj1_matter3_alt.out", 5, "Delta chi^2     6.3684 (1D ratio 0.97717-1.00026) -> FAIL against the gate 4"),
    ("num.xj1r.34", XJ1R + "RESULT_BLIND.md", 34, "SEc3 2.872 / 6.369"),
    ("num.f6.72", F6, 72, 'At matter level, the older gate: "| Ec3 | 2.87 PASS | 6.37 FAIL |" [Q12]'),
    # the adopted form (rule 6, k = 3, XJ1's junction) and the row's placement
    ("rule6.d29.11", D29, 11, "**Rule 6 of form B is adopted, with the integer k = 3.**"),
    ("rule6.xj1.237", XJ1 + "RESULT.md", 237, "k = 1, 2 and 3 only; nothing is claimed about it at k = 4."),
    ("place.d29c.19", D29C, 19, "| 21, forest at matter level | PASSES TRIVIALLY | PASSES / FAILS |"),
    ("place.d29c.35", D29C, 35, "row 21 could be retired,"),
    ("place.d29c.36", D29C, 36, "since the record grades the forest at flux level;"),
    ("place.swa.175", SWA, 175, "- **Row 21.** Proposed PASSES / FAILS. The alternative is to retire the row, since the record grades the forest at"),
    ("place.swa.176", SWA, 176, "that would remove a pass on canonical and a fail on alt together."),
    ("place.f6.203", F6, 203, "| 21, forest at matter level (the older gate) | PASSES TRIVIALLY | PASSES / FAILS |"),
    ("sc.178.word", SC, 178, "| yes | PASSES / FAILS | yes (JNT2R, trivial to f 2) |"),
    ("sc.178.note", SC, 178, "This is the older gate, with no gas physics; the record grades the forest at flux level (row 22)."),
    ("sc.236.canon", SC, 236, "No longer trivial, and neither blind nor a hit"),
    ("sc.258.fail", SC, 258, "on alt, the forest at matter level (21, 6.37 against 4; the older gate)"),
    ("sc.179.row22", SC, 179, "| fragile | PASSES | yes for the unsplit family"),
    ("flux.xj1r.17", XJ1R + "RESULT_BLIND.md", 17, "| third caustic | CAUSTIC 3 HOLDS, BLIND, FRAGILE (lam_x0.5) | CAUSTIC 3 HOLDS, BLIND, FRAGILE (lam_x0.5) |"),
    # status after the placement
    ("tab.79", TAB, 79, "Rows of the record outside G0-G15 that read FAILS for form B (the name does not require them; listed because the record carries them)"),
    ("tab.85", TAB, 85, "| R21 | Lyman-alpha forest at matter level, the older gate (row 21) | alt | FAILS | 6.37 on the older gate |"),
    ("tab.85.change", TAB, 85, "the flux-level forest row is a separate, newer gate"),
    ("p9.d1203.38", D1203, 38, "KiDS S8 and the rows that already failed (alt matter-level forest, scorecard rows 20, 25, 36) still fail."),
    ("p9.stf2.57", STF2 + "FROZEN_CRITERIA.md", 57, "matter level 2.87 PASS canonical / 6.37 FAIL alt"),
    ("cert.gtl1.94", "closure_2026_12_04/GTL1_gate_table_in_lean/LEDGER.md", 94, "Ec3 line, not quoted in the row's sources"),
    ("cert.gtl4.49", "closure_2026_12_04/GTL4_every_failing_row_in_lean/LEDGER.md", 49, "FRZ1C:60 FOREST ROW HOLDS iff Delta chi^2 <= 4, FAILS if > 4"),
    ("cert.gtl4.lean", "closure_2026_12_04/GTL4_every_failing_row_in_lean/GTL4.lean", 327, "theorem R21_alt : (/- fact line.frz1 -/ (4 : ℚ)) < (/- fact xj1.ec3.a -/ (637 / 10 ^ 2 : ℚ))"),
    ("cert.gtl3.53", "closure_2026_12_04/GTL3_every_passing_row_in_lean/LEDGER.md", 53, "`R21_canonical` (GTL3): 2.87 <= 4"),
    ("rts1.212", RTS1, 212, "not a gate; at matter level (the older gate) it PASSES canonical and FAILS alt"),
    ("lcg1.87", "closure_2026_12_05/LCG1_lcdm_on_the_same_gates/TABLE.md", 87, "Lyman-alpha forest at matter level on alt (row 21)"),
    ("rhoc1.81", "closure_2026_12_21/RHOC1_critical_density_regrade/RESULT.md", 81, "| R21, Lyman-α forest at matter level (the older gate) | 6.37 FAIL / 2.87 PASS |"),
]
if MUT:  # planted wrong excerpt: the frozen line moved to 5
    PINS = [(i, f, l, e.replace("Delta chi^2 <= 4 in reading L", "Delta chi^2 <= 5 in reading L") if i == "line.frz1.60" else e) for i, f, l, e in PINS]

P("R21 check (RHOC2). " + ("R21_MUTATE=1: three planted wrong facts must be caught." if MUT else "Normal mode."))
P("")
P("== P: pinned excerpts (file:line, exact substring)")
for pid, f, ln, ex in PINS:
    lines = rd(f).split("\n")
    ok = ln - 1 < len(lines) and ex in lines[ln - 1]
    chk(ok, f"{pid}: {f}:{ln}")

P("")
P("== N: the deciding number, three ways (record, blind build, this lane's re-run)")
GATE = 4.0
VAL = {}
for foot in ("canonical", "alt"):
    rec = json.load(open(os.path.join(REPO, XJ1, f"xj1_matter3_{foot}.json")))["cases"]["Ec3"]["dchi2"]
    ka = [l for l in rd(XJ1R + f"xj1r_grade_{foot}.out").split("\n") if "known answer (c0) SEc3:" in l][0]
    kad = json.loads(ka[ka.index("{"):])
    blind, blind_chain = kad["mine"], kad["chain"]          # XJ1R's own implementation, and the record's chain run by XJ1R
    mine_path = os.path.join(HERE, f"r21_rerun_{foot}.json")
    mine = json.load(open(mine_path))["cases"]["Ec3"]["dchi2"] if os.path.exists(mine_path) else float("nan")
    anchor = json.load(open(mine_path))["cases"]["J3"] if os.path.exists(mine_path) else {}
    P(f"[{foot}] record (XJ1) {rec:.5f}; blind build (XJ1R's own code) {blind:.5f} (record chain in XJ1R {blind_chain:.5f}); re-run here {mine:.5f}; "
      f"J3 anchor re-run {anchor.get('dchi2', float('nan')):.4f} vs JNT2's stored {anchor.get('record_value', float('nan'))}")
    chk(abs(blind / rec - 1) <= 1e-4, f"[{foot}] blind build equals the record to 1e-4")
    chk(abs(mine / rec - 1) <= 1e-4, f"[{foot}] re-run equals the record to 1e-4")
    chk(bool(anchor) and abs(anchor["rel"]) <= 0.01, f"[{foot}] re-run's anchor (FZS1's junction at f 3) within 1 % of JNT2's stored value")
    VAL[foot] = rec

P("")
P("== G: word against the frozen line (Delta chi^2 <= 4 holds; > 4 fails), with the signed margin (positive = pass side)")
RECWORD = {"canonical": "PASS", "alt": "FAIL"}
PLANT = {}
if MUT:  # planted numbers: each moved past the line by its margin plus 10 %
    for foot in VAL:
        m = GATE - VAL[foot]
        PLANT[foot] = VAL[foot] + 1.1 * m
for foot in ("canonical", "alt"):
    v = PLANT.get(foot, VAL[foot])
    word = "PASS" if v <= GATE else "FAIL"
    P(f"[{foot}] Delta chi^2 {v:.4f} against 4 -> {word}; margin {GATE - v:+.4f} ({v / GATE:.3f} of the line); record word {RECWORD[foot]}"
      + ("  [PLANTED]" if foot in PLANT else ""))
    chk(word == RECWORD[foot], f"[{foot}] word from the number equals the record's word")

P("")
P("== M: frozen section 2 mutation (number moved past the line by margin + 10 %), printed in both modes")
for foot in ("canonical", "alt"):
    v = VAL[foot]; m = GATE - v; vm = v + 1.1 * m
    w0 = "PASS" if v <= GATE else "FAIL"; w1 = "PASS" if vm <= GATE else "FAIL"
    P(f"[{foot}] {v:.4f} ({w0}) -> mutated {vm:.4f} ({w1})")
    chk(w0 != w1, f"[{foot}] the mutation flips the word")

P("")
P("== C: commit order (read-only git log / blame; author dates)")
def first_commit(rel):
    o = subprocess.run(["git", "-C", REPO, "log", "--format=%h %ct %ad", "--date=iso", "--", rel], capture_output=True, text=True).stdout.strip().split("\n")
    h, t, *d = o[-1].split(" "); return h, int(t), " ".join(d)
def commit_of_line(rel, ln):
    o = subprocess.run(["git", "-C", REPO, "blame", "-L", f"{ln},{ln}", "--porcelain", "--", rel], capture_output=True, text=True).stdout.split("\n")
    h = o[0].split()[0][:10]; t = int([l for l in o if l.startswith("author-time ")][0].split()[1])
    d = subprocess.run(["git", "-C", REPO, "log", "-1", "--format=%ad", "--date=iso", h], capture_output=True, text=True).stdout.strip()
    return h, t, d
c_line = first_commit(FRZ1F); c_xj1c = first_commit(XJ1 + "FROZEN_CRITERIA.md"); c_a5 = first_commit(XJ1 + "AMENDMENT_A5.md")
c_num = first_commit(XJ1 + "xj1_matter3_alt.out"); c_d29 = first_commit(D29); c_d29c = first_commit(D29C); c_sc = commit_of_line(SC, 178)
c_tab = first_commit(TAB); c_ara3 = first_commit(ARA3F); c_1203 = first_commit(D1203); c_rts = commit_of_line(RTS1, 212); c_g4 = first_commit("closure_2026_12_04/GTL4_every_failing_row_in_lean/GTL4.lean")
for nm, c in (("FRZ1 forest criteria (the line)", c_line), ("XJ1 criteria (section 7, gate 4)", c_xj1c), ("XJ1 A5 (Ec3 added)", c_a5),
              ("XJ1 Ec3 matter-level number", c_num), ("rule 6, k = 3 (decision)", c_d29), ("row 21 placement (decision 11-29c)", c_d29c),
              ("scorecard line 178", c_sc), ("ARA3 gate list", c_ara3), ("ARA3 TABLE (R21 off the list)", c_tab),
              ("P9 decision 12-03d", c_1203), ("GTL4 Lean (R21_alt)", c_g4), ("RTS1 line 212", c_rts)):
    P(f"  {nm}: {c[0]} {c[2]}")
chk(c_line[1] < c_num[1], "the frozen line (FRZ1 forest criteria) is older than the Ec3 number")
chk(c_xj1c[1] < c_a5[1] < c_num[1], "XJ1's criteria (gate 4 for the reported chain) < A5 (Ec3 added) < the Ec3 number")
chk(c_num[1] < c_d29[1] < c_d29c[1] <= c_sc[1], "Ec3 number < rule 6 adopted (k = 3) < row 21 placement decision <= scorecard line 178")
chk(c_d29c[1] < c_ara3[1] < c_tab[1] < c_1203[1] < c_g4[1] < c_rts[1], "placement < ARA3 gate list < ARA3 TABLE < P9 decision < GTL4 < RTS1:212")
blob = subprocess.run(["git", "-C", REPO, "show", f"e10f40272b:{SWA}"], capture_output=True).stdout
sha = hashlib.sha256(blob).hexdigest()
P(f"  decided draft (e10f40272b) sha256 {sha}")
chk(sha == "95bf4da83d2e5f3c4e63cbd91000c8980bca7ef8491427e47c873cd5a37e0495" and "95bf4da83d2e5f3c4e63cbd91000c8980bca7ef8491427e47c873cd5a37e0495" in rd(D29C),
    "the decided draft's sha256 equals the hash the decision cites")
chk(b"The alternative is to retire the row, since the record grades the forest at" in blob, "the decided draft offers retiring row 21")

P("")
P("== S: status (counts in the record's later closure files)")
n_ara3 = rd(ARA3F).lower().count("forest"); n_final = rd(FINAL).lower().count("forest")
sheet = rd(SHEET).split("\n"); sheet_forest = [i + 1 for i, l in enumerate(sheet) if "forest" in l.lower()]
P(f"  'forest' in ARA3's gate list: {n_ara3}; in FINAL_CLOSURE_2026_12_12: {n_final}; lines of the 12-08 closure sheet: {sheet_forest} (PA21's alternative completion only)")
chk(n_ara3 == 0, "ARA3's frozen gate list has no forest gate")
chk(n_final == 0, "FINAL_CLOSURE_2026_12_12 does not mention the forest")
chk(sheet_forest == [80, 94], "the 12-08 closure sheet mentions the forest only for PA21 (section 4), not in its seventeen rows")

P("")
P("== Reported, not a check: where the line sits between the footings (log-log interpolation of the two computed points)")
a0c, a0a = 9.3603e-11, 1.1312e-10
n = math.log(VAL["alt"] / VAL["canonical"]) / math.log(a0a / a0c)
a0x = a0c * (GATE / VAL["canonical"]) ** (1 / n)
P(f"  D ~ a0^{n:.2f}; D = 4 at a0 ~ {a0x:.4e} m/s^2 (interpolated, not computed; no footing on record sits there); alt is {a0a / a0x:.3f}x it")
P(f"  harness alt a0 1.1312e-10 vs RHOC1's critical-density value 1.131203541e-10: rel {1.131203541e-10 / 1.1312e-10 - 1:.1e}; "
  f"shifts D by about {n * (1.131203541e-10 / 1.1312e-10 - 1) * VAL['alt']:.1e}")

P("")
P(f"{NFAIL[0]} FAIL")
P("Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
open(os.path.join(HERE, "r21_check_MUTATE.out" if MUT else "r21_check.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if NFAIL[0] else 0)
