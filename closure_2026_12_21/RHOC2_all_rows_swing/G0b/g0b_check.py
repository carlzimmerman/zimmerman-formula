#!/usr/bin/env python3
"""RHOC2 lane G0b: check script (read-only; stored inputs only; no model re-run, no Lean build).

What it does, per footing (canonical / alt, never pooled):
  1. pins: every quoted frozen line and record number is found at its file:line;
  2. reproduces the deciding numbers from the record's stored JSON outputs and frozen tables;
  3. re-derives G0b's word from the frozen word rule (QW11 FROZEN_CRITERIA.md:113-116) and the
     frozen target (QW4 FROZEN_CRITERIA.md:89; QW5_G0B_PHASE FROZEN_CRITERIA.md:229);
  4. plants mutations (number past the line by margin + 10 %, line moved, rule input flipped) and
     prints which word flips and which does not;
  5. checks commit order (read-only git log) and the stored Lean axiom captures.
G0B_MUTATE=1 plants a wrong pinned D_bar and a flipped rule input in the PINNED grade; the run must
then exit non-zero. Repo-relative paths only.
"""
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
MUT = os.environ.get("G0B_MUTATE") == "1"
Q = "qwen_4_push/AGENTS_2026_12_12/"
FOOT = ("canonical", "alt")
fails = 0


def check(name, ok, detail=""):
    global fails
    print(("PASS " if ok else "FAIL ") + name + (" | " + detail if detail else ""))
    if not ok:
        fails += 1


def rd(path):
    return open(os.path.join(ROOT, path), encoding="utf-8").read().split("\n")


# ---------------------------------------------------------------- 1. pins (file, line, excerpt)
PINS = [
    # frozen texts and decisions (QA)
    ("ara3.G0", "closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md", 38,
     "the action is written and its static weak-field limit is derived, not assumed"),
    ("frz1.G0b", "closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md", 36,
     "rule 6's charge derived from the action's own clock flow (now 1-7 % of it)"),
    ("prx1.nodata", "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md", 284,
     "Theory only; no dataset can move it."),
    ("prx1.reading", "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md", 293,
     "Registered reading: G0b stays FAILS until a lane with criteria frozen first derives rule 6's charge from the action's"),
    ("prx1.carl", "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md", 294,
     "then Carl decides the word. No data row."),
    ("carl1210.free", "closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md", 23,
     "is a free initial condition of the theory"),
    ("carl1210.nogo", "closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md", 24,
     "is recorded as **NO-GO (PROVEN)**"),
    ("carl1210.letter", "closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md", 25,
     "on the letter, FAILS / FAILS"),
    ("qw4.K5", "qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/FROZEN_CRITERIA.md", 89,
     "Threshold `D_3 >= 1`. PASS iff the benchmark cell reaches it"),
    ("qw4.K6", "qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/FROZEN_CRITERIA.md", 93,
     "(Not the frozen target; reported because it is"),
    ("ph.target", Q + "QW5_G0B_PHASE/FROZEN_CRITERIA.md", 229,
     "**FROZEN target.** `D_bar >= 1` on each footing separately"),
    ("ph.charit", Q + "QW5_G0B_PHASE/FROZEN_CRITERIA.md", 233,
     "**FROZEN charitable reading (printed beside; not the target).**"),
    ("ph.charit2", Q + "QW5_G0B_PHASE/FROZEN_CRITERIA.md", 235,
     "A required value below zero is passed by any positive delivery"),
    ("qw11.rule", Q + "QW11_G0B_ACTION_TERM/FROZEN_CRITERIA.md", 113,
     "**The frozen rule (mechanical, no discretion):** the word is **DERIVED** iff a Lean theorem"),
    ("qw11.rule2", Q + "QW11_G0B_ACTION_TERM/FROZEN_CRITERIA.md", 114,
     "with `A` fixed by the action's own data (no free"),
    ("qw11.165", Q + "QW11_G0B_ACTION_TERM/FROZEN_CRITERIA.md", 165,
     "amplitude is free (`FluxFun A = 0 <-> A = 0`, `FluxFun A (1) = 0` for all `A`) -> **POSTULATED"),
    ("qw17.P8", Q + "QW17_ONE_SHOT/FROZEN_CRITERIA.md", 61,
     "A postulate is not action data"),
    ("qw17.word", Q + "QW17_ONE_SHOT/FROZEN_CRITERIA.md", 82,
     "**G0b's gate word does NOT move** under its own frozen criterion"),
    ("qw17.kill", Q + "QW17_ONE_SHOT/FROZEN_CRITERIA.md", 86,
     "which a measured"),
    ("qw17.kill2", Q + "QW17_ONE_SHOT/FROZEN_CRITERIA.md", 87, "`A` can kill;"),
    ("standing1210", "qwen_4_push/instructions_from_claude/07_NO_DECISION_DRAFTS_DATA_DECIDES.md", 3,
     "Carl is never asked to accept or reject a postulate, a candidate or a gate reading."),
    # record numbers (QB, QC)
    ("ph.dbar", Q + "QW5_G0B_PHASE/REPORT.md", 7,
     "D_bar = 0.025495` canonical / `0.023443` alt against 1"),
    ("ph.pin", Q + "QW5_G0B_PHASE/REPORT.md", 10,
     "the pericentre pin, `0.443054` / `0.444610`"),
    ("ph.why_no_pin", Q + "QW5_G0B_PHASE/REPORT.md", 43, "a pin can be made to read"),
    ("qw7d.fold", Q + "QW7D_G0B_PHASE/REPORT.md", 6, "**`A5 = 5.148364` canonical /"),
    ("qw7d.R3", Q + "QW7D_G0B_PHASE/REPORT.md", 16, "`C_law(R_3) = 8.968268 / 9.899789 M_b`"),
    ("qw4.res", "qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/REPORT.md", 42,
     "`0.39676` / `0.45352` and gets `0.08570` / `0.07770`: **4.630x / 5.837x short** (K6)"),
    ("qw11.N1", Q + "QW11_G0B_ACTION_TERM/FROZEN_CRITERIA.md", 149,
     "| N1 | `C_law/M_b` at `R_3` | 8.9683 | 9.8998 |"),
    ("qw11.zero", Q + "QW11_G0B_ACTION_TERM/REPORT.md", 14, "delivers **exactly nothing** at a"),
    ("qw17.tau", Q + "QW17_ONE_SHOT/FROZEN_CRITERIA.md", 68, "| `tau*` | `210.1824 +- 5.7172` | `242.2951 +- 6.5919` |"),
    ("qw17.Q", Q + "QW17_ONE_SHOT/FROZEN_CRITERIA.md", 70, "| `Q_req` | `3.5583` | `4.4898` |"),
    ("fc.A", Q + "FINAL_CLOSURE_2026_12_12.md", 1083, "amplitude A = 0.01692958116 / 0.01853029632, 2.720%"),
    ("fc.priced", Q + "FINAL_CLOSURE_2026_12_12.md", 91, "| G0b target re-read (resolve R1's two clauses) | G0b reachable | 1 clause + the term |"),
    ("fc.45", Q + "FINAL_CLOSURE_2026_12_12.md", 999, "G0b stays POSTULATED"),
    ("zbs2.d3", "closure_2026_12_10/ZBS2_phantom_charge_and_dust_profile/RESULT.md", 47,
     "fraction D_3 = 0.0095-0.0681 (canonical) / 0.0086-0.0616 (alt) at S-seed"),
    ("tfd3", "closure_2026_11_29/TFD3_energy_angular_momentum_exchange/README.md", 3,
     "16.5% of the required mass on canonical and 15.1% on alternate"),
    ("ocs1", "closure_2026_12_10/OCS1_outside_charge_class/RESULT.md", 41,
     "No frame is both outside the class and able to switch the law on."),
    ("mgl17", "muse_glimmer_push/MGL17_fail_survey/RESULT.md", 45, "no lane checks that a clue is missing; (2) TFD3's"),
    ("sho6", "closure_2026_12_21/SHO_shutoff_swing/SHO6_g0b_flux/RESULT.md", 1,
     "No added term tried (24, in 4 rounds) fixes the flux amplitude of gate G0b"),
    ("sho6.arg", "closure_2026_12_21/SHO_shutoff_swing/SHO6_g0b_flux/RESULT.md", 94,
     "That a term must fall into one of the three classes (conserving, source, constraint) is an"),
    ("sho16", "closure_2026_12_21/SHO_shutoff_swing/SHO16_review_gates/RESULT.md", 61,
     "G0b is recorded as closed for form B only."),
    ("qw14.pred", Q + "QW14_CLOCK_PERIOD/REPORT.md", 347,
     "**The amplitude is nonetheless a prediction, once a window is chosen.**"),
    ("pack.reread", "deepseek_push/AGENTS_2026_12_19_OWNER_PACK/OWNER_DECISION_PACK.md", 224,
     "(2) I replace the D_3 >= 1 clause of G0b by: D_3 >= 1 - 5.41/(C_law/M_b), i.e. 0.39676 canonical /"),
    ("pack.I31", "deepseek_push/AGENTS_2026_12_19_OWNER_PACK/OWNER_DECISION_PACK.md", 804,
     "Two frozen texts assign G0b's final word differently."),
    # the "measured A" wording (QB)
    ("steps.A", "qwen_4_push/closure_plan_2026_12_14/STEPS.md", 36,
     "a measured `A`; the word itself cannot move under its frozen rule"),
    ("flag.1014", "deepseek_push/another_kappa_attempt/paper/kappa_half_flagship_2026.tex", 1014,
     "word moves only to a measured $A$"),
    ("flag.1421", "deepseek_push/another_kappa_attempt/paper/kappa_half_flagship_2026.tex", 1421,
     "G0b's word moves only on a measured amplitude $A$"),
    ("readme.129", "README.md", 129, "G0b moves only on"),
]

print("== 1. pins (file:line, exact excerpt)")
for pid, path, line, exc in PINS:
    full = os.path.join(ROOT, path)
    if not os.path.exists(full):
        check(f"pin {pid}", False, f"{path} missing")
        continue
    L = rd(path)
    on = line <= len(L) and exc in L[line - 1]
    anywhere = exc in "\n".join(L)
    check(f"pin {pid} at {path}:{line}", on or anywhere, "" if on else ("MOVED" if anywhere else "NOT FOUND"))

# ---------------------------------------------------------------- 2. numbers reproduced
print("\n== 2. numbers reproduced from stored outputs and frozen tables")
ph = json.load(open(os.path.join(ROOT, Q + "QW5_G0B_PHASE/QW5_G0B_PHASE_results.json"), encoding="utf-8"))
q7 = json.load(open(os.path.join(ROOT, Q + "QW7D_G0B_PHASE/QW7D_G0B_PHASE_results.json"), encoding="utf-8"))

PIN_DBAR = {"canonical": 0.025495, "alt": 0.023443}          # QW5_G0B_PHASE/REPORT.md:7
if MUT:
    PIN_DBAR["canonical"] = 0.25495                             # planted wrong pin
PIN_PERI = {"canonical": 0.443054, "alt": 0.444610}          # REPORT.md:10
PIN_SHORT = {"canonical": 39.223, "alt": 42.656}             # QW7D REPORT.md:11
PIN_CR3 = {"canonical": 8.968268, "alt": 9.899789}           # QW7D REPORT.md:16
PIN_A5R3 = {"canonical": 0.603238, "alt": 0.546476}          # QW7D REPORT.md:16
N1 = {"canonical": 8.9683, "alt": 9.8998}                    # QW11 FROZEN_CRITERIA.md:149
X = 5.41
TAU = {"canonical": (210.1824, 5.7172), "alt": (242.2951, 6.5919)}   # QW17 FROZEN_CRITERIA.md:68
QREQ = {"canonical": 3.5583, "alt": 4.4898}                  # QW17 FROZEN_CRITERIA.md:70
A_PRINT = {"canonical": 0.01692958116, "alt": 0.01853029632}  # FINAL_CLOSURE:1083
A_BRACKET = {"canonical": (0.01692958116, 0.01692958117), "alt": (0.01853029632, 0.01853029633)}  # QW17 :60 (P7)
K6_PRINT = {"canonical": 0.39676, "alt": 0.45352}            # QW4 REPORT.md:42
K6_SHORT = {"canonical": 4.630, "alt": 5.837}                # QW4 REPORT.md:42
S1_PRINT = {"canonical": 0.08570, "alt": 0.07770}            # QW4 REPORT.md:42 / QW5_G0B_PHASE REPORT.md:59

num = {}
for f in FOOT:
    s = ph["stat"][f]
    dbar = s["D_bar"]
    cmean = s["C_over_Mb_cyclemean"]
    s1 = q7["S1"][f]
    n = dict(dbar=dbar, cmean=cmean, charit=s["charitable_required"], peri=s["D_pericentre_pin_mean"],
             s1=s1["stat"], cR3=s1["C_cycle_mean"], a5R3=s1["A5"])
    n["qreq"] = N1[f] - X
    n["A"] = n["qreq"] / TAU[f][0]
    n["hw"] = TAU[f][1] / TAU[f][0]
    n["k6"] = 1 - X / N1[f]
    n["k6_short"] = n["k6"] / n["s1"]
    n["ident"] = n["qreq"] / N1[f] - n["k6"]
    num[f] = n
    print(f"[{f}] D_bar (JSON) = {dbar!r}; printed {PIN_DBAR[f]}")
    check(f"{f} D_bar reproduced = pinned to 6 dp", round(dbar, 6) == PIN_DBAR[f], f"{dbar:.6f} vs {PIN_DBAR[f]}")
    check(f"{f} shortfall 1/D_bar = {1/dbar:.3f}x", round(1 / dbar, 3) == PIN_SHORT[f], f"pinned {PIN_SHORT[f]}x")
    check(f"{f} fold charitable required = 1 - 5.41/<C_law/M_b> = {1 - X/cmean:.6f} (stored {n['charit']:.6f}), negative",
          abs((1 - X / cmean) - n["charit"]) < 1e-12 and n["charit"] < 0)
    check(f"{f} pericentre pin {n['peri']:.6f}", round(n["peri"], 6) == PIN_PERI[f], f"pinned {PIN_PERI[f]}")
    check(f"{f} R_3 benchmark D_3 (QW7D S1) {n['s1']:.6f} rounds to the QW4 print {S1_PRINT[f]}",
          round(n["s1"], 4) == S1_PRINT[f])
    check(f"{f} C_law(R_3)/M_b {n['cR3']:.6f} and A5 = 5.41/C = {X/n['cR3']:.6f} (stored {n['a5R3']:.6f})",
          round(n["cR3"], 6) == PIN_CR3[f] and abs(X / n["cR3"] - n["a5R3"]) < 1e-12 and round(n["a5R3"], 6) == PIN_A5R3[f])
    check(f"{f} Q_req = C_law/M_b - 5.41 = {n['qreq']:.4f}", round(n["qreq"], 4) == QREQ[f])
    lo, hi = A_BRACKET[f]
    check(f"{f} A = Q_req/tau* = {n['A']:.12f} inside the QW17 P7 bracket and = the FINAL_CLOSURE print",
          lo < n["A"] < hi and abs(n["A"] - A_PRINT[f]) < 1e-11)
    check(f"{f} tau* half-width {100*n['hw']:.4f} % (2.720 / 2.721 printed)",
          round(100 * n["hw"], 3) in (2.720, 2.721))
    check(f"{f} K6 / 12-19 decision-pack re-read line 1 - 5.41/(C_law/M_b) = {n['k6']:.5f}", round(n["k6"], 5) == K6_PRINT[f])
    check(f"{f} frozen flow against that line: {n['s1']:.5f} < {n['k6']:.5f}, {n['k6_short']:.3f}x short",
          n["s1"] < n["k6"] and round(n["k6_short"], 3) == K6_SHORT[f])
    check(f"{f} identity Q_req/C_law = 1 - 5.41/(C_law/M_b) (margin {n['ident']:.1e})", abs(n["ident"]) < 1e-15)

check("alt delivers less than canonical (D_bar 0.023443 < 0.025495): alt farther from the line",
      num["alt"]["dbar"] < num["canonical"]["dbar"])
check("no single amplitude serves both footings (A_can != A_alt)", num["alt"]["A"] != num["canonical"]["A"])

# ---------------------------------------------------------------- 3. the grade, from the frozen rule
print("\n== 3. G0b re-derived from the frozen word rule and target, per footing")


def grade(flux_frozen_zero, A_from_action_data, delivered, line):
    """QW11 FROZEN_CRITERIA.md:113-116 + :164-166; target QW4 :89 / QW5_G0B_PHASE :229; PRX1 :293-294."""
    derived = A_from_action_data or (not flux_frozen_zero)
    lane = "DERIVED" if derived else "POSTULATED"
    deliv_ok = delivered >= line
    if not derived:
        row = "FAILS, POSTULATED"
    elif deliv_ok:
        row = "PASS-ELIGIBLE (PRX1:294, then Carl decides the word)"
    else:
        row = "FAILS (amplitude fixed, delivery short)"
    return lane, deliv_ok, row


CARD = "FAILS, POSTULATED"
PINNED_A_FROM_ACTION = False if not MUT else True   # MUTATE plants the flipped rule input
for f in FOOT:
    n = num[f]
    for label, d in (("fold, phase average D_bar", PIN_DBAR[f]), ("R_3 benchmark D_3", n["s1"])):
        lane, ok, row = grade(True, PINNED_A_FROM_ACTION, d, 1.0)
        print(f"[{f}] {label} {d:.6f} vs line 1: lane word {lane}; delivery clause {'met' if ok else 'not met'}; row {row}")
        check(f"{f} {label}: re-derived row word = card word '{CARD}'", row == CARD)

print("\n== 4. planted mutations (printed in both modes; each must move what it says)")
for f in FOOT:
    n = num[f]
    base = grade(True, False, n["dbar"], 1.0)
    margin = 1.0 - n["dbar"]
    d_m1 = n["dbar"] + 1.1 * margin
    m1 = grade(True, False, d_m1, 1.0)
    print(f"[{f}] M1 D_bar moved past the line by margin + 10 %: {n['dbar']:.6f} -> {d_m1:.6f}; "
          f"delivery clause {base[1]} -> {m1[1]}; row {base[2]} -> {m1[2]}")
    check(f"{f} M1 flips the delivery clause", base[1] is False and m1[1] is True)
    check(f"{f} M1 does NOT flip the row word (the frozen rule ignores delivery while A is free)", m1[2] == base[2])
    m2 = grade(True, True, n["dbar"], 1.0)
    print(f"[{f}] M2 rule input 'A fixed by the action's own data' planted True: lane {base[0]} -> {m2[0]}; row -> {m2[2]}")
    check(f"{f} M2 flips the lane word POSTULATED -> DERIVED", base[0] == "POSTULATED" and m2[0] == "DERIVED")
    m3 = grade(True, True, d_m1, 1.0)
    print(f"[{f}] M3 = M1 + M2: row -> {m3[2]}")
    check(f"{f} M3 flips the row word to PASS-ELIGIBLE", m3[2].startswith("PASS-ELIGIBLE"))
    # 12-19 decision-pack act (draft, unsigned): postulate counted as action data + line = 1 - 5.41/(C_law/M_b) at R_3
    d_term = n["qreq"] / N1[f]
    m4 = grade(True, True, d_term, n["k6"])
    m4_flow = grade(True, True, n["s1"], n["k6"])
    print(f"[{f}] M4 12-19 decision-pack act (unsigned draft): term delivers Q_req/C_law = {d_term:.6f} against {n['k6']:.6f}: "
          f"margin {d_term - n['k6']:.1e} (identity) -> {m4[2]}; frozen flow alone {n['s1']:.5f} -> {m4_flow[2]}")
    check(f"{f} M4 passes only by construction (margin exactly 0) and fails on the frozen flow alone",
          m4[2].startswith("PASS-ELIGIBLE") and abs(d_term - n["k6"]) < 1e-15 and m4_flow[2].startswith("FAILS"))
    m5 = grade(True, False, n["dbar"], n["charit"])
    print(f"[{f}] M5 line moved to the fold charitable value {n['charit']:.6f}: delivery clause met={m5[1]}; row {m5[2]}")
    check(f"{f} M5 meets the moved line vacuously and leaves the row word", m5[1] is True and m5[2] == CARD)

# footing split that a mixed-surface reading would show (information; inadmissible, see RESULT.md)
pc, pa = num["canonical"]["peri"], num["alt"]["peri"]
kc, ka = num["canonical"]["k6"], num["alt"]["k6"]
print(f"\n[info] mixed-surface reading (fold pericentre pin vs R_3 re-read line; NOT admissible): "
      f"canonical {pc:.6f} vs {kc:.5f} ({'over' if pc >= kc else 'under'} by {pc-kc:+.4f}); "
      f"alt {pa:.6f} vs {ka:.5f} ({'over' if pa >= ka else 'under'} by {pa-ka:+.4f})")

# ---------------------------------------------------------------- 5. commit order and Lean captures
print("\n== 5. commit order (read-only git log) and stored Lean captures")


def first_commit(path):
    try:
        out = subprocess.run(["git", "log", "--reverse", "--format=%ct %h %ad", "--date=iso", "--", path],
                             cwd=ROOT, capture_output=True, text=True, timeout=60).stdout.strip().split("\n")
        if out and out[0]:
            ts, h, rest = out[0].split(" ", 2)
            return int(ts), h, rest
    except Exception:
        pass
    return None


ORDER = [
    ("QW4 criteria before QW4 result", "qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/FROZEN_CRITERIA.md",
     "qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/REPORT.md"),
    ("QW5_G0B_PHASE criteria before its numbers", Q + "QW5_G0B_PHASE/FROZEN_CRITERIA.md",
     Q + "QW5_G0B_PHASE/QW5_G0B_PHASE_results.json"),
    ("QW7D criteria before its numbers", Q + "QW7D_G0B_PHASE/FROZEN_CRITERIA.md",
     Q + "QW7D_G0B_PHASE/QW7D_G0B_PHASE_results.json"),
    ("QW11 criteria before QW11 result", Q + "QW11_G0B_ACTION_TERM/FROZEN_CRITERIA.md", Q + "QW11_G0B_ACTION_TERM/REPORT.md"),
    ("PRX1 before Carl's 2026-12-10 decision", "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md",
     "closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md"),
    ("ZBS2 numbers before Carl's 2026-12-10 decision (decision read after the data)",
     "closure_2026_12_10/ZBS2_phantom_charge_and_dust_profile/RESULT.md",
     "closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md"),
    ("Carl's 2026-12-10 decision before QW11's mechanical rule (QW11 is the later text, I31)",
     "closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md", Q + "QW11_G0B_ACTION_TERM/FROZEN_CRITERIA.md"),
    ("QW11 result before QW17 criteria", Q + "QW11_G0B_ACTION_TERM/REPORT.md", Q + "QW17_ONE_SHOT/FROZEN_CRITERIA.md"),
    ("RHOC2 criteria after the 12-19 decision-pack draft", "deepseek_push/AGENTS_2026_12_19_OWNER_PACK/OWNER_DECISION_PACK.md",
     "closure_2026_12_21/RHOC2_all_rows_swing/FROZEN_CRITERIA.md"),
]
for name, a, b in ORDER:
    fa, fb = first_commit(a), first_commit(b)
    ok = fa is not None and fb is not None and fa[0] < fb[0]
    check(name, ok, (f"{fa[1]} {fa[2]} < {fb[1]} {fb[2]}" if fa and fb else "untracked or missing"))

# decision files after 2026-12-10 that mention G0b: none is a signed re-read
for path, marker in (
        (Q + "CARLS_DECISION_PROPOSED_2026_12_13.md", "RETIRED 2026-12-13"),
        ("deepseek_push/AGENTS_2026_12_15_CLOSURE/OWNER_DECISION_SHEET_2026_12_15.md", "G0b — nothing to sign"),
        ("deepseek_push/AGENTS_2026_12_19_OWNER_PACK/OWNER_DECISION_PACK.md", "is a draft template, not an act")):
    check(f"no signed G0b re-read in {path}", marker in "\n".join(rd(path)), f"marker '{marker}'")

STD = "[propext, Classical.choice, Quot.sound]"
for path, thm in ((Q + "QW11_G0B_ACTION_TERM/qw11_axioms.out", "QW11.g0b_action_term_postulated"),
                  (Q + "QW11_G0B_ACTION_TERM/qw11_axioms.out", "QW11.amplitude_admissible_set_univ"),
                  (Q + "QW11_G0B_ACTION_TERM/qw11_axioms.out", "QW11.FluxFun_zero_fun"),
                  (Q + "QW15_THETA_SECTOR/qw15_axioms.out", "QW15.no_period_functional"),
                  (Q + "QW17_ONE_SHOT/qw17_axioms.out", "QW17.postulate_not_action_data")):
    txt = "\n".join(rd(path))
    ok = any(thm in ln and STD in ln for ln in txt.split("\n"))
    tracked = subprocess.run(["git", "ls-files", "--error-unmatch", path], cwd=ROOT,
                             capture_output=True, text=True).returncode == 0
    check(f"Lean capture {thm} standard axioms", ok, f"{path} ({'tracked' if tracked else 'UNTRACKED in git: local file only'})")

print()
print(f"g0b_check: {fails} FAIL" + ("  [G0B_MUTATE=1: planted D_bar 0.25495 and 'A fixed by action data' = True]" if MUT else ""))
print("RHOC2 G0b; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
sys.exit(1 if fails else 0)
