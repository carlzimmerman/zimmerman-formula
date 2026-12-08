#!/usr/bin/env python3
"""PA21: writes PA21.lean and PA21_MUTATE.lean from pa21_stage2.json (the graded run under departure D1).
Usage: python3 -I -B pa21_make_lean.py
Naturals only (values x 1e6, chi^2 x 1e3), rounded against each claim. The mutant flips one claim and must not check."""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, "pa21_stage2.json")))
assert J["departure"] == "D1" and J["dry"] is False
L = J["lean_ints"]; LN = L["lines"]; FOOTS = ("canonical", "alt")
BANNER = J["banner"]
def lst(v): return "[" + ", ".join(str(int(x)) for x in v) + "]"
def bins(d, side): return [d[f"bin{i}_z{z}"][side] for z in (3, 2) for i in range(6)]
def body(mut):
    o = [f"-- {BANNER}",
         "-- PA21: the lane's words under departure D1 from its integer tables (written by pa21_make_lean.py from pa21_stage2.json).",
         "-- The frozen word is NOT EVALUABLE (stage 1 as frozen NOT READY: K3, K5); everything below is the reading under D1.",
         "-- T^2 x 1e6 and Delta chi^2 x 1e3, rounded against each claim. kappa = 1/2 and 5.41 FITTED. Adopts nothing; changes no gate word.",
         f"-- grader A's FAIL line: any bin below 0.5 (x 1e6 = {LN['bin_low']}) or T^2(k5) below 0.9 ({LN['k5_low']}); grader B's line: Delta chi^2 <= 4 (x 1e3 = {LN['dchi2']})"]
    for f in FOOTS:
        d = L[f]; s = d["start_row"]
        o += [f"-- [{f}] grader A at PA20's share, central case: the twelve bins (z = 3 then z = 2) and T^2(k5) at z = 3, 2, rounded up",
              f"def binsUp_{f} : List Nat := {lst(bins(d, 'up'))}",
              f"def k5Up_{f} : List Nat := {lst([d['k5_z3']['up'], d['k5_z2']['up']])}",
              f"theorem twelve_bins_{f} : binsUp_{f}.length = 12 := by decide",
              (f"theorem every_bin_below_half_{f} : binsUp_{f}.all (fun x => decide (x < {LN['bin_low']})) = true := by decide" if not (mut and f == "canonical") else
               f"theorem every_bin_below_half_{f} : binsUp_{f}.all (fun x => decide ({LN['bin_low']} < x)) = true := by decide"),
              f"theorem k5_below_line_{f} : k5Up_{f}.all (fun x => decide (x < {LN['k5_low']})) = true := by decide",
              f"-- [{f}] D1's start row (cold fluid at rest at the start, mix and reference alike), central case, rounded up",
              f"def startBinsUp_{f} : List Nat := {lst(bins(s, 'up'))}",
              f"theorem start_row_every_bin_below_half_{f} : startBinsUp_{f}.all (fun x => decide (x < {LN['bin_low']})) = true := by decide",
              f"-- [{f}] grader A's word codes (FAIL 0, UNDECIDED 1, PASS 2) for central, x_max, x0 = 0.1, SMOOTH: frozen start then w_c = 0",
              f"def codesFrozenStart_{f} : List Nat := {lst([s['word_codes'][k]['frozen_start'] for k in ('central', 'x_max', 'x0_0.1', 'SMOOTH')])}",
              f"def codesAtRest_{f} : List Nat := {lst([s['word_codes'][k]['w_c0'] for k in ('central', 'x_max', 'x0_0.1', 'SMOOTH')])}",
              f"theorem word_not_moved_by_the_start_{f} : codesFrozenStart_{f} = codesAtRest_{f} ∧ codesFrozenStart_{f}.all (fun x => decide (x = 0)) = true := by decide",
              f"-- [{f}] grader B: Delta chi^2 x 1e3 as read (B1) and after the record's refit (B2), rounded down",
              f"def graderB_{f} : List Nat := {lst([d['B1']['dn'], d['B2']['dn']])}",
              f"theorem grader_B_over_line_{f} : graderB_{f}.all (fun x => decide ({LN['dchi2']} < x)) = true := by decide"]
        D = J["per_foot"][f]; sh = int(math.floor(D["share"] * 1e9))
        fp = int(math.ceil(D["I1"]["bisect_A_PASS"]["f_hi"] * 1e9)); fn = int(math.ceil(D["I1"]["bisect_A_notFAIL"]["f_hi"] * 1e9))
        o += [f"-- [{f}] information row I1: PA20's share (x 1e9, rounded down) against the largest share grader A passes and the largest it does not fail (x 1e9, rounded up)",
              f"def share_{f} : Nat := {sh}",
              f"def largestPass_{f} : Nat := {fp}",
              f"def largestNotFail_{f} : Nat := {fn}",
              f"theorem share_over_1000_times_largest_pass_{f} : decide (1000 * largestPass_{f} < share_{f}) = true := by decide",
              f"theorem share_over_40_times_largest_not_fail_{f} : decide (40 * largestNotFail_{f} < share_{f}) = true := by decide"]
    return "\n".join(o) + "\n"
open(os.path.join(HERE, "PA21.lean"), "w").write(body(False))
open(os.path.join(HERE, "PA21_MUTATE.lean"), "w").write(body(True))
print("wrote PA21.lean and PA21_MUTATE.lean (mutant: the canonical 'every bin below 0.5' claim flipped)")
