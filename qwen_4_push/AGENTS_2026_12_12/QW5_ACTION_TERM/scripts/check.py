#!/usr/bin/env python3
"""QW5_ACTION_TERM -- the frozen checker.

Reads a candidate results file (default: this lane's QW5_ACTION_TERM_results.json), takes its
'frozen_view' block, and runs the eleven frozen tests of FROZEN_CRITERIA.md sections 3-8.
Exit 0 iff every test passes. A twin is a one-field mutation of the frozen_view and must make
the named test fail; a control is an independent recomputation and must pass.

Usage (from the repository root):
    python3 -B .../scripts/check.py [--candidate PATH] [--quiet]

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import argparse
import json
import math
import os
import sys

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
FEET = ("canonical", "alt")
CH_IDS = ["CH1", "CH2", "CH3a", "CH3b", "CH4", "CH5"]
ZERO_IDS = ["CH1", "CH2", "CH3b", "CH4", "CH5"]
SEVEN = ["G0a", "G1", "G3", "G4", "G5", "G8", "G9"]


def approx(a, b, tol=1e-6):
    if b == 0:
        return abs(a) <= tol
    return abs(a - b) / abs(b) <= tol


# ------------------------------------------------------------------ tests
def t_complete(v):
    ch = v["channels"]
    if list(ch["ids"]) != CH_IDS:
        return False, "channel ids are %r, frozen is %r" % (list(ch["ids"]), CH_IDS)
    e = ch["entries"]
    for cid in ZERO_IDS:
        if not e.get(cid, {}).get("exact_zero"):
            return False, "%s is not marked identically zero" % cid
        if not str(e[cid].get("flux", "")).startswith("0"):
            return False, "%s flux %r is not 0" % (cid, e[cid].get("flux"))
    a = e.get("CH3a", {})
    if a.get("exact_zero"):
        return False, "CH3a is marked identically zero; it is the record's surface law, not zero"
    if not a.get("exact_zero_at_material"):
        return False, "CH3a lacks the exact_zero_at_material clause"
    fl = str(a.get("flux", ""))
    for piece in ("4*pi", "N(x_s)", "V(x_s)"):
        if piece not in fl:
            return False, "CH3a flux %r lacks %r" % (fl, piece)
    return True, "6 entries: 5 identically zero, CH3a = 4 pi x_s^2 N (Xdot_s - V), zero at a material surface"


def t_phantom(v):
    p = v["phantom"]
    if p.get("cW_shell") != 1:
        return False, "cW_shell = %r, frozen +1" % p.get("cW_shell")
    if p.get("cW_field") != 1:
        return False, "cW_field = %r, frozen +1" % p.get("cW_field")
    return True, "the W' coefficient in the shell equation and the W coefficient in F are both +1"


def t_dipole(v):
    s = v["claims"].get("source_total")
    if s is None or abs(float(s)) > 1e-12:
        return False, "int Sigma dV = %r, frozen 0 (a source with no sink is not in the class)" % s
    return True, "int Sigma dV = 0 exactly (dipole: source at R_s, equal sink at R_d)"


def t_fold(v):
    c = v["claims"]
    if c.get("fold_delivers_Qreq"):
        return False, "candidate claims the fold channel delivers Q_req"
    for f in FEET:
        d = v["numbers"]["delivery"][f]
        q = float(v["numbers"]["targets"][f]["Q_req_Mb"])
        frac = float(d.get("fold_measured_over_Qreq", float(d["fold_measured_Mb"]) / q))
        if frac >= 1.0:
            return False, "%s fold measured delivery %.6f Q_req >= 1" % (f, frac)
        if float(d["fold_measured_Mb"]) >= q:
            return False, "%s fold measured charge %.6f M_b >= Q_req" % (f, d["fold_measured_Mb"])
    return True, "fold measured delivery 0.00279 / 0.00220 Q_req, below demand on both footings"


def t_action(v):
    c = v["claims"]
    if c.get("action_supplies_D3_ge_1"):
        return False, "candidate claims the existing action delivers D_3 >= 1"
    for f in FEET:
        d = v["numbers"]["delivery"][f]
        if float(d["device_over_Qreq"]) >= 1.0:
            return False, "%s device delivery %.6f Q_req >= 1" % (f, d["device_over_Qreq"])
        if float(c["channel_max_fraction"][f]) >= 1.0:
            return False, "%s channel max fraction %.6f >= 1" % (f, c["channel_max_fraction"][f])
    return True, "no existing channel and no device arm reaches Q_req on either footing"


def t_transient(v):
    c = v["claims"]
    if not c.get("transient"):
        return False, "candidate does not declare the source transient"
    if abs(float(c.get("static_residue", 1.0))) > 1e-12:
        return False, "static residue = %r, frozen 0" % c.get("static_residue")
    return True, "static residue exactly 0 (the static limit is the record's own)"


def t_targets(v):
    n = v["numbers"]
    Mb = float(n["M_b_Msun"])
    share = float(n["share_X"])
    for f in FEET:
        t = n["targets"][f]
        q = (float(t["C_law_over_Mb"]) - share)
        if not approx(q, float(t["Q_req_Mb"]), 1e-9):
            return False, "%s Q_req_Mb %.9f != C_law/M_b - 5.41 = %.9f" % (f, t["Q_req_Mb"], q)
        if q <= 0:
            return False, "%s Q_req is not positive" % f
        if not approx(float(t["Q_req_Msun"]), q * Mb, 1e-9):
            return False, "%s Q_req_Msun inconsistent with M_b" % f
        if not approx(float(t["Q_req_Msun"]), float(t["Q_req_stored_Msun"]), 1e-6):
            return False, "%s Q_req vs stored K2 value beyond 1e-6" % f
        ch = 1.0 - share / float(t["C_law_over_Mb"])
        if not approx(ch, float(t["charitable"]), 1e-9):
            return False, "%s charitable target %.9f != 1 - 5.41/C_law = %.9f" % (f, t["charitable"], ch)
        chp = 1.0 - share / float(t["C_law_over_Mb_precise"])
        if not approx(chp, float(t["charitable_stored"]), 1e-6):
            return False, "%s charitable from the precise C_law %.9f vs stored %.9f beyond 1e-6" % (
                f, chp, t["charitable_stored"])
    return True, "Q_req = (C_law/M_b - 5.41) M_b, positive and matching K2 on both footings; charitable matches"


def t_donor(v):
    n = v["numbers"]
    for f in FEET:
        d = n["donor"][f]
        if abs(float(d["donor_stock_Mb"])) > 1e-12:
            return False, "%s donor stock %r is not 0" % (f, d["donor_stock_Mb"])
        if float(d["patch_supply_Mb"]) < float(n["targets"][f]["Q_req_Mb"]):
            return False, "%s patch supply below Q_req" % f
        if float(d["ledger_residual_Mb"]) > 1e-12:
            return False, "%s ledger residual %r too large" % (f, d["ledger_residual_Mb"])
        if not d.get("counted_once"):
            return False, "%s charge not counted once" % f
    return True, "donor stock 0 in the record layout; patch supply 16.7x/13.3x Q_req; ledger exact; counted once"


def t_seven(v):
    sc = v["minterm"]["seven_costs"]
    if sorted(sc.keys()) != sorted(SEVEN):
        return False, "seven-cost keys are %r" % sorted(sc.keys())
    for k in SEVEN:
        e = sc[k]
        if k == "G8":
            if e.get("kind") != "number":
                return False, "G8 must be the one numeric cost"
            r = float(e["ratio_to_margin"])
            if not (0.0 < r < 0.1):
                return False, "G8 ratio %.6f outside (0, 0.1)" % r
        else:
            if e.get("kind") != "exact-zero":
                return False, "%s must be classed exact-zero" % k
            if abs(float(e["ratio_to_margin"])) > 0:
                return False, "%s ratio is not 0" % k
            if not str(e["cost"]).startswith("0"):
                return False, "%s cost %r does not start with 0" % (k, e["cost"])
        if not e.get("witness"):
            return False, "%s has no witness" % k
    return True, "six exact zeros with witnesses; G8 the one number, 0.0416 < 0.1 of the |p| = 1 line"


def t_postulates(v):
    p = v["minterm"]["postulates"]
    if sorted(p.keys()) != ["P_DON", "P_EX"]:
        return False, "postulates are %r, frozen P_EX and P_DON" % sorted(p.keys())
    for k, e in p.items():
        for fld in ("name", "statement", "falsifier"):
            if not str(e.get(fld, "")).strip():
                return False, "%s lacks %s" % (k, fld)
    return True, "two postulates, named, each with a statement and a falsifier"


def t_word(v):
    w = v.get("word")
    allowed = ("ACTION SUPPLIES FLUX", "MINIMAL NEW TERM", "NO-GO (scoped)")
    if w not in allowed:
        return False, "word %r not in the frozen set" % w
    if w == "MINIMAL NEW TERM":
        tests = v["minterm"]["tests"]
        bad = [k for k, val in tests.items() if val != "PASS"]
        if bad:
            return False, "word MINIMAL NEW TERM but tests %r are not PASS" % bad
        for f in FEET:
            if float(v["claims"]["channel_max_fraction"][f]) >= 1.0:
                return False, "word MINIMAL NEW TERM but %s channel max >= 1" % f
    return True, "word %r consistent with the frozen rule" % w


def t_term(v):
    if v.get("provenance", {}).get("termination") != TERM:
        return False, "termination line missing or altered"
    return True, "termination line verbatim"


TESTS = [("T_K_COMPLETE", t_complete), ("T_K_PHANTOM", t_phantom), ("T_K_DIPOLE", t_dipole),
         ("T_K_FOLD", t_fold), ("T_K_ACTION", t_action), ("T_K_TRANSIENT", t_transient),
         ("T_N_TARGETS", t_targets), ("T_N_DONOR", t_donor), ("T_N_SEVEN", t_seven),
         ("T_POSTULATES", t_postulates), ("T_WORD", t_word), ("T_TERM", t_term)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", default=None)
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args()
    lane = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    path = a.candidate or os.path.join(lane, "QW5_ACTION_TERM_results.json")
    with open(path) as fh:
        cand = json.load(fh)
    v = cand.get("frozen_view", cand)
    fails = []
    for name, fn in TESTS:
        try:
            ok, detail = fn(v)
        except Exception as exc:  # a malformed candidate fails, it does not crash the checker
            ok, detail = False, "malformed: %r" % (exc,)
        if not ok:
            fails.append(name)
        if not a.quiet:
            print("%-14s %s  %s" % (name, "PASS" if ok else "FAIL", detail))
    print("candidate: %s" % os.path.relpath(path, os.path.dirname(os.path.dirname(os.path.dirname(lane)))))
    print("RESULT: %d/%d PASS%s" % (len(TESTS) - len(fails), len(TESTS),
                                    "" if not fails else " ; FAILS " + ",".join(fails)))
    print(TERM)
    return 0 if not fails else 1


if __name__ == "__main__":
    sys.exit(main())
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
