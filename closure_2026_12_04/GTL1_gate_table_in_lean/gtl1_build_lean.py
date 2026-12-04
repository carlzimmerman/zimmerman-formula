#!/usr/bin/env python3
"""GTL1: write GateTable.lean and GateTable_MUTATE.lean from gtl1_facts.json.

Every literal from a source is written as an exact rational in Q and tagged /- fact <id> -/; every gate word is tagged
/- word <row>.<footing> -/. A twin carries its planted number tagged /- planted <id> -/ (or /- planted word -/).
The theorem list below (THEOREMS) is the whole certificate; the twin of each is in TWINS.

    python3 gtl1_build_lean.py
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json
import os
import re
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
FACTS = json.load(open(os.path.join(HERE, "gtl1_facts.json")))
VAL = {f["id"]: f["value"] for f in FACTS["facts"]}
WORD = {}
for w in FACTS["table_words"]:
    if w["footing"] == "both":
        WORD[(w["row"], "canonical")] = w["word"]
        WORD[(w["row"], "alt")] = w["word"]
    else:
        WORD[(w["row"], w["footing"])] = w["word"]
LEANWORD = {"PASSES": "Word.passes", "FAILS": "Word.fails", "NOT DECIDED": "Word.notDecided"}


def qlit(val):
    """Exact rational literal in Q from a decimal string, 10-power kept visible."""
    d = Decimal(val)
    sign, digits, exp = d.as_tuple()
    n = int("".join(map(str, digits))) if digits else 0
    s = "-" if sign else ""
    if exp >= 0:
        return "(%s%d : ℚ)" % (s, n * 10 ** exp)
    return "(%s%d / 10 ^ %d : ℚ)" % (s, n, -exp)


def render(tpl, planted=None):
    planted = planted or {}

    def sub(m):
        fid = m.group(1)
        if fid in planted:
            return "(/- planted %s -/ %s)" % (fid, qlit(planted[fid]))
        return "(/- fact %s -/ %s)" % (fid, qlit(VAL[fid]))
    return re.sub(r"\{([a-zA-Z0-9_.]+)\}", sub, tpl)


def wlit(row, foot, planted=None):
    if planted and (row, foot) in planted:
        return "(/- planted word -/ %s)" % LEANWORD[planted[(row, foot)]]
    return "(/- word %s.%s -/ %s)" % (row, foot, LEANWORD[WORD[(row, foot)]])


# (theorem name, row, footing, statement template, twin planted values, one-line meaning)
THEOREMS = [
    ("G1_canonical", "G1", "canonical",
     "{g1.c.q2max} ≤ {line.g1.park} ∧ {g1.c.rich} ≤ {line.g1.park} ∧ {g1.c.routeF} ≤ {line.g1.park} ∧ {g1.cassini_ms} < 1",
     {"g1.c.q2max": "1.04e-26"}, "max Q2 at 24 pc and both routes of the second calculation sit at or below Park's line; moving-Sun Cassini below its line"),
    ("G1_alt", "G1", "alt",
     "{g1.a.q2max} ≤ {line.g1.park} ∧ {g1.a.rich} ≤ {line.g1.park} ∧ {g1.a.routeF} ≤ {line.g1.park} ∧ {g1.cassini_ms} < 1",
     {"g1.a.rich": "6e-27"}, "the same on alt"),
    ("G2_canonical", "G2", "canonical",
     "¬ ({line.g2.c.lo} ≤ 1 + {g2.gv_minus_1} ∧ 1 + {g2.gv_minus_1} ≤ {line.g2.c.hi})",
     {"g2.gv_minus_1": "0.17"}, "gamma_v = 1 + 8.1e-6 is outside Arm A's canonical band (FAILS)"),
    ("G2_alt", "G2", "alt",
     "¬ ({line.g2.a.lo} ≤ 1 + {g2.gv_minus_1} ∧ 1 + {g2.gv_minus_1} ≤ {line.g2.a.hi})",
     {"g2.gv_minus_1": "0.2"}, "gamma_v = 1 + 8.1e-6 is outside Arm A's alt band (FAILS)"),
    ("G3_canonical", "G3", "canonical",
     "{g3.c.gamma} < {line.s1.gamma} ∧ {g3.c.beta} < {line.s1.beta} ∧ {g3.mars} < 1 ∧ {g3.saturn} < 1 ∧ {g3.mars_ms} < 1 ∧ "
     "{g3.mars} * ({g3.lstar_ref} / {line.g6.c.floor}) ^ 2 < 1",
     {"g3.c.gamma": "4.6e-5"}, "S1 gamma and beta below their lines; S2 Mars, Saturn and moving-Sun Mars below their bounds; Mars rescaled by L*^-2 to the canonical floor still below"),
    ("G3_alt", "G3", "alt",
     "{g3.a.gamma} < {line.s1.gamma} ∧ {g3.a.beta} < {line.s1.beta} ∧ {g3.mars} < 1 ∧ {g3.saturn} < 1 ∧ {g3.mars_ms} < 1 ∧ "
     "{g3.mars} * ({g3.lstar_ref} / {line.g6.a.floor}) ^ 2 < 1",
     {"g3.a.beta": "2e-4"}, "the same on alt, rescaled to the alt floor"),
    ("G4_canonical", "G4", "canonical",
     "{line.g4.lo} ≤ -{g4.c.dv} ∧ {g4.c.dv} ≤ {line.g4.hi}",
     {"g4.c.dv": "1e-15"}, "|dv/c| <= 5.1e-32 lies inside the GW170817 window"),
    ("G4_alt", "G4", "alt",
     "{line.g4.lo} ≤ -{g4.a.dv} ∧ {g4.a.dv} ≤ {line.g4.hi}",
     {"g4.a.dv": "4e-15"}, "|dv/c| <= 6.2e-32 lies inside the GW170817 window"),
    ("G6_canonical", "G6", "canonical", "{line.g6.c.floor} ≤ {g6.c.lstar}",
     {"g6.c.lstar": "21.6"}, "the adopted L* 21.7 pc is at or above D10's canonical floor 21.68 pc"),
    ("G6_alt", "G6", "alt", "{line.g6.a.floor} ≤ {g6.a.lstar}",
     {"g6.a.lstar": "22.8"}, "the adopted L* 22.9 pc is at or above D10's alt floor 22.85 pc"),
    ("G9_canonical", "G9", "canonical",
     "{g9.resid} < {line.g9.alpha2} ∧ {g9.tilt} < {line.g9.alpha2} ∧ {g9.tilt_ratio} < 1",
     {"g9.resid": "3.6e-7"}, "alpha2 clause: residual and leaf-tilt alpha2-equivalent below |alpha2| < 2.4e-7"),
    ("G9_alt", "G9", "alt",
     "{g9.resid} < {line.g9.alpha2} ∧ {g9.tilt} < {line.g9.alpha2} ∧ {g9.tilt_ratio} < 1",
     {"g9.tilt": "4.1e-7"}, "the same numbers on alt (the source gives one value for both footings)"),
    ("G10a_canonical", "G10a", "canonical", "{g10a.c.rms} ≤ {line.g10a}",
     {"g10a.c.rms": "0.0700"}, "SPARC rms 0.0563 at or below the 0.0660 line"),
    ("G10a_alt", "G10a", "alt", "{g10a.a.rms} ≤ {line.g10a}",
     {"g10a.a.rms": "0.0670"}, "SPARC rms 0.0558 at or below the 0.0660 line"),
    ("G10b_canonical", "G10b", "canonical", "{line.g10b} < {g10b.c.tilt}",
     {"g10b.c.tilt": "0.140"}, "FG1 tilt +0.170 above the 0.15 line (FAILS)"),
    ("G10b_alt", "G10b", "alt", "{g10b.a.tilt} ≤ {line.g10b}",
     {"g10b.a.tilt": "0.160"}, "FG1 tilt +0.090 at or below the 0.15 line (PASSES)"),
    ("G10d_canonical", "G10d", "canonical", "{line.g10d} < {g10d.c}",
     {"g10d.c": "0.140"}, "X-ray ellipticals +0.210 dex above the 0.15 line (FAILS)"),
    ("G10d_alt", "G10d", "alt", "{line.g10d} < {g10d.a}",
     {"g10d.a": "0.149"}, "X-ray ellipticals +0.189 dex above the 0.15 line (FAILS)"),
    ("G11a_canonical_outer_group", "G11a", "canonical", "{line.g11a.group} < |{g11a.c.g13_sig}|",
     {"g11a.c.g13_sig": "-1.9"}, "second failing clause: 1.3-2.7 Mpc group at -8.6 sigma, beyond 2 sigma (the 0.5-1.1 Mpc clause is FBL1's)"),
    ("G11a_alt_outer_group", "G11a", "alt", "{line.g11a.group} < |{g11a.a.g13_sig}|",
     {"g11a.a.g13_sig": "1.5"}, "the same on alt"),
    ("G11a_canonical_beside_HFG1", "G11a", "canonical", "{hfg1.c.p} < {line.g11a.p}",
     {"hfg1.c.p": "0.02"}, "beside the row (HFG1 host-free, own errors): chi^2 p 0.0013 below 0.01"),
    ("G11a_alt_beside_HFG1", "G11a", "alt", "{hfg1.a.p} < {line.g11a.p}",
     {"hfg1.a.p": "0.011"}, "beside the row (HFG1 host-free, own errors): chi^2 p 0.0027 below 0.01 (HFG1 marks alt FRAGILE)"),
    ("G11c_canonical", "G11c", "canonical",
     "|{g11c.c.A} - 1| ≤ {line.g11c} * {g11c.c.sA} ∧ |{g11c.c.D2} - 1| ≤ {line.g11c} * {g11c.c.sD2}",
     {"g11c.c.A": "1.5"}, "A within 2 sigma_tot of 1 on D1 and D2"),
    ("G11c_alt", "G11c", "alt",
     "|{g11c.a.A} - 1| ≤ {line.g11c} * {g11c.a.sA} ∧ |{g11c.a.D2} - 1| ≤ {line.g11c} * {g11c.a.sD2}",
     {"g11c.a.D2": "0.4"}, "the same on alt"),
    ("G13a_canonical", "G13a", "canonical",
     "{line.g13a} < {g13a.c.f1h1} ∧ {line.g13a} < {g13a.c.f1h2} ∧ {line.g13a} < {g13a.c.f2h1} ∧ {line.g13a} < {g13a.c.f2h2} ∧ {line.g13a} < {g13a.base}",
     {"g13a.c.f2h2": "1.9"}, "G-OUT-M3 |Z| above 2 in all four OTA1 cells and in ZN4's base (FAILS)"),
    ("G13a_alt", "G13a", "alt",
     "{line.g13a} < {g13a.a.f1h1} ∧ {line.g13a} < {g13a.a.f1h2} ∧ {line.g13a} < {g13a.a.f2h1} ∧ {line.g13a} < {g13a.a.f2h2} ∧ {line.g13a} < {g13a.base}",
     {"g13a.a.f2h2": "1.95"}, "the same on alt"),
]

# gate aggregation under TABLE.md's reading rule (line 25-27): FAILS if any sub-row FAILS, else NOT DECIDED if any is
# not decided, else PASSES.
AGG = {"G0": ["G0a", "G0b"], "G8": ["G8a", "G8b", "G8c"], "G10": ["G10a", "G10b", "G10c", "G10d"],
       "G11": ["G11a", "G11b", "G11c"], "G13": ["G13a", "G13b", "G13c", "G13d"]}
GATES = ["G%d" % i for i in range(16)]
# PASSES gates carrying a certificate here or by citation (G12: DR4RES1 + G12_*_rule here)
CERT_PASSES = {"G1": True, "G3": True, "G4": True, "G5": False, "G6": True, "G7": False, "G9": True, "G12": True,
               "G14": False}
FOOTS = ["canonical", "alt"]

HEADER = """/-
GTL1 (closure_2026_12_04/GTL1_gate_table_in_lean): form B's gate table G0-G15 as a Lean ledger.
Every literal from a source is an exact rational tagged /- fact <id> -/ and read from gtl1_facts.json (sources at origin
21899674e4, `git show <commit>:<path>`); every gate word is TABLE.md's, tagged /- word <row>.<footing> -/.
gtl1_audit.py checks each tag against its fact and each fact against its source line.
A theorem here certifies the step from the quoted numbers (or quoted sub-row words) to the row's word under the quoted
line. It certifies nothing about the inputs, the physics, the data or the code that produced the numbers.
Cited, not restated: FBL1.fbr1_every_stage_beyond_line_c / _a (G11a, 0.5-1.1 Mpc group) and DR4RES1's lfl1_* / mwb1_* /
wb_* theorems (G12, G15).
The registered Gaia DR4 wide-binary label is UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/
import Mathlib

namespace GTL1

/-- TABLE.md's three row words. -/
inductive Word | passes | fails | notDecided
  deriving DecidableEq, Repr

/-- TABLE.md's reading rule for a gate with sub-rows (TABLE.md lines 25-27). -/
def agg (ws : List Word) : Word :=
  if Word.fails ∈ ws then Word.fails else if Word.notDecided ∈ ws then Word.notDecided else Word.passes

/-- MWB1 row labels and the LFL1 vector label, as far as G12's rule needs them. -/
inductive MwLabel | notDiagnostic | excluded | other
  deriving DecidableEq, Repr
inductive LflLabel | level | formBPreferred | rivalPreferred
  deriving DecidableEq, Repr

/-- ARA3 FROZEN_CRITERIA.md line 50: G12 PASSES iff no MWB1 row reads EXCLUDED and LFL1 does not prefer the rival. -/
def g12 (rows : List MwLabel) (l : LflLabel) : Word :=
  if MwLabel.excluded ∈ rows ∨ l = LflLabel.rivalPreferred then Word.fails else Word.passes
"""


def arith_block(planted_mode):
    out = []
    for (name, row, foot, tpl, twin, meaning) in THEOREMS:
        if planted_mode:
            out.append("/-- TWIN of %s: planted %s. Must fail. -/" % (name, ", ".join("%s -> %s" % kv for kv in twin.items())))
            out.append("theorem TWIN_%s :\n    %s := by\n  norm_num [abs_lt, abs_le]\n" % (name, render(tpl, twin)))
        else:
            out.append("/-- %s %s (word %s): %s. -/" % (row, foot, WORD[(row, foot)], meaning))
            out.append("theorem %s :\n    %s := by\n  norm_num [abs_lt, abs_le]\n" % (name, render(tpl)))
    return out


def agg_block(planted_mode):
    out = []
    for g, subs in AGG.items():
        for foot in FOOTS:
            name = "%s_%s_word" % (g, foot)
            lst = ", ".join(wlit(s, foot) for s in subs)
            target = WORD[(g, foot)]
            if planted_mode:
                rev = "PASSES" if target != "PASSES" else "FAILS"
                out.append("/-- TWIN of %s: the gate word reversed to %s. Must fail. -/" % (name, rev))
                out.append("theorem TWIN_%s :\n    agg [%s] = (/- planted word -/ %s) := by\n  decide\n" % (name, lst, LEANWORD[rev]))
            else:
                out.append("/-- %s %s: TABLE.md's word %s follows from its sub-row words under the reading rule. -/" % (g, foot, target))
                out.append("theorem %s :\n    agg [%s] = %s := by\n  decide\n" % (name, lst, wlit(g, foot)))
    # G12's rule on the quoted labels: five MWB1 rows (vector, two slopes, V20, Vc(R0)), all NOT DIAGNOSTIC; LFL1 LEVEL
    for foot in FOOTS:
        name = "G12_%s_rule" % foot
        rows = ", ".join(["MwLabel.notDiagnostic"] * 5)
        if planted_mode:
            prow = ", ".join(["MwLabel.notDiagnostic"] * 4 + ["(/- planted word -/ MwLabel.excluded)"])
            out.append("/-- TWIN of %s: one MWB1 row planted EXCLUDED. Must fail. -/" % name)
            out.append("theorem TWIN_%s :\n    g12 [%s] LflLabel.level = %s := by\n  decide\n" % (name, prow, wlit("G12", foot)))
        else:
            out.append("/-- G12 %s: TABLE.md line 62, MWB1 'every row NOT DIAGNOSTIC', LFL1 'vector LEVEL'; the rule gives PASSES. -/" % foot)
            out.append("theorem %s :\n    g12 [%s] LflLabel.level = %s := by\n  decide\n" % (name, rows, wlit("G12", foot)))
    return out


def count_block(planted_mode):
    out = []
    for foot in FOOTS:
        lst = ",\n    ".join(wlit(g, foot) for g in GATES)
        out.append("/-- The sixteen gate words G0-G15, %s, in order (TABLE.md). -/" % foot)
        out.append("def gateWords_%s : List Word := [\n    %s]\n" % (foot, lst))
        for (w, n) in (("passes", 9), ("fails", 6), ("notDecided", 1)):
            name = "count_%s_%s" % (w, foot)
            if planted_mode:
                out.append("/-- TWIN of %s: count planted %d. Must fail. -/" % (name, n + 1))
                out.append("theorem TWIN_%s : gateWords_%s.count Word.%s = (/- planted count -/ %d) := by\n  decide\n" % (name, foot, w, n + 1))
            else:
                out.append("theorem %s : gateWords_%s.count Word.%s = %d := by\n  decide\n" % (name, foot, w, n))
        # PASSES gates with a certificate here or by citation
        pairs = ",\n    ".join("(%s, %s)" % (wlit(g, foot), "true" if CERT_PASSES.get(g, False) else "false") for g in GATES)
        out.append("/-- Each gate word with whether a certificate (here or cited) covers it; only PASSES gates are marked. -/")
        out.append("def gateCert_%s : List (Word × Bool) := [\n    %s]\n" % (foot, pairs))
        name = "count_certified_passes_%s" % foot
        n = sum(1 for v in CERT_PASSES.values() if v)
        if planted_mode:
            out.append("/-- TWIN of %s: count planted 9 (every PASSES gate certified). Must fail. -/" % name)
            out.append("theorem TWIN_%s :\n    (gateCert_%s.filter (fun p => p.1 = Word.passes ∧ p.2 = true)).length = (/- planted count -/ 9) := by\n  decide\n" % (name, foot))
        else:
            out.append("theorem %s :\n    (gateCert_%s.filter (fun p => p.1 = Word.passes ∧ p.2 = true)).length = %d := by\n  decide\n" % (name, foot, n))
    return out


def build(planted_mode):
    body = [HEADER]
    if planted_mode:
        body[0] = body[0].replace("GTL1 (closure", "GTL1 TWINS (closure").replace(
            "import Mathlib", "-- Every theorem below carries one planted error and must FAIL to compile; each is its own\n"
            "-- declaration, so Lean reports each failure separately (gtl1_twins.py maps errors to twins).\nimport Mathlib")
    body += ["-- Arithmetic rows.\n"] + arith_block(planted_mode)
    body += ["-- Gates with sub-rows, and G12's rule.\n"] + agg_block(planted_mode)
    body += ["-- Counts.\n"] + count_block(planted_mode)
    if not planted_mode:
        names = re.findall(r"^theorem (\S+)", "\n".join(body), flags=re.M)
        body.append("-- Axioms used by every theorem (expected: propext, Classical.choice, Quot.sound at most; no sorryAx).")
        body += ["#print axioms %s" % n for n in names]
        body.append("")
    body.append("end GTL1\n")
    return "\n".join(body)


def main():
    with open(os.path.join(HERE, "GateTable.lean"), "w") as f:
        f.write(build(False))
    with open(os.path.join(HERE, "GateTable_MUTATE.lean"), "w") as f:
        f.write(build(True))
    print("theorems: arithmetic %d, aggregation %d, G12 rule 2, counts %d" % (len(THEOREMS), 2 * len(AGG), 8))


if __name__ == "__main__":
    main()
