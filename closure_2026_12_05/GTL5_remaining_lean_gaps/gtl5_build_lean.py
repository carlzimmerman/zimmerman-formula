#!/usr/bin/env python3
"""GTL5: write GTL5.lean and GTL5_MUTATE.lean from gtl5_facts.json (every source literal is taken from the fact file,
so a literal cannot be typed by hand). Each certificate has a TWIN_ in the MUTATE file with one planted change.

A certificate checks the step from the quoted numbers to the word. It does not check the numbers, the physics, the
data or the code that produced them.

    python3 -I gtl5_build_lean.py
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
FACTS = {f["id"]: f for f in json.load(open(os.path.join(HERE, "gtl5_facts.json")))["facts"]}


def lit(v):
    """decimal string -> exact rational Lean literal"""
    neg = v.startswith("-")
    v = v.lstrip("-")
    if "." in v:
        a, b = v.split(".")
        n = int(a + b)
        s = "%s%d / 10 ^ %d" % ("-" if neg else "", n, len(b))
    else:
        s = "%s%d" % ("-" if neg else "", int(v))
    return "(%s : ℚ)" % s


def T(fid, planted=None):
    """a tagged literal; planted=value gives a planted literal for a twin"""
    if planted is None:
        return "(/- fact %s -/ %s)" % (fid, lit(FACTS[fid]["value"]))
    return "(/- planted %s -/ %s)" % (fid, lit(planted))


HEADER = """/-
GTL5 (closure_2026_12_05/GTL5_remaining_lean_gaps): GTL4's leftovers.
  Row 36 (NGC 147 and IC 1613, with DF2 and DF4 restated): RB2's LOW and reach lines on rb2.json's printed numbers.
  G10c, the HUD sub-claim: HIW1's frozen three-way word on hiw1.out's printed upper ends, both footings.
  G11b, scorecard row 13: RGK1's frozen run completed on alt by this lane (rgk1_one1.py resumed unchanged).
Every literal from a source is an exact rational tagged /- fact <id> -/ and taken from gtl5_facts.json (record files
at commit 16c4c51361 by `git show`; this lane's run outputs by sha256). gtl5_audit.py checks every tag.
A certificate checks the step from the quoted numbers to the word. It does not check the numbers, the physics, the
data or the code that produced them.
Untagged literals are structural: 0 and 2 as written in a quoted line, 1 (r_J / r_1/2 = 1), 1 / 10 ^ 12 (the float
tolerance of the s_i identity, a lane tolerance, not a frozen line), the counts 0 in a label rule.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/
import Mathlib

namespace GTL5
"""

FOOT = {"c": "canonical", "a": "alt"}
OBJ = {"n147": "NGC147", "ic1613": "IC1613"}
NAME = {"n147": "NGC 147", "ic1613": "IC 1613"}


def r36(twin):
    out = ["/-! ## R36 (row 36), NGC 147 and IC 1613: RB2 FROZEN_CRITERIA.md:83-84 (LOW), :89-90 (reach) -/", ""]
    tw = []
    for f in ("c", "a"):
        for o in ("n147", "ic1613"):
            p = "rb2j.%s.%s." % (f, o)
            nm = "R36_%s_%s" % (OBJ[o], FOOT[f])
            # LOW and reach
            planted = {"s.strong": "0.31"} if twin else {}
            s_str = T(p + "s.strong", planted.get("s.strong"))
            extra_rj = ""
            if FACTS[p + "rJs"]["value"] != "null":
                extra_rj = " ∧\n    1 < %s" % T(p + "rJs")
            doc = ("/-- %s %s: LOW (Delta_iso + 2 s_i < 0) and, at the strong edge, B's residual + 2 (its uncertainty) "
                   "< 0: TIDES CANNOT REACH.%s -/" % (NAME[o], FOOT[f],
                    " At the strong edge r_J / r_1/2 > 1 (printed), so tides do not act inside r_1/2 and the strong-edge "
                    "residual equals the isolated one." if extra_rj else
                    " No host (r_J null in rb2.json): the strong-edge residual is the isolated one."))
            if twin:
                doc = "/-- TWIN of %s: planted %ss.strong -> 0.31. Must fail. -/" % (nm, p)
            out += [doc, "theorem %s%s :" % ("TWIN_" if twin else "", nm),
                    "    %s + 2 * %s < 0 ∧" % (T(p + "D.iso"), T(p + "s")),
                    "    %s + 2 * %s < 0%s := by" % (T(p + "D.strong"), s_str, extra_rj),
                    "  norm_num", ""]
            tw.append(nm)
            # the s_i formula
            nm2 = "R36_%s_%s_s_formula" % (OBJ[o], FOOT[f])
            k = T(p + "k", "0.9" if twin else None)
            doc2 = ("/-- %s %s: the printed s_i is RB2's frozen formula sqrt(sd^2 + (0.15 k_i)^2) to the float "
                    "tolerance 1e-12 (on s_i^2). -/" % (NAME[o], FOOT[f]))
            if twin:
                doc2 = "/-- TWIN of %s: planted %sk -> 0.9. Must fail. -/" % (nm2, p)
            out += [doc2, "theorem %s%s :" % ("TWIN_" if twin else "", nm2),
                    "    |%s ^ 2 - (%s ^ 2 + (%s * %s) ^ 2)| ≤ 1 / 10 ^ 12 := by" % (
                        T(p + "s"), T(p + "sd.iso"), T("line.rb2.ups.code"), k),
                    "  rw [abs_le]; constructor <;> norm_num", ""]
            tw.append(nm2)
    # the row: all four objects, per footing
    for f in ("c", "a"):
        nm = "R36_row_%s" % FOOT[f]
        q = "rb2.%s." % f
        pl = "0.435" if twin else None
        doc = ("/-- Row 36 %s: all four objects (DF2, DF4 by RB2's U1 rule; NGC 147, IC 1613 by the dSph rule) are LOW "
               "and TIDES CANNOT REACH. -/" % FOOT[f])
        if twin:
            doc = "/-- TWIN of %s: planted %sdf2.e -> 0.435. Must fail. -/" % (nm, q)
        lines = []
        for o in ("df2", "df4"):
            e = T(q + o + ".e", pl if (twin and o == "df2") else None)
            lines.append("%s + 2 * %s < 0" % (T(q + o + ".E"), e))
            lines.append("%s + 2 * %s < 0" % (T(q + o + ".EB"), e))
        for o in ("n147", "ic1613"):
            p = "rb2j.%s.%s." % (f, o)
            lines.append("%s + 2 * %s < 0" % (T(p + "D.iso"), T(p + "s")))
            lines.append("%s + 2 * %s < 0" % (T(p + "D.strong"), T(p + "s.strong")))
        out += [doc, "theorem %s%s :" % ("TWIN_" if twin else "", nm)]
        out += ["    " + l + (" ∧" if i < len(lines) - 1 else " := by") for i, l in enumerate(lines)]
        out += ["  norm_num", ""]
        tw.append(nm)
    return out, tw


def hud(twin):
    out = ["/-! ## G10c, the HUD sub-claim: HIW1 FROZEN_CRITERIA.md:56-59 -/", "",
           "/-- HIW1's three words. -/",
           "inductive HW | explained | stands | noVerdict",
           "  deriving DecidableEq, Repr", "",
           "/-- HIW1 FROZEN_CRITERIA.md:56-59. LOW EXPLAINED BY CONVERSION iff on the central chain the 95 % upper end is",
           ">= line for H AND for F; LOW STANDS iff at the most favourable corner the upper end is < line for H AND for F;",
           "NO VERDICT otherwise. -/",
           "def hiwWord (line hc fc hk fk : ℚ) : HW :=",
           "  if line ≤ hc ∧ line ≤ fc then HW.explained",
           "  else if hk < line ∧ fk < line then HW.stands else HW.noVerdict", ""]
    tw = []
    for f in ("c", "a"):
        nm = "G10c_HUD_word_%s" % FOOT[f]
        p = "hiw1.%s." % f
        doc = ("/-- G10c %s, the HUDs: on hiw1.out's printed upper ends HIW1's frozen word is NO VERDICT (the central "
               "HUD end is below -0.10, so not EXPLAINED; FRIDA's corner end is at or above -0.10, so not STANDS)."
               "%s -/" % (FOOT[f], " HIW1's criteria make alt reported (FROZEN_CRITERIA.md:13)." if f == "a" else ""))
        fk = T(p + "corner.f.hi", "-0.138" if twin else None)
        if twin:
            doc = "/-- TWIN of %s: planted %scorner.f.hi -> -0.138 (then LOW STANDS). Must fail. -/" % (nm, p)
        out += [doc, "theorem %s%s :" % ("TWIN_" if twin else "", nm),
                "    hiwWord %s %s %s" % (T("line.hiw1.explained"), T(p + "central.h.hi"), T(p + "central.f.hi")),
                "      %s %s = HW.noVerdict := by" % (T(p + "corner.h.hi"), fk),
                "  unfold hiwWord; norm_num", ""]
        tw.append(nm)
    nm = "G10c_HUD_table_number"
    doc = ("/-- TABLE.md's HUD number -0.65 (canonical) is HIW1's central HUD median -0.647 to two decimals (the same "
           "number CDT1 prints); the alt counterpart in the record is -0.686 (hiw1.out and cdt1.out agree). No frozen "
           "line maps these medians to FAIL. -/")
    c = T("hiw1.c.central.h.med", "-0.657" if twin else None)
    if twin:
        doc = "/-- TWIN of %s: planted hiw1.c.central.h.med -> -0.657. Must fail. -/" % nm
    out += [doc, "theorem %s%s :" % ("TWIN_" if twin else "", nm),
            "    |%s - %s| ≤ 5 / 10 ^ 3 ∧" % (c, T("tab.hud")),
            "    %s = %s ∧" % (T("cdt1.c.hud105"), T("hiw1.c.central.h.med")),
            "    %s = %s := by" % (T("cdt1.a.hud105"), T("hiw1.a.central.h.med")),
            "  refine ⟨?_, ?_, ?_⟩ <;> norm_num [abs_le]", ""]
    tw.append(nm)
    return out, tw


def g11b(twin):
    if "run.a.kan.out" not in FACTS:
        return [], []
    out = ["/-! ## G11b, scorecard row 13 (RGK1, ONE1 chain): RGK1 FROZEN_CRITERIA.md section 6 -/", "",
           "/-- RGK1's row-13 label: every known answer must pass (KA-N among them), else NO VERDICT; then the gate",
           "status. -/",
           "inductive L13 | passes | fails | noVerdict",
           "  deriving DecidableEq, Repr", "",
           "def row13Label (nOutside : ℚ) (otherKA gatePass : Bool) : L13 :=",
           "  if nOutside = 0 ∧ otherKA = true then (if gatePass then L13.passes else L13.fails) else L13.noVerdict", ""]
    tw = []
    for f in ("c", "a"):
        nm = "G11b_row13_label_%s" % FOOT[f]
        n = T("run.%s.kan.out" % f, "0" if twin else None)
        doc = ("/-- G11b %s, row 13 (frozen run%s): KA-N has the printed number of configurations outside its frozen "
               "line, so the frozen label is NO VERDICT, whatever the other known answers and the gate status. -/"
               % (FOOT[f], ", completed on alt by this lane" if f == "a" else ""))
        if twin:
            doc = "/-- TWIN of %s: planted run.%s.kan.out -> 0. Must fail. -/" % (nm, f)
        out += [doc, "theorem %s%s (otherKA gatePass : Bool) :" % ("TWIN_" if twin else "", nm),
                "    row13Label %s otherKA gatePass = L13.noVerdict := by" % n,
                "  unfold row13Label; norm_num", ""]
        tw.append(nm)
    return out, tw


def build(twin):
    body, names = [], []
    for fn in (r36, hud, g11b):
        b, n = fn(twin)
        body += b
        names += n
    s = HEADER
    if twin:
        s = s.replace("GTL4's leftovers.", "GTL4's leftovers. MUTATE FILE: every TWIN_ must fail to compile.")
    s += "\n" + "\n".join(body)
    if not twin:
        s += "\n" + "\n".join("#print axioms GTL5.%s" % n for n in names) + "\n"
    s += "\nend GTL5\n"
    return s, names


if __name__ == "__main__":
    a, names = build(False)
    b, _ = build(True)
    open(os.path.join(HERE, "GTL5.lean"), "w").write(a)
    open(os.path.join(HERE, "GTL5_MUTATE.lean"), "w").write(b)
    json.dump(names, open(os.path.join(HERE, "gtl5_theorems.json"), "w"), indent=1)
    print("GTL5.lean: %d theorems; GTL5_MUTATE.lean: %d twins" % (len(names), len(names)))
