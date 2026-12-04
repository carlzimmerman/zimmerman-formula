#!/usr/bin/env python3
"""GTL1 audit: every Lean literal against gtl1_facts.json, every fact against its pinned source.

Checks
  A1 every /- fact ID -/ literal in GateTable.lean and GateTable_MUTATE.lean equals the fact's value exactly (rational);
  A2 every /- word ROW.FOOTING -/ equals TABLE.md's word at the pin;
  A3 no untagged number in a GateTable.lean statement except 0, 1, the 10-powers inside tagged rationals, G3's
     exponent 2 (TABLE.md's own L*^-2 rule, DEPARTURES D1) and the counts, which must equal the counts of TABLE.md's
     sixteen gate words and of CERT_PASSES (DEPARTURES D1);
  A4 every twin in GateTable_MUTATE.lean carries a planted value that differs from its fact (or a planted word/count);
  A5 every fact: the file's sha256 at the pin, the excerpt verbatim on the cited line, <= 20 words, value in excerpt;
  A6 every cited theorem exists at the pin and carries the literal of each mapped fact;
  A7 TABLE.md's own count line (line 149) gives 9 / 6 / 1.

    python3 gtl1_audit.py            -> gtl1_audit.out, exit 0 iff all pass
    python3 gtl1_audit.py --mutate   -> gtl1_audit_MUTATE.out: one wrong literal, one wrong source line, each must be
                                        caught; exit 0 iff both are caught
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import copy
import hashlib
import json
import os
import re
import subprocess
import sys
from decimal import Decimal
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE).decode().strip()
sys.path.insert(0, HERE)
import gtl1_build_lean as B  # noqa: E402  (THEOREMS, CERT_PASSES)

CITED = {
    ("closure_2026_12_03/FBL1_form_b_lensing_note/FBL1.lean", "fbr1_every_stage_beyond_line_c"): ["g11a.c.g05_sig", "line.g11a.group"],
    ("closure_2026_12_03/FBL1_form_b_lensing_note/FBL1.lean", "fbr1_every_stage_beyond_line_a"): ["g11a.a.g05_sig", "line.g11a.group"],
    ("closure_2026_12_02/DR4RES1_results_deposit/DR4RES1.lean", "lfl1_vector_gap_canonical"): ["g12.c.chiF", "g12.c.chiH"],
    ("closure_2026_12_02/DR4RES1_results_deposit/DR4RES1.lean", "lfl1_vector_gap_alt"): ["g12.a.chiF", "g12.a.chiH"],
    ("closure_2026_12_02/DR4RES1_results_deposit/DR4RES1.lean", "wb_label_canonical"): ["g15.c.gamma"],
    ("closure_2026_12_02/DR4RES1_results_deposit/DR4RES1.lean", "wb_label_alt"): ["g15.a.gamma"],
    ("closure_2026_12_02/DR4RES1_results_deposit/DR4RES1.lean", "printed_edge_screened_canonical"): ["g15.c.edge", "g15.c.sigma_b"],
    ("closure_2026_12_02/DR4RES1_results_deposit/DR4RES1.lean", "printed_edge_screened_alt"): ["g15.a.edge", "g15.a.sigma_b"],
}
TAG = re.compile(r"\(/- (fact|planted) ([A-Za-z0-9_.]+) -/ \((-?\d+)(?: / 10 \^ (\d+))? : ℚ\)\)")
WTAG = re.compile(r"\(/- word ([A-Za-z0-9]+)\.(canonical|alt) -/ Word\.(passes|fails|notDecided)\)")
LW = {"passes": "PASSES", "fails": "FAILS", "notDecided": "NOT DECIDED"}


def frac(n, k):
    return Fraction(int(n), 10 ** int(k)) if k else Fraction(int(n))


def show(pin, path):
    return subprocess.check_output(["git", "show", "%s:%s" % (pin, path)], cwd=ROOT)


def statements(text):
    """[(theorem name, statement text)] : the text between 'theorem NAME :' and ':= by'."""
    return [(m.group(1), m.group(2)) for m in re.finditer(r"theorem (\S+)\s*:\s*(.*?):= by", text, flags=re.S)]


def audit(facts, lean, mutate_text):
    fails, n = [], {"A1": 0, "A2": 0, "A3": 0, "A4": 0, "A5": 0, "A6": 0, "A7": 0}
    pin = facts["pinned_commit"]
    val = {f["id"]: Fraction(Decimal(f["value"])) for f in facts["facts"]}
    word = {}
    for w in facts["table_words"]:
        for ft in (["canonical", "alt"] if w["footing"] == "both" else [w["footing"]]):
            word[(w["row"], ft)] = w["word"]
    # A1, A2 on both files
    for label, text in (("GateTable.lean", lean), ("GateTable_MUTATE.lean", mutate_text)):
        for m in TAG.finditer(text):
            kind, fid, num, k = m.groups()
            if fid not in val:
                fails.append("A1 %s: unknown fact %s" % (label, fid)); continue
            if kind == "fact":
                n["A1"] += 1
                if frac(num, k) != val[fid]:
                    fails.append("A1 %s: %s literal %s != fact %s" % (label, fid, frac(num, k), val[fid]))
        for m in WTAG.finditer(text):
            n["A2"] += 1
            row, ft, w = m.groups()
            if word.get((row, ft)) != LW[w]:
                fails.append("A2 %s: word %s.%s is %s, TABLE.md says %s" % (label, row, ft, LW[w], word.get((row, ft))))
    # A3 untagged numbers in GateTable.lean statements
    gate = ["G%d" % i for i in range(16)]
    cnt = {}
    for ft in ("canonical", "alt"):
        ws = [word[(g, ft)] for g in gate]
        cnt[("passes", ft)], cnt[("fails", ft)], cnt[("notDecided", ft)] = ws.count("PASSES"), ws.count("FAILS"), ws.count("NOT DECIDED")
        cnt[("certified_passes", ft)] = sum(1 for g in gate if word[(g, ft)] == "PASSES" and B.CERT_PASSES.get(g, False))
    for name, st in statements(lean):
        s = TAG.sub("", st)
        s = WTAG.sub("", s)
        nums = re.findall(r"(?<![A-Za-z_.\d])\d+(?:\.\d+)?(?![A-Za-z_\d])", s)
        m = re.match(r"count_(passes|fails|notDecided|certified_passes)_(canonical|alt)$", name)
        for x in nums:
            n["A3"] += 1
            if x in ("0", "1"):
                continue
            if x == "2" and name.startswith("G3_") and "^ 2" in s:
                continue
            if m and int(x) == cnt[(m.group(1), m.group(2))]:
                continue
            fails.append("A3 GateTable.lean %s: untagged number %s" % (name, x))
        if m and not (nums and int(nums[-1]) == cnt[(m.group(1), m.group(2))]):
            fails.append("A3 GateTable.lean %s: count does not equal TABLE.md's" % name)
    # A4 every twin plants something that differs
    for name, st in statements(mutate_text):
        n["A4"] += 1
        planted = [m for m in TAG.finditer(st) if m.group(1) == "planted"]
        ok = any(frac(m.group(3), m.group(4)) != val.get(m.group(2)) for m in planted) or "planted word" in st or "planted count" in st
        if not ok:
            fails.append("A4 %s: no planted change" % name)
    # A5 facts against the pinned sources
    cache = {}
    for f in facts["facts"]:
        n["A5"] += 1
        if f["path"] not in cache:
            raw = show(pin, f["path"])
            cache[f["path"]] = (hashlib.sha256(raw).hexdigest(), raw.decode("utf-8").split("\n"))
        h, L = cache[f["path"]]
        if h != f["sha256"] or h != facts["files"].get(f["path"]):
            fails.append("A5 %s: sha256 differs" % f["id"])
        line = L[f["line"] - 1] if 1 <= f["line"] <= len(L) else ""
        if f["excerpt"] not in line:
            fails.append("A5 %s: excerpt not on %s:%d" % (f["id"], f["path"], f["line"]))
        if len(f["excerpt"].split()) > 20:
            fails.append("A5 %s: excerpt over 20 words" % f["id"])
        if f["value"].lstrip("-") not in f["excerpt"].replace("−", "-"):
            fails.append("A5 %s: value not in excerpt" % f["id"])
    # A6 cited theorems
    for (path, thm), fids in CITED.items():
        n["A6"] += 1
        text = show(pin, path).decode("utf-8")
        mm = re.search(r"theorem %s\s*:(.*?):= by" % re.escape(thm), text, flags=re.S)
        if not mm:
            fails.append("A6 %s: %s not found at the pin" % (path, thm)); continue
        lits = {Fraction(Decimal(x)) for x in re.findall(r"\((-?\d+(?:\.\d+)?(?:e-?\d+)?) : ℝ\)", mm.group(1))}
        for fid in fids:
            if val[fid] not in lits:
                fails.append("A6 %s.%s: fact %s = %s not among its literals" % (os.path.basename(path), thm, fid, val[fid]))
    # A7 TABLE.md's count line
    n["A7"] += 1
    tl = show(pin, "closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md").decode("utf-8").split("\n")
    c149 = tl[148]
    if not ("PASSES: G1, G3, G4, G5, G6, G7, G9, G12, G14 (9)" in c149 and "(6)" in c149):
        fails.append("A7 TABLE.md:149 count line differs")
    if not all(cnt[("passes", ft)] == 9 and cnt[("fails", ft)] == 6 and cnt[("notDecided", ft)] == 1 for ft in ("canonical", "alt")):
        fails.append("A7 word column counts differ from 9 / 6 / 1")
    return fails, n


def main():
    facts = json.load(open(os.path.join(HERE, "gtl1_facts.json")))
    lean = open(os.path.join(HERE, "GateTable.lean")).read()
    mut = open(os.path.join(HERE, "GateTable_MUTATE.lean")).read()
    if "--mutate" not in sys.argv:
        fails, n = audit(facts, lean, mut)
        out = ["GTL1 audit at pin %s" % facts["pinned_commit"]]
        out += ["  %s checks: %d" % (k, v) for k, v in sorted(n.items())]
        out += ["  FAIL " + x for x in fails]
        out.append("AUDIT PASSES" if not fails else "AUDIT FAILS (%d)" % len(fails))
        out.append("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
        open(os.path.join(HERE, "gtl1_audit.out"), "w").write("\n".join(out) + "\n")
        print("\n".join(out))
        return 0 if not fails else 1
    # planted errors
    out = ["GTL1 audit, planted-error run (each must be caught)"]
    caught_all = True
    # P1: one wrong literal in a copy of the Lean text (SPARC rms canonical 0.0563 -> 0.0573)
    bad = lean.replace("(/- fact g10a.c.rms -/ (563 / 10 ^ 4 : ℚ))", "(/- fact g10a.c.rms -/ (573 / 10 ^ 4 : ℚ))", 1)
    assert bad != lean
    f1, _ = audit(facts, bad, mut)
    c1 = any(x.startswith("A1 GateTable.lean: g10a.c.rms") for x in f1)
    out.append("P1 wrong literal (g10a.c.rms 0.0563 -> 0.0573 in GateTable.lean): %s" % ("CAUGHT" if c1 else "MISSED"))
    out += ["   " + x for x in f1]
    # P2: one wrong source line in a copy of the facts (g1.c.q2max line 40 -> 41)
    bf = copy.deepcopy(facts)
    for f in bf["facts"]:
        if f["id"] == "g1.c.q2max":
            f["line"] = 41
    f2, _ = audit(bf, lean, mut)
    c2 = any(x.startswith("A5 g1.c.q2max") for x in f2)
    out.append("P2 wrong source line (g1.c.q2max C6 README line 40 -> 41): %s" % ("CAUGHT" if c2 else "MISSED"))
    out += ["   " + x for x in f2]
    caught_all = c1 and c2
    out.append("BOTH PLANTED ERRORS CAUGHT" if caught_all else "A PLANTED ERROR WAS MISSED")
    open(os.path.join(HERE, "gtl1_audit_MUTATE.out"), "w").write("\n".join(out) + "\n")
    print("\n".join(out))
    return 0 if caught_all else 1


if __name__ == "__main__":
    sys.exit(main())
