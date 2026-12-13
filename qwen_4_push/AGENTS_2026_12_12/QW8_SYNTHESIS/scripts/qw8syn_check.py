#!/usr/bin/env python3
"""QW8_SYNTHESIS — independent check of the assembled record and the word.

Re-derives the word from QW8_SYNTHESIS_results.json alone, audits that every link carries a
statement, a symbolic derivation, a provenance file with an existing commit pin and a check
number, and that every declared check is present with a pass/fail. Prints QW8SYN CHECK OK.

Run:  python3 -B scripts/qw8syn_check.py
"""
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
R = json.load(open(os.path.join(LANE, "QW8_SYNTHESIS_results.json")))

fails = []


def need(cond, msg):
    if not cond:
        fails.append(msg)
    print("  %-72s %s" % (msg, "OK" if cond else "**FAIL**"))


print("QW8SYN CHECK — the assembled record, re-derived from QW8_SYNTHESIS_results.json")
print("=" * 100)

ids = [L["id"] for L in R["links"]]
need(ids == ["L1", "L2", "L3", "L4", "L5", "L6", "L7"], "the seven object links L1-L7 present, in order")
for L in R["links"]:
    need(bool(L["statement"]), "%s has a statement" % L["id"])
    need(bool(L["derivation"]), "%s has a symbolic derivation" % L["id"])
    need(L["status"] in ("DERIVED", "POSTULATE", "BROKEN"), "%s status is one of the three words" % L["id"])
    need(len(L["provenance"]) >= 1, "%s has a provenance file" % L["id"])
    for (p, h) in L["provenance"]:
        exists = os.path.exists(os.path.join(REPO, p))
        need(exists, "%s provenance file exists: %s" % (L["id"], p))
        if exists:
            rc = subprocess.run(["git", "-C", REPO, "cat-file", "-e", h], capture_output=True)
            need(rc.returncode == 0, "%s commit pin exists: %s @ %s" % (L["id"], p, h))
    need(len(L["checks"]) >= 1, "%s has at least one check number" % L["id"])
    for cid in L["checks"]:
        present = cid in R["checks_chain"] or cid in R["checks_empirical"]
        need(present, "%s check %s is in the record" % (L["id"], cid))

print("-" * 100)
print("  the break register (re-counted, independent of the assembler's arithmetic)")
conf = [b["id"] for b in R["breaks"] if b["confirmed"]]
notb = [b["id"] for b in R["breaks"] if not b["confirmed"]]
broken = [b["id"] for b in R["breaks"] if b["confirmed"] and b["type"] == "BROKEN"]
post = [b["id"] for b in R["breaks"] if b["confirmed"] and b["type"] == "POSTULATE"]
n = len(conf)
word = "SYNTHESIZED (%d breaks)" % n
print("  confirmed: %s  (%d BROKEN: %s ; %d POSTULATE: %s)" % (conf, len(broken), broken, len(post), post))
print("  not a break: %s" % notb)
need(word == R["word"], "the word re-derives: '%s'" % word)
need(R["counts"]["confirmed"] == n, "the assembler's count equals the re-count")
need(all(b["type"] in ("BROKEN", "POSTULATE", "NOT-A-BREAK") for b in R["breaks"]), "every register entry is typed")
need(len(R["breaks"]) == 10, "the register is the ten frozen candidates")
need(all(b["evidence"] for b in R["breaks"]), "every register entry carries its evidence")

print("-" * 100)
print("  the failed check (a deliverable, not a contradiction)")
fails_c = [k for k, v in R["checks_chain"].items() if not v["ok"]]
fails_e = [k for k, v in R["checks_empirical"].items() if not v["ok"]]
print("  chain FAIL: %s ; empirical FAIL: %s" % (fails_c or "-", fails_e or "-"))
need(fails_c == ["S13c"], "the one failed chain check is S13c (the composite gamma_v), as reported")

print("-" * 100)
print("  termination line present: %s" % (R["termination"].startswith("qwen_4_push wave 2026-12-12;")))
need(R["termination"] == ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
                          "adopts nothing; changes no gate word."), "the termination line is verbatim")

if fails:
    print("\nQW8SYN CHECK FAILED: %d item(s)" % len(fails))
    sys.exit(1)
print("\nQW8SYN CHECK OK — WORD: %s" % R["word"])
