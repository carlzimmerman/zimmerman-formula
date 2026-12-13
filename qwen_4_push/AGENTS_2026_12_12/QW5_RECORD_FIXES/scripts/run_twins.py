#!/usr/bin/env python3
"""QW5_RECORD_FIXES — run the checker on every twin and control.

Twins must FAIL on content (and on the rule they were built to break); controls must PASS.
Writes twins/twins.json and prints the table used in REPORT.md.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from check_corrections import check  # noqa: E402

CASES = [
    ("twins/T1_quote_altered", "FAIL", "V2"),
    ("twins/T2_invented_correction", "FAIL", "V1"),
    ("twins/T3_arithmetic", "FAIL", "V3"),
    ("twins/T4_gate_word", "FAIL", "V4"),
    ("twins/T5_unverifiable_citation", "FAIL", "V2"),
    ("twins/controls/C1_byte_copy", "PASS", None),
    ("twins/controls/C2_reordered", "PASS", None),
    ("twins/controls/C3_reflowed", "PASS", None),
]


def main():
    rows = []
    ok = True
    for rel, want, rule in CASES:
        d = os.path.join(LANE, rel)
        res = check(os.path.join(d, "corrections_items.json"),
                    os.path.join(d, "CORRECTIONS_2026_12_12.md"))
        got = "PASS" if res["pass"] else "FAIL"
        broken = sorted({r["id"] + ":" + k for r in res["items"]
                         for k, v in r["rules"].items() if not v["pass"]})
        if rule:
            hit = any(b.endswith(":" + rule) for b in broken)
        else:
            hit = True
        good = (got == want) and hit
        ok = ok and good
        rows.append({"case": rel, "expected": want, "got": got,
                     "rule_must_fail": rule, "rule_failed": hit,
                     "broken": broken, "summary": res["summary"]})
    print("QW5_RECORD_FIXES twins/controls:")
    for r in rows:
        print("  %-42s expected %s  got %s  rule %s  %s" % (
            r["case"], r["expected"], r["got"], r["rule_must_fail"] or "-",
            "OK" if (r["got"] == r["expected"] and r["rule_failed"]) else "MISMATCH"))
        if r["broken"]:
            print("      broken: " + ", ".join(r["broken"][:6]))
    with open(os.path.join(LANE, "twins", "twins.json"), "w", encoding="utf-8") as f:
        json.dump({"lane": "QW5_RECORD_FIXES", "wave": "2026-12-12", "cases": rows,
                   "all_ok": ok,
                   "termination": ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; "
                                   "footings never pooled; adopts nothing; changes no gate word.")}, f, indent=1)
        f.write("\n")
    print("ALL %s" % ("OK" if ok else "MISMATCH"))
    print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
          "adopts nothing; changes no gate word.")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
