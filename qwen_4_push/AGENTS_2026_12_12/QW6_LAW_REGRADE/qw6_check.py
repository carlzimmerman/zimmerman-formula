#!/usr/bin/env python3
"""QW6_LAW_REGRADE · qw6_check.py — the lane's own checker.

Recomputes every tally from the stored words, verifies the one changed row, the closure
identities, the no-absolute-path rule, the termination line on every text deliverable, and the
twins/controls summary.  Exit 0 on PASS, 1 on any failure.

Run from this folder:  python3 -B qw6_check.py > qw6_check.out
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TERM = "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."
J = json.load(open(os.path.join(HERE, "QW6_LAW_REGRADE_results.json")))
fail = []


def need(ok, msg):
    print(("PASS " if ok else "FAIL ") + msg)
    if not ok:
        fail.append(msg)


# 1 · the 17 rows and the two tallies, recomputed
WORDS = ["G0b", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10c", "G11a", "G12", "G13a", "G14", "G15", "G16"]
need(sorted(J["rows"]) == sorted(WORDS), f"17 rows present ({len(J['rows'])})")
for which, want in (("CAN", (10, 4, 2, 1)), ("QUAD", None)):
    for f in ("canonical", "alt"):
        t = J["tallies"][which][f]
        cnt = [t["PASSES"], t["FAILS"], t["NOT_DECIDED"], t["NO_GO"]]
        rec = [sum(1 for r in WORDS if J["rows"][r]["words_" + which.lower()][f] == w)
               for w in ("PASSES", "FAILS", "NOT DECIDED", "NO-GO")]
        need(cnt == rec and t["total"] == 17, f"{which} [{f}] {cnt} = words {rec}, total {t['total']}")
        if want:
            need(tuple(cnt) == want, f"{which} [{f}] is the record's {want}")
need((J["tallies"]["QUAD"]["canonical"]["PASSES"], J["tallies"]["QUAD"]["canonical"]["FAILS"]) == (9, 5),
     "QUAD canonical is 9 PASSES / 5 FAILS")

# 2 · the one changed row
ch = J["changed"]
need(len(ch) == 1 and ch[0]["row"] == "G12" and ch[0]["foot"] == "canonical"
     and ch[0]["word_can"] == "PASSES" and ch[0]["word_quad"] == "FAILS",
     f"changed list is exactly G12 canonical PASSES->FAILS ({[(c['row'], c['foot']) for c in ch]})")
g12 = J["rows"]["G12"]
need(abs(g12["can"]["canonical"]["chi2_F"] - 7.72) <= 0.01 and abs(g12["can"]["canonical"]["chi2_L_best"] - 7.24) <= 0.01,
     "G12 CAN reproduces 7.72 / 7.24")
need(g12["quad"]["canonical"]["lfl_label"] == "PREDICTED HALO PREFERRED"
     and g12["quad"]["canonical"]["delta"] <= -9.0, "G12 QUAD canonical crosses delta <= -9.00")
need(g12["quad"]["alt"]["lfl_label"] == "LEVEL", "G12 QUAD alt stays LEVEL")

# 3 · the closure identities
sys.path.insert(0, HERE)
import law_closures as LC
need(all(v["pass_"] for v in LC.identities().values()), "closures I1-I6")

# 4 · every text deliverable ends with the termination line
texts = []
for fn in ("FROZEN_CRITERIA.md", "REPORT.md", "DEPARTURES.md", "SOURCES.md", "qw6_regrade.out"):
    p = os.path.join(HERE, fn)
    if os.path.exists(p):
        texts.append(fn)
need(texts and all(open(os.path.join(HERE, fn), encoding="utf-8").read().rstrip().endswith(TERM) for fn in texts),
     f"termination line on {texts}")

# 5 · no absolute paths in committed outputs
BAD = ("/Users/", "/home/", "/workspace/", "C:\\Users\\")
bad = []
for root, dirs, files in os.walk(HERE):
    if "_scratch" in root or "__pycache__" in root:
        continue
    for fn in files:
        if fn.endswith((".md", ".json", ".out", ".txt", ".csv")):
            txt = open(os.path.join(root, fn), encoding="utf-8", errors="ignore").read()
            bad += [(fn, b) for b in BAD if b in txt]
need(not bad, f"no absolute path in committed outputs ({len(bad)} hits)")

# 6 · twins and controls
tw = os.path.join(HERE, "twins", "twins.out")
if os.path.exists(tw):
    t = open(tw, encoding="utf-8").read()
    need("SUMMARY: twins 8/8 bite; controls 6/6 pass" in t, "twins 8/8 bite, controls 6/6 pass")
else:
    need(False, "twins/twins.out exists")

print("\nQW6 CHECK PASS" if not fail else f"\nQW6 CHECK FAIL ({len(fail)})")
print(TERM)
sys.exit(0 if not fail else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
