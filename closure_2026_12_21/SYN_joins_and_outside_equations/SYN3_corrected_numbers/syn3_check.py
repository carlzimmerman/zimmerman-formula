#!/usr/bin/env python3
"""SYN3 check. (1) Every line cited in syn3_lines.tsv still holds the old text in the committed version (HEAD). (2) The words RESULT.md prints are the ones in the stored outputs.
python3 -B syn3_check.py          exits 0 if all hold; a line that has since been corrected or moved shows up here, and that is the purpose
python3 -B syn3_check.py MUTATE   adds one planted false entry and must exit 1"""
import csv, functools, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
@functools.lru_cache(None)
def show(f): return subprocess.run(["git", "-C", ROOT, "show", "HEAD:" + f], capture_output=True, text=True).stdout.split("\n")
R = [r[:4] for r in list(csv.reader(open(os.path.join(HERE, "syn3_lines.tsv")), delimiter="\t", quoting=csv.QUOTE_NONE))[1:]]
if "MUTATE" in sys.argv: R.append(["PLANTED", "README.md", "1", "a number that was never there: 0.123456789"])
bad = 0
for lab, f, n, old in R:
    q = show(f); ok = int(n) <= len(q) and old in q[int(n) - 1]
    if not ok: bad += 1; print("GONE", lab, f"{f}:{n}", old, "| now at", [i + 1 for i, l in enumerate(q) if old in l][:3])
print(f"cited lines: {len(R) - bad} of {len(R)} hold the old text")
W = {"syn3_words.out": ["known answer: the unmodified numbers return the four stored words: PASS", "known answer: CSW's stored changes on both footings: PASS"], "syn3_cff1_full.out": ["every supported correction                           1.69 / 1.56", "2.36 / 2.30", "3.27: PASS"], "syn3_lsc1.out": [": PASS", "2.30 / 2.30"],
     "syn3_csw_twin.out": ["smaller +7.8 against 10: NO VERDICT", "known answer: PASS", "Part 2 limit 1.5 v*"], "syn3_growth.out": ["+1.69 / +1.87", "+0.81 / +0.88"], "runs/NWT26_own.log": ["[canonical] WORD: ESCAPES THE CLASH", "[alt] WORD: ESCAPES THE CLASH"], "runs/NWT26_stock.log": ["[canonical] WORD: FAILS AT discs", "[alt] WORD: FAILS AT discs"],
     "runs/NWT9_own.log": ["[canonical] WORD: FAILS AT H8", "[alt] WORD: FAILS AT H8"], "runs/MWA0_clean5.log": ["WORD: MWA0-ALT"], "runs/A0V1_clean5b.log": ["WORD: A0V1-UNDECIDED"], "runs/OUT1_clean5.log": ["WORD: OUT1-UNDECIDED"], "runs/G12R1_clean5.log": ["WORD: G12R1-LEVEL-SURVIVES"], "runs/MWSR2_clean5b.log": ["WORD: MWSR2-CURVE-DEPENDENT"]}
for f, k in W.items():
    s = open(os.path.join(HERE, f)).read()
    for x in k:
        if x not in s: bad += 1; print("MISSING", f, x)
print("stored outputs checked:", len(W), "| PASS" if not bad else f"| {bad} FAIL"); sys.exit(1 if bad else 0)
