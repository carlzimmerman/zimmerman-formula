#!/usr/bin/env python3
"""LCT1 map checker (FROZEN_CRITERIA.md, Part A).

Re-reads every `path:line` "excerpt" in MAP.md with `git show <PIN>:<path>` and fails on any excerpt not found verbatim on
that line; checks excerpt length (<= 20 words), that every row of the summary table carries one of the four status words,
and that every prediction bullet carries one of the four tags. `--twin` plants one altered word in the first excerpt and
must fail. Information only; adopts nothing. kappa = 1/2 and 5.41 FITTED."""
import os, re, subprocess, sys

PIN = "4b78b6fcd1"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.check_output(["git", "-C", HERE, "rev-parse", "--show-toplevel"], text=True).strip()
STATUS = ("DONE BUT NOT DIAGNOSTIC", "OPEN AND RUNNABLE ON DISK", "OPEN, NEEDS DATA NOT ON DISK", "DONE")
TAGS = ("PREDICTION", "FIT", "BY DEFINITION", "FROM THE LITERATURE (PROVISIONAL)")
twin = "--twin" in sys.argv
text = open(os.path.join(HERE, "MAP.md")).read()
cites = re.findall(r"`([A-Za-z0-9_./-]+\.(?:md|out|py|txt|json|tsv|csv)):(\d+)` \"([^\"]+)\"", text)
if twin:
    p, l, e = cites[0]; w = e.split(); w[min(2, len(w) - 1)] = "PLANTED"; cites[0] = (p, l, " ".join(w))
cache, out, bad = {}, [], 0
for p, l, e in cites:
    if p not in cache:
        try: cache[p] = subprocess.check_output(["git", "-C", ROOT, "show", f"{PIN}:{p}"], text=True, stderr=subprocess.DEVNULL).split("\n")
        except subprocess.CalledProcessError: cache[p] = None
    lines = cache[p]; ex = e.replace("\\|", "|")
    ok = lines is not None and int(l) <= len(lines) and ex in lines[int(l) - 1]
    nw = len(ex.split()); okw = nw <= 20
    if not (ok and okw): bad += 1
    out.append(f"{'OK  ' if ok and okw else 'FAIL'} {p}:{l} words {nw}{'' if okw else ' (> 20)'}{'' if ok else ' NOT FOUND AT ' + PIN}")
# summary table rows
rows = [r for r in text.split("\n") if re.match(r"^\| (\d+) \|", r)]
nrow_bad = 0
for r in rows:
    st = r.split("|")[3]
    if not any(s in st for s in STATUS): nrow_bad += 1; out.append(f"FAIL status word missing: {r[:60]}")
pred = [r for r in text.split("\n") if re.match(r"^- \*\*(bare law|form B|LCDM)\*\* ", r)]
ntag_bad = 0
for r in pred:
    if not any(f"[{t}" in r for t in TAGS): ntag_bad += 1; out.append(f"FAIL tag missing: {r[:70]}")
out.append(f"excerpts {len(cites)}, mismatched {bad}; table rows {len(rows)} (expected 10), without status word {nrow_bad}; "
           f"prediction cells {len(pred)} (expected 30), without tag {ntag_bad}")
ok_all = bad == 0 and len(rows) == 10 and nrow_bad == 0 and len(pred) == 30 and ntag_bad == 0
out.append(("TWIN: " if twin else "") + ("ALL CHECKS PASS" if ok_all else "CHECK FAILED"))
out.append("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.")
open(os.path.join(HERE, "check_lct1_TWIN.out" if twin else "check_lct1.out"), "w").write("\n".join(out) + "\n")
print("\n".join(out[-3:]))
sys.exit(0 if ok_all else 1)
