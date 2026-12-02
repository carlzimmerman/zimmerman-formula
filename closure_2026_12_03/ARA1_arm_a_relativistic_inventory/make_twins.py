#!/usr/bin/env python3
"""ARA1 twins (FROZEN_CRITERIA section 8): plant wrong cells in scratch copies under twins/ and show ara1_check.py
catches each one, naming the planted cell. The Gaia DR4 wide-binary fit carried NO registered label when this was
written. The clean files are never touched."""
import copy
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TW = os.path.join(HERE, "twins")
os.makedirs(TW, exist_ok=True)
sys.path.insert(0, HERE)
import ara1_build  # noqa: E402

evA = json.load(open(os.path.join(HERE, "evidence_A.json"), encoding="utf-8"))
evB = json.load(open(os.path.join(HERE, "evidence_B.json"), encoding="utf-8"))
inv = open(os.path.join(HERE, "INVENTORY.md"), encoding="utf-8").read()


def run(name, inv_path, a_path, b_path, want):
    r = subprocess.run([sys.executable, os.path.join(HERE, "ara1_check.py"), "--inventory", inv_path, "--evA", a_path,
                        "--evB", b_path], capture_output=True, text=True)
    out = r.stdout.replace(HERE + os.sep, "")
    open(os.path.join(TW, name + ".out"), "w").write(out)
    caught = r.returncode != 0 and all(w in out for w in want)
    return caught, out


def save(obj, name):
    p = os.path.join(TW, name)
    json.dump(obj, open(p, "w"), indent=1, ensure_ascii=False)
    return p


def flip(cells, row, col, new):
    for e in cells:
        if e["row"] == row and e["col"] == col:
            old = e["word"]
            e["word"] = new
            return old
    raise KeyError((row, col))


A0p, B0p = os.path.join(HERE, "evidence_A.json"), os.path.join(HERE, "evidence_B.json")
results = []

# clean
ok, out = run("clean", os.path.join(HERE, "INVENTORY.md"), A0p, B0p, [])
results.append(("clean run passes", r"RESULT: PASS" in out))


def inventory_flip(text, row, col, old, new):
    """Flip one cell's word in a copy of INVENTORY.md: in the summary grid row and in the row's detail table."""
    lines = text.split("\n")
    cols = ["WB", "A0", "NP", "SS", "MW", "RC", "LG", "GW", "CL", "CM", "HL"]
    in_row = False
    for i, l in enumerate(lines):
        if l.startswith(f"| {row} |"):
            cells = l.split(" | ")
            k = 2 + cols.index(col)
            assert cells[k].strip(" |") == old, (cells[k], old)
            cells[k] = cells[k].replace(old, new)
            lines[i] = " | ".join(cells)
        if l.startswith(f"### {row} "):
            in_row = True
            continue
        if in_row and l.startswith("### "):
            in_row = False
        if in_row and l.startswith(f"| {col} | {old} |"):
            lines[i] = l.replace(f"| {col} | {old} |", f"| {col} | {new} |", 1)
    return "\n".join(lines)


# TA1: one wrong word in table A, in the inventory copy only (A3, Solar System: PASSES -> FAILS)
p = os.path.join(TW, "TA1_INVENTORY.md")
open(p, "w").write(inventory_flip(inv, "A3", "SS", "PASSES", "FAILS"))
c1, _ = run("TA1", p, A0p, B0p, ["M1 A3.SS"])
results.append(("TA1 table A, inventory word flipped (A3.SS PASSES -> FAILS)", c1))

# TB1: one wrong word in table B, in the inventory copy only (B2, GW: FAILS -> PASSES)
p = os.path.join(TW, "TB1_INVENTORY.md")
open(p, "w").write(inventory_flip(inv, "B2", "GW", "FAILS", "PASSES"))
c2, _ = run("TB1", p, A0p, B0p, ["M1 B2.GW"])
results.append(("TB1 table B, inventory word flipped (B2.GW FAILS -> PASSES)", c2))

# TA2: wrong word planted consistently in evidence AND inventory (A3.CL FAILS -> PASSES): only the source can catch it
a2 = copy.deepcopy(evA); flip(a2["cells"], "A3", "CL", "PASSES")
pa = save(a2, "TA2_evidence_A.json"); pi = os.path.join(TW, "TA2_INVENTORY.md")
ara1_build.main(pi, pa, B0p)
c3, _ = run("TA2", pi, pa, B0p, ["A2 A3.CL"])
results.append(("TA2 table A, word flipped in evidence and inventory together (A3.CL FAILS -> PASSES)", c3))

# TB2: same for table B (B1.LG FAILS -> PASSES)
b2 = copy.deepcopy(evB); flip(b2["cells"], "B1", "LG", "PASSES")
pb = save(b2, "TB2_evidence_B.json"); pi = os.path.join(TW, "TB2_INVENTORY.md")
ara1_build.main(pi, A0p, pb)
c4, _ = run("TB2", pi, A0p, pb, ["B2 B1.LG"])
results.append(("TB2 table B, word flipped in evidence and inventory together (B1.LG FAILS -> PASSES)", c4))

# TA3: a wrong citation (A4.SS cited one line off)
a3 = copy.deepcopy(evA)
for e in a3["cells"]:
    if e["row"] == "A4" and e["col"] == "SS":
        e["line"] = int(e["line"]) + 2
pa = save(a3, "TA3_evidence_A.json"); pi = os.path.join(TW, "TA3_INVENTORY.md")
ara1_build.main(pi, pa, B0p)
c5, _ = run("TA3", pi, pa, B0p, ["A1 A4.SS"])
results.append(("TA3 table A, citation moved two lines (A4.SS)", c5))

# TB3: a literature text that is not in its look-up record (B5.GW)
b3 = copy.deepcopy(evB)
for e in b3["cells"]:
    if e["row"] == "B5" and e["col"] == "GW":
        e["quote"] = "The tensor speed differs from c on galactic backgrounds"
pb = save(b3, "TB3_evidence_B.json"); pi = os.path.join(TW, "TB3_INVENTORY.md")
ara1_build.main(pi, A0p, pb)
c6, _ = run("TB3", pi, A0p, pb, ["B1 B5.GW"])
results.append(("TB3 table B, text not in its look-up record (B5.GW)", c6))

lines = ["ARA1 twins. The Gaia DR4 wide-binary fit carried NO registered label when this was written.", ""]
for lab, ok in results:
    lines.append(f"  [{'PASS' if ok else 'FAIL'}] {lab}" + ("" if lab.startswith("clean") else ("  -> caught" if ok else "  -> NOT caught")))
allok = all(ok for _, ok in results)
lines.append("")
lines.append("RESULT: " + ("clean run passes and every twin is caught" if allok else "FAIL"))
open(os.path.join(TW, "twins_summary.out"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
sys.exit(0 if allok else 1)
