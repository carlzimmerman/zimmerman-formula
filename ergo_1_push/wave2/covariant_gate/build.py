#!/usr/bin/env python3
"""W2-B build gate.

Compiles W2B_Statement and W2B_Main from source into an empty folder, captures
every target theorem's axioms (standard three only), rejects forbidden tokens,
and requires every deliberately false twin in W2B_Twins.lean to fail inside its
own marked block (and no error outside the marked blocks).

Usage:
    python3 -I build.py [folder with the Lean packages]
Default kit: ../../../fable_independent_2026/lean_2026 (Lean v4.34.0-rc2 pin).
Reads the kit; writes nothing into it or outside the lane.
"""
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

here = Path(__file__).resolve().parent
kit = (Path(sys.argv[1]).resolve() if len(sys.argv) > 1
       else (here / "../../../fable_independent_2026/lean_2026").resolve())
lean = subprocess.run(["elan", "which", "lean"], cwd=kit, capture_output=True,
                      text=True, check=True).stdout.strip()
libs = sorted(str(p) for p in kit.glob(".lake/packages/*/.lake/build/lib/lean"))

MAIN_FILES = ("W2B_Statement", "W2B_Main")
ALL_FILES = ("W2B_Statement", "W2B_Main", "W2B_Twins")
EXPECTED = (
    "t1_cone", "t2_equal_coeffs", "t3_weak_expansion", "t4_superluminal",
    "t5_Qlaw_cone", "t6_curvature", "t7_mirror_curvature", "t8_match",
    "t9_Qlaw_equal", "all",
)
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
FORBIDDEN = re.compile(
    r"\b(sorry|admit|axiom|unsafe|native_decide|implemented_by|extern|opaque)\b"
)

# ---------------------------------------------------------------------------
# 1. forbidden-token scan (all lane Lean sources, including the false twins)
# ---------------------------------------------------------------------------
token_ok = True
print("TOKEN SCAN")
for name in ALL_FILES:
    text = (here / (name + ".lean")).read_text()
    hits = [(i, m.group(0)) for i, line in enumerate(text.splitlines(), 1)
            for m in FORBIDDEN.finditer(line)]
    print(f"  {name}: {len(hits)} forbidden token(s)" + (f" {hits}" if hits else ""))
    token_ok &= not hits

# ---------------------------------------------------------------------------
# 2. compile statement + main from source in a new empty folder
# ---------------------------------------------------------------------------
top = Path(tempfile.mkdtemp(dir=os.environ.get("TMPDIR", tempfile.gettempdir())))
out = top / "o"
out.mkdir()
env = {**os.environ,
       "LEAN_PATH": ":".join([str(out)] + libs),
       "LEAN_NUM_THREADS": "2"}


def compile_one(name, source_dir):
    r = subprocess.run(
        ["nice", "-n", "5", lean, "-R", str(source_dir),
         "-o", str(out / (name + ".olean")), str(source_dir / (name + ".lean"))],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
    return r.returncode, r.stdout


print("\nSOURCE COMPILE")
compiled = {}
for name in MAIN_FILES:
    code, text = compile_one(name, here)
    compiled[name] = (code, text)
    holes = text.lower().count("sorry")
    print(f"  {name}: exit {code}, holes {holes}")
    if text.strip():
        for line in text.strip().splitlines():
            print(f"    | {line}")

compile_ok = all(compiled[n][0] == 0 for n in MAIN_FILES)
source_holes = sum(compiled[n][1].lower().count("sorry") for n in MAIN_FILES)

# ---------------------------------------------------------------------------
# 3. axioms capture for every target
# ---------------------------------------------------------------------------
print("\nAXIOMS")
ax_text = compiled["W2B_Main"][1]
depends = re.compile(r"'W2B\.([^']+)' depends on axioms: \[(.*?)\]")
found = {}
for m in depends.finditer(ax_text):
    found[m.group(1)] = [x.strip() for x in m.group(2).split(",") if x.strip()]
for name in EXPECTED:
    if "does not depend on any axioms" in ax_text and name not in found:
        found.setdefault(name, [])
axioms_ok = True
for name in EXPECTED:
    if name not in found:
        print(f"  {name}: MISSING")
        axioms_ok = False
        continue
    ax = found[name]
    bad = sorted(set(ax) - ALLOWED_AXIOMS)
    ok = not bad
    axioms_ok &= ok
    print(f"  {name}: [{', '.join(ax)}]  {'OK' if ok else 'DISALLOWED ' + str(bad)}")

# ---------------------------------------------------------------------------
# 4. deliberately false twins must fail in their own marked blocks
# ---------------------------------------------------------------------------
print("\nFALSE TWINS")
code_t, text_t = compile_one("W2B_Twins", here)
twin_ok = code_t != 0
lines = (here / "W2B_Twins.lean").read_text().splitlines()
markers = [(i + 1, m.group(1)) for i, line in enumerate(lines)
           if (m := re.match(r"\s*--\s*TWIN:\s*(\S+)", line))]
blocks = []
for j, (start, nm) in enumerate(markers):
    end = markers[j + 1][0] - 1 if j + 1 < len(markers) else len(lines)
    blocks.append((start, end, nm))
err_lines = [int(m.group(1)) for m in
             re.finditer(r"W2B_Twins\.lean:(\d+):\d+: error", text_t)]
hit = {nm: 0 for _, _, nm in blocks}
outside = []
for ln in err_lines:
    owner = None
    for start, end, nm in blocks:
        if start <= ln <= end:
            owner = nm
            break
    if owner is None:
        outside.append(ln)
    else:
        hit[owner] += 1
for start, end, nm in blocks:
    print(f"  {nm} (lines {start}-{end}): {hit[nm]} error(s)")
if outside:
    print(f"  errors outside marked blocks: {sorted(set(outside))}")
missing_blocks = [nm for nm, count in hit.items() if count == 0]
twin_ok &= (not outside) and (not missing_blocks) and len(markers) >= 4
print(f"  twins file exit {code_t}; expected non-zero; "
      f"blocks failed {sum(1 for v in hit.values() if v)}/{len(blocks)}")
if not twin_ok:
    print("  RAW TWIN OUTPUT (first 40 lines):")
    for line in text_t.splitlines()[:40]:
        print(f"    | {line}")

# ---------------------------------------------------------------------------
# 5. verdict
# ---------------------------------------------------------------------------
ok = token_ok and compile_ok and source_holes == 0 and axioms_ok and twin_ok
print("\nSUMMARY")
print(f"  forbidden tokens absent: {token_ok}")
print(f"  source compile clean:    {compile_ok}")
print(f"  source holes:            {source_holes}")
print(f"  axioms standard-only:    {axioms_ok}")
print(f"  false twins refused:     {twin_ok}")
print("BUILD:", "PASS" if ok else "FAIL")

import shutil
shutil.rmtree(top, ignore_errors=True)
sys.exit(0 if ok else 1)
