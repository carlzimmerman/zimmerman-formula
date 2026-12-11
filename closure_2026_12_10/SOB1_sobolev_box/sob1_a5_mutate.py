"""SOB1 addendum A5 MUTATE twins (FROZEN_CRITERIA_A5.md, section MUTATE).

Run from fable_independent_2026/lean_2026:  python3 ../../closure_2026_12_10/SOB1_sobolev_box/sob1_a5_mutate.py [TAG ...]

Each twin copies a theorem block verbatim from the library, renames it, and writes a CONTROL copy (unchanged) and a
MUTANT copy (statement mutated, proof unchanged); each is compiled with `lake env lean`.
Prediction (frozen before any A5 Lean): every control exits 0, every mutant exits != 0.

  M-fB:   fB_bounds with the upper bound (2/3) t^3 replaced by (1/3) t^3; false for small t.
  M-tail: tail_infinite_energy with the lower bound k/|x| replaced by k/|x|^2 (Newtonian tail).
  M-mass: unbounded_below with M > 0 weakened to M >= 0; false for rho = 0.
"""
import os
import subprocess

HERE = os.path.relpath(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "sob1_a5_mutate.out")


def block(path, name):
    src = open(path).read()
    i = src.index(f"theorem {name} ")
    j = len(src)
    for pat in ("\n/--", "\ntheorem ", "\nend ", "\n/-!", "\nnoncomputable def ", "\ndef "):
        k = src.find(pat, i + 1)
        if k != -1:
            j = min(j, k)
    return src[i:j].rstrip() + "\n"


HDR = ("import SOB1\n\nopen MeasureTheory Real Set\n\nnamespace SOB1\n\nnamespace Box\n\n"
       "variable {n : ℕ} (B : Box n)\n\n")
FTR = "\nend Box\n\nend SOB1\n"
HDR_CUT = ("import SOB1\n\nopen MeasureTheory Real Set Filter Topology\n\nnamespace SOB1\n\nnamespace Box\n\n"
           "variable {n : ℕ} {B : Box n}\n\nnamespace Cut\n\nvariable (C : Cut B)\n\n")
FTR_CUT = "\nend Cut\n\nend Box\n\nend SOB1\n"
HDR_SOB = ("import SOB1\n\nopen MeasureTheory Real Set Filter Topology\n\nnamespace SOB1\n\n"
           "variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]\n\n")
FTR_SOB = "\nend SOB1\n"
HDR_R3 = ("import SOB1\n\nopen MeasureTheory Real Set Filter Topology Metric\n\nnamespace SOB1.R3\n\n"
          "local notation \"fB\" => DRV1.LAT.fB\n\n")
FTR_R3 = "\nend SOB1.R3\n"
TWINS = [
    dict(tag="MFB", path="SOB1/R3.lean", name="fB_bounds", count=1,
         old="fB t ≤ 2 / 3 * t ^ 3)", new="fB t ≤ 1 / 3 * t ^ 3)", hdr=HDR_R3, ftr=FTR_R3),
    dict(tag="MTAIL", path="SOB1/R3.lean", name="tail_infinite_energy", count=1,
         old="k / ‖x‖ ≤ ‖fderiv ℝ u x‖)", new="k / ‖x‖ ^ 2 ≤ ‖fderiv ℝ u x‖)", hdr=HDR_R3, ftr=FTR_R3),
    dict(tag="MMASS", path="SOB1/R3.lean", name="unbounded_below", count=1,
         old="(hM : 0 < M)", new="(hM : 0 ≤ M)", hdr=HDR_R3, ftr=FTR_R3),
]
import sys
if len(sys.argv) > 1:
    TWINS = [t for t in TWINS if t["tag"] in sys.argv[1:]]

lines = []
ok_all = True
for t in TWINS:
    b = block(t["path"], t["name"]).replace(f"theorem {t['name']} ", f"theorem {t['name']}_twin ", 1)
    assert b.count(t["old"]) == t["count"], (t["tag"], "old text count", b.count(t["old"]))
    res = {}
    for kind, body in (("control", b), ("mutant", b.replace(t["old"], t["new"]))):
        fn = os.path.join(HERE, f"sob1_a5_{t['tag'].lower()}_{kind}.lean")
        open(fn, "w").write(t.get("hdr", HDR) + body + t.get("ftr", FTR))
        r = subprocess.run(["lake", "env", "lean", fn], capture_output=True, text=True,
                           env=dict(os.environ, LEAN_NUM_THREADS="2"))
        res[kind] = r.returncode
        errs = [l for l in (r.stdout + r.stderr).splitlines() if "error" in l][:2]
        lines.append(f"{t['tag']} {kind}: exit {r.returncode}"
                     + ("" if not errs else "  | " + " / ".join(e.split(': ', 1)[-1][:110] for e in errs)))
    ok = res["control"] == 0 and res["mutant"] != 0
    ok_all &= ok
    lines.append(f"{t['tag']}: {'AS PREDICTED' if ok else 'NOT AS PREDICTED'}")
lines.append(f"ALL: {'AS PREDICTED' if ok_all else 'NOT AS PREDICTED'}")
open(OUT, "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
