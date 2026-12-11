"""SOB1 addendum A7 MUTATE twins (FROZEN_CRITERIA_A7.md, section MUTATE).

Run from fable_independent_2026/lean_2026:  python3 ../../closure_2026_12_10/SOB1_sobolev_box/sob1_a7_mutate.py [TAG ...]

Each twin copies a theorem block verbatim from the library, renames it, and writes a CONTROL copy (unchanged) and a
MUTANT copy (statement mutated, proof unchanged); each is compiled with `lake env lean`.
Prediction (frozen before any A7 Lean): every control exits 0, every mutant exits != 0.

  M-neon:  neon_ineq with 1/4 -> 1/2 (false: a = -b/2).
  M-formB: formB_lower with 8 a0 -> a0/8 (false: a = 0, small b).
  M-hardy: hardy_1d with 4 -> 3 (proof expected to fail).
  M-mono:  radial_lower without monotonicity (proof expected to fail).
"""
import os
import subprocess

HERE = os.path.relpath(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "sob1_a7_mutate.out")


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
HDR_N = ("import SOB1\n\nopen MeasureTheory Real Set Filter Topology\n\nnamespace SOB1.RN\n\n"
         "variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]\n\n")
FTR_N = "\nend SOB1.RN\n"
TWINS = [
    dict(tag="MNEON", path="SOB1/Renorm.lean", name="neon_ineq", count=1,
         old="1 / 4 * (‖a‖ + ‖b‖)", new="1 / 2 * (‖a‖ + ‖b‖)", hdr=HDR_N, ftr=FTR_N),
    dict(tag="MFORMB", path="SOB1/Renorm.lean", name="formB_lower", count=1,
         old="1 / 2 * min ((‖a‖ + ‖b‖) / (8 * a0))", new="1 / 2 * min ((‖a‖ + ‖b‖) / (a0 / 8))", hdr=HDR_N, ftr=FTR_N),
    dict(tag="MHARDY", path="SOB1/Renorm.lean", name="hardy_1d", count=1,
         old="≤ 4 * ∫", new="≤ 3 * ∫", hdr=HDR_N, ftr=FTR_N),
    dict(tag="MMONO", path="SOB1/Renorm.lean", name="radial_lower", count=1,
         old="(hm : MonotoneOn h (Ici 0)) ", new="", hdr=HDR_N, ftr=FTR_N),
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
        fn = os.path.join(HERE, f"sob1_a7_{t['tag'].lower()}_{kind}.lean")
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
