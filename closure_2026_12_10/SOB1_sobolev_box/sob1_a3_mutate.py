"""SOB1 addendum A3 MUTATE twins (FROZEN_CRITERIA_A3.md, section MUTATE).

Run from fable_independent_2026/lean_2026:  python3 ../../closure_2026_12_10/SOB1_sobolev_box/sob1_a3_mutate.py [TAG ...]

Each twin copies a theorem block verbatim from the library, renames it, and writes a CONTROL copy (unchanged) and a
MUTANT copy (statement mutated, proof unchanged); each is compiled with `lake env lean`.
Prediction (frozen before any A3 Lean): every control exits 0, every mutant exits != 0.

  M-coco: nirenberg_flux with co-coercivity weakened to monotonicity with constant 0 (FluxMon A univ 0).
  M-rad:  radial_coco with the hypothesis that g(t) = a(t) t is nondecreasing dropped.
  M-g0:   formB_lieberman_structure with the upper bound 2 replaced by 3/2 (false: t g'/g -> 2 as t -> 0).
"""
import os
import subprocess

HERE = os.path.relpath(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "sob1_a3_mutate.out")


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
TWINS = [
    dict(tag="MCOCO", path="SOB1/NirFlux.lean", name="nirenberg_flux", count=1,
         old="(hco : FluxCoco A L)", new="(hco : FluxMon A univ 0)", hdr=HDR_CUT, ftr=FTR_CUT),
    dict(tag="MRAD", path="SOB1/Coco.lean", name="radial_coco", count=1,
         old="    (hmono : ∀ s t, 0 ≤ s → s ≤ t → a s * s ≤ a t * t)\n", new="", hdr=HDR_SOB, ftr=FTR_SOB),
    dict(tag="MG0", path="SOB1/Lieberman.lean", name="formB_lieberman_structure", count=1,
         old="t * gL' a0 t / gL a0 t ≤ 2 := by", new="t * gL' a0 t / gL a0 t ≤ 3 / 2 := by", hdr=HDR_SOB, ftr=FTR_SOB),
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
        fn = os.path.join(HERE, f"sob1_a3_{t['tag'].lower()}_{kind}.lean")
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
