"""SOB1 MUTATE twins (FROZEN_CRITERIA.md section 6).

Run from fable_independent_2026/lean_2026:  python3 ../../closure_2026_12_10/SOB1_sobolev_box/sob1_mutate.py

Each twin copies a theorem block verbatim from the library, renames it, and writes a CONTROL copy (unchanged) and a
MUTANT copy (statement mutated, proof unchanged); each is compiled with `lake env lean`.
Prediction (frozen in the criteria before any Lean): every control exits 0, every mutant exits != 0.

  M-C: Phi0_lower (the coercive lower bound behind aqual_exists) with the profile replaced by 0 (the functional
       becomes the constant 0). The library proves the consequence: SOB1.Box.no_min_zero_profile (no minimiser).
  M-V: Coef.Pf_strict_mid (the strict midpoint convexity behind aqual_unique) for the flat non-convex profile
       Pflat(w) = min(1, max(0, |w| - 1)). The library proves the consequence: SOB1.Box.flat_not_convex and
       SOB1.Box.flat_two_minimisers (two distinct minimisers).
"""
import os
import subprocess

HERE = os.path.relpath(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "sob1_mutate.out")


def block(path, name):
    src = open(path).read()
    i = src.index(f"theorem {name} ")
    j = len(src)
    for pat in ("\n/--", "\ntheorem ", "\nend ", "\n/-!", "\nnoncomputable def "):
        k = src.find(pat, i + 1)
        if k != -1:
            j = min(j, k)
    return src[i:j].rstrip() + "\n"


HDR_F = ("import SOB1\n\nopen MeasureTheory Real Set Filter Topology\n\nnamespace SOB1\n\nnamespace Box\n\n"
         "variable {n : ℕ} (B : Box n) (K : Coef)\n\n")
FTR_F = "\nend Box\n\nend SOB1\n"
HDR_P = ("import SOB1\n\nopen Set DRV1 DRV1.LAT\n\nnamespace SOB1\n\n"
         "variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]\n\nnamespace Coef\n\nvariable (K : Coef)\n\n")
FTR_P = "\nend Coef\n\nend SOB1\n"
TWINS = [
    dict(tag="MC", path="SOB1/Functional.lean", name="Phi0_lower", hdr=HDR_F, ftr=FTR_F,
         old="≤ B.Phi0 K y := by", new="≤ (0 : ℝ) := by"),
    dict(tag="MV", path="SOB1/Pointwise.lean", name="Pf_strict_mid", hdr=HDR_P, ftr=FTR_P,
         old="K.Pf ((1 / 2 : ℝ) • (a + b)) < (K.Pf a + K.Pf b) / 2",
         new="SOB1.Box.Pflat ((1 / 2 : ℝ) • (a + b)) < (SOB1.Box.Pflat a + SOB1.Box.Pflat b) / 2"),
]

lines = []
ok_all = True
for t in TWINS:
    b = block(t["path"], t["name"]).replace(f"theorem {t['name']} ", f"theorem {t['name']}_twin ", 1)
    assert b.count(t["old"]) == 1, (t["tag"], "old text not unique")
    res = {}
    for kind, body in (("control", b), ("mutant", b.replace(t["old"], t["new"]))):
        fn = os.path.join(HERE, f"sob1_{t['tag'].lower()}_{kind}.lean")
        open(fn, "w").write(t["hdr"] + body + t["ftr"])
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
