"""SOB1 addendum A9 MUTATE twins (FROZEN_CRITERIA_A9.md, section Hygiene and MUTATE).

Run from fable_independent_2026/lean_2026:  python3 ../../closure_2026_12_10/SOB1_sobolev_box/sob1_a9_mutate.py [TAG ...]

Each twin copies a theorem block verbatim from the library, renames it, and writes a CONTROL copy (unchanged) and a
MUTANT copy (statement mutated, proof unchanged); each is compiled with `lake env lean`.
Prediction (frozen before any A9 Lean): every control exits 0, every mutant exits != 0.

  M-bound: bound3 without w > 0 a.e. (proof expected to fail).
  M-local: local_L2 with 16 a0^2 -> a0^2 (false at a = 0, |b| = 2 a0).
  M-cut:   cutoff_mem without tsupport psi in Omega (proof expected to fail).
  M-minty: minty_local without monotonicity (proof expected to fail).
  M-hardy: hardy_critical with value 1 -> 1/2 (false).
Beside the frozen list (added at the result, not frozen):
  M-pw:    exists_weak_local without the named Prop PoincareWirtinger (proof expected to fail).
"""
import os
import subprocess
import sys

HERE = os.path.relpath(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "sob1_a9_mutate.out")


def block(path, name):
    src = open(path).read()
    i = src.index(f"theorem {name} ")
    j = len(src)
    for pat in ("\n/--", "\ntheorem ", "\nend ", "\n/-!", "\nnoncomputable def ", "\ndef ", "\nomit ",
                "\nstructure ", "\nsection "):
        k = src.find(pat, i + 1)
        if k != -1:
            j = min(j, k)
    return src[i:j].rstrip() + "\n"


OPEN = "import SOB1\n\nopen MeasureTheory Real Set Filter Topology\n\nnamespace SOB1.GL\n\n"
FTR = "\nend SOB1.GL\n"
HDR_B = OPEN + "variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]\n\n"
HDR_G = OPEN + "variable {n : ℕ}\n\nopen SOB1 (Pt Vec Box)\nopen ELV1.D3 (pdi IsTestU)\n\n"
HDR_M = OPEN + ("variable {α : Type*} [MeasurableSpace α] {ν : Measure α} {E : Type*} [NormedAddCommGroup E]\n"
                "  [InnerProductSpace ℝ E]\n\n")
HDR_F = OPEN + "variable {n : ℕ}\n\nopen SOB1 (Pt Vec Box Coef)\nopen ELV1.D3 (pdi IsTestU)\n\n"
TWINS = [
    dict(tag="MBOUND", path="SOB1/Glue.lean", name="bound3", count=1,
         old="\n    (hw : ∀ᵐ x ∂μ, 0 < wt κ a0 (a x)) :", new=" :", hdr=HDR_B),
    dict(tag="MLOCAL", path="SOB1/Glue.lean", name="local_L2", count=1,
         old="+ 16 * a0 ^ 2 := by", new="+ a0 ^ 2 := by", hdr=HDR_B),
    dict(tag="MCUT", path="SOB1/Glue.lean", name="cutoff_mem", count=1,
         old="(hψ : IsTestU Ω ψ)", new="(hψ : ContDiff ℝ 1 ψ ∧ HasCompactSupport ψ)", hdr=HDR_G),
    dict(tag="MMINTY", path="SOB1/Glue.lean", name="minty_local", count=1,
         old="\n    (hmono : ∀ x p q, 0 ≤ inner ℝ (T x p - T x q) (p - q))", new="", hdr=HDR_M),
    dict(tag="MHARDY", path="SOB1/Glue.lean", name="hardy_critical", count=1,
         old="= 1 ∧\n      Real.log (L / 1)", new="= 1 / 2 ∧\n      Real.log (L / 1)", hdr=HDR_B),
    dict(tag="MPW", path="SOB1/Glue2.lean", name="exists_weak_local", count=1,
         old="(hPW : PoincareWirtinger n) ", new="", hdr=HDR_F),
]
if len(sys.argv) > 1:
    TWINS = [t for t in TWINS if t["tag"] in sys.argv[1:]]

lines = []
ok_all = True
for t in TWINS:
    b = block(t["path"], t["name"]).replace(f"theorem {t['name']} ", f"theorem {t['name']}_twin ", 1)
    assert b.count(t["old"]) == t["count"], (t["tag"], "old text count", b.count(t["old"]))
    res = {}
    for kind, body in (("control", b), ("mutant", b.replace(t["old"], t["new"]))):
        fn = os.path.join(HERE, f"sob1_a9_{t['tag'].lower()}_{kind}.lean")
        open(fn, "w").write(t["hdr"] + body + FTR)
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
