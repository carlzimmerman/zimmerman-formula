"""SOB1 addendum A2 MUTATE twins (FROZEN_CRITERIA_A2.md, section MUTATE).

Run from fable_independent_2026/lean_2026:  python3 ../../closure_2026_12_10/SOB1_sobolev_box/sob1_a2_mutate.py [TAG ...]

Each twin copies a theorem block verbatim from the library, renames it, and writes a CONTROL copy (unchanged) and a
MUTANT copy (statement mutated, proof unchanged); each is compiled with `lake env lean`.
Prediction (frozen before any A2 Lean): every control exits 0, every mutant exits != 0.

  M-T:   the H^2 identity (miranda_talenti, the norm half of poisson_H2) with the weight lambda_k^2 replaced by
         lambda_k: sum_{i,j} ||D2_ij||^2 = sum_k lambda_k c_k(u)^2 in place of ||f||^2.
  M-lam: nirenberg_bound with 0 < lambda weakened to 0 <= lambda (stage R2).
"""
import os
import subprocess

HERE = os.path.relpath(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "sob1_a2_mutate.out")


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
TWINS = [
    dict(tag="MLAM", path="SOB1/NirBound.lean", name="nirenberg_bound", count=1,
         old="(hlam : 0 < lam)", new="(hlam : 0 ≤ lam)", hdr=HDR_CUT, ftr=FTR_CUT),
    dict(tag="MT", path="SOB1/Poisson.lean", name="miranda_talenti", count=1,
         old="‖B.D2 f i j‖ ^ 2 = ‖f‖ ^ 2 := by",
         new="‖B.D2 f i j‖ ^ 2 = ∑' k, B.lam k * (inner ℝ (B.phiL k) (B.U (B.poissonSol f))) ^ 2 := by"),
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
        fn = os.path.join(HERE, f"sob1_a2_{t['tag'].lower()}_{kind}.lean")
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
