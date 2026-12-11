"""SOB1 addendum A4 MUTATE twins (FROZEN_CRITERIA_A4.md, section MUTATE).

Run from fable_independent_2026/lean_2026:  python3 ../../closure_2026_12_10/SOB1_sobolev_box/sob1_a4_mutate.py [TAG ...]

Each twin copies a theorem block verbatim from the library, renames it, and writes a CONTROL copy (unchanged) and a
MUTANT copy (statement mutated, proof unchanged); each is compiled with `lake env lean`.
Prediction (frozen before any A4 Lean): every control exits 0, every mutant exits != 0.

  M-gap:   k_gap with the zero mode allowed (Lam replaced by all of Z^3); false at m = 0.
  M-HT:    torus_HT with the upper bound K^-1 replaced by delta / 2; false.
  M-ghost: km1_mode_T3 with eps > 0 replaced by eps < 0; A > 0 is false for -2/3 < eps < 0.
"""
import os
import subprocess

HERE = os.path.relpath(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "sob1_a4_mutate.out")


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
HDR_TOR = ("import SOB1\n\nopen Real Filter Topology ContinuousLinearMap\n\nnamespace SOB1.Torus\n\n")
FTR_TOR = "\nend SOB1.Torus\n"
TWINS = [
    dict(tag="MGAP", path="SOB1/Torus.lean", name="k_gap", count=1,
         old="(m : Lam) : (2 * π / l) ^ 2 ≤ lamT l m.1", new="(m : Fin 3 → ℤ) : (2 * π / l) ^ 2 ≤ lamT l m",
         hdr=HDR_TOR, ftr=FTR_TOR),
    dict(tag="MHT", path="SOB1/Torus.lean", name="torus_HT", count=1,
         old=": C2 Lam →L[ℂ] C2 Lam) ≤ (K⁻¹ : ℂ) • (1 : C2 Lam →L[ℂ] C2 Lam) := by",
         new=": C2 Lam →L[ℂ] C2 Lam) ≤ (δ / 2 : ℂ) • (1 : C2 Lam →L[ℂ] C2 Lam) := by", hdr=HDR_TOR, ftr=FTR_TOR),
    dict(tag="MGHOST", path="SOB1/Torus.lean", name="km1_mode_T3", count=1,
         old="(he : 0 < eps)", new="(he : eps < 0)", hdr=HDR_TOR, ftr=FTR_TOR),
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
        fn = os.path.join(HERE, f"sob1_a4_{t['tag'].lower()}_{kind}.lean")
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
