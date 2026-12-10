"""SOB1 addendum A1 MUTATE twins (FROZEN_CRITERIA_A1.md section 5).

Run from fable_independent_2026/lean_2026:  python3 ../../closure_2026_12_10/SOB1_sobolev_box/sob1_a1_mutate.py

Each twin copies a theorem block verbatim from the library, renames it, and writes a CONTROL copy (unchanged) and a
MUTANT copy (statement mutated, proof unchanged); each is compiled with `lake env lean`.
Prediction (frozen before any A1 Lean): every control exits 0, every mutant exits != 0.

  M-K: sigma_complete with the constant dropped (the hypothesis only for indices k_j >= 1 in every cosine coordinate).
       The library proves the mutated statement FALSE: SOB1.Box.mk_witness (the constant is nonzero and orthogonal to
       every all-cosine mode with all indices >= 1).
  M-W: ell_weight_zero (the transfer step R3) with the sine weight w_sigma replaced by the constant 1. The proof needs
       the weight to lie in S_sigma; 1 does not when a coordinate is sine, so the proof route breaks.
"""
import os
import subprocess

HERE = os.path.relpath(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "sob1_a1_mutate.out")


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
TWINS = [
    dict(tag="MK", path="SOB1/Complete.lean", name="sigma_complete", count=1,
         old="(h : ∀ k : Mode n, ∫ x, B.rawMode σ k x * f x ∂B.μ = 0) : f = 0 := by",
         new="(h : ∀ k : Mode n, (∀ j, σ j = false → 1 ≤ k j) → ∫ x, B.rawMode σ k x * f x ∂B.μ = 0) : f = 0 := by"),
    dict(tag="MW", path="SOB1/Complete.lean", name="ell_weight_zero", count=3,
         old="B.modeC σ (k0 σ)", new="(1 : C(B.X, ℝ))"),
]

lines = []
ok_all = True
for t in TWINS:
    b = block(t["path"], t["name"]).replace(f"theorem {t['name']} ", f"theorem {t['name']}_twin ", 1)
    assert b.count(t["old"]) == t["count"], (t["tag"], "old text count", b.count(t["old"]))
    res = {}
    for kind, body in (("control", b), ("mutant", b.replace(t["old"], t["new"]))):
        fn = os.path.join(HERE, f"sob1_a1_{t['tag'].lower()}_{kind}.lean")
        open(fn, "w").write(HDR + body + FTR)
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
