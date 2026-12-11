"""SOB1 addendum A8 MUTATE twins (FROZEN_CRITERIA_A8.md, section MUTATE).

Run from fable_independent_2026/lean_2026:  python3 ../../closure_2026_12_10/SOB1_sobolev_box/sob1_a8_mutate.py [TAG ...]

Each twin copies a theorem block verbatim from the library, renames it, and writes a CONTROL copy (unchanged) and a
MUTANT copy (statement mutated, proof unchanged); each is compiled with `lake env lean`.
Prediction (frozen before any A8 Lean): every control exits 0, every mutant exits != 0.

  M-absorb: 2C + D^2 -> C + D^2/2 (false: C = 0, M = D^2).
  M-gauge:  gauge_invariance without int s = 0 (false).
  M-minty:  minty_trick without monotonicity (proof expected to fail).
  M-unif:   uniform_bound_radial with 4/kappa^2 -> 1/kappa^2 (proof expected to fail).
"""
import os
import subprocess

HERE = os.path.relpath(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "sob1_a8_mutate.out")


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
HDR_X = ("import SOB1\n\nopen MeasureTheory Real Set Filter Topology\n\nnamespace SOB1.EX\n\n"
         "open SOB1.R3 (E3)\n\n")
FTR_X = "\nend SOB1.EX\n"
TWINS = [
    dict(tag="MABSORB", path="SOB1/Exhaust.lean", name="absorb", count=1,
         old="M ≤ 2 * C + D ^ 2", new="M ≤ C + D ^ 2 / 2", hdr=HDR_X, ftr=FTR_X),
    dict(tag="MGAUGE", path="SOB1/Exhaust.lean", name="gauge_invariance", count=1,
         old="(h0 : ∫ x, s x ∂μ = 0) ", new="", hdr=HDR_X, ftr=FTR_X),
    dict(tag="MMINTY", path="SOB1/Exhaust.lean", name="minty_trick", count=1,
         old="(hmono : ∀ u v, 0 ≤ inner ℝ (T u - T v) (u - v)) ", new="", hdr=HDR_X, ftr=FTR_X),
    dict(tag="MUNIF", path="SOB1/Exhaust.lean", name="uniform_bound_radial", count=1,
         old="≤ 4 / κ ^ 2 * ∫", new="≤ 1 / κ ^ 2 * ∫", hdr=HDR_X, ftr=FTR_X),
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
        fn = os.path.join(HERE, f"sob1_a8_{t['tag'].lower()}_{kind}.lean")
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
