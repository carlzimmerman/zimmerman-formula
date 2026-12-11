"""SOB1 addendum A6 MUTATE twins (FROZEN_CRITERIA_A6.md, section MUTATE).

Run from fable_independent_2026/lean_2026:  python3 ../../closure_2026_12_10/SOB1_sobolev_box/sob1_a6_mutate.py [TAG ...]

Each twin copies a theorem block verbatim from the library, renames it, and writes a CONTROL copy (unchanged) and a
MUTANT copy (statement mutated, proof unchanged); each is compiled with `lake env lean`.
Prediction (frozen before any A6 Lean): every control exits 0, every mutant exits != 0.

  M-lim:    unique_R3 without w -> 0 at infinity (false: u2 = u1 + 1).
  M-strict: unique_R3 without strict monotonicity (false: A = 0, rho = 0, u1 = 0, u2 a bump).
  M-eps:    unique_R3 with eps > 0 weakened to eps >= 0 (proof expected to fail; truth not claimed).
"""
import os
import subprocess

HERE = os.path.relpath(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "sob1_a6_mutate.out")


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
HDR_U = ("import SOB1\n\nopen MeasureTheory Real Set Filter Topology Metric\n\nnamespace SOB1.R3U\n\n"
         "open SOB1.R3 (E3 vB vB_pos)\n\n")
FTR_U = "\nend SOB1.R3U\n"
TWINS = [
    dict(tag="MLIM", path="SOB1/Unique.lean", name="unique_R3", count=1,
         old="    (hlim : Tendsto (fun x => u1 x - u2 x) (cocompact E3) (𝓝 0))\n", new="", hdr=HDR_U, ftr=FTR_U),
    dict(tag="MSTRICT", path="SOB1/Unique.lean", name="unique_R3", count=1,
         old="    (hstrict : ∀ p q : D3, (p - q) (A p - A q) = 0 → p = q)\n", new="", hdr=HDR_U, ftr=FTR_U),
    dict(tag="MEPS", path="SOB1/Unique.lean", name="unique_R3", count=1,
         old="(hε : 0 < ε)", new="(hε : 0 ≤ ε)", hdr=HDR_U, ftr=FTR_U),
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
        fn = os.path.join(HERE, f"sob1_a6_{t['tag'].lower()}_{kind}.lean")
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
