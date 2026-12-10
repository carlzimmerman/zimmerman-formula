"""ELV2 MUTATE twins (FROZEN_CRITERIA.md H4).

Run from fable_independent_2026/lean_2026:  python3 ../../closure_2026_12_10/ELV2_3d_uniqueness/elv2_mutate.py

For each twin the theorem block is copied verbatim from the library, renamed, and written twice: a CONTROL copy
(unchanged statement) and a MUTANT copy (statement mutated, proof unchanged). Each copy is compiled with
`lake env lean`. Prediction (frozen before any Lean): every control exits 0, every mutant exits != 0.

  M1: JB_strictMono with the non-monotone flux Jbad(v) = v / (1 + |v|^2) in place of form B's J_B.
      The library also proves the mutant claim false (`ELV2.bad_not_strictMono`).
  M2: formB_strong_unique with the boundary condition phi1 = phi2 on the boundary dropped.
      The library also proves the mutant claim false (`ELV2.no_bc_not_unique`).
  M3: weak_unique with the strict-monotonicity hypothesis dropped (no library counter-proof promised).
"""
import os
import subprocess

HERE = os.path.relpath(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "elv2_mutate.out")


def block(path, name):
    src = open(path).read()
    i = src.index(f"theorem {name} ")
    j = len(src)
    for pat in ("\n/--", "\ntheorem ", "\nend ELV2", "\n/-!"):
        k = src.find(pat, i + 1)
        if k != -1:
            j = min(j, k)
    return src[i:j].rstrip() + "\n"


HDR_U = "open Set Filter Topology MeasureTheory Finset\n\nnamespace ELV2\n\nvariable {n : ℕ}\n\n"
# Monotone.lean imports no measure theory: its twin opens only Finset (D3: the first run used HDR_U for M1 too)
HDR_M = "open Finset\n\nnamespace ELV2\n\nvariable {n : ℕ}\n\n"
TWINS = [
    dict(tag="M1", path="ELV2/Monotone.lean", name="JB_strictMono", imp="import ELV2.Monotone\n\n", hdr=HDR_M,
         old="StrictMonoFlux (n := n) (JB a0)", new="StrictMonoFlux (n := n) Jbad"),
    dict(tag="M2", path="ELV2/Unique.lean", name="formB_strong_unique", imp="import ELV2.Unique\n\n", hdr=HDR_U,
         old="    (hbd : ∀ x ∈ Icc a b, x ∉ openBox a b → φ₁ x = φ₂ x) :\n", new="    :\n"),
    dict(tag="M3", path="ELV2/Unique.lean", name="weak_unique", imp="import ELV2.Unique\n\n", hdr=HDR_U,
         old="    (hJ : StrictMonoFlux J) (hJc : Continuous J)", new="    (hJc : Continuous J)"),
]

lines = []
ok_all = True
for t in TWINS:
    b = block(t["path"], t["name"]).replace(f"theorem {t['name']} ", f"theorem {t['name']}_twin ", 1)
    assert b.count(t["old"]) == 1, (t["tag"], "old text not unique")
    res = {}
    for kind, body in (("control", b), ("mutant", b.replace(t["old"], t["new"]))):
        fn = os.path.join(HERE, f"elv2_{t['tag'].lower()}_{kind}.lean")
        open(fn, "w").write(t["imp"] + t["hdr"] + body + "\nend ELV2\n")
        r = subprocess.run(["lake", "env", "lean", fn], capture_output=True, text=True,
                           env=dict(os.environ, LEAN_NUM_THREADS="2"))
        res[kind] = r.returncode
        errs = [l for l in (r.stdout + r.stderr).splitlines() if "error" in l][:2]
        lines.append(f"{t['tag']} {kind}: exit {r.returncode}" + ("" if not errs else "  | " + " / ".join(e.split(': ', 1)[-1][:110] for e in errs)))
    ok = res["control"] == 0 and res["mutant"] != 0
    ok_all &= ok
    lines.append(f"{t['tag']}: {'AS PREDICTED' if ok else 'MISMATCH'}")
lines.append("ALL AS PREDICTED" if ok_all else "NOT ALL AS PREDICTED")
open(OUT, "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
