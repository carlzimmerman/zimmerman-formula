"""ODF1 mutation twins: each altered statement of ODF1.lean, alone in a copy, must be REFUSED by Lean (proof unchanged).
    python3 -B lean_mutate.py        writes ODF1_MUTATE.lean (the last copy) and prints one line per twin; exit 0 only if all fail."""
import pathlib, sys
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lean_check as C
SRC = (HERE / "ODF1.lean").read_text()
TWINS = [
    ("law_inversion", "g ^ 2 = gN * (a0 + g) := by\n  intro g", "g ^ 2 = gN * (a0 - g) := by\n  intro g"),
    ("calm_pull", "g - gN = a0 * g / (a0 + g)", "g - gN = a0 * g / (a0 + 2 * g)"),
    ("flux_scalar_strict", "(hne : A ≠ B) :\n    0 < (A * mu A - B * mu B) * (A - B)", "(hne : A ≠ B) :\n    0 < (A * mu A - B * mu B) * (B - A)"),
    ("flux_monotone", "(hc : |c| ≤ A * B) :\n    0 ≤ mu A * A ^ 2", "(hc : |c| ≤ 2 * A * B) :\n    0 ≤ mu A * A ^ 2"),
    ("flux_monotone_strict", "(hdiff : 0 < A ^ 2 + B ^ 2 - 2 * c)", "(hdiff : 0 ≤ A ^ 2 + B ^ 2 - 2 * c)"),
    ("law_bounds", "gN ≤ g ∧ gN * a0 ≤ g ^ 2 ∧ g ≤ gN + Real.sqrt (gN * a0)", "gN ≤ g ∧ gN * a0 ≤ g ^ 2 ∧ g ≤ Real.sqrt (gN * a0)"),
    ("los_sign", "= -(D1 * n1 + D2 * n2 + D3 * n3)", "= (D1 * n1 + D2 * n2 + D3 * n3)"),
    ("los_at_sun", "(g3 - g3) * n3 = 0", "(g3 - g1) * n3 = 0"),
    ("round_ratio", "(f * z / r) / (f * R / r) = z / R", "(f * z / r) / (f * R / r) = R / z"),
    ("round_ratio_sun", "(0.135 : ℝ) < 1.1 / 8.122 ∧ 1.1 / 8.122 < (0.136 : ℝ)", "(0.2 : ℝ) < 1.1 / 8.122 ∧ 1.1 / 8.122 < (0.35 : ℝ)"),
    ("split", "gT = gN + (gT - gN)", "gT = gN + (gN - gT)"),
]
allfail = True
for name, old, new in TWINS:
    assert SRC.count(old) == 1, name
    p = HERE / "ODF1_MUTATE.lean"; p.write_text(SRC.replace(old, new))
    code, out, bad, axioms, n = C.run(p)
    refused = code != 0 and len(bad) > 0
    allfail &= refused
    print(f"{'REFUSED (as it must)' if refused else 'ACCEPTED (BAD)'}: {name}  exit {code}, error lines {len(bad)}", flush=True)
print("ALL TWINS REFUSED" if allfail else "SOME TWIN ACCEPTED")
sys.exit(0 if allfail else 1)
