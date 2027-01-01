"""PRG1 mutation twins: each altered statement of PRG1.lean, alone in a copy, must be REFUSED by Lean (proof unchanged).
    python3 -B lean_mutate.py        writes PRG1_MUTATE.lean (the last copy) and prints one line per twin; exit 0 only if all fail."""
import pathlib, sys
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lean_check as C
SRC = (HERE / "PRG1.lean").read_text()
TWINS = [
    ("los_linear", "- (b1 * n1 + b2 * n2 + b3 * n3) := by", "+ (b1 * n1 + b2 * n2 + b3 * n3) := by"),
    ("los_at_sun", "(g3 - g3) * n3 = 0", "(g3 - g1) * n3 = 0"),
    ("parallax_band", "1 / (p + s) < 1 / p ∧ 1 / p < 1 / (p - s)", "1 / (p - s) < 1 / p ∧ 1 / p < 1 / (p + s)"),
    ("slab_identity", "Sig = K / (2 * Real.pi * G)", "Sig = K / (4 * Real.pi * G)"),
    ("forecast_10yr", "Real.sqrt (10 / 20) < 0.18", "Real.sqrt (10 / 20) < 0.17"),
    ("forecast_5yr", "Real.sqrt (10 / 15) < 0.37", "Real.sqrt (10 / 15) < 0.36"),
    ("shk_term_falls", "v ^ 2 / d2 * f < v ^ 2 / d1 * f", "v ^ 2 / d1 * f < v ^ 2 / d2 * f"),
    ("power_grows", "lam ≤ lam + (D / s) ^ 2", "lam + (D / s) ^ 2 ≤ lam"),
    ("min_gap_le", "min (min g1 g2) (min g3 g4) ≤ g1 ∧", "g1 ≤ min (min g1 g2) (min g3 g4) ∧"),
    ("band_blocks", "(hb : gap ≤ sb)", "(hb : sb ≤ gap)"),
    ("needed_suffices", "(h : sm < Real.sqrt (gap ^ 2 - sb ^ 2))", "(h : sm < Real.sqrt (gap ^ 2))"),
]
allfail = True
for name, old, new in TWINS:
    assert SRC.count(old) == 1, name
    p = HERE / "PRG1_MUTATE.lean"; p.write_text(SRC.replace(old, new))
    code, out, bad, axioms, n = C.run(p)
    refused = code != 0 and len(bad) > 0
    allfail &= refused
    print(f"{'REFUSED (as it must)' if refused else 'ACCEPTED (BAD)'}: {name}  exit {code}, error lines {len(bad)}", flush=True)
print("ALL TWINS REFUSED" if allfail else "SOME TWIN ACCEPTED")
sys.exit(0 if allfail else 1)
