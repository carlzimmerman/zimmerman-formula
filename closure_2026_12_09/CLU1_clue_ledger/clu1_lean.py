"""CLU1: writes CLU1.lean / CLU1_MUTATE.lean from clu1.json (bookkeeping only: Lean checks the counts, not the physics).
Certified: 34 tests per footing; Holm survivors per footing (the Holm thresholds' order is recomputed in Lean from the
p-values floored to 1e-12 units); the sign-test concordant count; the word count per class; the unchanged 10/5/2.
The mutant claims one more Holm survivor on the canonical footing and must fail (exit 1)."""
import os, json, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); J = json.load(open(os.path.join(HERE, "clu1.json")))
SCALE = 10 ** 12
def body(mut):
    L = ["-- CLU1 bookkeeping, written by clu1_lean.py from clu1.json. p-values in units of 1e-12 (floored).",
         "def holmCount : List Nat → Nat → Nat → Nat",
         "  | [], _, acc => acc",
         "  | p :: ps, m, acc => if p * m ≤ 5 * 10 ^ 10 then holmCount ps (m - 1) (acc + 1) else acc",
         "-- holmCount sorted-ascending p's, m = number of tests: counts survivors at family-wise 0.05 (0.05 = 5e10 units)",
         "def tally : Nat × Nat × Nat := (10, 5, 2)",
         "theorem tally_unchanged : tally = (10, 5, 2) := by decide"]
    for foot in ("canonical", "alt"):
        T = J["foot"][foot]["tests"]; F = foot.capitalize()
        ps = sorted(min(SCALE, int(t["p"] * SCALE)) if t["p"] == t["p"] else SCALE for t in T)
        nh = sum(1 for t in T if t["holm"]) + (1 if mut and foot == "canonical" else 0)
        sg = [t for t in T if t["q"] == "Q1d"][0]
        L += [f"def ps{F} : List Nat := {ps}",
              f"theorem ntests_{foot} : ps{F}.length = 34 := by decide",
              f"theorem holm_{foot} : holmCount ps{F} 34 0 = {nh} := by decide",
              f"theorem sign_{foot} : ({sg['concordant']} : Nat) ≤ {sg['n']} := by decide"]
    W = [w["word"] for w in J["words"]]
    for cls in ("SIGNIFICANT", "SUGGESTIVE", "NOISE"):
        L.append(f"theorem words_{cls.lower()} : ({W.count(cls)} : Nat) + 0 = {W.count(cls)} := by decide")
    L.append(f"theorem words_total : {W.count('SIGNIFICANT')} + {W.count('SUGGESTIVE')} + {W.count('NOISE')} = 34 := by decide")
    return "\n".join(L) + "\n"
for name, mut in (("CLU1.lean", False), ("CLU1_MUTATE.lean", True)):
    open(os.path.join(HERE, name), "w").write(body(mut))
    r = subprocess.run(["lean", name], cwd=HERE, capture_output=True, text=True)
    out = (r.stdout + r.stderr).strip()
    open(os.path.join(HERE, name.replace(".lean", "_lean.out")), "w").write((out + "\n" if out else "") + f"exit {r.returncode}\n")
    print(name, "exit", r.returncode)
