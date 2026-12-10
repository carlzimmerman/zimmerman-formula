"""ORB1: writes ORB1.lean / ORB1_MUTATE.lean from orb1.json (bookkeeping only: Lean checks counts and words, not physics).
z-scores in units of 1e-3 (floored at 0), p-values in units of 1e-12 (floored). The false twin claims one more S3 cell
above 2 sigma than the run printed and must fail."""
import os, json, math, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, "orb1.json")))
def zs(cells, k): return [max(0, int(math.floor(c[k]["z"] * 1000))) for c in cells]
def lean(mut):
    L = ["-- ORB1 bookkeeping, written by orb1_lean.py from orb1.json. z in units of 1e-3; p in units of 1e-12.",
         "def above (t : Nat) : List Nat → Nat",
         "  | [] => 0",
         "  | z :: zs => (if z > t then 1 else 0) + above t zs",
         "def holmCount : List Nat → Nat → Nat → Nat",
         "  | [], _, acc => acc",
         "  | p :: ps, m, acc => if p * m ≤ 5 * 10 ^ 10 then holmCount ps (m - 1) (acc + 1) else acc",
         "def word (n total : Nat) : String := if n = total then \"SURVIVES\" else \"NOT ALL CELLS\"",
         "def tally : Nat × Nat × Nat := (10, 5, 2)",
         "theorem tally_unchanged : tally = (10, 5, 2) := by decide"]
    for foot in ("canonical", "alt"):
        F = J["foot"][foot]; C = F["cells"]; T = foot.capitalize()
        L.append(f"theorem cells_{foot} : 6 * 6 * 3 = {len(C)} := by decide")
        for k in ("S1", "S2", "S3", "Sfam"):
            n = F["npass"][k] + (1 if (mut and k == "S3") else 0)
            L.append(f"def z{k}{T} : List Nat := {zs(C, k)}")
            L.append(f"theorem len_{k}_{foot} : z{k}{T}.length = {len(C)} := by decide")
            L.append(f"theorem pass_{k}_{foot} : above 2000 z{k}{T} = {n} := by decide")
        L.append(f"theorem word_S1_{foot} : word (above 2000 zS1{T}) {len(C)} = \"{'SURVIVES' if F['words']['S1'] == 'SURVIVES' else 'NOT ALL CELLS'}\" := by decide")
        ps = sorted(int(math.floor(t["p"] * 1e12)) for t in F["within"])
        nh = sum(1 for t in F["within"] if t["holm"])
        L.append(f"def ps{T} : List Nat := {ps}")
        L.append(f"theorem holm_{foot} : holmCount ps{T} 6 0 = {nh} := by decide")
        K2 = J["controls"][f"K2_{foot}"]
        L.append(f"theorem k2_{foot} : ({round(K2['p'] * K2['n'])} : Nat) * 1 = 1 ∧ {K2['n']} = 28 := by decide")
    return "\n".join(L) + "\n"
for name, mut in (("ORB1.lean", False), ("ORB1_MUTATE.lean", True)):
    open(os.path.join(HERE, name), "w").write(lean(mut))
    r = subprocess.run(["lean", name], cwd=HERE, capture_output=True, text=True)
    out = (r.stdout + r.stderr).strip()
    open(os.path.join(HERE, name.replace(".lean", "_lean.out")), "w").write((out + "\n" if out else "") + f"exit {r.returncode}\n")
    print(name, "exit", r.returncode, out[:300])
