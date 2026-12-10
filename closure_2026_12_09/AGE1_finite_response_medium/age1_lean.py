"""Writes AGE1.lean (every graded member's row -> its word -> the footing word, after the frozen red team and permutation
null) and AGE1_MUTATE.lean (the alt mover's red-team count changed to 17: the certified NO must then fail), runs both.
Lean checks the bookkeeping, not the numbers. Information only; adopts nothing."""
import os, json, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "age1.json")))
def rows(foot):
    out = []
    for k, g in R["grades"][foot].items():
        if k.startswith("M3"): continue
        lift = int(round(1000 * g["lift"]))
        g10b = "worse" not in str(g["G10b"])
        held = R["redteam_r1"][foot].get(k, 0) if isinstance(R["redteam_r1"][foot], dict) else 0
        out.append((k, lift, g["G10a"] == "PASSES", g10b, bool(g["A6"]), bool(g["G10c_CLOSES"]), held))
    return out
def perm_hits(foot):
    p = R["perm"][foot]; return int(round(p["rate"] * p["n"])) if isinstance(p, dict) else 0
def b(x): return "true" if x else "false"
def write(fn, mutate):
    L = ["-- AGE1 bookkeeping, written by age1_lean.py from age1.json. Lean checks the bookkeeping, not the numbers.",
         "-- row = (lift in milli-dex, G10a passes, G10b not worse than form B, A6, G10c closes, red-team holds of 20)",
         "structure Row where", "  lift : Int", "  g10a : Bool", "  g10b : Bool", "  a6 : Bool", "  closes : Bool", "  held : Nat",
         "def mover (r : Row) : Bool := r.g10a && r.g10b && r.a6 && (decide (r.lift ≥ 100) || r.closes)",
         "def survives (r : Row) (permHits : Nat) : Bool := mover r && decide (r.held ≥ 16) && decide (permHits * 20 < 200)",
         "-- 0 NO, 1 MOVES, 2 CLOSES",
         "def preWord (l : List Row) : Nat := if l.any (fun r => mover r && r.closes) then 2 else if l.any mover then 1 else 0",
         "def word (l : List Row) (ph : Nat) : Nat := if l.any (fun r => survives r ph && r.closes) then 2 else if l.any (fun r => survives r ph) then 1 else 0"]
    for foot in ("canonical", "alt"):
        rs = rows(foot); nm = foot.capitalize()
        if mutate and foot == "alt":
            rs = [(k, l, a, bb, c, d, 17 if (a and bb and c and l >= 100) else h) for (k, l, a, bb, c, d, h) in rs]
        L.append(f"def rows{nm} : List Row := [" + ", ".join(
            f"⟨{l}, {b(a)}, {b(bb)}, {b(c)}, {b(d)}, {h}⟩" for (_, l, a, bb, c, d, h) in rs) + "]")
        L.append(f"theorem count_{foot} : rows{nm}.length = 81 := by decide")
        pre = 1 if foot == "alt" else 0
        L.append(f"theorem pre_{foot} : preWord rows{nm} = {pre} := by decide")
        L.append(f"theorem word_{foot}_NO : word rows{nm} {perm_hits(foot)} = 0 := by decide")
    open(fn, "w").write("\n".join(L) + "\n")
for fn, m in (("AGE1.lean", False), ("AGE1_MUTATE.lean", True)):
    p = os.path.join(HERE, fn); write(p, m)
    r = subprocess.run(["lean", fn], cwd=HERE, capture_output=True, text=True)
    open(p[:-5] + "_lean.out", "w").write((r.stdout + r.stderr)[-3000:] + f"exit {r.returncode}\n")
    print(fn, "exit", r.returncode)
