"""Writes KMS1.lean (bookkeeping certificate from kms1.json: every member's row -> tally under outcomes B and N, form
B's tallies, and each word's condition) and KMS1_MUTATE.lean (one member's N tally planted at 12/3/2/0 while its row is
unchanged, which must make Lean fail).  Lean checks the bookkeeping, not the physics.
Run: python3 kms1_lean.py && lean KMS1.lean (exit 0) && lean KMS1_MUTATE.lean (must exit 1)."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "kms1.json")))
CODE = {"PASSES": 0, "FAILS": 1, "NOT DECIDED": 2, "NOT GRADED": 3}
ROWS = ["G0", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10", "G11", "G12", "G13", "G14", "G15", "G16"]
WC = {"BEATS FORM B": "beats", "TIES": "ties", "NO MEMBER BEATS FORM B": "none"}
def lst(xs): return "[" + ", ".join(str(x) for x in xs) + "]"
def tup(t): return f"({t[0]}, {t[1]}, {t[2]}, {t[3]})"
def write(path, plant):
    L = ["-- KMS1 bookkeeping, written by kms1_lean.py from kms1.json. Codes 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED.",
         "-- Lean checks rows -> tallies and the words' conditions against form B's tally under the same outcome, not the physics.",
         "def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length",
         "def tup (l : List Nat) : Nat × Nat × Nat × Nat := (count 0 l, count 1 l, count 2 l, count 3 l)",
         "def better (t f : Nat × Nat × Nat × Nat) : Bool := t.1 > f.1 && t.2.1 ≤ f.2.1"]
    first = True
    for f, cards in R["cards"].items():
        for oc in ("B", "N"):
            fb = R["form_B"][f][oc]; tag = f"{f}_{oc}"
            L.append(f"def formB_{tag} : Nat × Nat × Nat × Nat := {tup(fb)}")
            names = []
            for c in cards:
                nm = f"{c['comb']}_{c['tau']}_{tag}"; names.append(nm)
                row = [CODE[c["out"][oc]["row"][g]] for g in ROWS]; t = list(c["out"][oc]["tally"])
                if plant and first and oc == "N": t = [12, 3, 2, 0]; first = False
                L += [f"def row_{nm} : List Nat := {lst(row)}",
                      f"theorem tally_{nm} : tup row_{nm} = {tup(t)} := by decide"]
            L.append(f"def tallies_{tag} : List (Nat × Nat × Nat × Nat) := [" + ", ".join(f"tup row_{n}" for n in names) + "]")
            w = WC[R["words"][f][oc]["word"]]
            if w == "beats": L.append(f"theorem word_{tag} : (tallies_{tag}.any (fun t => better t formB_{tag})) = true := by decide")
            elif w == "ties":
                L.append(f"theorem word_{tag}_nobeat : (tallies_{tag}.all (fun t => !better t formB_{tag})) = true := by decide")
                L.append(f"theorem word_{tag}_tie : (tallies_{tag}.any (fun t => t == formB_{tag})) = true := by decide")
            else:
                L.append(f"theorem word_{tag}_nobeat : (tallies_{tag}.all (fun t => !better t formB_{tag})) = true := by decide")
                L.append(f"theorem word_{tag}_notie : (tallies_{tag}.all (fun t => t != formB_{tag})) = true := by decide")
    open(path, "w").write("\n".join(L) + "\n")
write(os.path.join(HERE, "KMS1.lean"), False)
write(os.path.join(HERE, "KMS1_MUTATE.lean"), True)
print("written KMS1.lean, KMS1_MUTATE.lean")
