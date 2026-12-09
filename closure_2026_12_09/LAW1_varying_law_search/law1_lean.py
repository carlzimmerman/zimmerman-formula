"""Writes LAW1.lean (the ghost-lemma core, proved over R with Mathlib, plus the bookkeeping certificate of every frozen
card in law1_main.json) and LAW1_MUTATE.lean (a planted 12/3/2/0 card, which must make the no-beat theorem fail).
Lean checks the lemma and the bookkeeping, not the physics."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "law1_main.json")))
ROWS = ["G0", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10", "G11", "G12", "G13", "G14", "G15", "G16"]
CODE = {"PASSES": 0, "FAILS": 1, "NOT DECIDED": 2, "NOT GRADED": 3}
LEMMA = open(os.path.join(HERE, "law1_lemma.lean.in")).read()
def lst(xs): return "[" + ", ".join(str(x) for x in xs) + "]"
def write(path, plant):
    L = ["import Mathlib", "", "namespace LAW1", "", LEMMA, "",
         "-- Bookkeeping: codes 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED.",
         "def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length",
         "def tallyOf (l : List Nat) : Nat × Nat × Nat × Nat := (count 0 l, count 1 l, count 2 l, count 3 l)",
         "-- beats: more PASSES than the reference and no more FAILS",
         "def beats (t r : Nat × Nat × Nat × Nat) : Bool := t.1 > r.1 && t.2.1 ≤ r.2.1"]
    for f, v in R["footings"].items():
        F = f.capitalize()
        rows = [[CODE[c["row"][g]] for g in ROWS] for c in v["cards"].values()]
        if plant: rows = [[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 2, 2] + []] + rows   # a planted 12/3/2/0 card
        tl = [c["tally"] for c in v["cards"].values()]
        L += [f"def cards{F} : List (List Nat) := [" + ", ".join(lst(r) for r in rows) + "]",
              f"def tallies{F} : List (Nat × Nat × Nat × Nat) := [" + ", ".join(f"({a}, {b}, {c}, {d})" for a, b, c, d in tl) + "]",
              f"theorem rows17_{f} : cards{F}.all (fun r => r.length == 17) = true := by decide",
              f"theorem tallies_match_{f} : (cards{F}.drop {1 if plant else 0}).map tallyOf = tallies{F} := by decide",
              f"theorem no_card_beats_formB_{f} : cards{F}.all (fun r => !beats (tallyOf r) (10, 5, 2, 0)) = true := by decide",
              f"theorem no_card_beats_seed_{f} : cards{F}.all (fun r => !beats (tallyOf r) (11, 4, 2, 0)) = true := by decide",
              f"theorem no_card_passes_all_{f} : cards{F}.all (fun r => (tallyOf r).1 != 17) = true := by decide"]
        k0 = v["controls"]
        L += [f"theorem k0_{f} : ({k0['formB'][0]}, {k0['formB'][1]}, {k0['formB'][2]}, {k0['formB'][3]}) = ((10, 5, 2, 0) : Nat × Nat × Nat × Nat) ∧ "
              f"({k0['seed'][0]}, {k0['seed'][1]}, {k0['seed'][2]}, {k0['seed'][3]}) = ((11, 4, 2, 0) : Nat × Nat × Nat × Nat) ∧ {k0['mutate_search_five']} = 0 := by decide"]
    L += ["", "end LAW1", "", "#print axioms LAW1.law1_bounded_convex_mono_const"]
    open(path, "w").write("\n".join(L) + "\n")
write(os.path.join(HERE, "LAW1.lean"), False)
write(os.path.join(HERE, "LAW1_MUTATE.lean"), True)
print("written LAW1.lean, LAW1_MUTATE.lean")
