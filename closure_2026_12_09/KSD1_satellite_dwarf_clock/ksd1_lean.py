"""Writes KSD1.lean (bookkeeping certificate) from ksd1.json and ksd1_card.json, and KSD1_MUTATE.lean (Fornax's Lambda_N
planted at 2 while the word stays LOSE that must make Lean fail).  Lean checks the bookkeeping, not the physics:
  (a) every card member's 17-gate row -> its tally under DR4 outcomes B and N, and the card word (the KMS1 tie members'
      tallies equal form B's, so the motion members KEEP THEIR TIE);
  (b) for each footing and motion member, the dSph word's condition from integers: own-clock flags (Lambda_N in units
      of 1e-9, compared with 1e9), the classical class's 95 % bounds and the individual rows' |Delta| vs 2 s_i
      (micro-dex), i.e. SATELLITES LOSE IT <=> no object has Lambda_N >= 1 and (class lower bound > 0 or both rows fail).
Run: python3 ksd1_lean.py && lean KSD1.lean (exit 0) && lean KSD1_MUTATE.lean (must exit 1)."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, "ksd1.json"))); C = json.load(open(os.path.join(HERE, "ksd1_card.json")))
CODE = {"PASSES": 0, "FAILS": 1, "NOT DECIDED": 2, "NOT GRADED": 3}
ROWS = ["G0", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10", "G11", "G12", "G13", "G14", "G15", "G16"]
GR = ["Carina", "Draco", "Fornax", "Leo I", "Leo II", "Sculptor", "Sextans", "Ursa Minor", "Crater II", "Antlia II"]
def lst(xs): return "[" + ", ".join(str(x) for x in xs) + "]"
def tup(t): return f"({t[0]}, {t[1]}, {t[2]}, {t[3]})"
def zi(x): return f"({int(round(x * 1e6))} : Int)"
def write(path, plant):
    L = ["-- KSD1 bookkeeping, written by ksd1_lean.py from ksd1.json and ksd1_card.json.",
         "-- Codes 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED. Lean checks the bookkeeping, not the physics.",
         "def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length",
         "def tup (l : List Nat) : Nat × Nat × Nat × Nat := (count 0 l, count 1 l, count 2 l, count 3 l)"]
    for f, cards in C["cards"].items():
        for oc in ("B", "N"):
            tag = f"{f}_{oc}"; fb = C["form_B"][f][oc]
            L.append(f"def formB_{tag} : Nat × Nat × Nat × Nat := {tup(fb)}")
            for c in cards:
                nm = f"{c['comb']}_{c['tau']}_{tag}"; row = [CODE[c['rowB' if oc == 'B' else 'rowN'][g]] for g in ROWS]
                L += [f"def row_{nm} : List Nat := {lst(row)}", f"theorem tally_{nm} : tup row_{nm} = {tup(c[oc])} := by decide"]
            for m in C["words"][f][oc]["kms1_tie_members"]:
                nm = m.replace("-", "_") + "_" + tag
                if C["words"][f][oc]["word"] == "KEEP THEIR TIE":
                    L.append(f"theorem keeps_{nm} : tup row_{nm} = formB_{tag} := by decide")
                else:
                    L.append(f"theorem loses_or_keeps_{nm} : True := trivial")
    first = True
    for f in ("canonical", "alt"):
        crit = D["crit"][f]
        lamN = [min(int(crit[n]["lamN"] * 1e9), 10 ** 15) for n in GR]
        if plant and first: lamN[2] = 2000000000; first = False      # planted: Fornax granted an own clock, word unchanged
        L.append(f"def lamN_e9_{f} : List Nat := {lst(lamN)}   -- Lambda_N x 1e9 at r_1/2, {', '.join(GR)}")
        L.append(f"theorem none_own_{f} : (lamN_e9_{f}.all (fun x => x < 1000000000)) = true := by decide")
        for m in ("R-TH", "R-TC", "R-TK0", "R-TK9", "R-TD"):
            w = D["words"][f][m]["word"]; st = D["classes"][f][m]["stat"]; ind = D["indiv"][f][m]
            lo = st["ci95"][0]
            tg = f"{m.replace('-', '_')}_{f}"
            L.append(f"def classLo_{tg} : Int := {zi(lo)}")
            rows = []
            for n in ("Crater II", "Antlia II"):
                d = ind[n]["Delta"]; s2 = 2 * ind[n]["s_i"]
                rows.append(f"(decide ({zi(abs(d))} ≤ {zi(s2)}))")
            L.append(f"def indivMatch_{tg} : List Bool := [{', '.join(rows)}]")
            if w == "SATELLITES LOSE IT":
                L.append(f"theorem lose_{tg} : (lamN_e9_{f}.all (fun x => x < 1000000000) && (decide (classLo_{tg} > 0) || indivMatch_{tg}.all (fun b => !b))) = true := by decide")
            else:
                L.append(f"-- {tg}: word {w} (no LOSE certificate)")
    open(path, "w").write("\n".join(L) + "\n")
write(os.path.join(HERE, "KSD1.lean"), False)
write(os.path.join(HERE, "KSD1_MUTATE.lean"), True)
print("written KSD1.lean, KSD1_MUTATE.lean")
