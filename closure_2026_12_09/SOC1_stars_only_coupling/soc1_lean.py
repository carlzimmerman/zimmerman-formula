"""SOC1: writes SOC1.lean / SOC1_MUTATE.lean from soc1.json (bookkeeping only; Lean checks the counts, not the physics)."""
import os, json
HERE = os.path.dirname(os.path.abspath(__file__)); J = json.load(open(os.path.join(HERE, "soc1.json")))
WORD = {"BEATS FORM B": 0, "MOVES": 1, "TIES": 2}
def body(mut):
    L = ["-- SOC1 bookkeeping, written by soc1_lean.py from soc1.json. Word codes 0 BEATS FORM B, 1 MOVES, 2 TIES.",
         "def word (fstarIdx : Nat) (liftCenti : Int) (closes keeps holdout : Bool) : Nat :=",
         "  if fstarIdx < 20 && liftCenti >= 10 && closes && keeps && holdout then 0",
         "  else if fstarIdx < 20 && liftCenti >= 10 then 1 else 2"]
    for foot in ("canonical", "alt"):
        o = J["OUT"][foot]; T = foot.capitalize()
        g10 = ["true" if g["g10a_word"] == "PASSES" else "false" for g in o["grid"]]
        n = sum(g == "true" for g in g10) - (1 if mut and foot == "canonical" else 0)
        idx = [g["f"] for g in o["grid"]].index(o["fstar"]); lift = int(round(100 * o["lift"] - 0.5)) if o["lift"] > 0 else int(round(100 * o["lift"]))
        L += [f"def g10a{T} : List Bool := [{', '.join(g10)}]",
              f"theorem grid_size_{foot} : g10a{T}.length = 21 := by decide",
              f"theorem g10a_passing_{foot} : (g10a{T}.filter id).length = {n} := by decide",
              f"-- f_g* = {o['fstar']} (grid index {idx}); HUD lift {o['lift']:+.3f} dex (floored to {lift} centidex); G10c closes {o['closes']}; GD {o['best']['GD']}; hold-out {o['holdout_ok']}",
              f"theorem word_{foot} : word {idx} {lift} {str(o['closes']).lower()} {str(o['best']['GD']).lower()} {str(o['holdout_ok']).lower()} = {WORD[o['word']]} := by decide"]
    return "\n".join(L) + "\n"
open(os.path.join(HERE, "SOC1.lean"), "w").write(body(False)); open(os.path.join(HERE, "SOC1_MUTATE.lean"), "w").write(body(True))
print("written SOC1.lean, SOC1_MUTATE.lean")
