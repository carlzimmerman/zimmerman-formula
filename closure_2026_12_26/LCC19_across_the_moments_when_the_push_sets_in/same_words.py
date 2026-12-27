"""LCC19: is "word for word" true? Compares the formulas of X1 to X6 and F1 to F7 in LCC19_Statement.lean with LCC18's H1 to H6, F1 to F7 and LCC15's H1, H2 in the neighbouring folders, letter by letter.
Only two things may differ: `Box` carries its home's name, because LCC15's and LCC18's are both open there; and the brackets around the three parts of X6. `Motion` is spelled the same and means the wider class.
Run: python3 -I same_words.py (at once). MUTATE=1 puts one wrong letter into X1, which must be found."""
import os, re, sys
here = os.path.dirname(os.path.abspath(__file__)); up = os.path.dirname(here)
def text(*p): return open(os.path.join(*p), encoding="utf-8").read()
def body(src, name): return re.search(rf"^def {name} : Prop :=(.*?)(?=\n\n|\n/--|\Z)", src, re.S | re.M).group(1).strip()
new, l18, l15 = text(here, "LCC19_Statement.lean"), text(up, "LCC18_flat_sheets_and_one_gravity_wave", "LCC18_Statement.lean"), text(up, "LCC15_worlds_made_of_flat_sheets", "LCC15_Statement.lean")
if os.environ.get("MUTATE"): new = new.replace("∀ s ∈ J, One w K s S S'", "∀ s ∈ J, One w K t S S'", 1)
home = lambda s, h: re.sub(r"(?<![.\w])Box A t", h + ".Box A t", s)
bad = 0
def ask(what, a, b):
    global bad
    ok = a == b; bad += not ok; print(("same   " if ok else "DIFFERS"), what)
for x, h in [("X1", "H1"), ("X2", "H2"), ("X3", "H3"), ("X4", "H4"), ("X5", "H5")] + [(f"F{i}", f"F{i}") for i in range(1, 8)]: ask(f"{x} = LCC18's {h}", body(new, x), home(body(l18, h), "LCC18"))
ask("X6 = LCC18's H6 and LCC15's H1 and LCC15's H2", re.sub(r"\s+", " ", body(new, "X6")), re.sub(r"\s+", " ", f"({home(body(l18, 'H6'), 'LCC18')}) ∧ ({body(l15, 'H1')}) ∧ ({home(body(l15, 'H2'), 'LCC15')})"))
def fields(src, name): return re.search(rf"^structure {name} .*? where\n(.*?)(?=\n\n)", src, re.S | re.M).group(1).split("\n")
old, now = fields(text(up, "LCC13_the_state_fixes_its_own_change", "LCC13_Statement.lean"), "Motion"), fields(new, "Fits")
d = [(a.strip(), b.strip()) for a, b in zip(old, now) if a != b]
ask("`Fits` = LCC13's list but for the clock's rate and the helper (Soft 1 for Soft 2), and `obeys`, which stands in `Motion`", (d, old[len(now):]), ([("N : Soft 2 J S.N ∧ ∀ e, e 0 ∈ J → 0 < S.N e", "N : Soft 1 J S.N ∧ ∀ e, e 0 ∈ J → 0 < S.N e"), ("l : Soft 2 J S.l", "l : Soft 1 J S.l")], ["  obeys : LCC12.Steady w K J S.F S.l"]))
print("ALL THE SAME" if not bad else f"{bad} DIFFER"); sys.exit(bool(bad))
