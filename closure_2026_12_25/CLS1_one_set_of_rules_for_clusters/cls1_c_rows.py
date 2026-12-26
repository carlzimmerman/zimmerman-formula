"""CLS1 test C, added rows (DEPARTURES.md D6): is the loss inside a galaxy real or made by the program? The heavier galaxy, alone and on the round orbit, with twice the charges, half the step, another draw.
  python3 -W ignore -B cls1_c_rows.py run | grade      Never changes test C's word. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import cls1_c as C, sys, os, json
from cls1_lib import BIG, HERE, END, FT
B0 = C.build; ROWS = dict(charges2=dict(NC=40000), step2=dict(DT=1e-3), draw2=dict(seed=2)); G1 = "1e11"; OR = ("alone", "round500")
def row(w, f, o):
    k = dict(ROWS[w]); sd = k.pop("seed", 1); old = {q: getattr(C, q) for q in ("NC", "DT", "OUT")}; C.build = lambda *a, **q: B0(*a, seed=sd, **q); C.OUT = BIG + "/c_rows/" + w; os.makedirs(C.OUT, exist_ok=True)
    for q in k: setattr(C, q, k[q])
    try: return C.one(f, G1, o)
    finally:
        C.build = B0
        for q in old: setattr(C, q, old[q])
if __name__ == "__main__":
    if sys.argv[1] == "run":
        for w in ROWS:
            for f in FT:
                for o in OR: print("==", w, f, o, flush=True); row(w, f, o)
        print("done")
    else:
        L = ["Test C, added rows: 1e11 Msun of stars, round orbit at 500 kpc less alone, mass inside the half-light radius, dex (line -0.065)"]
        for f in FT:
            d = lambda R: C.last(R["round500"]) - C.last(R["alone"]); L.append("  %-9s as run %+.3f | %s" % (f, d({o: C.one(f, G1, o) for o in OR}), " | ".join("%s %+.3f" % (w, d({o: row(w, f, o) for o in OR})) for w in ROWS)))
        L.append(END); print("\n".join(L)); open(HERE + "/cls1_c_rows.out", "w").write("\n".join(L) + "\n")
