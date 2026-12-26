"""STW1, input for both programs: the distances (Mpc, as the surveys give them) of the other measured discs stored in _external_data/eqp1_rings.npz. Apertif: its own flow distance (Hubble constant 75); WALLABY: dist_h (70). No speed enters.
    python3 -B -W ignore stw1_distances.py     writes stw1_distances.csv
Information only; adopts nothing."""
import csv, math, os, sys; sys.dont_write_bytecode = True; H = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.join(H, "..", ".."); sys.path.insert(0, os.path.join(TOP, "closure_2026_12_24", "ULM1_law_as_upper_limit")); import numpy as np, ulm1 as U
E, P, B = U.E, U.A.P, U.A.B; L = E.atlas(); F = E.prep(E.apertif(L) + E.wallaby(L)); Z = np.load(os.path.join(B.REPO, "_external_data", "eqp1_rings.npz")); K = np.flatnonzero(Z["kind"] == 1); assert len(K) == len(F) and np.allclose(Z["ms"][K], [math.log10(q["Ms"]) for q in F], atol=1e-6)
D = {q["AWES"]: P.num(q["Dcf4-1"]) for q in P.tsv(os.path.join(P.FR, "galaxies.tsv"))}
for f in ("AS102.wallaby_pilot_dr1_sourcefind_cat_v01.csv", "AS102.wallaby_pdr2_sourcecatalogue_v01.csv"): D.update({r["name"]: P.num(r["dist_h"]) for r in csv.DictReader(open(os.path.join(B.REPO, "_external_data", "wrb1", f)))})
with open(os.path.join(H, "stw1_distances.csv"), "w") as o:
    o.write("index,name,survey,distance_mpc\n")
    for j, q in zip(K, F): o.write(f"{j},{q['n']},{q['src']},{D[q['n']]:.3f}\n")
print(len(F), "distances written")
