#!/usr/bin/env python3
"""ENV1, why control 1 of ADDENDUM_A1 reads 0.95 (post hoc, sets no word): the box borrows the crowd in front of and behind a galaxy from the REAL sky; made skies have their own. Control 1 again with the crowd borrowed from the made skies.
nice -n 10 python3 -B env1_diag.py -> env1_diag.out. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import env1_lib as L
from env1_controls import *
out = []; P = lambda t="": (print(t, flush=True), out.append(str(t))); M = {s: get(f"made_{s}.pkl") for s in TEST}; keep = L.Z; r = np.random.default_rng(8); bg = []
for s in TEST[:4]: d = np.load(os.path.join(CA, f"mock_{s}.npz")); bg.append(around(unit(d["ra"], d["de"]), unit(*randoms(Z["mask"], 50000, r).T)))
bg = np.concatenate(bg); P("targets within 20, 40, 65, 100, 160, 300 arcsec of a random place (rings), real sky " + " ".join(f"{x:.2f}" for x in Z["bg"].mean(0)) + " | made skies " + " ".join(f"{x:.2f}" for x in bg.mean(0))); P("their scatter, real " + " ".join(f"{x:.2f}" for x in Z["bg"].std(0)) + " | made " + " ".join(f"{x:.2f}" for x in bg.std(0)))
for nm, b in (("crowd from the real sky (as run)", None), ("crowd from the made skies", bg)):
    if b is not None: L.Z = {k: keep[k] for k in keep.files}; L.Z["bg"] = b
    for f in FL:
        cz, cl = (np.concatenate([M[s][f][k] for s in TEST]) for k in ("cz", "cl")); D = [Side(f, a, Fmock(), sc=Z["SC10.0"]) for a in range(3)]
        for tag, key, B in (("lone", "S", [Box(x, cz, cl, lent=lent_table(f)) for x in D]), ("all", "A", [Box(x, cz, cl, rule=False, allow=False) for x in D])):
            Eb, Db = boxE(B), boxdraws(B); v = np.array([[ratio(M[s][f][key].E(), Eb, M[s][f][key].draws(), Db, q)[0] for q in (IN_, OUT_)] for s in TEST]); P(f"{nm}, floor {f}, {tag}: A_in {v[:, 0].mean():.3f} +- {v[:, 0].std(ddof=1) / 8 ** .5:.3f}, A_out {v[:, 1].mean():.3f} +- {v[:, 1].std(ddof=1) / 8 ** .5:.3f}")
open(os.path.join(HERE, "env1_diag.out"), "w").write("\n".join(out) + "\n")
