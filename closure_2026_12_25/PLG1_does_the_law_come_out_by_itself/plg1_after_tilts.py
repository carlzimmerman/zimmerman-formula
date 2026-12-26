"""PLG1, after the reading, no vote: the tilt of the other measured discs, once as their gas model has it (used in every speed) and once from the shape of the galaxy in ordinary images (Siena atlas).
    python3 -B -W ignore plg1_after_tilts.py        writes plg1_after_tilts.csv; about a minute
No speed enters the image's tilt. cos^2 = (axis ratio^2 - 0.2^2) / (1 - 0.2^2). plg1_after_others.py uses the table to choose discs by their image alone.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import csv, math, os, sys; sys.dont_write_bytecode = True; H = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.join(H, "..", ".."); sys.path.insert(0, os.path.join(TOP, "closure_2026_12_24", "ULM1_law_as_upper_limit")); import numpy as np, ulm1 as U
E, P, B = U.E, U.A.P, U.A.B; L = E.atlas(); F = E.prep(E.apertif(L) + E.wallaby(L)); Z = np.load(os.path.join(B.REPO, "_external_data", "eqp1_rings.npz")); K = np.flatnonzero(Z["kind"] == 1); assert len(K) == len(F) and np.allclose(Z["ms"][K], [math.log10(q["Ms"]) for q in F], atol=1e-6)      # same discs in the same order as the stored rings
A = {q["AWES"]: (P.num(q["RAJ2000"]), P.num(q["DEJ2000"]), P.num(q["IncKin"])) for q in P.tsv(os.path.join(P.FR, "galaxies.tsv"))}
for f in ("AS102.wallaby_pilot_dr1_kinmodel_cat_v01.csv", "AS102.wallaby_pdr2_kinematic_models_v01.csv"): A.update({r["name"]: (float(r["ra_model"]), float(r["dec_model"]), float(r["inc_model"])) for r in csv.DictReader(open(os.path.join(B.REPO, "_external_data", "wrb1", f)))})
S = [x for x in csv.DictReader(open(E.LI.SGA)) if x["ba"] and x["d26"]]; ra, de = (np.array([float(x[c]) for x in S]) for c in ("ra", "dec")); n = 0
with open(os.path.join(H, "plg1_after_tilts.csv"), "w") as o:
    o.write("index,name,survey,atlas_name,arcsec_apart,axis_ratio,tilt_used,tilt_image\n")
    for j, q in zip(K, F):
        r0, d0, inc = A[q["n"]]; s = np.hypot((ra - r0) * math.cos(math.radians(d0)), de - d0) * 3600; c = np.flatnonzero(s < 60)
        if not len(c): continue
        m = max(c, key=lambda u: float(S[u]["d26"])); ba = float(S[m]["ba"]); t = math.degrees(math.acos(math.sqrt(min(1., max(0., (ba * ba - .04) / .96))))); n += 1; o.write(f"{j},{q['n']},{q['src']},{S[m]['galaxy']},{s[m]:.1f},{ba:.3f},{inc:.1f},{t:.1f}\n")
print(n, "of", len(F), "discs have an image in the atlas")
