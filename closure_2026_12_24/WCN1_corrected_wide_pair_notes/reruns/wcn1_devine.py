#!/usr/bin/env python3
"""Do Devine's speeds already hold the repair of the motions? Compared pair by pair with ours, before and after it; and DLC1's frozen rule read again against our repaired values.
python3 -B wcn1_devine.py -> wcn1_devine.json.  After the fact, information only; canonical and alt never pooled."""
import sys; sys.dont_write_bytecode = True
import csv, json, os
import numpy as np
import wcn1_draw as R
W, D, Q = R.W, R.D, R.Q; HERE = os.path.dirname(os.path.abspath(__file__)); L = os.path.join(Q.ROOT, "closure_2026_12_08", "DLC1_devine_catalogue_like_for_like"); sys.path.insert(0, L)
import dlc1 as X
t = np.load(os.path.join(Q.ROOT, "_external_data", "wbm_shared", "trials_U.npz")); f = ("parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "ra", "dec", "bp_rp", "radial_velocity", "radial_velocity_error")
m = t["reg"]; st = D.stars("U", t["i1"][m], t["i2"][m], f); z = {q: np.zeros(int(m.sum())) for q in "12"}; his = {tuple(sorted((int(r["source_id_1"]), int(r["source_id_2"])))): float(r["v_2d_kms"]) for r in csv.DictReader(open(X.HIS, newline=""))}
j = [(i, his[k]) for i, k in enumerate(tuple(sorted((int(a), int(b)))) for a, b in zip(st["source_id1"], st["source_id2"])) if k in his]; i = np.array([a for a, _ in j]); v = np.array([b for _, b in j]); o = {"shared": len(j)}
for n, vec in (("before", False), ("after", True)): x = abs(v / D.pairs(st, z, vector=vec)["v_perp_kms"][i] - 1); o[n] = dict(median=float(np.median(x)), p95=float(np.percentile(x, 95)))
g = json.load(open(os.path.join(L, "dlc1.json")))["fits"]["D1"]; ref = [x for x in json.load(open(os.path.join(Q.BIG, "draw_registered.json"))) if x[0] == "registered_motions"][0][2]; o["word"] = {}; o["his"] = {}
for F in W.FOOTS:
    a, s = g[F][0], g[F][1]; r = ref[F][0]; est, sel = abs(a - r) <= 2 * s and a - 1 >= 2 * s, abs(a - 1) <= 2 * s and r - a >= 2 * s; o["his"][F] = a; o["word"][F] = "HIS ESTIMATOR CARRIES THE DIFFERENCE" if est and not sel else "HIS SELECTION CARRIES THE DIFFERENCE" if sel and not est else "CANNOT TELL"
json.dump(o, open(os.path.join(HERE, "wcn1_devine.json"), "w"), indent=1); print(json.dumps(o))
