#!/usr/bin/env python3
"""The registered list itself in the fit used for the 200 draws (three random steps averaged; the registered value rests on one step), and averaged over 200 steps; and how many pairs another seed swaps (the registered sweep of release day).
python3 -B wcn1_regfit.py -> wcn1_regfit.json.  Information only; canonical and alt never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
import wcn1_draw as R
W, D, Q, C, H = R.W, R.D, R.Q, R.C, R.H; HERE = os.path.dirname(os.path.abspath(__file__)); C.H.models(); C.H.dp8_model()
t = np.load(os.path.join(Q.ROOT, "_external_data", "wbm_shared", "trials_U.npz")); f = ("parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "ra", "dec", "bp_rp", "radial_velocity", "radial_velocity_error")
st = D.stars("U", t["i1"], t["i2"], f); n = len(t["i1"]); e = D.pairs(st, {q: np.zeros(n) for q in "12"}, vector=False); M = e["M1_msun"] + e["M2_msun"]; gN = H.G * M * H.MSUN / (e["sep_kAU"] * H.KAU) ** 2; vt = e["v_perp_kms"] * 1e3 / np.sqrt(H.G * M * H.MSUN / (e["sep_kAU"] * H.KAU)); m = t["reg"]
g = lambda F, s: float(C.gfit(gN, vt, F, np.random.default_rng(s), m)[0]); o = {}
for F in W.FOOTS: z = np.array([g(F, [24, q]) for q in range(200)]); o[F] = dict(three=float(np.mean([g(F, [5, q]) for q in range(3)])), mean200=float(z.mean()), step=float(z.std(ddof=1)))
s = np.array(json.load(open(os.path.join(Q.ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/seed_sweep_manifest_dr4_g50.json")))["flips_vs_k0"]); o["swapped"] = dict(leave=float(s[:, 0].mean()), enter=float(s[:, 1].mean()), least=int(s.min()), most=int(s.max()))
json.dump(o, open(os.path.join(HERE, "wcn1_regfit.json"), "w"), indent=1); print(json.dumps(o))
