#!/usr/bin/env python3
"""wcn1_clean.py's clean third, averaged over the random step inside the fit: one fit of 2,472 pairs is not steady to 0.02.
python3 -B wcn1_clean_many.py [steps] -> wcn1_clean_many.json, .out.  After the fact, information only; canonical and alt never pooled."""
import sys; sys.dont_write_bytecode = True
import csv, json, os
import numpy as np
import wcn1_draw as R
W, D, Q, C = R.W, R.D, R.Q, R.C; H = C.H; HERE = os.path.dirname(os.path.abspath(__file__)); N = int(sys.argv[1]) if len(sys.argv) > 1 else 60; H.models(); H.dp8_model()
t = np.load(os.path.join(Q.ROOT, "_external_data", "wbm_shared", "trials_U.npz")); f = ("parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "ra", "dec", "bp_rp", "radial_velocity", "radial_velocity_error", "ruwe")
m = t["reg"]; st = D.stars("U", t["i1"][m], t["i2"][m], f); n = int(m.sum()); r = np.maximum(st["ruwe1"], st["ruwe2"]); r = np.where(np.isfinite(r), r, np.inf); k = r <= np.sort(r)[int(np.ceil(n / 3)) - 1]
bi = {int(x["source_id"]): float(x["tentative_parallax_bias"]) for x in csv.DictReader(open(W.BIAS))}; own = {q: np.array([bi[int(i)] for i in st["source_id" + q]]) for q in "12"}; z0 = {q: np.zeros(n) for q in "12"}; out = {"clean": int(k.sum()), "steps": N}; L = []
for name, b, v in (("as registered", z0, False), ("parallax", own, False), ("motions", z0, True), ("both", own, True)):
    e = D.pairs(st, b, vector=v); M = e["M1_msun"] + e["M2_msun"]; gN = R.H.G * M * R.H.MSUN / (e["sep_kAU"] * R.H.KAU) ** 2; vt = e["v_perp_kms"] * 1e3 / np.sqrt(R.H.G * M * R.H.MSUN / (e["sep_kAU"] * R.H.KAU)); out[name] = {}
    for g in W.FOOTS:
        z = np.array([C.gfit(gN, vt, g, np.random.default_rng([24, q]), k)[:2] for q in range(N)]); out[name][g] = dict(mean=float(z[:, 0].mean()), step=float(z[:, 0].std(ddof=1)), fit_error=float(z[:, 1].mean()))
    L.append(f"{name:16s}" + "   ".join(f"{g} {out[name][g]['mean']:.4f} (one step scatters by {out[name][g]['step']:.4f}; fit error {out[name][g]['fit_error']:.3f})" for g in W.FOOTS)); print(L[-1], flush=True)
json.dump(out, open(os.path.join(HERE, "wcn1_clean_many.json"), "w"), indent=1); open(os.path.join(HERE, "wcn1_clean_many.out"), "w").write(f"clean third, {int(k.sum())} pairs, {N} random steps\n" + "\n".join(L) + "\n")
