#!/usr/bin/env python3
"""KSY1 DEPARTURES D1: the staging checks K1-K3 recomputed from the staged file, with K2's second half on the STACKED
bin (the sums over the 2,000 planted lenses per R bin), as the criteria's "the bin's weighted mean R" reads. The staging
run evaluated it per lens and bin cell (25,210 cells, some with 2-3 sources), where the gap between <1/R> and 1/<R> can
reach the Kantorovich bound (1 + b)^2 / (4 b) - 1 = 2.37 % for the bin width b = 1.359; one cell reached 2.15 %.
Also checks the 478.8 unit factor against an independent value. Reads only staged products.
  python3 -I -B ksy1_stage_recheck.py   -> ksy1_stage_recheck.json / .out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
D = os.path.join(REPO, "real_research", "data", "lensing_rar"); OUT = []
def P(s): OUT.append(s); print(s, flush=True)
z = np.load(os.path.join(D, "ksy1_perlens_R.npz")); K = float(z["KG2SUN"]); NK = 2000; res = {}
C110 = np.load(os.path.join(D, "cfg110_perlens.npz"))
d1 = max(float(np.max(np.abs(z[a] - C110[b][:NK]) / np.maximum(np.abs(C110[b][:NK]), 1e-300) * (np.abs(C110[b][:NK]) > 0))) for a, b in (("WGg", "WG"), ("WWg", "WW"), ("NNg", "NN")))
z1 = all(np.array_equal(z[a] == 0, C110[b][:NK] == 0) for a, b in (("WGg", "WG"), ("WWg", "WW"), ("NNg", "NN")))
res["K1"] = dict(max_rel=d1, zero_pattern_equal=bool(z1), pass_=bool(d1 <= 1e-10 and z1)); P(f"K1: max rel {d1:.1e}, zero pattern equal {z1} -> {'PASS' if res['K1']['pass_'] else 'FAIL'}")
W = z["WW"][:NK].sum(0); rec = (z["WGp"].sum(0) - z["WGt"][:NK].sum(0)) / W; avg = z["WRp"].sum(0) / W / K; mR = z["WR"][:NK].sum(0) / W
d2a = float(np.max(np.abs(rec / avg - 1))); d2b = float(np.max(np.abs(rec * K / (1.0 / mR) - 1)))
kf = (3.0857e16) ** 2 / 1.98847e30; d2c = abs(K / kf - 1)
res["K2"] = dict(stack_exact_max_rel=d2a, stack_vs_meanR_max_rel=d2b, unit_factor=K, unit_factor_independent=kf, unit_rel=d2c,
                 pass_=bool(d2a <= 1e-8 and d2b <= 0.02 and d2c <= 1e-3), staging_per_cell_vs_meanR=0.0215)
P(f"K2 on the stack: exact {d2a:.1e}; vs profile at the stacked bin's weighted mean R {d2b:.2e} (per-bin {np.round(np.abs(rec * K * mR - 1), 4).tolist()}); "
  f"unit factor {K:.2f} vs independent {kf:.2f} (rel {d2c:.1e}) -> {'PASS' if res['K2']['pass_'] else 'FAIL'}")
p96 = np.load(os.path.join(D, "cfg96_stack.npz"))["patch"]; e3 = bool(np.array_equal(p96, z["patch"])); res["K3"] = dict(pass_=e3); P(f"K3: {e3} -> {'PASS' if e3 else 'FAIL'}")
res["counts"] = json.load(open(os.path.join(HERE, "ksy1_stage.json")))["counts"]
json.dump(res, open(os.path.join(HERE, "ksy1_stage_recheck.json"), "w"), indent=1)
open(os.path.join(HERE, "ksy1_stage_recheck.out"), "w").write("\n".join(OUT) + "\n")
