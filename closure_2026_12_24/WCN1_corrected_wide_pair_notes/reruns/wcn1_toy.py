#!/usr/bin/env python3
"""GEX1's toy with the catalogue's cut on pairs that move too fast (without noise: speed ratio below sqrt(5 / M), M in solar masses). Same seed. python3 -B wcn1_toy.py
A toy: no number here says anything about real stars. Information only."""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
import wcn1_cut as W
sys.path.insert(0, os.path.join(W.ROOT, "closure_2026_12_05", "GEX1_the_question_is_gamma_explainer"))
import gamma_toy as T
rng, ref, J = np.random.default_rng(T.SEED), T.reference_median(np.random.default_rng(T.SEED + 1)), {}
for case in ("newton", "boost", "companions"):
    p = T.make_case(rng, case); x = T.speed_ratio(p); g, s = T.gamma_hat(rng, x, ref); m = x < np.sqrt(5 / (p["m1"] + p["m2"])); h, t = T.gamma_hat(np.random.default_rng(T.SEED + 2), x[m], ref)
    J[case] = dict(published=[g, s], cut=[h, t], dropped=float(1 - m.mean())); print(f"{case:11s} as published {g:.4f} +- {s:.4f}   with the cut {h:.4f} +- {t:.4f}   pairs dropped {1 - m.mean():.3f}")
json.dump(J, open(os.path.join(W.HERE, "wcn1_toy.json"), "w"), indent=1)
