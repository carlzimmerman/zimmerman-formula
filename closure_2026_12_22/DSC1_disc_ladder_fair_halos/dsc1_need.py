#!/usr/bin/env python3
"""DSC1: what would a fresh set of far-out giants, picked by star mass, add? Made-up skies only. python3 -B dsc1_need.py. Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys; sys.dont_write_bytecode = True
import dsc1 as D, dsc1_far as X, apf1 as P, numpy as np
S = P.Out(); R = {}; a = P.A0["canonical"]; rng = np.random.default_rng(77); base = D.rungs(sp=False); F = X.table(); S("Law's lead (-2 ln L) in made-up skies: fresh galaxies only (77 Apertif, 18 super spirals), then with N new giants like the 25 far-out ones, own scatter 0.05 dex")
for N in (0, 15, 30, 60):
    T = base
    if N: j = rng.choice(len(F["n"]), N); g = {k: v[j] for k, v in F.items()}; g["es"] = np.full(N, 0.15); g["einc"] = np.full(N, 4.0); T = {k: np.concatenate([base[k], g[k]]) for k in base}
    own = {q: 0.05 for q in set(T["rung"])}; law = [D.fake(rng, T, "law", a, own) for _ in range(30)]; l0 = [D.fit(t, "law", a)["m2"] for t in law]; o = []
    for m in ("moster", "behroozi", "lensing"):
        gl = np.percentile([D.fit(t, m, a)["m2"] - l for t, l in zip(law, l0)], [2.5, 50, 97.5]); gh = np.percentile([D.fit(t, m, a)["m2"] - D.fit(t, "law", a)["m2"] for t in (D.fake(rng, T, m, a, own) for _ in range(30))], [2.5, 50, 97.5]); R[f"{N}|{m}"] = [gl.tolist(), gh.tolist()]; o.append(f"{m}: law true {gl[1]:+.0f} ({gl[0]:+.0f} to {gl[2]:+.0f}), halos true {gh[1]:+.0f} ({gh[0]:+.0f} to {gh[2]:+.0f})")
    S(f"  N {N:3d}: " + "; ".join(o))
D.save(R, S, "dsc1_need")
