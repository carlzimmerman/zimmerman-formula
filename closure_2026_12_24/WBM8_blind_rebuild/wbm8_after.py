#!/usr/bin/env python3
"""WBM8 step 4, after the reading: how well the published shapes fit the directions; far skies lowered; comparison with the shared repaired lists.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys
sys.dont_write_bytecode = True
import numpy as np
import wbm8 as W
mod = W.model_medians()
T = np.load(W.OUT / "tables_main.npz"); D = {x: W.load(x) for x in ("U", "cU", "R", "cR")}
V = np.linalg.pinv(np.vander(W.AGRID, 6, increasing=True)); tot = {}
for name, al in (("published", lambda s: W.alpha_pub(s, (1.30, 1.32, 1.17))), ("one shape 1.35", lambda s: 0 * s + 1.35), ("thermal", lambda s: 0 * s + 1.0)):
    c = {"close, under 2 kAU": 0, "wide, over 2 kAU": 0}
    for x in "UR":
        S = (D[x], D["c" + x]); q = W.q_bins(S, (S[0]["dv"], S[1]["dv"])); s = np.concatenate([d["s"] for d in S]); cf = V @ np.concatenate([T[x], T["c" + x]], 1)
        a = al(s); m = sum(cf[k] * a ** k for k in range(6)); b = np.clip(np.digitize(s, W.QED) - 1, 0, 7); m = np.bincount(b, m, 8) / np.bincount(b)
        z2 = ((q[:, 0] - m) / q[:, 1]) ** 2; c["close, under 2 kAU"] += z2[:3].sum(); c["wide, over 2 kAU"] += z2[3:].sum()
    print("directions against", name, {k: round(v, 1) for k, v in c.items()}, "for 6 and 10 means")
z = np.load(W.OUT / "skies.npz"); K = [k.split("|") for k in z.files]
def G(n, off=0.0): return {x: {g: {f: z[f"{n}|{x}|{g}|{f}"] - (off if x == "R" else 0) for f in W.A0} for g in "NB"} for x in "UR"}
real = {f: {x: W.value(D[x], D[x]["dv"], f, mod, range(32)) for x in "UR"} for f in W.A0}
for n in ("main", "published shapes"):
    r = {f: W.read(real[f], G(n, 0.02), f) for f in W.A0}
    print(n, "with both far skies 0.02 lower:", W.word(r), {f: (round(q["zN"], 2), round(q["zB"], 2), round(q["share"], 2), round(q["err"], 2)) for f, q in r.items()})
P = np.load(W.REPO / "_external_data/wbm_shared/pairs.npz")
for x in "UR":
    g = lambda c: P[f"{x}_main|{c}"]
    mine = {(a, b): i for i, (a, b) in enumerate(zip(D[x]["id1"].tolist(), D[x]["id2"].tolist()))}
    j = np.array([mine.get(k, -1) for k in zip(g("source_id1").tolist(), g("source_id2").tolist())]); m = j >= 0
    v = np.hypot(*D[x]["dv"].T); q = W.q_of(D[x], D[x]["dv"])
    print(x, "mine", len(v), "shared", len(j), "in both", int(m.sum()), "| size ratio off by at most %.1e" % np.abs(D[x]["s"][j[m]] / g("sep_kAU")[m] - 1).max(),
          "speed ratio median %.5f, 1 in 100 off by more than %.4f" % (np.median(v[j[m]] / g("v_perp_kms")[m]), np.percentile(np.abs(v[j[m]] / g("v_perp_kms")[m] - 1), 99)), "cos 2 psi differs by %.4f on average" % np.nanmean(np.abs(q[j[m]] - g("q")[m])))
    M = g("M1_msun") + g("M2_msun"); s = g("sep_kAU") * W.P.KAU
    for f in W.A0:
        print("   gamma of the shared list", f, W.gamma(W.P.G * M * W.P.MSUN / s ** 2, g("v_perp_kms") * 1e3 / np.sqrt(W.P.G * M * W.P.MSUN / s), f, mod, range(32)).round(4), "mine", round(real[f][x], 4))
