#!/usr/bin/env python3
"""SSC1: do the mean distances of bright, middle and faint clusters fit a world?  Pools come from ssc1_pool.py.
  python3 -B ssc1_compare.py --power          K5: made-up data drawn from each world, 11 clusters in each of three equal bins
  python3 -B ssc1_compare.py data.json        the measured bins: list of [V magnitude bright edge, faint edge, number, mean distance in kpc]
  add --mutate to swap the brightest and the faintest bin (the word must change)      kappa = 1/2 FITTED. Adopts nothing."""
import json, os, sys
import numpy as np
from ssc1_fast import HERE
D0 = os.environ.get("SSC1_CACHE", HERE); SS = (1, 1.5, 2, 3); WORLDS = "LHS"; NB = 20000
mass = lambda V, D: 2 * 10 ** (-0.4 * (V - 5 * np.log10(D * 1e5) - 4.83))
def load(w, foot, var): z = np.load(os.path.join(D0, f"pool_{w}_{foot}_{var}.npz")); return {s: {k: z[f"{k}_{s}"] for k in ("m", "P", "v", "sunk", "nin", "nc")} for s in SS}
def table(p, bins, D, rng):
    """for each start size: mean and spread of ln(mean distance / Re) with the bin's number of clusters, and draws of it"""
    T = {}
    for s in SS:
        M, S, Z = [], [], []
        for a, b, n in bins:
            ok = (p[s]["m"] <= mass(a, D)) & (p[s]["m"] > mass(b, D)); q = p[s]["P"][ok].ravel(); q = q[q < 2]; z = np.log(q[rng.integers(0, len(q), (NB, n))].mean(1)); M.append(z.mean()); S.append(z.std()); Z.append(z)
        T[s] = np.array(M), np.array(S), np.array(Z)
    return T
def m2lnL(T, y): return np.array([(((y - T[s][0][:, None]) / T[s][1][:, None]) ** 2).sum(0) + 2 * np.log(T[s][1]).sum() for s in SS])                 # (start sizes, sets)
def fit(T, y):
    y = np.asarray(y, float).reshape(len(y), -1); L = m2lnL(T, y); return L.min(0), L.argmin(0)
def pval(T, y):
    L, i = fit(T, y); s = SS[int(i[0])]; c = 2 * np.log(T[s][1]).sum(); Z = T[s][2][:, :4000]; Lz, iz = fit(T, Z); cz = np.array([2 * np.log(T[k][1]).sum() for k in SS])[iz]; return float(np.mean(Lz - cz >= L[0] - c - 1e-9)), float(L[0]), s, float(L[0] - c)
word = lambda p: "HOLDS" if p >= 0.05 else "STRAINED" if p >= 0.0027 else "FAILS"
if __name__ == "__main__":
    rng = np.random.default_rng(5)
    if "--power" in sys.argv:
        q = np.quantile(24.62 + np.random.default_rng(3).normal(0, 1.1, 200000)[lambda z: z < 0.5] if False else (lambda z: z[z < 25])(24.62 + np.random.default_rng(3).normal(0, 1.1, 200000)), [0, 1 / 3, 2 / 3, 1]); B = [(q[i], q[i + 1], 11) for i in range(3)]; print("three equal bins, V edges", q.round(2))
        for foot in ("canonical", "alt"):
            T = {w: table(load(w, foot, "base"), B, 26.5, rng) for w in WORLDS}
            for w in WORLDS: print(f"  {foot} {w}: mean distance / Re in the three bins, by start size " + "; ".join(f"s {s}: " + " ".join("%.2f" % x for x in np.exp(T[w][s][0])) for s in SS))
            for w in WORLDS:
                for s in SS:
                    Y = T[w][s][2][:, 4000:8000]; L = {k: fit(T[k], Y)[0] for k in WORLDS}; print(f"  {foot}: planted {w} with s = {s}: " + ", ".join(f"{w} preferred over {k} {100 * np.mean(L[k] - L[w] >= 6):.0f}%, {k} over {w} {100 * np.mean(L[w] - L[k] >= 6):.0f}%" for k in WORLDS if k != w))
        sys.exit()
    data = json.load(open(sys.argv[1])); B0 = data["bins"]; D = 26.5; R = 1.9; y = np.log([b[3] / R for b in B0])
    if "--mutate" in sys.argv: y = y[::-1]
    print(data["source"], "\n", B0, "\n mean distance / Re:", np.exp(y).round(3)); W = {}
    for foot in ("canonical", "alt"):
        for var in ("base", "ln0.67", "ln1.5", "m1.3", "t8", "t12", "nopair", "D0.9", "nostop"):
            if not all(os.path.exists(os.path.join(D0, f"pool_{w}_{foot}_{var}.npz")) for w in WORLDS): continue
            DD = 26.5 * (0.9 if var == "D0.9" else 1); P = {}
            for w in WORLDS: pl = load(w, foot, var); T = table(pl, [(a, b, n) for a, b, n, _ in B0], DD, rng); P[w] = pval(T, y) + (pl,)
            words = {w: word(P[w][0]) for w in WORLDS}; pr = {a + b: P[b][1] - P[a][1] for a, b in ("LH", "LS", "HS")}; cmp_ = {k: (k[0] + " PREFERRED" if d >= 6 else k[1] + " PREFERRED" if d <= -6 else "CANNOT TELL") for k, d in pr.items()}; W[foot, var] = (words, cmp_)
            print(f"{foot} {var}: " + "; ".join(f"{w} {words[w]} (p {P[w][0]:.3f}, chi2 {P[w][3]:.1f}, s {P[w][2]}, sunk {np.median(P[w][4][P[w][2]]['sunk']):.1e}, above 3e6 in {100 * np.mean(P[w][4][P[w][2]]['sunk'] > 3e6):.0f}%, speed {np.sqrt(np.mean(P[w][4][P[w][2]]['v'][P[w][4][P[w][2]]['P'] < 2] ** 2)):.1f})" for w in WORLDS) + " | " + "; ".join(f"{k[0]} against {k[1]}: {d:+.1f} {cmp_[k]}" for k, d in pr.items()))
        base = W[foot, "base"]; ch = [v for f, v in W if f == foot and W[f, v] != base]; print(f"WORDS {foot}: {base[0]} {base[1]}; changes in {len(ch)} of {sum(f == foot for f, _ in W) - 1} variations: {ch} -> {'FRAGILE' if ch else 'steady'}")
        for var in ("nfw9.0", "nfw9.5", "nfw10.0", "nfw10.5"):
            if os.path.exists(os.path.join(D0, f"pool_H_{foot}_{var}.npz")): p = pval(table(load("H", foot, var), [(a, b, n) for a, b, n, _ in B0], D, rng), y); print(f"   information, ordinary halo 10^{var[3:]} Msun: p {p[0]:.3f}, chi2 {p[3]:.1f}, s {p[2]}, -2lnL against L {p[1] - pval(table(load('L', foot, 'base'), [(a, b, n) for a, b, n, _ in B0], D, rng), y)[1]:+.1f}")
