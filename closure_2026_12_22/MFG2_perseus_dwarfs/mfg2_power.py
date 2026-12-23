#!/usr/bin/env python3
"""MFG2: what can the published radii tell? Quick forecasts and made-up samples, made BEFORE any radius is read (none is read here).
  MFG_CACHE=dir python3 -B mfg2_power.py forecast      the radius the published fit would give after 10 Gyr (mfg2_emulate.py) for each galaxy of the clean sample, world, footing and start size
  MFG_CACHE=dir python3 -B mfg2_power.py counts        the same for the second statistic: clusters inside 1.5 effective radii over all clusters, for every galaxy with 10 or more clusters
  MFG_CACHE=dir python3 -B mfg2_power.py power         made-up samples: how often two worlds are told apart; start rule: powers of radius and mass with a break at 1e8 Msun, sizes of single galaxies scatter round it
Settings: MIDDLE=one|apart, NSIM, OWN (scatter of the start sizes), FITS=1 (rule without a break) or 2. Outputs kept: mfg2_forecast.out, mfg2_counts.out, mfg2_power.out (NSIM=40), mfg2_power_scatter05.out
(NSIM=20 OWN=0.5), mfg2_power_counts.out (second statistic, NSIM=100)
Worlds: L the law on stars, no outside pull (form B's written rule); E the law on stars with the pull of the Perseus cluster in it (AQUAL's rule, simple version: strengthening nu taken at
sqrt(g_N^2 + g_Ne^2)); H, S as in MFG1, same total pull as L.
Stand-in for MFG1's grids: circular orbits, friction formula and factors of SSC1/MFG1 (E: those of L). kappa = 1/2 FITTED. Adopts nothing."""
import json, os, sys
import numpy as np, torch
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "MFG1_many_faint_galaxies"))
import mfg_model as mm
from mfg_model import sf, r as RR, G, A0, nu, shape
from mfg2_emulate import published_radius
torch.set_num_threads(1); CACHE = os.environ["MFG_CACHE"]; OUT = os.path.join(CACHE, f"mfg2_forecast_{os.environ.get('MIDDLE', 'one')}.npz"); OUC = OUT.replace("forecast", "counts")
ALL = json.load(open(os.path.join(HERE, "mfg2_sample_blind.json")))["galaxies"]; S = [g for g in ALL if g["radius"] and not g["cut"]]; S2 = [g for g in ALL if g["cut"] in ("", "no radius published") and g["cut2"] == ""]
cal = json.load(open(os.path.join(HERE, "..", "MFG1_many_faint_galaxies", "mfg_calibration.json"))); W, F_ = "LEHS", ("canonical", "alt")
SG = np.geomspace(0.35, 9, 14)                                                                             # half-number radius at the start / effective radius of the stars
MT = 2 * 10 ** (0.4 * (7.69 - 0.5 + 4.83)); Z = np.array([0.126, 0.385, 0.674, 1.036, 1.645]); MC = MT * 10 ** (0.4 * Z)      # five equal shares of the clusters brighter than the turnover, 1 mag wide
def nfw_gN(Rkpc, foot):
    """Newtonian pull of what the Perseus cluster weighs (6.65e14 Msun inside 1790 kpc, concentration 5) at 1.2 times the distance on the sky; the weight is dynamical, so this IS the true pull, turned into g_N"""
    x = 1.2 * Rkpc / 358; g = G * 6.65e14 * (np.log(1 + x) - x / (1 + x)) / (np.log(6) - 5 / 6) / (1.2 * Rkpc) ** 2; return g * g / (A0[foot] + g)
MID = os.environ.get("MIDDLE", "one")                                                                      # one: clusters that arrive in the middle count as one source in every world; apart: in L and E they stay separate sources
def forecast(w, foot, g):
    ms, Re, ns = 10 ** g["logM"], g["Re"], round(np.clip(g["n"], 0.6, 2.4) / 0.2) * 0.2; e = nfw_gN(g["Rcl"], foot) if w == "E" else 0.0; base = "L" if w == "E" else w; old = sf.Model
    def make(*a):
        M = mm.Dwarf(foot, ms, Re, ns)
        if w == "E": M.g = nu(np.sqrt(M.gN ** 2 + e ** 2), A0[foot]) * M.gN
        return M
    sf.Model = make
    try: F = sf.Fast(base, foot, cal[base]["C"])
    finally: sf.Model = old
    if w == "E": F.tab[1] = torch.sqrt(F.tab[1] ** 2 + e ** 2)
    d = np.geomspace(0.05 * Re, 40 * Re, 160); vc2 = np.interp(d, RR, F.g * RR); kap = 1 + 0.5 * np.gradient(np.log(vc2), np.log(d)); res = np.empty((len(MC), len(SG))); td = torch.tensor(d, dtype=torch.float32); rad = []
    dens = shape(Re, 1.0) * 0                                                                               # starts: exponential on the sky, as in MFG1
    for m in MC:
        k = F.exact(F.look(td), td, torch.tensor(vc2, dtype=torch.float32), torch.tensor(np.full(len(d), m), dtype=torch.float32)).numpy() * F.C
        if base == "L": k = np.where(d < cal["L"]["a"] * Re * (m / ms) ** cal["L"]["p"], cal["L"]["e"], 1) * k
        dt = kap / np.maximum(k, 1e-9) / d; T = np.concatenate([[0], np.cumsum(0.5 * (dt[1:] + dt[:-1]) * np.diff(d))]) * 0.9777922      # Gyr to fall from d to 0.05 Re
        rad.append(np.interp(T - 10.0, T, d, left=0.0))                                                     # radius now against radius at the start; 0 = arrived
    out = np.empty(len(SG)); arr = np.empty(len(SG)); fr = np.empty((2, len(SG))); u = (np.arange(400) + 0.5) / 400
    for j, s in enumerate(SG):
        c = np.concatenate([[0], np.cumsum(0.5 * np.diff(RR) * ((lambda q: q[1:] + q[:-1])(4 * np.pi * RR ** 2 * shape(Re * s, 1.0))))]); r0 = np.interp(u * c[-1], c, RR); fin = np.stack([np.where(r0 < d[0], 0, np.where(r0 > d[-1], r0, np.interp(r0, d, q))) for q in rad]).ravel()
        arr[j] = (fin == 0).mean(); nc = max(0.42 * g["NGC"], 3); wt = np.ones(len(fin)); wt[fin == 0] = min(1.0, 1 / (nc * arr[j])) if ((base != "L" or MID == "one") and arr[j] > 0) else 1.0
        fin = np.maximum(fin, 0.05 * Re); x = np.geomspace(0.02 * Re, 60 * Re, 300); P = np.array([(wt * (1 - np.sqrt(np.maximum(1 - (X / fin) ** 2, 0)) * (fin > X))).sum() for X in x]) / wt.sum(); out[j] = published_radius(fin, wt, Re) / Re if sys.argv[1] == 'forecast' else np.nan; fr[:, j] = np.interp([1.5 * Re, Re / 3], x, P)
    return out, arr, fr
if sys.argv[1] == "forecast":
    Y = np.empty((4, 2, len(S), len(SG))); Q = Y.copy()
    for a, w in enumerate(W):
        for b, foot in enumerate(F_):
            for i, g in enumerate(S): Y[a, b, i], Q[a, b, i], _ = forecast(w, foot, g)
            print(w, foot, "median over the sample of (radius now / radius at the start): ", " ".join(f"{s:.1f}: {v:.2f}" for s, v in zip(SG[::2], np.median(Y[a, b] / SG, 0)[::2])), "| arrived", " ".join("%.2f" % v for v in np.median(Q[a, b], 0)[::2]), flush=True)
    np.savez(OUT, Y=Y, Q=Q, SG=SG)
elif sys.argv[1] == "counts":
    Y = np.empty((4, 2, len(S2), 2, len(SG)))
    for a, w in enumerate(W):
        for b, foot in enumerate(F_):
            for i, g in enumerate(S2): Y[a, b, i] = forecast(w, foot, g)[2]
            print(w, foot, len(S2), "galaxies: median share of the clusters inside 1.5 Re / inside Re/3:", " ".join(f"{s:.1f}: {u:.2f} / {v:.2f}" for s, (u, v) in zip(SG[::2], np.median(Y[a, b], 0).T[::2])), flush=True)
    np.savez(OUC, Y=Y)
else:
    z = np.load(OUT); lY = np.log(np.maximum(z["Y"], 0.15)); ls = np.log(SG); lR = np.array([np.log(g["Re"] / 1.9) for g in S]); lM = np.array([np.log(10 ** g["logM"] / 3e8) for g in S]); N = np.array([max(0.42 * g["NGC"], 3) for g in S]); sm = 1.4 / np.sqrt(2 * N); n = len(S)      # chance error of a radius from N clusters with a background
    def pred(a, b, q):
        """ln (radius now / effective radius) for ln start sizes q[..., galaxy]"""
        q = np.clip(q, ls[0], ls[-1]); k = np.clip(np.searchsorted(ls, q) - 1, 0, len(ls) - 2); f = (q - ls[k]) / (ls[k + 1] - ls[k]); i = np.arange(n); return lY[a, b, i, k] * (1 - f) + lY[a, b, i, k + 1] * f
    lB = np.minimum(lM - np.log(1e8 / 3e8), 0); X4 = np.stack([np.ones(n), lR, lM, lB]); TAU = (0.1, 0.2, 0.3, 0.45, 0.65, 0.9); QG = np.linspace(ls[0], ls[-1], 90); PG = [[pred(a, b, np.repeat(QG[:, None], n, 1)).T for b in (0, 1)] for a in range(4)]; err = np.sqrt(sm ** 2 + 0.15 ** 2)
    K = [np.exp(-0.5 * ((QG[:, None] - QG[None]) / x) ** 2) for x in TAU]; K = [k / k.sum(0) for k in K]                                                  # start sizes of single galaxies scatter round the rule by TAU (natural log)
    lin = np.linspace; TH = {1: np.array([(x, p, q, 0) for x in lin(ls[0], ls[-1], 28) for p in lin(-2, 1.5, 11) for q in lin(-1, 1, 13)]), 2: np.array([(x, p, q, k) for x in lin(ls[0], ls[-1], 24) for p in lin(-2, 1.5, 8) for q in lin(-1, 1, 9) for k in lin(-1, 1, 7)])}      # 1: free powers of radius and mass; 2: an extra power of the mass below 1e8 Msun
    NF = {1: "a free power law", 2: "a broken one"}; FF = [int(x) for x in os.environ.get("FITS", "2")]; HI = np.array([ls[-1], 1.5, 1, 1]); LO = np.array([ls[0], -2, -1, -1]); gi = np.arange(n)
    def place(Th): u = (np.clip(Th @ X4, QG[0], QG[-1]) - QG[0]) / (QG[1] - QG[0]); k = np.minimum(u.astype(int), len(QG) - 2); return k, u - k
    PL = {f: place(TH[f]) for f in FF}
    def best(a, b, y, f):
        """best -2 ln L over the start rule and the scatter of the start sizes: whole grid, then the six best places refined by halving steps"""
        E = np.exp(-0.5 * ((y[:, None] - PG[a][b]) / err[:, None]) ** 2) / err[:, None] + 1e-12; top = 1e9
        for k in K:
            T = -2 * np.log(E @ k); val = lambda kf: (T[gi, kf[0]] * (1 - kf[1]) + T[gi, kf[0] + 1] * kf[1]).sum(1); m = val(PL[f]); o = np.argsort(m)[:30]
            if m[o[0]] > top + 8: continue
            keep = [o[0]]
            for q in o[1:]:
                if len(keep) < 4 and all(abs(TH[f][q] - TH[f][z]).max() > 0.3 for z in keep): keep.append(q)
            for q in keep:
                th, w, st = TH[f][q].copy(), m[q], np.array([0.08, 0.25, 0.12, 0.15])
                for _ in range(20):
                    Q = np.clip(np.array([th + s * st * (np.arange(4) == z) for z in range(3 if f == 1 else 4) for s in (-1, 1)] + [th + s * st * np.array([1, 0, u, 0]) for s in (-1, 1) for u in (-1, 1)]), LO, HI); v = val(place(Q)); g = int(v.argmin())
                    if v[g] < w - 1e-3: th, w = Q[g], v[g]
                    else: st = st / 2
                    if st[0] < 0.008: break
                top = min(top, w)
        return float(top)
    NS = int(os.environ.get("NSIM", 200)); OWN = float(os.environ.get("OWN", 0.3)); print("galaxies", n, "| median chance error of one radius (natural log)", np.median(sm).round(2), "| clusters that reach the middle:", "one source" if MID == "one" else "separate sources in L and E", "| made-up samples per row:", NS, "| scatter of the start sizes", OWN, "| friction", {k: v for k, v in cal.items() if k in "LHS"})
    low = np.array([g["logM"] for g in S]) < 8; print("galaxies below 1e8 Msun:", low.sum(), "| clusters' own mass over the mass of the stars there, median %.2f" % np.median([0.5 * g["NGC"] * MT * 10 ** 0.27 / 10 ** g["logM"] for g in np.array(S)[low]]))
    ST = [("1.6 effective radii in every galaxy", np.log(1.6) + 0 * lR), ("3 kpc in every galaxy", np.log(3.0 / 1.9) - lR), ("1.6 effective radii, but falling as the root of the mass below 1e8 Msun", np.log(1.6) + 0.5 * lB)]
    for b, foot in enumerate(F_):
        for nm, q0 in ST:
            print(f"\n{foot}, true start: {nm}")
            for a, w in enumerate(W):
                rng = np.random.default_rng([22, b, a]); ys = [pred(a, b, q0 + OWN * rng.normal(size=n)) + rng.normal(size=n) * err for _ in range(NS)]
                for f in FF: D = np.array([[best(c, b, y, f) for c in range(4)] for y in ys]); print(f"  truth {w}, fitted with {NF[f]}: ", " | ".join(f"over {W[c]} {np.median(D[:, c] - D[:, a]):+6.1f}, told apart {np.mean(D[:, c] - D[:, a] >= 6):.2f}, wrong {np.mean(D[:, c] - D[:, a] <= -6):.2f}" for c in range(4) if c != a), flush=True)
    if not os.path.exists(OUC): sys.exit()
    # second statistic: N(inside 1.5 Re) = c x N(all) x share, c free (the two papers count to different depths), errors of both counts, own scatter
    Z = np.load(OUC)["Y"][:, :, :, 0]; n = len(S2); lR = np.array([np.log(g["Re"] / 1.9) for g in S2]); lM = np.array([np.log(10 ** g["logM"] / 3e8) for g in S2]); Nt = np.array([g["NGC"] for g in S2]); eN = np.array([g["eNGC"] for g in S2]); bg = 1.2 * np.array([g["Re"] / 1.7 for g in S2]) ** 2; CC = np.geomspace(0.5, 1.3, 9)
    def share(a, b, q): q = np.clip(q, ls[0], ls[-1]); k = np.clip(np.searchsorted(ls, q) - 1, 0, len(ls) - 2); f = (q - ls[k]) / (ls[k + 1] - ls[k]); i = np.arange(n); return Z[a, b, i, k] * (1 - f) + Z[a, b, i, k + 1] * f
    T2 = np.array([(x, p, q) for x in np.linspace(ls[0], ls[-1], 24) for p in np.linspace(-2, 1.5, 8) for q in np.linspace(-1, 1, 9)]); P2 = [[share(a, b, T2[:, :1] + T2[:, 1:2] * lR + T2[:, 2:3] * lM) for b in (0, 1)] for a in range(4)]
    def best2(a, b, y):
        m = 1e9
        for c in CC:
            u = c * P2[a][b] * Nt; v = 4 * (np.maximum(u, 1) / 2 + bg) + (c * P2[a][b] * eN) ** 2 + (0.25 * u) ** 2; m = min(m, float(((y - u) ** 2 / v + np.log(v)).sum(1).min()))
        return m
    print(f"\nsecond statistic: clusters inside 1.5 effective radii against all, {n} galaxies with 10 or more clusters, {int((lM < np.log(1e8 / 3e8)).sum())} of them below 1e8 Msun, radius not needed; start: free power law")
    ST = [("1.6 effective radii in every galaxy", np.log(1.6) + 0 * lR), ("3 kpc in every galaxy", np.log(3.0 / 1.9) - lR)]
    for b, foot in enumerate(F_):
        for nm, q0 in ST:
            print(f"{foot}, true start: {nm}")
            for a, w in enumerate(W):
                rng = np.random.default_rng([23, b, a]); u = 0.75 * share(a, b, q0) * np.maximum(Nt + rng.normal(size=(NS // 2, n)) * eN, 3); y = 2 * (rng.poisson(u / 2 + bg) - bg) + rng.normal(size=u.shape) * 0.25 * u; D = np.array([[best2(c, b, k) for c in range(4)] for k in y])
                print(f"  truth {w}: ", " | ".join(f"over {W[c]} {np.median(D[:, c] - D[:, a]):+6.1f}, told apart {np.mean(D[:, c] - D[:, a] >= 6):.2f}, wrong {np.mean(D[:, c] - D[:, a] <= -6):.2f}" for c in range(4) if c != a), flush=True)
