#!/usr/bin/env python3
"""MFG2: what could galaxies with a list of single clusters tell (Virgo and Fornax surveys with the Hubble telescope)? Made-up samples only; no distance of a cluster is read here.
  python3 -I mfg2_single_power.py QUERYDIR sample       which Virgo galaxies would be used; writes mfg2_virgo_blind.json
  MFG_CACHE=dir python3 -B mfg2_single_power.py - forecast | power
Here every galaxy has its own free start size, so no rule for start sizes is needed: only the difference between heavy and light clusters of the SAME galaxy counts.
Stand-in for MFG1's grids as in mfg2_power.py. Virgo's own pull in world E: the same simple rule, cluster of 4.2e14 Msun inside 1.55 Mpc. kappa = 1/2 FITTED. Adopts nothing."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); BL = os.path.join(HERE, "mfg2_virgo_blind.json"); f = lambda s: float(s) if s.strip() else float("nan")
if sys.argv[2] == "sample":
    Q = sys.argv[1]
    def rd(p): return [l.rstrip("\n").split("\t") for l in open(os.path.join(Q, p)) if l.strip() and not l.startswith("#")][3:]
    M = {r[0].strip(): r for r in rd("vir_mass.tsv")}; T = {r[0].strip(): r for r in rd("vir_type.tsv")}; St = {r[0].strip(): r for r in rd("vir_struct.tsv")}; c = {}
    for r in rd("vir_count.tsv"): c[r[0].strip()] = c.get(r[0].strip(), 0) + 1
    G = []
    for k, m in M.items():
        s = St.get(k)
        if s is None or not (1e8 <= f(m[5]) * 1e9 <= 5e9): continue
        G.append(dict(acs=int(k), vcc=int(m[1]), logM=round(float(np.log10(f(m[5]) * 1e9)), 3), Re=round(f(s[4]) * np.sqrt(1 - (f(s[9]) if np.isfinite(f(s[9])) else 0.2)) * 16.5 / 206.265, 3), n=f(s[3]), N=c.get(m[1].strip(), 0), Rcl=round(f(m[4]) * 1000), type=T[k][2].strip(), nuc=T[k][3].strip()))
    med = lambda g: np.median([h["N"] for h in G if h["vcc"] != g["vcc"] and abs(h["logM"] - g["logM"]) <= 0.3])
    for g in G: g["cut"] = "Sersic index above 3" if g["n"] > 3 else "effective radius below 0.5 kpc" if g["Re"] < 0.5 else "more than 2.5 times the clusters usual at its mass (a giant's)" if g["N"] > 2.5 * med(g) else "fewer than 10 candidates" if g["N"] < 10 else ""
    print(len(G), "Virgo galaxies of 1e8 to 5e9 Msun;", {c or "kept": [g["vcc"] for g in G if g["cut"] == c] if c else sum(not g["cut"] for g in G) for c in sorted({g["cut"] for g in G})}); G = [g for g in G if not g["cut"]]
    print(len(G), "kept;", sum(g["N"] for g in G), "cluster candidates with probability 0.5 or more; log M", np.percentile([g["logM"] for g in G], [5, 50, 95]).round(2), "Re kpc", np.percentile([g["Re"] for g in G], [5, 50, 95]).round(2), "n", np.percentile([g["n"] for g in G], [5, 50, 95]).round(2), "candidates each", np.percentile([g["N"] for g in G], [5, 50, 95]))
    json.dump(G, open(BL, "w"), indent=0); sys.exit()
sys.path.insert(0, os.path.join(HERE, "..", "MFG1_many_faint_galaxies"))
import torch
import mfg_model as mm
from mfg_model import sf, r as RR, G as GN, A0, nu, shape
torch.set_num_threads(1); G = json.load(open(BL)); cal = json.load(open(os.path.join(HERE, "..", "MFG1_many_faint_galaxies", "mfg_calibration.json"))); W, FT = "LEHS", ("canonical", "alt"); OUT = os.path.join(os.environ["MFG_CACHE"], "mfg2_single.npz")
SG, MC, XB = np.geomspace(0.5, 8, 11), 10 ** np.arange(4.7, 6.71, 0.25), np.concatenate([[0.15], np.geomspace(0.25, 8, 14)])          # start size, cluster mass, edges of distance on the sky / effective radius
def pulls(w, foot, g):
    ms, Re, ns = 10 ** g["logM"], g["Re"], round(np.clip(g["n"], 0.6, 2.4) / 0.2) * 0.2; e = 0.0
    if w == "E": R = 1.2 * max(g["Rcl"], 50); x = R / 310; t = GN * 4.2e14 * (np.log(1 + x) - x / (1 + x)) / (np.log(6) - 5 / 6) / R ** 2; e = t * t / (A0[foot] + t)
    old = sf.Model
    def make(*a):
        M = mm.Dwarf(foot, ms, Re, ns)
        if w == "E": M.g = nu(np.sqrt(M.gN ** 2 + e ** 2), A0[foot]) * M.gN
        return M
    b = "L" if w == "E" else w; sf.Model = make
    try: F = sf.Fast(b, foot, cal[b]["C"])
    finally: sf.Model = old
    if w == "E": F.tab[1] = torch.sqrt(F.tab[1] ** 2 + e ** 2)
    return F, b, ms, Re
def forecast(w, foot, g):
    """share of clusters in each distance bin, for start size and cluster mass; what is missing from 1 is nearer than 0.15 or farther than 8 effective radii"""
    F, b, ms, Re = pulls(w, foot, g); d = np.geomspace(0.05 * Re, 40 * Re, 160); vc2 = np.interp(d, RR, F.g * RR); kap = 1 + 0.5 * np.gradient(np.log(vc2), np.log(d)); td = torch.tensor(d, dtype=torch.float32); v2 = torch.tensor(vc2, dtype=torch.float32); out = np.empty((len(SG), len(MC), len(XB) - 1), dtype=np.float32); u = (np.arange(300) + 0.5) / 300; rad = []
    for m in MC:
        k = F.exact(F.look(td), td, v2, torch.tensor(np.full(len(d), m), dtype=torch.float32)).numpy() * F.C
        if b == "L": k = np.where(d < cal["L"]["a"] * Re * (m / ms) ** cal["L"]["p"], cal["L"]["e"], 1) * k
        dt = kap / np.maximum(k, 1e-9) / d; T = np.concatenate([[0], np.cumsum(0.5 * (dt[1:] + dt[:-1]) * np.diff(d))]) * 0.9777922; rad.append(np.interp(T - 10.0, T, d, left=0.0))
    for j, s in enumerate(SG):
        c = 4 * np.pi * RR ** 2 * shape(Re * s, 1.0); c = np.concatenate([[0], np.cumsum(0.5 * (c[1:] + c[:-1]) * np.diff(RR))]); r0 = np.interp(u * c[-1], c, RR)
        for k, q in enumerate(rad): fin = np.maximum(np.where(r0 < d[0], 0, np.where(r0 > d[-1], r0, np.interp(r0, d, q))), 1e-4); P = np.array([(1 - np.sqrt(np.maximum(1 - (X * Re / fin) ** 2, 0)) * (fin > X * Re)).mean() for X in XB]); out[j, k] = np.diff(P)
    return out
if sys.argv[2] == "forecast":
    Y = np.empty((4, 2, len(G), len(SG), len(MC), len(XB) - 1), dtype=np.float32)
    for a, w in enumerate(W):
        for b, foot in enumerate(FT):
            for i, g in enumerate(G): Y[a, b, i] = forecast(w, foot, g)
            med = [[np.median([np.interp(0.5, np.cumsum(y[j, k]) / max(y[j, k].sum(), 1e-6), XB[1:]) for y in Y[a, b]]) for k in (0, 2, 4, 6)] for j in (3, 5)]; print(w, foot, "median distance outside 0.15 Re, for 5e4, 1.6e5, 5e5, 1.6e6 Msun: start", SG[3].round(1), np.round(med[0], 2), " start", SG[5].round(1), np.round(med[1], 2), flush=True)
    np.savez(OUT, Y=Y)
else:
    from scipy.optimize import minimize
    Y = np.load(OUT)["Y"]; NS = int(os.environ.get("NSIM", 60)); FP = float(os.environ.get("STRAY", 6)); ls = np.log(SG); area = np.diff(XB ** 2); n = len(G)
    base = np.array([area / max((min(8.0, 8.1 / g["Re"])) ** 2 - 0.15 ** 2, 1) for g in G]); print("galaxies", n, "strays per galaxy", FP, "made-up samples per row", NS)      # share of evenly spread strays per bin (field half-width 8.1 kpc)
    lm = np.log10(MC); Pm = np.exp(-0.5 * ((lm - 5.2) / 0.4) ** 2); Pm /= Pm.sum(); Pf = np.exp(-0.5 * ((lm - 4.9) / 0.3) ** 2); Pf /= Pf.sum()                                  # masses of clusters and of strays (faint)
    def m2(p, a, b, C):
        w = np.exp(-0.5 * ((ls - p[0]) / np.exp(p[1])) ** 2) + 1e-12; w /= w.sum(); tot = 0
        for i in range(n):
            if C[i].sum() == 0: continue
            q = Y[a, b, i]; q = q / np.maximum(q.sum(2, keepdims=True), 1e-6); fs = (FP * Pf / (FP * Pf + max(G[i]["N"] - FP, 3) * Pm))[None, :, None]; q = (1 - fs) * q + fs * (base[i] / base[i].sum())[None, None, :]; L = (C[i][None] * np.log(np.maximum(q, 1e-9))).sum((1, 2)); k = L.max(); tot += -2 * (k + np.log((w * np.exp(L - k)).sum()))
        return tot + 1e2 * max(0, -1.6 - p[1]) ** 2 + 1e2 * max(0, p[1] - 0.3) ** 2 + 1e2 * max(0, p[0] - ls[-1]) ** 2 + 1e2 * max(0, ls[0] - p[0]) ** 2
    for b, foot in enumerate(FT):
        for s in (1.5, 2.5):
            for a, w in enumerate(W):
                rng = np.random.default_rng([22, b, a]); D = np.empty((NS, 4))
                for t in range(NS):
                    C = np.zeros((n, len(MC), len(XB) - 1))
                    for i in range(n):
                        j = np.argmin(abs(ls - np.log(s) - 0.35 * rng.normal())); N = max(G[i]["N"] - FP, 3); C[i] = rng.poisson(N * Pm[:, None] * Y[a, b, i, j] + FP * Pf[:, None] * base[i][None])
                    D[t] = [minimize(m2, [np.log(s), np.log(0.4)], args=(c, b, C), method="Nelder-Mead", options=dict(maxiter=90, xatol=0.01, fatol=0.02)).fun for c in range(4)]
                print(f"{foot:9s} start {s} truth {w} ({int(C.sum())} clusters used): ", " | ".join(f"over {W[c]} {np.median(D[:, c] - D[:, a]):+6.1f}, told apart {np.mean(D[:, c] - D[:, a] >= 6):.2f}, wrong {np.mean(D[:, c] - D[:, a] <= -6):.2f}" for c in range(4) if c != a), flush=True)
