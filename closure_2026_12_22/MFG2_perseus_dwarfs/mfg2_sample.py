#!/usr/bin/env python3
"""MFG2: the galaxies of the Perseus cluster that have a published radius of their star cluster system. The radius itself is NOT read here.
  python3 -I mfg2_sample.py QUERYDIR        writes mfg2_sample_blind.json beside this file
QUERYDIR holds the answers of the queries listed in FROZEN_CRITERIA.md section 2. Stellar mass and effective radius: the table of Saifollahi et al. 2025. Adopts nothing."""
import json, os, sys
import numpy as np
Q = sys.argv[1]; HERE = os.path.dirname(os.path.abspath(__file__)); f = lambda s: float(s) if s.strip() else float("nan")
def rd(p):
    L = [l.rstrip("\n").split("\t") for l in open(os.path.join(Q, p)) if l.strip() and not l.startswith("#")]
    assert not any(c.strip() in ("RGC", "E_RGC", "e_RGC", "NNSC+GV") or (p.startswith("mar") and c.strip() == "NGC") for c in L[0]), "a sealed column is in " + p
    return {r[0].strip(): [c.strip() for c in r] for r in L[3:]}
A, V, P, E, has = rd("pers_gal.tsv"), rd("mar_visual.tsv"), rd("mar_phot.tsv"), rd("mar_ext.tsv"), set(rd("has_radius.tsv"))
RA0, DE0, D = 49.9507, 41.5117, 72.0                                                                        # NGC 1275; distance used by both papers, Mpc
G = []
for k, a in A.items():
    p, v = P[k], V[k]; ra, de = f(a[1]), f(a[2]); R = np.hypot((ra - RA0) * np.cos(np.radians(DE0)), de - DE0) * np.pi / 180 * D * 1000
    G.append(dict(id=k, logM=round(f(a[3]), 3), Re=f(a[4]), NGC=f(a[5]), eNGC=f(a[6]), n=f(p[5]), en=f(p[6]), q=f(p[7]), mu0=f(p[8]), AI=f(E[k][1]), flag=int(E[k][2]), morph=v[2], nuc=v[4] == "Yes", dist=v[5] == "Yes", Rcl=round(float(R), 1), radius=k in has))
def why(g):
    """first cut that takes a galaxy with a radius out of the clean sample"""
    if g["morph"] != "dE": return "not an early type"
    if g["dist"]: return "disturbed shape"
    if g["flag"] == 3: return "strong light of a neighbour (flag 3)"
    if not g["NGC"] >= 10: return "fewer than 10 clusters"
    if not 7.0 <= g["logM"] <= 9.6: return "stellar mass outside 1e7 to 4e9"
    if not g["Re"] >= 0.9: return "effective radius below 0.9 kpc"
    if not g["n"] <= 2.5: return "Sersic index above 2.5"
    return ""
for g in G: g["cut2"] = why(g); g["cut"] = g["cut2"] if g["radius"] else "no radius published"          # cut2: the same cuts without asking for a radius
H = [g for g in G if g["radius"]]; S = [g for g in H if not g["cut"]]; rich = [g for g in G if g["NGC"] >= 10]
print(len(G), "rows;", sum(np.isfinite(g["NGC"]) for g in G), "with a number of clusters;", len(rich), "with 10 or more;", len(H), "with a radius;", len(S), "in the clean sample;", sum(not g["cut2"] for g in G), "pass the same cuts with or without a radius")
c = {}
for g in H: c[g["cut"] or "kept"] = c.get(g["cut"] or "kept", 0) + 1
print("  ", c)
for lo, hi in ((10, 15), (15, 20), (20, 30), (30, 50), (50, 200)): x = [g for g in G if lo <= g["NGC"] < hi]; print(f"   {lo} to {hi} clusters: {len(x)} galaxies, {sum(g['radius'] for g in x)} with a radius")
for lo, hi in ((5, 7), (7, 8), (8, 8.5), (8.5, 9), (9, 9.7)): x = [g for g in rich if lo <= g["logM"] < hi]; print(f"   10 or more clusters, log M {lo} to {hi}: {len(x)}, {sum(g['radius'] for g in x)} with a radius; nucleated {sum(g['nuc'] for g in x)}")
for nm in ("logM", "Re", "n", "NGC", "Rcl", "AI"): print(f"   clean sample {nm}: 5, 50, 95 per cent", np.percentile([g[nm] for g in S], [5, 50, 95]).round(2))
print("   nucleated in the clean sample:", sum(g["nuc"] for g in S), " correlation of log M and log Re %.2f" % np.corrcoef([g["logM"] for g in S], np.log10([g["Re"] for g in S]))[0, 1])
json.dump(dict(galaxies=G), open(os.path.join(HERE, "mfg2_sample_blind.json"), "w"), indent=0)
