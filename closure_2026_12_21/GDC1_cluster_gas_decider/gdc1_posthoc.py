#!/usr/bin/env python3
"""GDC1 post hoc cuts (not in FROZEN_CRITERIA.md; they set no word): why MUTATE missed its line, and whether the excess sits inside R500,
in heavy clusters, or in cool cores.   python3 -I gdc1_posthoc.py -> gdc1_posthoc.out        kappa = 1/2, 5.41 and L* FITTED."""
import importlib.util, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); a_ = sys.argv; sys.argv = ["x", "none"]
def mod(n, f):
    s = importlib.util.spec_from_file_location(n, os.path.join(HERE, f)); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
G = mod("g", "gdc1_fit.py"); sys.argv = a_; F = G.F; OUT = []
def P(s): print(s); OUT.append(s)
def dl(d, e):
    d, e = np.asarray(d, float), np.asarray(e, float); w = 1 / e ** 2; m = (w * d).sum() / w.sum(); q = (w * (d - m) ** 2).sum(); c = w.sum() - (w ** 2).sum() / w.sum()
    t2 = max(0.0, (q - (len(d) - 1)) / c) if len(d) > 1 and c > 0 else 0.0; w = 1 / (e ** 2 + t2); return float((w * d).sum() / w.sum())
def boot(d, e, nb=2000, seed=17):
    r = np.random.default_rng(seed); d, e = np.asarray(d), np.asarray(e); return float(np.std([dl(d[i], e[i]) for i in r.integers(0, len(d), (nb, len(d)))]))
def like_r(P0, Mg, R5, lo=0.0, hi=1e9):
    """RAW13b's likelihood on the annuli lying between lo and hi (Mpc) only, own background annulus"""
    p = dict(P0); p["Mgas500"], p["R500"], p["X_sel"] = Mg, R5, p["X_m1.0"]; K = F.model_K(p, 4.0); idx, nb = F.annuli(p, F.EDGES, (4.0, 6.0), F.EDGES[0])
    C, X, M = F.bins(np.array(p["C_m1.0"], float), idx, nb), F.bins(np.asarray(p["X_sel"]), idx, nb), F.bins(K, idx, nb); g = X > 0
    for i in range(nb - 1): g[i] &= F.EDGES[i] >= lo - 1e-9 and F.EDGES[i + 1] <= hi + 1e-9
    if X[-1] <= 0 or g[:-1].sum() < 1: return None
    g[-1] = True; return G.est(F.ll_table(C[g], X[g], M[..., g])[0][0])
J = json.load(open(os.path.join(HERE, "gdc1.json"))); R = json.load(open(os.path.join(HERE, "tmp", "fit_PX.json"))); T = json.load(open(os.path.join(HERE, "gdc1_targets.json"))); PR = {**G.load("P"), **G.load("X")}
P("GDC1 post hoc (sets no word)")
TP = [t for t in T if t["set"] == "P" and t["name"] in J["fit"] and "central" in J["fit"][t["name"]]["sweep"]]; core = {}
for t in TP:
    p = PR[G.key(t)]; core[t["name"]] = float(np.asarray(p["X_m1.0"])[F.RC < 0.5].sum())
live = [t for t in TP if core[t["name"]] > 0]; dead = [t["name"] for t in TP if core[t["name"]] <= 0]; P(f"1. no exposure at the cluster itself: {dead} (outside the DR1 half-sky); the frozen sample rule kept it because its background annulus has exposure")
d = np.array([J["fit"][t["name"]]["sweep"]["central"]["d"] for t in live]); e = np.array([J["fit"][t["name"]]["sweep"]["central"]["e"] for t in live]); mu = np.array([R["mutate"][t["name"]][0] for t in live])
P(f"   without it: D {dl(d, e):+.4f} +- {boot(d, e):.4f} (n {len(d)}); MUTATE rms {d.std():.3f} -> {mu.std():.3f} (x{mu.std() / d.std():.1f}); as frozen it was 0.212 -> 0.394 (x1.9, line x2)")
P("2. by published gas mass"); mg = np.array([np.exp(np.mean([np.log(G.rows70(r)[0]) for r in t["rows"]])) for t in live])
for lab, m in (("M_gas >= 1.73e13 (the heavy-tercile cut)", mg >= 1.73e13), ("below it", mg < 1.73e13)): P(f"   {lab}: D {dl(d[m], e[m]):+.4f} +- {boot(d[m], e[m]):.4f} (n {m.sum()}: {', '.join(t['name'] for t, q in zip(live, m) if q)})")
P("3. only annuli inside the published R500 (where the published mass is defined), only outside it, and 0.40 Mpc to R500")
for lab, f in (("inside R500", lambda R5: (0.0, 1.08 * R5)), ("outside R500", lambda R5: (0.92 * R5, 3.0)), ("0.40 Mpc to R500", lambda R5: (0.40, 1.08 * R5))):
    v = []
    for t in live:
        x = [like_r(PR[G.key(t)], *G.rows70(r), *f(G.rows70(r)[1])) for r in t["rows"]]; x = [q for q in x if q is not None and not q[2]]
        if x: v.append((np.mean([q[0] for q in x]), np.mean([q[1] for q in x]), t["name"]))
    a, b = np.array([q[0] for q in v]), np.array([q[1] for q in v]); P(f"   {lab:17s} D {dl(a, b):+.4f} +- {boot(a, b):.4f} (n {len(v)}; median {np.median(a):+.3f})")
P("4. the lensing clusters against the pointed clusters: raw / catalogue"); ok = [t for t in live if "cat" in J["fit"][t["name"]] and not J["fit"][t["name"]]["cat"]["edge"]]
a = np.array([J["fit"][t["name"]]["cat"]["d"] for t in ok]); b = np.array([J["fit"][t["name"]]["cat"]["e"] for t in ok]); hv = np.array([G.CAT[t["erass"]]["Mg"] if hasattr(G, "CAT") else G.catalogue()[t["erass"]]["Mg"] for t in ok]) >= 1.73e13
for lab, m in (("all", hv | ~hv), ("catalogue-heavy", hv)): P(f"   pointed, {lab}: {dl(a[m], b[m]):+.4f} +- {boot(a[m], b[m]):.4f} (n {m.sum()}); KiDS lensing clusters +0.144 / +0.114 / +0.094 light / middle / heavy")
open(os.path.join(HERE, "gdc1_posthoc.out"), "w").write("\n".join(OUT) + "\n")
