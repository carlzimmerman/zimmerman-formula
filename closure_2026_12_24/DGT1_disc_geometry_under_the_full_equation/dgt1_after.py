#!/usr/bin/env python3
"""DGT1, after the fact, changes no word.   python3 -B dgt1_after.py fine | reach | store | discs canonical|alt (again until all are done)
fine: main row on a finer grid.  reach: how wide the matter must lie for geometry to make the trend.  discs: GSH1's 164 measured discs through the theory's own equation (GSH1 used the quasi-linear form)
Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, math; sys.dont_write_bytecode = True
import numpy as np, dgt1 as T
H = T.HERE; L10 = np.log10; S = T.Out(); END = "\nAfter the fact. Information only; adopts nothing; kappa = 1/2 FITTED; footings never pooled.\n"
if sys.argv[1] == "fine":
    F = T.Field(dr=0.0125, dz=0.002, qr=1.05, qz=1.06, nr=128, nz=10); S(f"grid {F.nr} x {F.nz}")
    for ft in T.A0: K, s = T.read(F, T.A0[ft], {}); S(f"[{ft}] main row, finer grid: last ring {s['edge'][0]:+.4f}, inside {s['inside'][0]:+.4f}, edge minus inside {s['diff'][0]:+.4f}, width {s['wid'][0]:+.4f}, 300 kpc {s['far300'][0]:+.4f}")
    open(os.path.join(H, "dgt1_after_fine.out"), "w").write("\n".join(S.L) + END)
if sys.argv[1] == "reach":
    S("Kuzmin discs (exact answer): full minus simple in dex of speed at the last ring R, by disc length a over R and share of the mass beyond R; Newtonian pull 0.05 a0")
    for a in (0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0): y = 0.05; tot = y * math.sqrt(1 + a * a); S(f"  a/R {a:.1f}, mass beyond R {a / math.sqrt(1 + a * a):.2f}: {0.5 * float(L10(T.nu(np.array(tot), T.EPS) / T.nu(np.array(y), 0.0))):+.4f} (0.003 left out {0.5 * float(L10(T.nu(np.array(tot), 0.0) / T.nu(np.array(y), 0.0))):+.4f})")
    S("mass beyond the last ring in the made-up discs of the main row:")
    for mb in T.MB: S(f"  10^{mb}: " + ", ".join(f"x {x:+.1f} {(lambda g: (g['Ms'] * (1 + g['L'] / g['Rd']) * math.exp(-g['L'] / g['Rd']) + (lambda t: float((2 * math.pi * t * g['sg'](t)).sum() * (t[1] - t[0])))(np.linspace(g['L'], 8 * g['R'], 20000))) / g['M'])(T.disc(mb, x, {})):.2f}" for x in T.XS))
    open(os.path.join(H, "dgt1_after_reach.out"), "w").write("\n".join(S.L) + END)
STORE = os.path.join(H, "..", "..", "_external_data", "dgt1")
if sys.argv[1] == "store":   # GSH1's 164 measured discs and the law's own miss, once
    import pickle; sys.path.insert(0, os.path.join(H, "..", "..", "closure_2026_12_22", "GSH1_gas_share_of_equal_discs")); sys.argv = sys.argv[:1]; import gsh1_edge_after as X
    G = X.fresh(); keep = [dict(n=g["n"], x=g["x"], mb=g["mb"], r=np.array(g["r"]), i=np.array(g["i"]), Rd=float(g["Rd"]), Ms=float(g["Ms"]), h=X.KEEP[g["n"]]) for g in G]; pickle.dump((keep, {ft: X.E.misses(G, "law", T.A0[ft]) for ft in T.A0}), open(os.path.join(STORE, "discs.pkl"), "wb")); print(len(G))
if sys.argv[1:2] == ["discs"]:   # in parts of at most 70 s; a coarser grid, checked on the main row first
    import pickle, time; t0 = time.time(); ft = sys.argv[2]; a0 = T.A0[ft]; G, M = pickle.load(open(os.path.join(STORE, "discs.pkl"), "rb")); fn = os.path.join(STORE, f"discs_{ft}.json"); C = json.load(open(fn)) if os.path.exists(fn) else {}; F = T.Field(out=30, dr=0.025, dz=0.004, qr=1.1, qz=1.13, nr=60, nz=5)
    if "main row" not in C: K, s = T.read(F, a0, {}); C["main row"] = [s["edge"][0], s["diff"][0]]
    for g in G:
        if g["n"] in C or time.time() - t0 > 65: continue
        L = g["r"][-1]; hr, hs = g["h"]; e = hr[-1] + 0.5 * (hr[-1] - hr[-2]); q = dict(L=L, Rd=g["Rd"], R=e, ss=lambda r: g["Ms"] / (2 * math.pi * g["Rd"] ** 2) * np.exp(-r / g["Rd"]), sg=lambda r: np.where(r <= e, np.interp(r, hr, hs), 0.0)); m = T.model(F, q, a0, {}); C[g["n"]] = np.interp(g["r"], m["r"], L10(m["full"] / m["simple"])).tolist()
    json.dump(C, open(fn, "w")); print(ft, len(C) - 1, "of", len(G), f"{time.time() - t0:.0f} s, main row on this grid {C['main row']}")
    if len(C) == len(G) + 1:
        sys.path.insert(0, os.path.join(H, "..", "..", "closure_2026_12_22", "GSH1_gas_share_of_equal_discs")); sys.argv = sys.argv[:1]; import gsh1_edge_after as X
        e, i = M[ft]; z = lambda v: "%+.4f +- %.4f" % tuple(np.ravel(w)[0] for w in X.fit(v, G)); ce, ci = np.array([C[g["n"]][-1] for g in G]), np.array([np.median(np.array(C[g["n"]])[g["i"]]) for g in G]); S(f"[{ft}] main row on this coarser grid: last ring {C['main row'][0]:+.4f}, edge minus inside {C['main row'][1]:+.4f}")
        S(f"[{ft}] {len(G)} measured discs, the theory's own equation, true thickness, 0.003 kept: slope on x of log(V full / V simple): last ring {z(ce)}, inside {z(ci)}, edge minus inside {z(ce - ci)}"); S(f"[{ft}] the law's own miss, edge minus inside: simple form {z(e - i)}, this equation {z(e - i - ce + ci)}; last ring: simple form {z(e)}, this equation {z(e - ce)}"); open(os.path.join(H, f"dgt1_after_discs_{ft}.out"), "w").write("\n".join(S.L) + END)
