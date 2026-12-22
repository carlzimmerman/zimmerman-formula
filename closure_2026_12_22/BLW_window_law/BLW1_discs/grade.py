#!/usr/bin/env python3
"""BLW1: SPD1's grader on the window fields; controls N, Q, A; what drives the tilt.  grade.py [--mutate]   exit 1 if a control fails (or, with --mutate, if it bites)"""
import json, sys
from blwlib import *
import qx8 as Q8, spd1 as SP
MUT = "--mutate" in sys.argv; OUT = []; J = {}; NODES = Q8.NODES; SHP = ("ball",) if MUT else W.SHAPES
def P(s=""): print(s, flush=True); OUT.append(str(s))
GAL = Q8.load_sparc(); n = len(GAL); Z = np.load(os.path.join(HERE, "sparc_T_MUTATE.npz" if MUT else "sparc_T.npz")); off = np.concatenate([[0], np.cumsum(Z["count"])]); assert list(Z["count"]) == [len(q["R"]) for q in GAL]
split = lambda A: [A[..., off[i]:off[i + 1]] for i in range(n)]
gr = lambda T, a0: SP.grade_set(GAL, T, a0, range(n), False, np.random.default_rng(SP.SEED))
def word(r): a = SP.sline(r["S_ex"]); b = abs(r["t_ex"]) <= SP.LINE_T; return "DISCS FIT" if a and b else "G10a ONLY" if a else "DISCS FAIL"
P(f"BLW1 SPARC{' -- MUTATE: deep constant x 2/3' if MUT else ''}. kappa = 1/2, 5.41, L* FITTED; footings never pooled; lines rms <= {SP.LINE_S}, median U 0.50 to 0.80, |tilt| <= {SP.LINE_T}\n")
OK = {}; q11 = json.load(open(os.path.join(REPO, "closure_2026_11_06/QX11_fg1_tilt_exact/qx11.json")))["footings"]; AQ = {}; RA = {}
for f, a0 in FOOT.items():
    AQ[f] = [np.load(os.path.join(Q8.PARTS, f, f"{i:03d}.npz"))["T"] for i in range(n)]; RA[f] = gr(AQ[f], a0); r = RA[f]; OK["A", f] = abs(r["t_ex"] - q11[f]["tilt_exact"]) < 1e-9 and abs(r["S_ex"]["rms"] - q11[f]["S_exact"]["rms"]) < 1e-9
    P(f"control A [{f}] AQUAL parts: rms {r['S_ex']['rms']:.4f}, median U {r['S_ex']['U_median']:.2f}, tilt {r['t_ex']:+.3f} -> {'PASS' if OK['A', f] else 'FAIL'}; the algebraic law (T = 0): rms {r['S_law']['rms']:.4f}, U {r['S_law']['U_median']:.2f}, tilt {r['t_law']:+.3f}")
if not MUT:                                      # from here on AQUAL carries UGC02953 refitted (gascheck.py); control A above used QX8's parts as stored
    iu = [i for i in range(n) if GAL[i]["name"] == "UGC02953"][0]
    for f, a0 in FOOT.items(): AQ[f][iu] = np.load(os.path.join(HERE, "ugc02953_aqual.npz"))[f]; r = gr(AQ[f], a0); P(f"AQUAL with UGC02953 refitted [{f}]: rms {r['S_ex']['rms']:.4f}, median U {r['S_ex']['U_median']:.2f}, tilt {r['t_ex']:+.3f}")
fine = np.load(os.path.join(HERE, "sparc_T_fine.npz")) if not MUT else None
for s in SHP:
    x = Z[f"{s}_nt"]; g = np.isfinite(x); d = np.abs(x[g] - 1); OK["N", s] = np.mean(d <= .02) >= .95; rec = Z[f"{s}_rec"]
    P(f"control N {s}: windows/direct Newton at {g.sum()} (radius, U) pairs: median {np.median(x[g]):.4f}, 5 and 95 per cent {np.percentile(x[g], 5):.4f} {np.percentile(x[g], 95):.4f}, extremes {x[g].min():.3f} {x[g].max():.3f}; within 2 per cent at {100 * np.mean(d <= .02):.2f} per cent (at U 0.6: {100 * np.nanmean(np.abs(x[2][np.isfinite(x[2])] - 1) <= .02):.2f}) -> {'PASS' if OK['N', s] else 'FAIL'}")
    if not MUT:
        T0 = np.concatenate([split(Z[f"{s}_T"])[i] for i in fine["idx"]], axis=-1); dT = np.abs(fine[f"{s}_T"] - T0)[0]; OK["Q", s] = np.mean(dT <= .005) >= .95; P(f"control Q {s}: 1.5 times finer, {len(fine['idx'])} galaxies: |dT| median {np.median(dT):.5f}, 95 per cent {np.percentile(dT, 95):.5f}, largest {dT.max():.4f} -> {'PASS' if OK['Q', s] else 'FAIL'}")
x = Z["ball_rec"]; P(f"mass model against SPARC's own Vgas, Vdisk, Vbul at U 0.5 (V^2 ratio): 5, 50, 95 per cent {np.percentile(x, 5):.3f} {np.median(x):.3f} {np.percentile(x, 95):.3f}\n")
TT = {(s, m, f): split(Z[f"{s}_T"][k, j]) for s in SHP for k, m in enumerate("PL") for j, f in enumerate(FOOT)}; RES = {}
for f, a0 in FOOT.items():
    P(f"=== {f}")
    for s in SHP:
        for m in "PL":
            r = gr(TT[s, m, f], a0); RES[s, m, f] = r; c = all(OK.get(k, True) for k in (("A", f), ("N", s), ("Q", s))); w = word(r) if c else "NO WORD (control failed)"; J[f"{m}-{s} {f}"] = dict(word=w, rms=r["S_ex"]["rms"], U=r["S_ex"]["U_median"], tilt=r["t_ex"], sd=r["sd_ex"])
            P(f"  {m}-{s:8s} rms {r['S_ex']['rms']:.4f}  median U {r['S_ex']['U_median']:.2f}  tilt {r['t_ex']:+.3f} (bootstrap sd {r['sd_ex']:.3f}; U slow {r['medU_lo_ex']:.3f}, fast {r['medU_hi_ex']:.3f})  -> {w}{'' if r['sd_ex'] < SP.LINE_T / 2 else ', tilt NOT RESOLVED'}")
if not MUT:
    P("\n=== the ball on other mass models (information, no word)")
    for v, d in (("rings", "gas in flat rings as QX8, sums 1.5 times finer"), ("thick", "both scale heights doubled")):
        Y = np.load(os.path.join(HERE, f"sparc_T_{v}.npz")); x = Y["ball_nt"]; x = x[np.isfinite(x)]
        for j, (f, a0) in enumerate(FOOT.items()): r = gr(split(Y["ball_T"][0, j]), a0); J[f"P-ball {v} {f}"] = dict(rms=r["S_ex"]["rms"], U=r["S_ex"]["U_median"], tilt=r["t_ex"], word="information"); P(f"  {d}, {f}: rms {r['S_ex']['rms']:.4f}  median U {r['S_ex']['U_median']:.2f}  tilt {r['t_ex']:+.3f}; would read {word(r)}; Newton within 2 per cent at {100 * np.mean(np.abs(x - 1) <= .02):.1f} per cent")
    P("\n=== what drives the tilt (information). Slow: 0 < Vflat < 100 km/s, fast: > 150, SPD1's quality cut")
    Rd = [max(q["meta"]["Rdisk"], .05) for q in GAL]; good = [q["meta"]["Q"] <= 2 and q["meta"]["Inc"] >= 30 for q in GAL]; lo = [i for i in range(n) if good[i] and 0 < GAL[i]["meta"]["Vflat"] < 100]; hi = [i for i in range(n) if good[i] and GAL[i]["meta"]["Vflat"] > 150]
    for f, a0 in FOOT.items():
        P(f"--- {f}: median T at U 0.6 by R/R_d (slow | fast; number of radii)")
        for a, b in ((0, 1), (1, 2), (2, 3), (3, 5), (5, 8), (8, 99)):
            def md(T, S): v = np.concatenate([T[i][2][(GAL[i]["R"] / Rd[i] >= a) & (GAL[i]["R"] / Rd[i] < b)] for i in S]); return np.median(v) if len(v) else np.nan, len(v)
            P(f"   {a} to {b}: " + "; ".join(f"{nm} {md(T, lo)[0]:+.3f} | {md(T, hi)[0]:+.3f}" for nm, T in [("AQUAL", AQ[f])] + [(s, TT[s, "P", f]) for s in SHP]) + f"   ({md(AQ[f], lo)[1]} | {md(AQ[f], hi)[1]})")
        P("    tilt when the correction T is kept only in part (rest = algebraic law, T = 0)")
        for nm, T in [("AQUAL", AQ[f])] + [(s, TT[s, "P", f]) for s in SHP]:
            o = []
            for lab, fu in (("T < 0 only", lambda i, t: np.minimum(t, 0)), ("T > 0 only", lambda i, t: np.maximum(t, 0)), ("R < 2 R_d only", lambda i, t: t * (GAL[i]["R"] < 2 * Rd[i])), ("R > 2 R_d only", lambda i, t: t * (GAL[i]["R"] >= 2 * Rd[i])), ("slow galaxies only", lambda i, t: t * (i in lo)), ("fast galaxies only", lambda i, t: t * (i in hi))): r = gr([fu(i, T[i]) for i in range(n)], a0); o.append(f"{lab} {r['t_ex']:+.3f} (rms {r['S_ex']['rms']:.4f})")
            P(f"     {nm:8s} all {gr(T, a0)['t_ex']:+.3f}; " + "; ".join(o))
        def ubest(T): return np.array([Q8.UPS[Q8.fit_one(GAL[i], np.log10(np.maximum(SP.nu(GAL[i]["GB"], a0) * GAL[i]["GB"], 1e-300)) + np.array([np.interp(SP.lU, SP.lN, T[i][:, j]) for j in range(T[i].shape[1])]))[2]] for i in range(n)])
        u0, u1, us = ubest([0 * t for t in AQ[f]]), ubest(TT["ball", "P", f]), ubest(TT["poisson", "P", f]); P(f"    best star mass, algebraic law -> ball window -> poisson window: slow median {np.median(u0[lo]):.2f} -> {np.median(u1[lo]):.2f} -> {np.median(us[lo]):.2f}; fast {np.median(u0[hi]):.2f} -> {np.median(u1[hi]):.2f} -> {np.median(us[hi]):.2f}; slow at the upper edge of the grid (1.20): {np.mean(u0[lo] > 1.195):.2f} -> {np.mean(u1[lo] > 1.195):.2f}, at the lower edge (0.30): {np.mean(u0[lo] < .305):.2f} -> {np.mean(u1[lo] < .305):.2f}")
        k = sorted(lo, key=lambda i: -(u1[i] - u0[i]))[:12]; P("    slow galaxies raised most by the ball: " + ", ".join(f"{GAL[i]['name']} {u0[i]:.2f}->{u1[i]:.2f}" for i in k)); k = sorted(hi, key=lambda i: u1[i] - u0[i]); P("    fast galaxies lowered most: " + ", ".join(f"{GAL[i]['name']} {u0[i]:.2f}->{u1[i]:.2f}" for i in k[:8]) + "; raised most: " + ", ".join(f"{GAL[i]['name']} {u0[i]:.2f}->{u1[i]:.2f}" for i in k[-8:]))
        # which galaxies carry the rms: change of weighted square against AQUAL
        def sq(T): L = [Q8.fit_one(GAL[i], np.log10(np.maximum(SP.nu(GAL[i]["GB"], a0) * GAL[i]["GB"], 1e-300)) + np.array([np.interp(SP.lU, SP.lN, T[i][:, j]) for j in range(T[i].shape[1])])) for i in range(n)]; return np.array([a[0] for a in L]), sum(a[1] for a in L)
        qb, w = sq(TT["ball", "P", f]); qa, w = sq(AQ[f]); d = (qb - qa) / w; k = np.argsort(-d)[:8]; P(f"    mean square, ball minus AQUAL: {d.sum():.6f}; from the first eight galaxies {d[k].sum():.6f}: " + ", ".join(f"{GAL[i]['name']} {d[i]:.6f}" for i in k))
bad = [str(k) for k, v in OK.items() if not v]; P(f"\ncontrols failed: {bad or 'none'}"); ex = 1 if bad else 0
if MUT:
    J0 = json.load(open(os.path.join(HERE, "grade.json"))); ch = [k for k in J if J[k]["word"] != J0[k]["word"]]; ex = 1 if ch else 0; P(f"MUTATE {'BITES' if ch else 'DOES NOT BITE'}: words changed: " + (", ".join(f"{k} {J0[k]['word']} -> {J[k]['word']}" for k in ch) or "none"))
json.dump(J, open(os.path.join(HERE, "grade_MUTATE.json" if MUT else "grade.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "grade_MUTATE.out" if MUT else "grade.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(ex)
