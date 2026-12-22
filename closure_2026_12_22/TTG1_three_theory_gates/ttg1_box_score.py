#!/usr/bin/env python3
"""TTG1 G0b, Z2: how much cold dark energy sits around the lumps of ordinary matter in the box, with the law and without it (same random numbers).
    TTG1_SCRATCH=<scratch with the boxes> python3 -B ttg1_box_score.py lumps <L> <seed>   -> lumps_*.json in scratch
    TTG1_SCRATCH=... python3 -B ttg1_box_score.py score                                    -> ttg1_box_score.out / .json ; exit 1 if a check fails.
Information only; footings never pooled. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math, json, glob
sys.dont_write_bytecode = True
from ttg1_lib import *
from scipy.spatial import cKDTree
from scipy.ndimage import maximum_filter, gaussian_filter
RHO = 0.315 * 3 * H674 ** 2 * C ** 2 / (8 * math.pi * G) * MPC / MS                                      # all matter today, Msun/Mpc^3  (H674 in 1/Mpc)
def lumps(foot, L, seed, N=128, M=256):
    q = np.load(os.path.join(SCR, f"box_{foot}_L{L:g}_N{N}_M{M}_s{seed}.npz")); xb, xc = [np.asarray(q[k], float) % L for k in ("xb", "xc")]; mb, mc = RHO * L ** 3 * FB / N ** 3, RHO * L ** 3 * (1 - FB) / N ** 3; g = 256; d = np.histogramdd(xb, bins=(g,) * 3, range=[(0, L)] * 3)[0]; d = gaussian_filter(d, 1.0, mode="wrap") * g ** 3 / N ** 3
    pk = np.argwhere((d == maximum_filter(d, 5, mode="wrap")) & (d > 60)); c = (pk + 0.5) * L / g; tb, tc = cKDTree(xb, boxsize=L), cKDTree(xc, boxsize=L); R0 = max(0.25, 1.3 * L / M)
    for R in (2 * R0, 1.5 * R0, R0, R0, R0):
        ix = tb.query_ball_point(c, R); c = np.array([(c[i] + np.mean((xb[j] - c[i] + L / 2) % L - L / 2, 0)) % L if len(j) else c[i] for i, j in enumerate(ix)])
    n = lambda t, R: t.query_ball_point(c, R, return_length=True); m0 = n(tb, R0) * mb; o = np.argsort(-m0); keep = []; tr = cKDTree(c, boxsize=L); near = tr.query_ball_point(c, 1.0); dead = np.zeros(len(c), bool)
    for i in o:
        if dead[i] or m0[i] < 30 * mb: continue
        keep.append(i); dead[near[i]] = True
    c = c[keep]; res = {f"{k}{R}": (n(t, R) * m).tolist() for R in (0.25, 0.5, 1.0) for k, t, m in (("b", tb, mb), ("c", tc, mc))}; return dict(x=c.tolist(), R0=R0, mb=mb, mc=mc, **res)
if sys.argv[1:2] == ["lumps"]:
    L, seed = float(sys.argv[2]), int(sys.argv[3]); o = {f: lumps(f, L, seed) for f in ("off",) + FOOT}; json.dump(o, open(os.path.join(SCR, f"lumps_L{L:g}_s{seed}.json"), "w")); print(L, seed, {f: len(v["x"]) for f, v in o.items()}); sys.exit(0)
OUT, BAD = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
P("TTG1 Z2: cold dark energy around lumps of ordinary matter, from the equations alone. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
RES = {}
for fn in sorted(glob.glob(os.path.join(SCR, "lumps_L*_s*.json"))):
    o = json.load(open(fn)); L = float(fn.split("_L")[1].split("_")[0]); seed = fn.split("_s")[-1].split(".")[0]; off = o["off"]; t = cKDTree(np.array(off["x"]) % L, boxsize=L)
    for f in FOOT:
        q = o[f]; d, j = t.query(np.array(q["x"]) % L, distance_upper_bound=0.4); ok = np.isfinite(d); P(f"\n[{f}] box {L:g} Mpc, random numbers {seed}: {len(q['x'])} lumps with the law, {len(off['x'])} without; {ok.sum()} are the same lump (centres within 0.4 Mpc)")
        for R in (0.25, 0.5, 1.0):
            if R < 1.2 * L / 256 * 1.0 or R < off["R0"] * 0.99: continue
            co, cn, bo, bn = np.array(off[f"c{R}"])[j[ok]], np.array(q[f"c{R}"])[ok], np.array(off[f"b{R}"])[j[ok]], np.array(q[f"b{R}"])[ok]; key = np.array(off["c0.5"])[j[ok]]; row = []
            for lo, hi in ((1e11, 1e12), (1e12, 1e13), (1e13, 1e14), (1e14, 1e16)):
                m = (key >= lo) & (key < hi) & (co > 40 * off["mc"])
                if m.sum() < 4: continue
                r, rb = cn[m] / co[m], bn[m] / np.maximum(bo[m], 1); s = dict(n=int(m.sum()), cold=float(np.median(r)), lo=float(np.percentile(r, 16)), hi=float(np.percentile(r, 84)), ordinary=float(np.median(rb)), share_on=float(np.median(cn[m] / np.maximum(bn[m], 1))), share_off=float(np.median(co[m] / np.maximum(bo[m], 1)))); RES[f"{f}|{L:g}|{seed}|{R}|{lo:.0e}"] = s
                row.append(f"cold {lo:.0e} to {hi:.0e} ({s['n']}): cold x {s['cold']:.3f} ({s['lo']:.2f} to {s['hi']:.2f}), ordinary x {s['ordinary']:.2f}, cold/ordinary {s['share_off']:.1f} -> {s['share_on']:.1f}")
            P(f"   within {R} Mpc: " + "; ".join(row))
        # by the lump's own ordinary mass, as an observer would sort them
        Rm = 0.5; bo, co, bn, cn = [np.array(v[k]) for v, k in ((off, f"b{Rm}"), (off, f"c{Rm}"), (q, f"b{Rm}"), (q, f"c{Rm}"))]; e = np.geomspace(3e10, 3e13, 7); row = []
        for lo, hi in zip(e[:-1], e[1:]):
            a, b = (bo >= lo) & (bo < hi), (bn >= lo) & (bn < hi)
            if min(a.sum(), b.sum()) >= 6: row.append(f"{math.sqrt(lo * hi):.1e}: {np.median(cn[b]) / np.median(co[a]):.2f}"); RES[f"{f}|{L:g}|{seed}|byordinary|{lo:.1e}"] = float(np.median(cn[b]) / np.median(co[a]))
        P("   cold within 0.5 Mpc at the SAME ordinary mass within 0.5 Mpc, law over no law: " + "; ".join(row))
for f in FOOT:
    v = [(k, s) for k, s in RES.items() if k.startswith(f) and isinstance(s, dict)]; w = max(v, key=lambda t_: abs(math.log(t_[1]["cold"]))) if v else None
    if w: check(f"Z2_amounts_{f}", all(abs(s["cold"] - 1) < 0.2 for _, s in v), f"cold mass around the same lump with the law over without it: medians from {min(s['cold'] for _, s in v):.3f} to {max(s['cold'] for _, s in v):.3f} in {len(v)} bins (line: within 20 per cent of 1)")
json.dump(RES, open(os.path.join(HERE, "ttg1_box_score.json"), "w"), indent=1); P(f"checks failed: {BAD}"); open(os.path.join(HERE, "ttg1_box_score.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
