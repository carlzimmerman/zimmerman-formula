#!/usr/bin/env python3
"""BLW6 part 4, row discs: SYN14's 3,968 real edge-on discs.   nice -n 10 python3 -W ignore -B blw6_discs.py [MUTATE] -> blw6_discs[_MUTATE].out, .json
Push of ordinary matter against its own halo from the real neighbours = window pull on ordinary matter less that on cold dark energy at the disc's centre. All neighbours sit in the balls together (no sum over pairs), each with its counted halo; own system: half of it in every ball that touches the centre and is larger than it.
SYN14's list, depth draws (first 6 of 24), bend per unit push and likelihood, read through OVL1's loader (both read-only). Balls: 24 sizes from 8 kpc to 6 Mpc, 120 directions in opposite pairs, turned at random. The bend table belongs to a Newtonian grip of the halo (a kindness, see RESULT.md).
MUTATE: the cold part taken out of the balls (law read by ordinary matter alone); the push must go back to that of the law alone (above 0.8 of SYN14's; the row's word is FAILS already, so here the number is the test), exit 1. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
_m = "MUTATE" in __import__("sys").argv[1:]; import sys; sys.argv = sys.argv[:1]
from blw6_lib import *
import json, io, contextlib, time
OV = os.path.join(REPO, "closure_2026_12_22", "OVL1_count_once"); src = open(os.path.join(OV, "ovl1_discs.py")).read(); G_ = {"__name__": "x"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:src.index('P("\\n== 2. Outside field')].replace("__file__", repr(os.path.join(OV, "ovl1_discs.py"))), "ovl1_discs.py", "exec"), G_)
g_ = G_; V, ra, de, z, Mb, gid, cnt, gz, sv, own, dD, tr, head, depth, PHI, H0, C, n, ED = (g_[k] for k in ("V", "ra", "de", "z", "Mb", "gid", "cnt", "gz", "sv", "own", "dD", "tr", "head", "depth", "PHI", "H0c", "C", "n", "ED")); dA = np.load(ED + "/fc_main.npz")["dA"]
OUT, RES = [], {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
CA = [("B", D) for D in DS] + [("A", 0), ("A", 200), ("C", 0), ("law", 0)] if not _m else [("law", 0)]; NDR = 6; t0 = time.time()
P(f"BLW6 discs{' MUTATE (no cold in the balls)' if _m else ''}: {n} real edge-on discs. Line: push at most 0.12 of SYN14's forecast (root mean square along the axis). Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
# part of a halo (concentration 7) in a ball: table in ln(R/R200) and (c - R)/R200
lx, dy = np.linspace(-4, 5, 73), np.linspace(-1.3, 1.3, 105); xs, ms = (lambda x: (np.sqrt(x[1:] * x[:-1]), np.diff(mn(7 * x)) / mn(7)))(np.geomspace(1e-3, 1, 120)); TB = np.array([(cut(xs, np.maximum(math.exp(a) + dy, 0)[:, None], math.exp(a)) * ms).sum(1) for a in lx]).astype(np.float32).ravel(); own_half = np.array([(cut(xs, math.exp(a), math.exp(a)) * ms).sum() for a in lx])
def inball(c, R, R2): i = np.clip(((np.log(R / R2) + 4) * 8 + .5).astype(np.int32), 0, 72); y = (c - R) / R2; j = np.clip(((y + 1.3) * 40 + .5).astype(np.int32), 0, 104); return np.where(y > 1.02, 0, np.where((y < -1.02), 1, TB[i * 105 + j]))
Rb = np.geomspace(.008, 6., 24); dl = math.log(Rb[1] / Rb[0]); k = np.arange(60) + .5; cz = 1 - k / 60; ph = math.pi * (1 + 5 ** .5) * k; HALF = np.stack([np.sqrt(1 - cz ** 2) * np.cos(ph), np.sqrt(1 - cz ** 2) * np.sin(ph), cz], 1); DIR = np.concatenate([HALF, -HALF])
MM = m200(np.clip(Mb, 1e6, 1e13)); R2 = par(MM, 0.)[1] / 1e3; vol = 4 * math.pi / 3 * RHOB0 * (Rb * 1e3) ** 3; OUTP = np.zeros((n, NDR, len(CA), 2, 3))
CF = os.path.join(HERE, 'cache', f"discs{'_MUTATE' if _m else ''}.npz"); have = os.path.exists(CF)
if have: _z = np.load(CF); OUTP, NEAR = _z['p'], _z['near']
else: NEAR = np.full((n, NDR), np.inf)
for i in range(0 if have else n):
    g = np.random.default_rng(1000 + i); me = own[i]; D = dD[i]; u = V[me]; E1 = np.array([-math.sin(math.radians(ra[me])), math.cos(math.radians(ra[me])), 0]); N1 = np.cross(u, E1); v = N1 * math.sin(PHI[i]) - E1 * math.cos(PHI[i]); m = N1 * math.cos(PHI[i]) + E1 * math.sin(PHI[i])
    Jn = np.array(tr.query_ball_point(u, min(5.8 / D, 1.0))); dv = C * (gz[gid[Jn]] - gz[gid[me]]); Jn = Jn[(np.abs(dv) < 1500) | (gid[Jn] == gid[me])]; Jn = Jn[Jn != me]
    if len(Jn) == 0: continue
    P2 = (V[Jn] - u) @ np.stack([v, m], 1) * D; h0 = head[gid[me]]; p0 = (V[h0] - u) @ np.stack([v, m], 1) * D; gs, gi = np.unique(gid[Jn], return_inverse=True); hs = head[gs]; pg = (V[hs] - u) @ np.stack([v, m], 1) * D; dg = C * (gz[gs] - gz[gid[me]])
    sG = depth(g, np.linalg.norm(pg - p0, axis=1), dg, np.sqrt(283.0 ** 2 + np.where(cnt[gs] > 2, sv[gs], 0) ** 2 / np.maximum(cnt[gs], 1) + 0 * dg), 24); sG[gs == gid[me]] = 0; sM = depth(g, np.linalg.norm(P2 - pg[gi], axis=1), C * (z[Jn] - gz[gid[Jn]]), np.sqrt(283.0 ** 2 + (1.5 * sv[gid[Jn]]) ** 2), 24); sM[Jn == hs[gi]] = 0
    s0 = np.zeros(24) if h0 == me else depth(g, np.array([np.linalg.norm(p0)]), np.array([C * (z[me] - gz[gid[me]])]), np.array([math.hypot(283.0, 1.5 * sv[gid[me]])]), 24)[0]
    rr = np.random.default_rng(i); mo = Mb[me] / 2 + vol; co = X5 * vol + X5 / (1 + X5) * MM[me] * np.interp(np.log(Rb / R2[me]), lx, own_half)
    for d in range(NDR):
        X = np.column_stack([P2, sG[gi, d] + sM[:, d] - s0[d]]); r = np.sqrt((X ** 2).sum(1) + .003 ** 2); q = r < 6.; Q_ = np.linalg.qr(rr.normal(size=(3, 3)))[0]; nn = DIR @ Q_
        if not q.any(): continue
        NEAR[i, d] = r[q].min()
        X, r, mj, rj, cj = X[q], r[q], Mb[Jn][q], R2[Jn][q], X5 / (1 + X5) * MM[Jn][q]; c = np.sqrt(np.maximum(Rb[:, None, None] ** 2 + r ** 2 - 2 * Rb[:, None, None] * (nn @ X.T), 0)); R3 = Rb[:, None, None]; mb = mo[:, None] + ((c < R3) * mj).sum(2); mc = co[:, None] + (inball(c, R3, rj) * cj).sum(2)
        for a, f in enumerate(FEET):
            ks = (GK / (Rb * 1e3) ** 2 / A0[f])[:, None]
            for b_, (F, D_) in enumerate(CA): xb, xc = ex("A" if F == "law" else F, ks * mb, ks * mc, ks * D_ * vol[:, None]); OUTP[i, d, b_, a] = A0[f] / math.pi * dl * 4 * math.pi / 120 * ((xb - xc).sum(0)[:, None] * nn).sum(0)
    if i % 500 == 0: print(i, round(time.time() - t0), flush=True)
os.makedirs(os.path.join(HERE, 'cache'), exist_ok=True); np.savez(CF, p=OUTP, near=NEAR)
exec(src[src.index('P("\\n== 4. Against'):src.index('for f in FEET:\n    foot = f; exec(_s, L_)')], g_); clip = lambda v: np.clip(v, -5e-12, 5e-12); fit = g_["fit"]; w, er_ = g_["w"], g_["e"]; Bn = g_["Bn"]
for a, f in enumerate(FEET):
    g_["foot"] = f; exec(g_["_s"], g_["L_"]) if False else None; L_ = g_["L_"]; L_["foot"] = f; g_["foot"] = f; src_s = g_["_s"]; exec(src_s, {**g_, **L_, "foot": f}, L_); held = L_["held"]; A8 = dA[:, :NDR, a, 0]
    for b_, (F, D_) in enumerate(CA):
        Pp = OUTP[:, :, b_, a, 0]; rat = math.sqrt((clip(Pp) ** 2).mean() / (clip(A8) ** 2).mean()); med = float(np.median(np.abs(Pp)) / np.median(np.abs(A8))); Z = []
        for g, md in ((.5, "rigid"), (.5, "live"), (1., "live")): T = Pp * Bn[f"{f}|{g}|{md}"][:, None]; A, e1 = fit(w, er_, T.mean(1), T.std(1), held)[:2]; Z.append((A, e1, (0.55 - A) / e1))
        T = Pp * Bn[f"{f}|0.5|live"][:, None]; W2 = np.where(held, T.mean(1) ** 2, 0); half = int(np.searchsorted(np.cumsum(np.sort(W2)[::-1]), .5 * W2.sum()) + 1); top = held & (np.abs(T.mean(1)) < np.percentile(np.abs(T.mean(1))[held], 99)); A, e1 = fit(w, er_, T.mean(1), T.std(1), top)[:2]; big = np.abs(Pp) > .12 * np.sqrt((clip(A8) ** 2).mean()); far = float(np.median(NEAR[big])) * 1e3 if big.any() else float('nan'); quiet = float((np.abs(Pp).max(1) < .1 * np.abs(A8).max(1)).mean())
        nm = "law on ordinary matter alone" if F == "law" else f"{F} D {D_ or 'none'}"; RES[f"{f}|{nm}"] = dict(ratio=rat, median=med, fits=Z, trimmed=[A, e1], half=half, quiet=quiet, near=far); P(f"[{f}] {nm:30s} push over SYN14's: rms {rat:.3f}, median {med:.3f} -> {'PASSES' if rat <= .12 else 'FAILS'} the line; bend found over forecast " + "; ".join(f"{md} {g}: {A:+.2f} +- {E:.2f} (0.55 is {s:.1f} away)" for (A, E, s), (g, md) in zip(Z, ((.5, "rigid"), (.5, "live"), (1., "live")))) + f"; live 0.5 with the strongest 1 per cent out: {A:+.2f} +- {e1:.2f} (0.55 is {(0.55 - A) / e1:.1f} away, {0.55 / e1:.1f} tall); half of the weight on {half} discs; discs with under a tenth of SYN14's push in every draw {100 * quiet:.0f} per cent; nearest neighbour where the push is large, median {far:.0f} kpc")
if _m: bad = all(RES[f"{f}|law on ordinary matter alone"]["ratio"] > .8 for f in FEET); P(f"MUTATE: without the cold part the shield {'is gone: the control trips' if bad else 'still stands'}"); open(os.path.join(HERE, "blw6_discs_MUTATE.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if bad else 0)
json.dump(RES, open(os.path.join(HERE, "blw6_discs.json"), "w"), indent=0, default=float); open(os.path.join(HERE, "blw6_discs.out"), "w").write("\n".join(OUT) + "\n")
