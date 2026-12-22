#!/usr/bin/env python3
"""OVL1 attack D5, steps 3 and 4: the 3,968 real edge-on discs of SYN14 against the push this theory makes.   nice -n 5 python3 -W ignore -B ovl1_discs.py [threshold] [MUTATE] -> ovl1_discs[_threshold].out, .json
SYN14's own neighbour list, depth draws, bend per unit push (its table bend.npz) and likelihood are used, read-only (credit: SYN14, origin 648f6ce8fb). New here: the outside field in the count-once theory and the share of it that reaches the disc.
Outside field at a disc, draw by draw, from its neighbours with counted halos (NWT28, normal concentration, cut at R200): N = sum of Newton pulls of baryons and cold, P = of baryons. Locked (|P| <= F'(|N|)): y = N, u = 0; else |y| = (|N| - |P|)/(1 - (|N| - |P|)/a0) along N, u = law(|P|) - |y| along P. No reach limit on u (a second run: u = 0, the kindest reach limit there is).
Push on the disc against its halo = T_u u + T_y y, T from ovl1_push_<footing>.json at the disc's own largest c/p outside 2 R_d; own halo counted, with 0.2 dex scatter drawn anew in each draw. Reads the measured warps only in step 4.
Section 5 is the harder version (DEPARTURES.md D5): bend per outside pull from ovl1_bend_<footing>.json, the theory's own grip of the halo, at each disc's own c/p with the counted halo's inner slope 0.5 or 1; its word is the one reported.
threshold: the second equation; only the harder version is run (sections 1, 2, 5), and SYN14's own forecast as control.
MUTATE: the shield taken away (every outside pull lands as in the law without cold): both words must become RULED OUT, exit 1. Rules: DEPARTURES.md D3, D5. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); S14 = os.path.join(REPO, "closure_2026_12_21", "SYN_joins_and_outside_equations", "SYN14_real_discs"); ED = os.path.join(REPO, "_external_data", "syn14_warps"); sys.dont_write_bytecode = True; MUT = "MUTATE" in sys.argv[1:]; sys.path[:0] = [S14, HERE]
from ovl1_s import S as THR, TAG
import numpy as np
from scipy.optimize import minimize
np.seterr(all="ignore"); OUT, BAD, RES = [], [], {}; t0 = time.time()
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
FEET = ("canonical", "alt"); A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; GSI = 6.6743e-11 * 1.98847e30 / (3.0856775814913673e22) ** 2                      # m/s^2 per Msun / Mpc^2
J = json.load(open(os.path.join(REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT28_halo_budget", "nwt28_budget.json"))); LB, LR = np.array(J["lgMb"]), np.array(J["lgM200"]["a"]) - np.array(J["lgMb"]); mn = lambda x: np.log1p(x) - x / (1 + x); RHOC = 3 * (70e3 / 3.0856775814913673e22) ** 2 / (8 * math.pi * 6.6743e-11) * (3.0856775814913673e22) ** 3 / 1.98847e30          # Msun/Mpc^3
def halo(Mb, dex=0.0): M = Mb * 10 ** (np.interp(np.log10(Mb), LB, LR) + dex); c = 5.71 * (M / (2e12 / 0.7)) ** -0.084; return M, c, (3 * M / (800 * math.pi * RHOC)) ** (1 / 3)          # Msun, -, Mpc
def cold(r, M, c, R): return 5.41 / 6.41 * M * mn(np.minimum(r, R) * c / R) / mn(c)
law = lambda b, a0: 0.5 * b + np.sqrt(0.25 * b * b + a0 * b)
def text(name, a, b): s = open(os.path.join(S14, name)).read(); return s[s.index(a):s.index(b)]
# ---- SYN14's list, geometry and depth draws (its own code, executed)
_G = dict(np=np, math=math, os=os, ED=ED, run="main"); exec("from astropy.io import fits\nfrom scipy.spatial import cKDTree\n" + text("syn14_forecast.py", "C, H0 = 299792.458", "k_, K_ = int(part)"), _G); ra, de, z, Mb, gid, cnt, gz, sv, own, dD, V, tr, head, depth, PHI, H0c = (_G[k] for k in ("ra", "de", "z", "Mb", "gid", "cnt", "gz", "sv", "own", "dD", "V", "tr", "head", "depth", "PHI", "H0")); C = 299792.458
Bn = np.load(ED + "/bend.npz"); Rd = Bn["Rd"]; ND, RMAX = 24, 6.0; n = len(own); MB = Mb[own]
P(f"OVL1 attack D5 on {n} real edge-on discs{f', threshold s = {THR:.5f} a0' if TAG else ''}{' MUTATE (no shield)' if MUT else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
P("\n== 1. How close each disc's halo comes to locking (largest c / p(b) outside 2 R_d, inside R200)"); x = np.geomspace(2, 60, 60); rng = np.random.default_rng(22); DEX = rng.normal(0, 0.2, (n, ND)); KAP = {}
def kappa(f, dex, light=False):
    r = x[None] * Rd[:, None] * 1e-3; b = GSI * MB[:, None] * (1 - (1 + x) * np.exp(-x)) / r ** 2                                                                              # round equivalent of an exponential disc
    if light: H = np.load(ED + "/catalogue/catalogue/warp_halos.npy")[np.load(ED + "/sources.npz")["rows"]]; Vv, rs = 10 ** H[:, 9], 10 ** H[:, 11] * 1e-3; M = Vv ** 3 / (10 * 4.30091e-6 * 0.07); R = 4.30091e-6 * M / Vv ** 2 * 1e-3; c = R / rs
    else: M, c, R = halo(MB, dex)
    cc = GSI * cold(r, M[:, None], c[:, None], R[:, None]) / r ** 2; return np.where(r < R[:, None], cc / (law(b, A0[f]) - b), 0).max(1)
for f in FEET:
    k0, kl = kappa(f, 0.0), kappa(f, 0.0, True); KAP[f] = np.stack([kappa(f, DEX[:, d]) for d in range(ND)], 1); P(f"[{f}] counted halo: (16, 50, 84) {np.percentile(k0, [16, 50, 84]).round(2)}, locked shell round {100 * (k0 >= 1).mean():.0f} per cent of the discs ({100 * (KAP[f] >= 1).mean():.0f} with 0.2 dex scatter); the disc paper's own lighter halos: {np.percentile(kl, [16, 50, 84]).round(2)}, {100 * (kl >= 1).mean():.0f} per cent"); RES[f"locked|{f}"] = [float((k0 >= 1).mean()), float((KAP[f] >= 1).mean()), float((kl >= 1).mean())]
P("\n== 2. Outside field from the real neighbours"); FLD = {f: np.zeros((n, ND, 2, 3)) for f in FEET}; dA = np.load(ED + "/fc_main.npz")["dA"]
MM, CC, RR = halo(np.clip(Mb, 1e6, 1e13))
for i in range(n):
    g = np.random.default_rng(1000 + i); me = own[i]; D = dD[i]; u = V[me]; E_ = np.array([-math.sin(math.radians(ra[me])), math.cos(math.radians(ra[me])), 0]); N_ = np.cross(u, E_); v = N_ * math.sin(PHI[i]) - E_ * math.cos(PHI[i]); m = N_ * math.cos(PHI[i]) + E_ * math.sin(PHI[i])
    Jn = np.array(tr.query_ball_point(u, min(5.8 / D, 1.0))); dv = C * (gz[gid[Jn]] - gz[gid[me]]); Jn = Jn[(np.abs(dv) < 1500) | (gid[Jn] == gid[me])]; Jn = Jn[Jn != me]
    if len(Jn) == 0: continue
    P2 = (V[Jn] - u) @ np.stack([v, m], 1) * D; h0 = head[gid[me]]; ph = (V[h0] - u) @ np.stack([v, m], 1) * D; gs, gi = np.unique(gid[Jn], return_inverse=True); hs = head[gs]; pg = (V[hs] - u) @ np.stack([v, m], 1) * D; Rg_ = np.linalg.norm(pg - ph, axis=1); dg = C * (gz[gs] - gz[gid[me]])
    sG = depth(g, Rg_, dg, np.sqrt(283.0 ** 2 + np.where(cnt[gs] > 2, sv[gs], 0) ** 2 / np.maximum(cnt[gs], 1) + 0 * dg), ND); sG[gs == gid[me]] = 0; Rm = np.linalg.norm(P2 - pg[gi], axis=1); sM = depth(g, Rm, C * (z[Jn] - gz[gid[Jn]]), np.sqrt(283.0 ** 2 + (1.5 * sv[gid[Jn]]) ** 2), ND); sM[Jn == hs[gi]] = 0
    s0 = np.zeros(ND) if h0 == me else depth(g, np.array([np.linalg.norm(ph)]), np.array([C * (z[me] - gz[gid[me]])]), np.array([math.hypot(283.0, 1.5 * sv[gid[me]])]), ND)[0]
    X = np.concatenate([np.repeat(P2[:, None], ND, 1), (sG[gi] + sM - s0)[:, :, None]], 2); r = np.sqrt((X ** 2).sum(2) + 0.003 ** 2); w = r < RMAX; B_ = GSI * (Mb[Jn][:, None] / r ** 3 * w)[:, :, None] * X; C_ = GSI * (cold(r, MM[Jn][:, None], CC[Jn][:, None], RR[Jn][:, None]) / r ** 3 * w)[:, :, None] * X; Pb, Nt = B_.sum(0), (B_ + C_).sum(0); p_, q_ = np.linalg.norm(Pb, axis=1), np.linalg.norm(Nt, axis=1)
    for f in FEET:
        a0 = A0[f]; lk = p_ <= q_ * q_ / (a0 + q_) + THR * a0; dc = np.clip(q_ - p_ + THR * a0, 0, 0.9 * a0); y = np.where(lk, q_, dc / (1 - dc / a0)); uu = np.where(lk, 0, np.maximum(law(np.maximum(p_ - THR * a0, 0), a0) - y, 0)); FLD[f][i, :, 0] = Nt * (y / np.maximum(q_, 1e-300))[:, None]; FLD[f][i, :, 1] = Pb * (uu / np.maximum(p_, 1e-300))[:, None]
for k, f in enumerate(FEET):
    Y, U = np.linalg.norm(FLD[f][:, :, 0], axis=2), np.linalg.norm(FLD[f][:, :, 1], axis=2); a = np.linalg.norm(dA[:, :, k], axis=2); s = np.sign(FLD[f][:, :, 0, 0]) == np.sign(dA[:, :, k, 0]); P(f"[{f}] cold's own pull y (16, 50, 84) {np.percentile(Y, [16, 50, 84])}, extra pull u {np.percentile(U, [16, 50, 84])} m/s2; the baryon-only law's pull SYN14 used {np.percentile(a, [16, 50, 84])}; same side of the disc {100 * s[a > 0].mean():.0f} per cent")
P(f"   [{time.time() - t0:.0f} s]")
PUSH = {}; P("\n== 3. Share that reaches the disc" + (": not run for the second equation" if TAG else ""))
for f in () if TAG else FEET:
    T = json.load(open(os.path.join(HERE, f"ovl1_push_{f}.json"))); kp = np.array([q["cp"] for q in T["rows"]]); Tu, Ty = [np.array([q[w]["mean"] / 1e-12 for q in T["rows"]]) for w in ("u", "y")]; base = T["base"]; P(f"[{f}] c/p {kp.round(2).tolist()}: T_u {Tu.round(3).tolist()}, T_y {Ty.round(3).tolist()}; the same number for the law without cold {base:.2f} (SYN14's forecast stands for that one)")
    tu, ty = np.interp(KAP[f], kp, Tu) / base, np.interp(KAP[f], kp, Ty) / base
    if MUT: tu, ty = 0 * tu + 1, 0 * ty + 1
    PUSH[f] = {"with u": tu * FLD[f][:, :, 1, 0] + ty * FLD[f][:, :, 0, 0], "u = 0": ty * FLD[f][:, :, 0, 0]}; a = dA[:, :, FEET.index(f), 0]
    for w, v in PUSH[f].items(): P(f"   {w}: push along the axis over the baryon-only law's, root mean square over discs and draws {math.sqrt((np.clip(v, -5e-12, 5e-12) ** 2).mean() / (np.clip(a, -5e-12, 5e-12) ** 2).mean()):.2f}; discs whose mean push is under a tenth of it: {100 * (np.abs(v.mean(1)) < 0.1 * np.abs(a.mean(1))).mean():.0f} per cent")
    RES[f"T|{f}"] = dict(kp=kp.tolist(), Tu=Tu.tolist(), Ty=Ty.tolist(), base=base)
P("\n== 4. Against the measured warps (SYN14's likelihood; r band)"); foot = "canonical"; H = np.load(ED + "/catalogue/catalogue/warp_halos.npy"); N = np.load(ED + "/measurement/measurement/new_w1.npz"); I = np.load(ED + "/sources.npz")["rows"]; F_ = dict(np=np, math=math, minimize=minimize); th = Bn["th"]; F_["bins"] = np.digitize(th, np.percentile(th, [25, 50, 75])); exec(text("syn14_fit.py", "LG = lambda r, v", "def fc(run"), F_); fit = F_["fit"]
FC = {"main": np.load(ED + "/fc_main.npz")}; _s = text("syn14_fit.py", "# what the halo can hold", "near = FC"); CN = [("canonical", 8), ("alt", 8), ("canonical", 10), ("alt", 10)]; L_ = dict(np=np, math=math, Bn=Bn, S=np.load(ED + "/sources.npz"), own=own, H=H, I=I, dA=lambda run, nn: FC["main"]["dA"][:, :, CN.index((foot, nn))]); WORD = {}; held_of = {}; w, e = N["w1_mf_r"][I], N["w1_mf_err_r"][I]; rng = np.random.default_rng(14)
for f in FEET:
    foot = f; exec(_s, L_); held = L_["held"]; held_of[f] = held; A8 = dA[:, :, FEET.index(f), 0]; Z = []
    a = A8 * Bn[f"{f}|0.5|live"][:, None]; A, er = fit(w, e, a.mean(1), a.std(1), held)[:2]; check(f"SYN14_returned {f}", abs(A - {"canonical": -0.0077, "alt": -0.0127}[f]) < 0.003, f"its own forecast (live halo, slope 0.5, n 8): {A:+.4f} +- {er:.4f}")
    for tag in () if TAG else ("with u", "u = 0"):
        for g, md in ((0.5, "live"), (1.0, "live"), (0.5, "rigid")):
            D = PUSH[f][tag] * Bn[f"{f}|{g}|{md}"][:, None]; F, s = D.mean(1), D.std(1)
            A, er, ef, cen, _ = fit(w, e, F, s, held, 600, rng); E = max(er, ef)
            zz = (0.55 - A) / E; Z.append((zz, abs(A) / E)); P(f"[{f}] {tag:7s} halo {md:5s} slope {g}: bend found over forecast {A:+.4f} +- {E:.4f}; 0.55 is {zz:.1f} errors away; discs that carry half of the forecast's weight: {int(np.searchsorted(np.cumsum(np.sort(F[held] ** 2)[::-1]), 0.5 * (F[held] ** 2).sum()) + 1)}"); RES[f"fit|{f}|{tag}|{md}|{g}"] = [A, E, zz]
    if TAG: continue
    lo = min(q[0] for q in Z); share = float((np.abs(PUSH[f]["u = 0"].mean(1)) > 0.02 * np.abs(A8.mean(1))).mean()); WORD[f] = "SURVIVES THE DISCS" if lo < 2 else "RULED OUT BY THE DISCS" if lo > 4 else "STRAINED"; P(f"[{f}] kindest case {lo:.1f} errors; share of discs with any forecast {100 * share:.0f} per cent -> {WORD[f]}")
P("" if TAG else "\nFIRST WORD D5 (Newton's grip, as frozen): " + "; ".join(f"{f}: {v}" for f, v in WORD.items())); RES["first_word"] = dict(WORD)
P("\n== 5. Harder version: the bend solved in the theory's own field (ovl1_bend)"); WORD5 = {}; xg, cg = np.geomspace(1e-3, 3, 220), np.linspace(3, 20, 18)
def shape(g):
    """mass inside r of the counted halo over its mass inside R200, on a grid of concentration and r / R200 (inner slope g; as `counted` in ovl1_bend.py)"""
    out = []
    for c in cg: r = np.geomspace(1e-5, 30, 3000); y = r * c; rho = y ** -g * (1 + y) ** (g - 3) * np.where(r > 1, np.exp(-((r - 1) / 0.25) ** 2), 1.0); l = math.log(r[1] / r[0]); q = rho * r ** 3; m = np.concatenate([[0], np.cumsum(0.5 * (q[1:] + q[:-1])) * l]) + q[0] / (3 - g); out.append(np.interp(xg, r, m) / np.interp(1.0, r, m))
    return np.array(out)
def kappa_g(f, g, dex):
    r = x[None] * Rd[:, None] * 1e-3; b = GSI * MB[:, None] * (1 - (1 + x) * np.exp(-x)) / r ** 2; M, c, R = halo(MB, dex); T = SH[g]; a = np.clip((c - cg[0]) / (cg[1] - cg[0]), 0, len(cg) - 1.001); i = a.astype(int); a = (a - i)[:, None]; u = np.clip((np.log(r / R[:, None]) - math.log(xg[0])) / math.log(xg[1] / xg[0]), 0, len(xg) - 1.001); j = u.astype(int); u = u - j; i = i[:, None]
    m = (T[i, j] * (1 - a) + T[i + 1, j] * a) * (1 - u) + (T[i, j + 1] * (1 - a) + T[i + 1, j + 1] * a) * u; return np.where(r < R[:, None], GSI * 5.41 / 6.41 * M[:, None] * m / r ** 2 / (law(b, A0[f]) - b), 0).max(1)
SH = {g: shape(g) for g in (0.5, 1.0)}
for f in FEET:
    J_ = json.load(open(os.path.join(HERE, f"ovl1_bend_{f}{TAG}.json"))); Z = []; A8 = dA[:, :, FEET.index(f), 0]
    for g in (0.5, 1.0):
        rw = sorted([q for q in J_["rows"] if q["g"] == g], key=lambda q: q["cp"]); kp = np.array([q["cp"] for q in rw]); KG = np.stack([kappa_g(f, g, DEX[:, d]) for d in range(ND)], 1); k0 = kappa_g(f, g, 0.0); P(f"[{f}] inner slope {g}: c/p (16, 50, 84) {np.percentile(k0, [16, 50, 84]).round(2)}; locked shell round {100 * (k0 >= 1).mean():.0f} per cent of the discs ({100 * (KG >= 1).mean():.0f} with 0.2 dex scatter)"); RES[f"locked5|{f}|{g}"] = [float((k0 >= 1).mean()), float((KG >= 1).mean())]
        for im, md in enumerate(("rigid", "live")):
            Ru, Ry = [np.interp(KG, kp, np.array([q[w][im] for q in rw])) for w in ("Ru", "Ry")]
            if MUT: Ru, Ry = 0 * Ru + 1, 0 * Ry + 1
            for tag, D0 in (("with u", Ru * FLD[f][:, :, 1, 0] + Ry * FLD[f][:, :, 0, 0]), ("u = 0", Ry * FLD[f][:, :, 0, 0])):
                D = D0 * Bn[f"{f}|{g}|{md}"][:, None]; F, s = D.mean(1), D.std(1); A, er, ef, cen, _ = fit(w, e, F, s, held_of[f], 600, rng); E = max(er, ef); zz = (0.55 - A) / E; Z.append((zz, 0.55 / E, md, g, tag)); hl = held_of[f]; P(f"[{f}] slope {g} halo {md:5s} {tag:7s}: bend found over forecast {A:+.4f} +- {E:.4f}; 0.55 is {zz:.1f} errors away; forecast's own height {1 / E:.1f} errors; discs that carry half of its weight {int(np.searchsorted(np.cumsum(np.sort(F[hl] ** 2)[::-1]), 0.5 * (F[hl] ** 2).sum()) + 1)}"); RES[f"fit5|{f}|{tag}|{md}|{g}"] = [A, E, zz]
    lo = min(Z); WORD5[f] = "SURVIVES THE DISCS" if lo[0] < 2 else "RULED OUT BY THE DISCS" if lo[0] > 4 else "STRAINED"; P(f"[{f}] kindest case {lo[0]:.1f} errors (slope {lo[3]}, halo {lo[2]}, {lo[4]}), where 0.55 itself is {lo[1]:.1f} errors tall -> {WORD5[f]}" + (" (NO POWER in that case)" if lo[1] < 3 else ""))
P("\nWORD D5 (reported): " + "; ".join(f"{f}: {v}" for f, v in WORD5.items())); RES["word"] = WORD5
if MUT: BAD += ["both words RULED OUT (as they must)"] if set(WORD.values()) | set(WORD5.values()) == {"RULED OUT BY THE DISCS"} else []
P(f"checks failed: {BAD} [{time.time() - t0:.0f} s]"); json.dump(RES, open(os.path.join(HERE, f"ovl1_discs{TAG}{'_MUTATE' if MUT else ''}.json"), "w"), indent=0, default=float); open(os.path.join(HERE, f"ovl1_discs{TAG}{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
