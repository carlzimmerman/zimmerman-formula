"""SYN16 A step 1: the law's pull on each disc from the neighbours whose standing halo (rule 6, R_3) covers it. python3 -B syn16_pull.py <part> <parts> ; python3 -B syn16_pull.py join <parts>. Reads no measured warp.
SYN14's list, masses and depth draws (same seeds and same order of draws), SYN14's sum without a reach limit. Readings: own, either, group; wide = R_3 set to 6 Mpc for every mass (check against SYN15's reach-free pulls, every 24th disc, 4 draws). Information only; footings never pooled."""
import os, sys, math, time, json, glob
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); S14 = os.path.join(os.path.dirname(HERE), "SYN14_real_discs"); REPO = os.path.abspath(os.path.join(HERE, *[".."] * 3)); sys.path.insert(0, S14)
from syn14_pull import *; HERE = os.path.dirname(os.path.abspath(__file__))                    # syn14_pull sets its own HERE
SC = os.environ.get("SYN16_SCRATCH", os.path.join(REPO, "_external_data", "syn14_warps", "syn16")); os.makedirs(SC, exist_ok=True); ED = os.path.join(REPO, "_external_data", "syn14_warps"); READ = ("own", "either", "group", "wide"); FT = ("canonical", "alt"); ND = 24
R3 = lambda M: 0.0527 * (M / 1e10) ** (1 / 3)                                                    # Mpc
if sys.argv[1] == "join":
    Z = [np.load(f"{SC}/p_{k}.npz") for k in range(int(sys.argv[2]))]; o = np.argsort(np.concatenate([z["idx"] for z in Z])); D = {k: np.concatenate([z[k] for z in Z])[o] for k in Z[0].files}; assert (D["idx"] == np.arange(len(o))).all(); np.savez_compressed(os.path.join(HERE, "pull.npz"), dA=D["dA"].astype(np.float32), nc=D["nc"].astype(np.int16)); L = []
    d = max(abs(R3(10 ** j["logMb"]) * 1e3 / j["at_z"]["0.0"]["R_3"] - 1) for j in map(lambda f: json.load(open(f)), glob.glob(REPO + "/closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/shells/*.json")) if 9 <= j["logMb"] <= 12); L.append(f"{'PASS' if d < 0.03 else 'FAIL'} R_3 fit against XJ1's stored shells, lg M_b 9 to 12: largest difference {d:.3f}")
    far = np.load(ED + "/fc_far.npz")["dA"]; s = D["nc"][:, :4, 3].sum(1) > 0; s[np.arange(len(s)) % 24 != 0] = False
    for f, ft in enumerate(FT):
        r = np.median(np.linalg.norm(D["dA"][s, :4, 3, f], axis=2), 1) / np.median(np.linalg.norm(far[s, :, f], axis=2), 1); L.append(f"{'PASS' if abs(np.median(r) - 1) < 0.25 else 'FAIL'} R_3 = 6 Mpc for all, {ft}: pull over SYN15's reach-free pull (16, 50, 84) {np.percentile(r, [16, 50, 84]).round(2)} on {s.sum()} discs")
        for a, rd in enumerate(READ[:3]):
            c = (D["nc"][:, :, a] > 0).mean(1); g = np.linalg.norm(D["dA"][:, :, a, f], axis=2); h = c >= 0.5; L.append(f"{ft} {rd:6s}: discs covered in any draw {np.sum(c > 0)}, in half the draws or more {h.sum()}; covering masses per covered draw (16, 50, 84) {np.percentile(D['nc'][:, :, a][D['nc'][:, :, a] > 0], [16, 50, 84])}; pull in covered draws (16, 50, 84) {np.percentile(g[D['nc'][:, :, a] > 0], [16, 50, 84])} m/s^2")
    print("\n".join(L)); open(os.path.join(HERE, "syn16_pull.out"), "w").write("\n".join(L) + "\n"); sys.exit(any(l.startswith("FAIL") for l in L))
from astropy.io import fits; from scipy.spatial import cKDTree
src = open(S14 + "/syn14_forecast.py").read(); a, b = src.index("C, H0 = 299792.458"), src.index("Dz = C * gz[gid]"); run = "main"; exec(compile(src[a:b], "fc", "exec"))                 # list, axes, depth(): SYN14's own lines
k_, K_ = int(sys.argv[1]), int(sys.argv[2]); idx = np.arange(len(own))[k_::K_]; out = np.zeros((len(idx), ND, 4, 2, 3)); nc = np.zeros((len(idx), ND, 4), int); t0 = time.time(); VST = {"canonical": 668.5, "alt": 807.9}; gM = S["gM"]; CASES = [(f, 0) for f in FT]
vlaw = lambda M, f: (6.6743e-11 * 1.98892e30 * M * A0[f]) ** 0.25 / 1e3
for a, i in enumerate(idx):
    rng = np.random.default_rng(1000 + i); me = own[i]; D = dD[i]; u = V[me]; E_ = np.array([-math.sin(math.radians(ra[me])), math.cos(math.radians(ra[me])), 0]); N_ = np.cross(u, E_); v = N_ * math.sin(PHI[i]) - E_ * math.cos(PHI[i]); m = N_ * math.cos(PHI[i]) + E_ * math.sin(PHI[i])
    J = np.array(tr.query_ball_point(u, min(5.8 / D, 1.0))); J = J[keep[J]]; dv = C * (gz[gid[J]] - gz[gid[me]]); J = J[(np.abs(dv) < 1500) | (gid[J] == gid[me])]; J = J[J != me]; mass = Mb[J]
    if len(J) == 0: continue
    P2 = (V[J] - u) @ np.stack([v, m], 1) * D; rp = np.linalg.norm(P2, axis=1); mg = gid[J] == gid[me]; RG = R3(gM[gid[me]]); wide = i % 24 == 0
    if not wide and not ((rp < np.maximum(R3(mass), R3(Mb[me]))).any() or mg.any()): continue
    h0 = head[gid[me]]; ph = (V[h0] - u) @ np.stack([v, m], 1) * D; gs, gi = np.unique(gid[J], return_inverse=True); hs = head[gs]; pg = (V[hs] - u) @ np.stack([v, m], 1) * D; Rg_ = np.linalg.norm(pg - ph, axis=1); dg = C * (gz[gs] - gz[gid[me]])
    sG = depth(rng, Rg_, dg, np.sqrt(283.0 ** 2 + np.where(cnt[gs] > 2, sv[gs], 0) ** 2 / np.maximum(cnt[gs], 1) + 0 * dg), ND); sG[gs == gid[me]] = 0
    Rm = np.linalg.norm(P2 - pg[gi], axis=1); sM = depth(rng, Rm, C * (z[J] - gz[gid[J]]), np.sqrt(283.0 ** 2 + (1.5 * sv[gid[J]]) ** 2), ND); sM[J == hs[gi]] = 0
    s0 = np.zeros(ND) if h0 == me else depth(rng, np.array([np.linalg.norm(ph)]), np.array([C * (z[me] - gz[gid[me]])]), np.array([math.hypot(283.0, 1.5 * sv[gid[me]])]), ND)[0]
    for d in range(ND):
        X = np.column_stack([P2, sG[gi, d] + sM[:, d] - s0[d]]); r = np.linalg.norm(X, axis=1); rot = randrot(rng); own_ = r < R3(mass); ei = r < np.maximum(R3(mass), R3(Mb[me])); co = (mass[mg] @ X[mg]) / (mass[mg].sum() + Mb[me]) if mg.any() else np.zeros(3); gr = {f: ei.copy() for f in FT}
        if mg.any() and np.linalg.norm(co) < RG:
            for f in FT:
                if vlaw(gM[gid[me]], f) < VST[f]: gr[f] |= mg & (np.linalg.norm(X - co, axis=1) < RG)
        for w_, (q, cs) in enumerate(((own_, CASES), (ei, CASES), (None, None), (r < 6 if wide and d < 4 else np.zeros(len(r), bool), CASES))):
            if q is None:
                for f, ft in enumerate(FT):
                    q = gr[ft]; nc[a, d, 2] = q.sum()
                    if q.any(): out[a, d, 2, f] = out[a, d, 1, f] if (q == ei).all() else pull(Mb[me], X[q], mass[q], [(ft, 0)], rot=rot)[0]
            elif q.any(): nc[a, d, w_] = q.sum(); out[a, d, w_] = out[a, d, 0] if w_ == 1 and (q == own_).all() else pull(Mb[me], X[q], mass[q], cs, rot=rot)
np.savez(f"{SC}/p_{k_}.npz", idx=idx, dA=out, nc=nc); print(f"part {k_}: {len(idx)} discs, {time.time()-t0:.0f} s", flush=True)
