"""CLF1 part C step 1: the law's pull on each disc from neighbours whose standing halo reaches k R_3. python3 -B clf1_edges.py <part> <parts> ; join <parts>. Reads no measured warp.
SYN16's program (reading own), same list, seeds and order of draws, first 12 draws; only the edge changes. Rules FROZEN_CRITERIA.md section 4. Footings never pooled."""
import os, sys, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, *[".."] * 2)); SY = os.path.join(REPO, "closure_2026_12_21", "SYN_joins_and_outside_equations"); S14 = os.path.join(SY, "SYN14_real_discs"); sys.path.insert(0, S14)
from syn14_pull import *; HERE = os.path.dirname(os.path.abspath(__file__))
SC = os.environ["CLF1_SCRATCH"]; os.makedirs(SC, exist_ok=True); ED = os.path.join(REPO, "_external_data", "syn14_warps"); FT = ("canonical", "alt"); ND, NU = 24, 12; KS = np.array([1, 1.5, 2, 3, 4, 6, 10]); R3 = lambda M: 0.0527 * (M / 1e10) ** (1 / 3)
if sys.argv[1] == "join":
    Z = [np.load(f"{SC}/e_{k}.npz") for k in range(int(sys.argv[2]))]; o = np.argsort(np.concatenate([z["idx"] for z in Z])); D = {k: np.concatenate([z[k] for z in Z])[o] for k in Z[0].files}; assert (D["idx"] == np.arange(len(o))).all(); np.savez_compressed(os.path.join(HERE, "edges.npz"), dA=D["dA"].astype(np.float32), nc=D["nc"].astype(np.int16), KS=KS)
    B = np.load(os.path.join(SY, "SYN16_edge_and_shield", "pull.npz")); a, b = D["dA"][:, :, 0], B["dA"][:, :NU, 0].astype(float); same = (D["nc"][:, :, 0] == B["nc"][:, :NU, 0]).all(); m = np.abs(b).max(); d = np.abs(a - b).max() / m; L = [f"{'PASS' if same and d < 1e-5 else 'FAIL'} k = 1 against SYN16's own pulls, first 12 draws: same neighbours {same}, largest difference {d:.1e} of the largest pull"]
    for j, k in enumerate(KS):
        c = D["nc"][:, :, j] > 0; f = c.mean(1)
        for i, ft in enumerate(FT): g = np.linalg.norm(D["dA"][:, :, j, i], axis=2); L.append(f"k {k:4.1f} {ft:9s}: covered in any draw {np.sum(f > 0)}, in half or more {np.sum(f >= 0.5)}; neighbours per covered draw (16, 50, 84) {np.percentile(D['nc'][:, :, j][c], [16, 50, 84])}; pull in covered draws {np.percentile(g[c], [16, 50, 84])} m/s^2")
    print("\n".join(L)); open(os.path.join(HERE, "clf1_edges.out"), "w").write("\n".join(L) + "\n"); sys.exit(L[0].startswith("FAIL"))
from astropy.io import fits; from scipy.spatial import cKDTree
src = open(S14 + "/syn14_forecast.py").read(); a, b = src.index("C, H0 = 299792.458"), src.index("Dz = C * gz[gid]"); run = "main"; exec(compile(src[a:b], "fc", "exec"))                 # list, axes, depth(): SYN14's own lines
k_, K_ = int(sys.argv[1]), int(sys.argv[2]); idx = np.arange(len(own))[k_::K_]; out = np.zeros((len(idx), NU, len(KS), 2, 3)); nc = np.zeros((len(idx), NU, len(KS)), int); t0 = time.time(); CASES = [(f, 0) for f in FT]
for a, i in enumerate(idx):
    rng = np.random.default_rng(1000 + i); me = own[i]; D = dD[i]; u = V[me]; E_ = np.array([-math.sin(math.radians(ra[me])), math.cos(math.radians(ra[me])), 0]); N_ = np.cross(u, E_); v = N_ * math.sin(PHI[i]) - E_ * math.cos(PHI[i]); m = N_ * math.cos(PHI[i]) + E_ * math.sin(PHI[i])
    J = np.array(tr.query_ball_point(u, min(5.8 / D, 1.0))); J = J[keep[J]]; dv = C * (gz[gid[J]] - gz[gid[me]]); J = J[(np.abs(dv) < 1500) | (gid[J] == gid[me])]; J = J[J != me]; mass = Mb[J]
    if len(J) == 0: continue
    P2 = (V[J] - u) @ np.stack([v, m], 1) * D; rp = np.linalg.norm(P2, axis=1); r3 = R3(mass)
    if not (rp < KS[-1] * r3).any(): continue
    h0 = head[gid[me]]; ph = (V[h0] - u) @ np.stack([v, m], 1) * D; gs, gi = np.unique(gid[J], return_inverse=True); hs = head[gs]; pg = (V[hs] - u) @ np.stack([v, m], 1) * D; Rg_ = np.linalg.norm(pg - ph, axis=1); dg = C * (gz[gs] - gz[gid[me]])
    sG = depth(rng, Rg_, dg, np.sqrt(283.0 ** 2 + np.where(cnt[gs] > 2, sv[gs], 0) ** 2 / np.maximum(cnt[gs], 1) + 0 * dg), ND); sG[gs == gid[me]] = 0
    Rm = np.linalg.norm(P2 - pg[gi], axis=1); sM = depth(rng, Rm, C * (z[J] - gz[gid[J]]), np.sqrt(283.0 ** 2 + (1.5 * sv[gid[J]]) ** 2), ND); sM[J == hs[gi]] = 0
    s0 = np.zeros(ND) if h0 == me else depth(rng, np.array([np.linalg.norm(ph)]), np.array([C * (z[me] - gz[gid[me]])]), np.array([math.hypot(283.0, 1.5 * sv[gid[me]])]), ND)[0]
    for d in range(NU):
        X_ = np.column_stack([P2, sG[gi, d] + sM[:, d] - s0[d]]); r = np.linalg.norm(X_, axis=1); rot = randrot(rng); last = None
        for w_, k in enumerate(KS):
            q = r < k * r3; nc[a, d, w_] = q.sum()
            if not q.any(): continue
            out[a, d, w_] = out[a, d, w_ - 1] if last is not None and (q == last).all() else pull(Mb[me], X_[q], mass[q], CASES, rot=rot); last = q
np.savez(f"{SC}/e_{k_}.npz", idx=idx, dA=out, nc=nc); print(f"part {k_}: {len(idx)} discs, {time.time()-t0:.0f} s", flush=True)
