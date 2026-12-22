"""CLF2 step 2: the outside clock field on each disc when halos end at k R_3 and the stiffness is mu_K. python3 -B clf2_pull.py <part> <parts> ; join <parts>. Reads no measured warp. Rules FROZEN_CRITERIA.md section 3.
CLF1's draws (clf1_edges.py: same list, seeds and order). Neighbours closer than k R_3: CLF1's pull (edges.npz). Further, to 6 Mpc: G M_tau (1 + mu_K d) exp(-mu_K d)/d^2 toward the neighbour, M_tau = the law's mass inside k R_3 less M_b."""
import os, sys, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, *[".."] * 2)); SY = os.path.join(REPO, "closure_2026_12_21", "SYN_joins_and_outside_equations"); S14 = os.path.join(SY, "SYN14_real_discs"); sys.path.insert(0, S14)
from syn14_pull import *; HERE = os.path.dirname(os.path.abspath(__file__)); C1 = os.path.join(REPO, "closure_2026_12_22", "CLF1_does_the_clock_fall")
SC = os.environ["CLF2_SCRATCH"]; os.makedirs(SC, exist_ok=True); ED = os.path.join(REPO, "_external_data", "syn14_warps"); FT = ("canonical", "alt"); ND, NU = 24, 12; KV = np.array([1, 1.5]); MU = np.array([0, 1, 2, 4, 6.3, 10, 16, 25, 40.0]); RMAX = 6.0; R3 = lambda M: 0.0527 * (M / 1e10) ** (1 / 3); GMPC = 6.6743e-11 * 1.98892e30 / 3.0856776e22 ** 2
def mtau(M, r, f): N = GMPC * M / r ** 2; return (N / 2 + np.sqrt(N * N / 4 + N * A0[f])) * r * r / GMPC - M
if sys.argv[1] == "join":
    Z = [np.load(f"{SC}/t_{k}.npz") for k in range(int(sys.argv[2]))]; o = np.argsort(np.concatenate([z["idx"] for z in Z])); D = {k: np.concatenate([z[k] for z in Z])[o] for k in Z[0].files}; assert (D["idx"] == np.arange(len(o))).all(); E = np.load(C1 + "/edges.npz"); L = []; bad = 0
    def ck(ok, s):
        global bad; bad += not ok; L.append(("PASS " if ok else "FAIL ") + s)
    ck((D["nc"] == E["nc"][:, :, :2]).all(), f"neighbours inside k R_3 are CLF1's, disc by disc and draw by draw, k = 1 and 1.5 ({int((D['nc'] > 0).sum())} covered draws)")
    one = D["nc"][:, :, 0] == 1; a = E["dA"][:, :, 0, 0].astype(float)[one]; b = D["near"][:, :, 0][one]; cs = (a * b).sum(1) / np.linalg.norm(a, axis=1) / np.linalg.norm(b, axis=1); ck(np.median(cs) > 0.95, f"direction: CLF1's pull from a single covering neighbour against the direction to it, cosine median {np.median(cs):.3f}, 5 per cent {np.percentile(cs,5):.3f}")
    big = np.abs(D["tail"][:, :, :, -1]).max() / np.abs(D["tail"][:, :, :, 0]).max(); L.append(f"     largest tail at mu_K 40 over mu_K 0: {big:.3f}")
    for j, k in enumerate(KV):
        for i, f in enumerate(FT):
            g = np.linalg.norm(D["tail"][:, :, j, :, i], axis=3) / A0[f]; L.append(f"k {k:g} {f}: tail over a0 at mu_K {MU.tolist()}: median {[float('%.2g' % x) for x in np.median(g, (0, 1))]}; 95 per cent {[float('%.2g' % x) for x in np.percentile(g, 95, (0, 1))]}")
    np.savez(f"{SC}/tail.npz", tail=D["tail"].astype(np.float32), nc=D["nc"], KV=KV, MU=MU); L.append("ALL PASS" if not bad else f"{bad} FAIL"); print("\n".join(L)); open(os.path.join(HERE, "clf2_pull.out"), "w").write("\n".join(L) + "\n"); sys.exit(bad > 0)
from astropy.io import fits; from scipy.spatial import cKDTree
src = open(S14 + "/syn14_forecast.py").read(); a, b = src.index("C, H0 = 299792.458"), src.index("Dz = C * gz[gid]"); run = "main"; exec(compile(src[a:b], "fc", "exec"))                 # list, axes, depth(): SYN14's own lines
k_, K_ = int(sys.argv[1]), int(sys.argv[2]); idx = np.arange(len(own))[k_::K_]; out = np.zeros((len(idx), NU, len(KV), len(MU), 2, 3), np.float32); nc = np.zeros((len(idx), NU, len(KV)), int); near = np.zeros((len(idx), NU, len(KV), 3)); t0 = time.time()
for a, i in enumerate(idx):
    rng = np.random.default_rng(1000 + i); me = own[i]; D = dD[i]; u = V[me]; E_ = np.array([-math.sin(math.radians(ra[me])), math.cos(math.radians(ra[me])), 0]); N_ = np.cross(u, E_); v = N_ * math.sin(PHI[i]) - E_ * math.cos(PHI[i]); m = N_ * math.cos(PHI[i]) + E_ * math.sin(PHI[i])
    J = np.array(tr.query_ball_point(u, min(5.8 / D, 1.0))); J = J[keep[J]]; dv = C * (gz[gid[J]] - gz[gid[me]]); J = J[(np.abs(dv) < 1500) | (gid[J] == gid[me])]; J = J[J != me]; mass = Mb[J]
    if len(J) == 0: continue
    P2 = (V[J] - u) @ np.stack([v, m], 1) * D; r3 = R3(mass); h0 = head[gid[me]]; ph = (V[h0] - u) @ np.stack([v, m], 1) * D; gs, gi = np.unique(gid[J], return_inverse=True); hs = head[gs]; pg = (V[hs] - u) @ np.stack([v, m], 1) * D; Rg_ = np.linalg.norm(pg - ph, axis=1); dg = C * (gz[gs] - gz[gid[me]])
    sG = depth(rng, Rg_, dg, np.sqrt(283.0 ** 2 + np.where(cnt[gs] > 2, sv[gs], 0) ** 2 / np.maximum(cnt[gs], 1) + 0 * dg), ND); sG[gs == gid[me]] = 0
    Rm = np.linalg.norm(P2 - pg[gi], axis=1); sM = depth(rng, Rm, C * (z[J] - gz[gid[J]]), np.sqrt(283.0 ** 2 + (1.5 * sv[gid[J]]) ** 2), ND); sM[J == hs[gi]] = 0
    s0 = np.zeros(ND) if h0 == me else depth(rng, np.array([np.linalg.norm(ph)]), np.array([C * (z[me] - gz[gid[me]])]), np.array([math.hypot(283.0, 1.5 * sv[gid[me]])]), ND)[0]
    MT = np.stack([[mtau(mass, k * r3, f) for f in FT] for k in KV])                                       # k, footing, neighbour
    for d in range(NU):
        X_ = np.column_stack([P2, sG[gi, d] + sM[:, d] - s0[d]]); r = np.linalg.norm(X_, axis=1); Y = (1 + MU[:, None] * r) * np.exp(-MU[:, None] * r) / r ** 3
        for w_, k in enumerate(KV):
            q = r < k * r3; nc[a, d, w_] = q.sum(); t = (~q) & (r < RMAX); out[a, d, w_] = GMPC * np.einsum("fn,mn,nx->mfx", MT[w_][:, t], Y[:, t], X_[t])
            if q.any(): near[a, d, w_] = (X_[q] * (mass[q] / r[q] ** 3)[:, None]).sum(0)
np.savez(f"{SC}/t_{k_}.npz", idx=idx, tail=out, nc=nc, near=near); print(f"part {k_}: {len(idx)} discs, {time.time()-t0:.0f} s", flush=True)
