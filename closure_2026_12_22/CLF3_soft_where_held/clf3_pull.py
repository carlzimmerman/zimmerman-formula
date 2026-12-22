"""CLF3 step 3: the pull of neighbours' halos and clock fields on each disc. python3 -B clf3_pull.py table <theta> ; <part> <parts> ; join <parts>. Reads no measured warp. Rules FROZEN_CRITERIA.md section 5 and ADDENDUM_A1.md item 3.
CLF1's draws and near pull (clf1_edges.py). Neighbour closer than its edge R: the law's pull. Further, to 6 Mpc: |grad Xi| of the full outside solution for the charge q = m/u(R), toward the neighbour; second kind: the same charge with no stiffness outside (power check)."""
import os, sys, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True; MY = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, MY); from clf3_term import *; import numpy as np
SC = os.environ["CLF3_SCRATCH"]; KMIN = 0.558; VAR = [("H1", t, m) for t in (0.5, 0.8) for m in (6.3, 10, 16, 25, 40)] + [("H2", t, m) for t in (0.8, 0.95) for m in (4, 6.3, 10, 16)] + [("ctl", 0, 6.3)]; NM = [f"{a}_{t:g}_{m:g}" for a, t, m in VAR]
if sys.argv[1] == "table":
    th = float(sys.argv[2]); lnA, x, S, u, P, xc, Q, Sc = family(th); ok = np.isfinite(xc); xg = np.geomspace(2.2e-3, 29.9, 1100); T = np.empty((ok.sum(), len(xg)))
    for n, j in enumerate(np.where(ok)[0]): f = np.minimum(Q[j] / xg ** 2, 0.97); g = np.isfinite(u[:, j]); T[n] = np.where(xg < xc[j], np.log(f / (1 - f)), np.interp(-xg, -x[g], np.log(u[g, j])))
    np.savez(f"{SC}/tail_{th:g}.npz", lnq=np.log(Q[ok]), lnx=np.log(xg), lnu=T); print(th, "table done"); sys.exit(0)
if sys.argv[1] == "join":
    Z = [np.load(f"{SC}/d_{k}.npz") for k in range(int(sys.argv[2]))]; o = np.argsort(np.concatenate([z["idx"] for z in Z])); D = {k: np.concatenate([z[k] for z in Z])[o] for k in Z[0].files}; assert (D["idx"] == np.arange(len(o))).all(); C1 = os.path.join(MY, "..", "CLF1_does_the_clock_fall"); E = np.load(C1 + "/edges.npz"); T = np.load(os.environ["CLF2_SCRATCH"] + "/tail.npz"); L = []; bad = 0
    def ck(ok, s):
        global bad; bad += not ok; L.append(("PASS " if ok else "FAIL ") + s)
    c = NM.index("ctl_0_6.3"); a, b = D["near"][:, :, c], E["dA"][:, :, 0].astype(float); ck((D["nc"][:, :, c, 0] == E["nc"][:, :, 0]).all() and np.abs(a - b).max() < 1e-5 * np.abs(b).max(), f"control row, halos at rule 6's edge: near pulls are CLF1's (largest difference {np.abs(a-b).max()/np.abs(b).max():.1e} of the largest)"); a, b = D["tail"][:, :, c, :, 0], T["tail"][:, :, 0, 4]; ck(np.abs(a - b).max() < 1e-4 * np.abs(b).max(), f"control row, constant stiffness 6.3: tails are CLF2's (largest difference {np.abs(a-b).max()/np.abs(b).max():.1e} of the largest)")
    AA = (9.3603e-11, 1.1312e-10)
    for n, nm in enumerate(NM):
        r = [np.sqrt((np.linalg.norm(D["tail"][:, :, n, i, kd], axis=2) ** 2).mean()) / AA[i] for i in (0, 1) for kd in (0, 1)]; L.append(f"{nm:12s} rms tail over a0: canonical {r[0]:.5f} (no stiffness {r[1]:.5f}), alt {r[2]:.5f} ({r[3]:.5f}); covered draws {int((D['nc'][:, :, n, 0] > 0).sum())} / {int((D['nc'][:, :, n, 1] > 0).sum())}")
    np.savez(f"{SC}/pulls.npz", tail=D["tail"], near=D["near"].astype(np.float32), nc=D["nc"], NM=np.array(NM)); L.append("ALL PASS" if not bad else f"{bad} FAIL"); print("\n".join(L)); open(MY + "/clf3_pull.out", "w").write("\n".join(L) + "\n"); sys.exit(bad > 0)
REPO = os.path.abspath(os.path.join(MY, "..", "..")); S14 = os.path.join(REPO, "closure_2026_12_21", "SYN_joins_and_outside_equations", "SYN14_real_discs"); sys.path.insert(0, S14); from syn14_pull import *
ED = os.path.join(REPO, "_external_data", "syn14_warps"); FT = ("canonical", "alt"); ND, NU = 24, 12; R3 = lambda M: 0.0527 * (M / 1e10) ** (1 / 3); GMPC = 6.6743e-11 * 1.98892e30 / 3.0856776e22 ** 2; CASES = [(f, 0) for f in FT]
from astropy.io import fits; from scipy.spatial import cKDTree
src = open(S14 + "/syn14_forecast.py").read(); a, b = src.index("C, H0 = 299792.458"), src.index("Dz = C * gz[gid]"); run = "main"; exec(compile(src[a:b], "fc", "exec"))                 # list, axes, depth(): SYN14's own lines
HT = {t: np.load(f"{SC}/halo_{t:g}.npz") for t in (0.5, 0.8, 0.95)}; TT = {t: np.load(f"{SC}/tail_{t:g}.npz") for t in (0.5, 0.8, 0.95)}; TT = {t: (z["lnq"], z["lnx"], z["lnu"]) for t, z in TT.items()}
def look(t, lq, lx):
    q, X, U = TT[t]; i = np.clip(np.searchsorted(q, lq), 1, len(q) - 1); a = np.clip((lq - q[i - 1]) / (q[i] - q[i - 1]), 0, 1); b = np.clip((lx - X[0]) / (X[1] - X[0]), 0, len(X) - 1.001); j = b.astype(int); b = b - j; return np.where(lx > X[-1], 0, np.exp((U[i - 1, j] * (1 - b) + U[i - 1, j + 1] * b) * (1 - a) + (U[i, j] * (1 - b) + U[i, j + 1] * b) * a))
k_, K_ = int(sys.argv[1]), int(sys.argv[2]); idx = np.arange(len(own))[k_::K_]; nv = len(VAR); tail = np.zeros((len(idx), NU, nv, 2, 2, 3), np.float32); near = np.zeros((len(idx), NU, nv, 2, 3)); nc = np.zeros((len(idx), NU, nv, 2), np.int16); t0 = time.time()
for a, i in enumerate(idx):
    rng = np.random.default_rng(1000 + i); me = own[i]; D = dD[i]; u = V[me]; E_ = np.array([-math.sin(math.radians(ra[me])), math.cos(math.radians(ra[me])), 0]); N_ = np.cross(u, E_); v = N_ * math.sin(PHI[i]) - E_ * math.cos(PHI[i]); m = N_ * math.cos(PHI[i]) + E_ * math.sin(PHI[i])
    J = np.array(tr.query_ball_point(u, min(5.8 / D, 1.0))); J = J[keep[J]]; dv = C * (gz[gid[J]] - gz[gid[me]]); J = J[(np.abs(dv) < 1500) | (gid[J] == gid[me])]; J = J[J != me]; mass = Mb[J]
    if len(J) == 0: continue
    P2 = (V[J] - u) @ np.stack([v, m], 1) * D; r3 = R3(mass); h0 = head[gid[me]]; ph = (V[h0] - u) @ np.stack([v, m], 1) * D; gs, gi = np.unique(gid[J], return_inverse=True); hs = head[gs]; pg = (V[hs] - u) @ np.stack([v, m], 1) * D; Rg_ = np.linalg.norm(pg - ph, axis=1); dg = C * (gz[gs] - gz[gid[me]])
    sG = depth(rng, Rg_, dg, np.sqrt(283.0 ** 2 + np.where(cnt[gs] > 2, sv[gs], 0) ** 2 / np.maximum(cnt[gs], 1) + 0 * dg), ND); sG[gs == gid[me]] = 0
    Rm = np.linalg.norm(P2 - pg[gi], axis=1); sM = depth(rng, Rm, C * (z[J] - gz[gid[J]]), np.sqrt(283.0 ** 2 + (1.5 * sv[gid[J]]) ** 2), ND); sM[J == hs[gi]] = 0
    s0 = np.zeros(ND) if h0 == me else depth(rng, np.array([np.linalg.norm(ph)]), np.array([C * (z[me] - gz[gid[me]])]), np.array([math.hypot(283.0, 1.5 * sv[gid[me]])]), ND)[0]
    HR = np.empty((nv, 2, len(J))); LQ = np.empty_like(HR)                                               # edge in Mpc and ln charge (units of 1/mu) of every neighbour
    for n, (h, t, mu) in enumerate(VAR):
        for f, ft in enumerate(FT):
            mm = GMPC * mass / A0[ft] * mu ** 2; R = r3 if h == "ctl" else np.interp(np.log(mm), HT[t]["lnm"], HT[t]["R"]) / mu; R = np.minimum(R, KMIN * r3) if h == "H2" else R; HR[n, f] = R; X = np.maximum(R * mu, 1e-6); LQ[n, f] = np.log(mm / law(mm / X ** 2))
    rot0 = (P2 ** 2).sum(1); far = not (np.sqrt(rot0) < 10 * r3).any()
    for d in range(NU):
        X_ = np.column_stack([P2, sG[gi, d] + sM[:, d] - s0[d]]); r = np.linalg.norm(X_, axis=1); lr = np.log(r); memo = {}; rot = None if far else randrot(rng); w = r < 6.0
        for n, (h, t, mu) in enumerate(VAR):
            lx = lr + math.log(mu); x = r * mu
            for f in (0, 1):
                q = r < HR[n, f]; nc[a, d, n, f] = q.sum(); o = w & ~q; ff = np.minimum(np.exp(LQ[n, f][o]) / x[o] ** 2, 0.97); free = ff / (1 - ff); st = np.exp(LQ[n, f][o]) * (1 + x[o]) * np.exp(-x[o]) / x[o] ** 2 if h == "ctl" else look(t, LQ[n, f][o], lx[o]); e = X_[o] / r[o][:, None] * A0[FT[f]]; tail[a, d, n, f, 0] = st @ e; tail[a, d, n, f, 1] = free @ e
                if q.any():
                    ky = q.tobytes()
                    if ky not in memo: memo[ky] = pull(Mb[me], X_[q], mass[q], CASES, rot=rot)
                    near[a, d, n, f] = memo[ky][f]
np.savez(f"{SC}/d_{k_}.npz", idx=idx, tail=tail, near=near, nc=nc); print(f"part {k_}: {len(idx)} discs, {time.time()-t0:.0f} s", flush=True)
