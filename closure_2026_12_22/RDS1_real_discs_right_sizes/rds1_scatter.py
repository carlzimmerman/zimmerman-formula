"""RDS1 step 4: how far do chance errors in the tables pull A toward zero by themselves? SDA1's made-up observer (sda1_scatter.py) with the range term (n 8) and with errors in the halo too. The tables are the truth, one of the 24 draws of the depths; the observer sees them with errors and averages the other 23.
python3 -B rds1_scatter.py pull <part> <parts>  -> _external_data/rds1/scatter_<part>.npz ;   join <foot> <parts> -> rds1_scatter_<foot>.out. Reads no measured warp."""
from rds1_lib import *; import time; t0 = time.time(); import syn14_pull as sp
SM, SO, SR, MISS, SHM, SHC, NREAL = 0.3, 0.2, 0.1, 0.3, 0.2, 0.1, 5; pick = np.sort(np.random.default_rng(2).choice(len(own), 600, replace=False)); CASES = [("canonical", 8), ("alt", 8)]
if sys.argv[1] == "pull":
    from scipy.spatial import cKDTree
    src = open(S14 + "/syn14_forecast.py").read(); a, b = src.index("C, H0 = "), src.index("Dz = C * gz[gid]"); sys_argv = sys.argv; run, RMAX, ND = "main", 6.0, 24; exec(compile(src[a:b], "forecast", "exec"))                      # its tables and its depth(), unedited
    k_, K_ = int(sys_argv[2]), int(sys_argv[3]); idx = pick[k_::K_]; Dd = np.zeros((len(idx), 2, ND, 2)); chk = []; Mb_all = S["Mb"]; st = np.load(ED + "/fc_main.npz")["dA"]
    for a, i in enumerate(idx):                                    # the draws of syn14_forecast.py with its own seeds
        rng = np.random.default_rng(1000 + i); me = S["own"][i]; Di = dD[i]; u = V[me]; E_ = np.array([-math.sin(math.radians(ra[me])), math.cos(math.radians(ra[me])), 0]); N_ = np.cross(u, E_); v = N_ * math.sin(PHI[i]) - E_ * math.cos(PHI[i]); m = N_ * math.cos(PHI[i]) + E_ * math.sin(PHI[i])
        J = np.array(tr.query_ball_point(u, min(5.8 / Di, 1.0))); J = J[keep[J]]; dv = C * (gz[gid[J]] - gz[gid[me]]); J = J[(np.abs(dv) < 1500) | (gid[J] == gid[me])]; J = J[J != me]; mass = Mb_all[J]
        if len(J) == 0: continue
        P2 = (V[J] - u) @ np.stack([v, m], 1) * Di; h0 = head[gid[me]]; ph = (V[h0] - u) @ np.stack([v, m], 1) * Di; gs, gi = np.unique(gid[J], return_inverse=True); hs = head[gs]; pg = (V[hs] - u) @ np.stack([v, m], 1) * Di; Rg_ = np.linalg.norm(pg - ph, axis=1); dg = C * (gz[gs] - gz[gid[me]])
        sG = depth(rng, Rg_, dg, np.sqrt(283.0 ** 2 + np.where(cnt[gs] > 2, sv[gs], 0) ** 2 / np.maximum(cnt[gs], 1) + 0 * dg), ND); sG[gs == gid[me]] = 0; Rm = np.linalg.norm(P2 - pg[gi], axis=1); sM = depth(rng, Rm, C * (z[J] - gz[gid[J]]), np.sqrt(283.0 ** 2 + (1.5 * sv[gid[J]]) ** 2), ND); sM[J == hs[gi]] = 0
        s0 = np.zeros(ND) if h0 == me else depth(rng, np.array([np.linalg.norm(ph)]), np.array([C * (z[me] - gz[gid[me]])]), np.array([math.hypot(283.0, 1.5 * sv[gid[me]])]), ND)[0]; r2 = np.random.default_rng([77, int(i)]); fm = 10 ** (SM * r2.normal(size=len(J))); see = r2.random(len(J)) >= MISS
        for d in range(ND):
            X = np.column_stack([P2, sG[gi, d] + sM[:, d] - s0[d]]); q = np.linalg.norm(X, axis=1) < RMAX
            if not q.any(): continue
            rot = sp.randrot(rng)
            if a < 3 and d < 2: chk.append(np.abs(sp.pull(Mb_all[me], X[q], mass[q], CASES, rmax=RMAX, rot=rot)[:, 0] / st[i, d, :2, 0] - 1).max())
            Dd[a, 0, d] = sp.pull(Mb_all[me], X[q], (mass * fm)[q], CASES, rmax=RMAX, rot=rot)[:, 0]; q &= see
            if q.any(): Dd[a, 1, d] = sp.pull(Mb_all[me], X[q], (mass * fm)[q], CASES, rmax=RMAX, rot=rot)[:, 0]
    assert max(chk) < 1e-3, chk; np.savez(os.path.join(XD, f"scatter_{k_}.npz"), idx=idx, D=Dd); print(f"part {k_}: {len(idx)} discs; stored pulls come back within {max(chk):.0e}; {time.time()-t0:.0f} s", flush=True); sys.exit(0)
foot, n = sys.argv[2], int(sys.argv[3]); fi = FOOT.index(foot); Z = [np.load(os.path.join(XD, f"scatter_{k}.npz")) for k in range(n)]; idx = np.concatenate([q["idx"] for q in Z]); DD = np.concatenate([q["D"] for q in Z])[..., fi]; tr_ = np.load(ED + "/fc_main.npz")["dA"][idx][:, :, fi, 0]; ND = DD.shape[2]; O = open(os.path.join(HERE, f"rds1_scatter_{foot}.out"), "w"); med = np.median(np.linalg.norm(np.load(ED + "/fc_main.npz")["dA"][idx][:, :, fi], axis=2), 1)
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
P(f"{foot}: {len(idx)} discs. Errors put in: neighbours' masses {SM} dex, own mass {SO}, size {SR}, halo mass {SHM} at fixed star mass, halo scale radius {SHC}, {MISS:.0%} of the neighbours missing; {NREAL} sets of errors")
Mc, Rc, rc = counted(); HAL = {"table": (M0, R0, rs0), "c4": (AMOUNT[foot][3] * Mc, Rc, rc), "c5": (AMOUNT[foot][4] * Mc, Rc, rc)}; low = []; full = np.array([(lambda f: (f.sum(0) - f) / (ND - 1))(o.T) for o in (tr_, DD[:, 0], DD[:, 1])])        # [kind, draw, disc]: mean of the other draws
for nm, (M, R2, rs) in HAL.items():
    be = np.polyfit(np.log10(Mb), np.log10(M), 1)[0]
    for h in HS:
        B = np.load(os.path.join(XD, f"bends_{foot}_{h}.npz")); held = med < 0.5 * B[f"top|{nm}"][idx]; rng = np.random.default_rng(9); e = rng.normal(size=(5, NREAL, len(idx))); f1, f2, fh, fc = 10 ** (SO * e[0]), 10 ** (SR * e[1]), 10 ** (SHM * e[2]), 10 ** (SHC * e[3]); T = lambda v: np.tile(v[idx], (NREAL, 1)); Mo = T(M) * f1 ** be * fh; c = (Mo / T(M)) ** (1 / 3)
        for g in (0.5, 1.0):
            ob = bends_raw(foot, h, g, (T(Mb) * f1).ravel(), (T(T50) * f2).ravel(), Mo.ravel(), (T(R2) * c).ravel(), (T(rs) * c * fc).ravel(), T(OB).ravel(), KAP[h]); s = []
            for md in ("rigid", "live1", "live2") if nm == "table" else ("live1", "live2"):
                b0 = B[f"{nm}|{g}|{md}"][idx]; k = held & np.isfinite(b0); bo = ob[md].reshape(NREAL, -1); k &= np.isfinite(bo).all(0); t = tr_.T[:, k] * b0[k]
                def lam(o, bl): f = o[None][:, :, k] * bl[:, None, k]; x, y = (t * f).sum((0, 1)), (f * f).sum((0, 1)); j = np.random.default_rng(3).integers(0, len(x), (300, len(x))); return x.sum() / y.sum(), np.std(x[j].sum(1) / y[j].sum(1))
                v = [lam(full[0], b0[None]), lam(full[1], b0[None]), lam(full[2], b0[None]), lam(full[2], bo)]; low.append((v[3][0], nm, h, g, md)); s.append(f"{md} " + " > ".join(f"{a:.2f}" for a, _ in v) + f" +- {v[3][1]:.2f}")
            P(f"{nm:5s} h {h} slope {g}, {k.sum()} discs, a true 1 is found as (depths > + neighbours' masses > + missing > + own mass, size, halo): " + "; ".join(s) + f" [{time.time()-t0:.0f} s]")
L = min(low); P(f"FACTOR {L[0]:.3f} (smallest of {len(low)} cases: {L[1:]}); median {np.median([q[0] for q in low]):.3f}, largest {max(low)[0]:.3f}")
