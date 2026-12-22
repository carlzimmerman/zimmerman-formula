"""BRC3 step 1: what the neighbours of each of SYN14's 3,968 discs do to it under balls round the centre. Reads no measured warp.
nice -n 10 python3 -W ignore -B brc3_pull.py quick | <part> <parts> | <part> <parts> rev (the third block from its far end, for a second process) | join -> quick.npz, pull_<part>.npz, pull.npz in BRC3_SCRATCH. A finished draw is kept, so a stopped run goes on where it was.
SYN14's neighbours, depths (24 draws, its seeds) and frames, read only. Per disc, draw and footing: pull [m/s^2] on the disc's ordinary matter and on each of 7 layers of its counted cold halo, from T1 and T2, by the engine; and the quick look's vector sum.
Cases T1: X = 1, 10, 100 (listed matter less the list's mean), 100 with the mean inside rho_s. T2: X = 1, 1 with the mean inside. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import brc3_lib as B, numpy as np, math, os, sys, time, glob
np.seterr(all="ignore"); S14 = os.path.join(B.REPO, "closure_2026_12_21", "SYN_joins_and_outside_equations", "SYN14_real_discs"); ED = os.path.join(B.REPO, "_external_data", "syn14_warps"); FEET = B.FEET; KG = B.KG
def text(name, a, b): s = open(os.path.join(S14, name)).read(); return s[s.index(a):s.index(b)]
_G = dict(np=np, math=math, os=os, ED=ED, run="main"); exec("from astropy.io import fits\nfrom scipy.spatial import cKDTree\n" + text("syn14_forecast.py", "C, H0 = 299792.458", "k_, K_ = int(part)"), _G)
ra, de, z, Mb, gid, cnt, gz, sv, own, dD, V, tr, head, depth, PHI, Dz, sel, om = (_G[k] for k in ("ra", "de", "z", "Mb", "gid", "cnt", "gz", "sv", "own", "dD", "V", "tr", "head", "depth", "PHI", "Dz", "sel", "om")); C = 299792.458; n = len(own); RD = np.load(ED + "/bend.npz")["Rd"]; RMAX = 6.0
Mc_ = B.halo(np.clip(Mb, 1e6, 1e13))[0] * B.X5 / (1 + B.X5); ed_ = np.arange(0, 311, 10.); vol = om / 3 * np.diff(ed_ ** 3); mid = np.arange(5, 306, 10.)
LB_, LC_ = (np.histogram(Dz[sel], ed_, weights=w[sel])[0] / vol / 1e9 for w in (Mb, Mc_)); lmean = lambda D: (min(float(np.interp(D, mid, LB_)), .8 * B.RHOB), min(float(np.interp(D, mid, LC_)), .8 * B.RHOC))                       # the list's own mean densities, Msun/kpc^3
def neighbours(i, ND=24):
    """relative places [j, draw, 3] in Mpc (axis, along the disc, line of sight) and list rows of the neighbours of disc i: SYN14's own steps and seeds"""
    g = np.random.default_rng(1000 + i); me = own[i]; D = dD[i]; u = V[me]; E_ = np.array([-math.sin(math.radians(ra[me])), math.cos(math.radians(ra[me])), 0]); N_ = np.cross(u, E_); v = N_ * math.sin(PHI[i]) - E_ * math.cos(PHI[i]); m = N_ * math.cos(PHI[i]) + E_ * math.sin(PHI[i])
    Jn = np.array(tr.query_ball_point(u, min(5.8 / D, 1.0))); dv = C * (gz[gid[Jn]] - gz[gid[me]]); Jn = Jn[(np.abs(dv) < 1500) | (gid[Jn] == gid[me])]; Jn = Jn[Jn != me]
    if len(Jn) == 0: return np.zeros((0, ND, 3)), Jn
    P2 = (V[Jn] - u) @ np.stack([v, m], 1) * D; h0 = head[gid[me]]; ph = (V[h0] - u) @ np.stack([v, m], 1) * D; gs, gi = np.unique(gid[Jn], return_inverse=True); hs = head[gs]; pg = (V[hs] - u) @ np.stack([v, m], 1) * D; Rg_ = np.linalg.norm(pg - ph, axis=1); dg = C * (gz[gs] - gz[gid[me]])
    sG = depth(g, Rg_, dg, np.sqrt(283.0 ** 2 + np.where(cnt[gs] > 2, sv[gs], 0) ** 2 / np.maximum(cnt[gs], 1) + 0 * dg), ND); sG[gs == gid[me]] = 0; Rm = np.linalg.norm(P2 - pg[gi], axis=1); sM = depth(g, Rm, C * (z[Jn] - gz[gid[Jn]]), np.sqrt(283.0 ** 2 + (1.5 * sv[gid[Jn]]) ** 2), ND); sM[Jn == hs[gi]] = 0
    s0 = np.zeros(ND) if h0 == me else depth(g, np.array([np.linalg.norm(ph)]), np.array([C * (z[me] - gz[gid[me]])]), np.array([math.hypot(283.0, 1.5 * sv[gid[me]])]), ND)[0]
    return np.concatenate([np.repeat(P2[:, None], ND, 1), (sG[gi] + sM - s0)[:, :, None]], 2), Jn
def lump(X, M, L, S, tol=.1):
    """neighbours closer to each other than tol times their distance from the disc are one peak at every radius that can reach the disc: one body at their centre of mass, their spread added to the widths. X kpc [j, 3], M [j], layers L, S [k, j]"""
    q = np.linalg.norm(X, axis=1); o = np.argsort(-(M + L.sum(0))); free = np.ones(len(M), bool); out = []
    for a in o:
        if not free[a]: continue
        w = free & (np.linalg.norm(X - X[a], axis=1) < tol * q[a]); free[w] = False; mt = (M + L.sum(0))[w]; x = (X[w] * mt[:, None]).sum(0) / mt.sum(); sp = ((X[w] - x) ** 2).sum(1) / 3; out.append((x, w, sp))
    return out
WID = .1                                                                                            # a neighbour's layers narrower than this share of its distance are one Gaussian with their summed spread
def slim(x, mu, va, ty, mo):
    """for T2, which reads all matter alike: ordinary matter and cold of one neighbour in one Gaussian where both are narrow"""
    q = np.linalg.norm(x, axis=1); keep = np.ones(len(mu), bool); mu, va = mu.copy(), va.copy()
    for a in np.where((mo < 0) & (ty == 0))[0]:
        b = a + 1
        if b < len(mu) and mo[b] < 0 and ty[b] == 1 and (x[b] == x[a]).all():
            k = b + int(np.argmin(np.where((np.arange(len(mu)) >= b) & (np.cumsum((np.arange(len(mu)) > b) & (ty == 0)) == 0), va, np.inf)[b:]))
            if va[a] < (WID * q[a]) ** 2 and va[k] < (WID * q[a]) ** 2: va[k] = (mu[k] * va[k] + mu[a] * va[a]) / (mu[k] + mu[a]); mu[k] += mu[a]; keep[a] = False
    return x[keep], mu[keep], va[keep], ty[keep], mo[keep]
def bodies(i, X, J, tol=.1):
    """Gaussians, movers (0 disc, 1 to 7 its cold layers) and body centres for disc i with neighbours at X [j, 3] kpc"""
    mb = Mb[own[i]]; Lo, So = B.gauss(mb); xs, mu, va, ty, mo, xb = [np.zeros(3)] * (1 + KG), [mb] + list(Lo), [2 * RD[i] ** 2] + list(So), [0] + [1] * KG, list(range(1 + KG)), [np.zeros(3)]
    if len(J):
        M = Mb[J]; L, S = B.gauss(np.clip(M, 1e6, 1e13)); vb = 2 * B.rd(M) ** 2
        for x, w, sp in lump(X, M, L, S, tol):
            q = np.linalg.norm(x); xb.append(x); m = M[w]; xs.append(x); mu.append(m.sum()); va.append((m * (vb[w] + sp)).sum() / m.sum()); ty.append(0); mo.append(-1); l = L[:, w].sum(1); s = (L[:, w] * (S[:, w] + sp)).sum(1) / np.maximum(l, 1e-300); nar = s < (WID * q) ** 2
            if nar.sum() > 1: l, s = np.append(l[~nar], l[nar].sum()), np.append(s[~nar], (l[nar] * s[nar]).sum() / l[nar].sum())
            for a, b in zip(l, s):
                if a > 0: xs.append(x); mu.append(a); va.append(b); ty.append(1); mo.append(-1)
    return [np.array(q) for q in (xs, mu, va, ty, mo, xb)]
XT = (1., 10., 100., 100.); X2 = (1., 1.); H_ = .02                                                    # working step in ln r; accuracy: brc3_check.out
def real(i, X, J, h=.03, tol=.1, sub=True):
    """accelerations by the engine: a1 [foot, case, 1 + 7, 3], a2 likewise"""
    x, mu, va, ty, mo, xb = bodies(i, X, J, tol); lb, lc = lmean(dD[i]) if sub else (0., 0.); R = B.halo(mu[0])[2]; q = np.linalg.norm(xb[1:], axis=1).min(); kw = dict(means=(lb, lc), h=h, eps=h, hx=1.5 * R, rmin=min(max(.12 * q, 2.), 30.))
    F1, b1 = B.balls(x, mu, va, ty, mo, xb, 1, X_=XT, offs=(-lb,) * 3 + (B.RHOB - lb,), **kw); F2, b2 = B.balls(*slim(x, mu, va, ty, mo), xb, 2, X_=X2, offs=(-lb - lc, B.RHOM - lb - lc), **kw); w = mu[:1 + KG][None, None, :, None]; return F1 / w, F2 / w, b1 + b2, len(xb)
def quick(i, X, J):
    """the quick look: neighbours added as vectors, one effective distance; X [j, draw, 3] Mpc. Pull [foot, X, draw, 3] on the disc's ordinary matter"""
    GSI = B.GK / 1e6; r = np.sqrt((X ** 2).sum(2) + .003 ** 2); w = r < RMAX; Bv = GSI * (Mb[J][:, None] / r ** 3 * w)[:, :, None] * X; Cv = (GSI * np.array([B.cold(r[j] * 1e3, max(min(Mb[J[j]], 1e13), 1e6)) for j in range(len(J))]) / r ** 3 * w)[:, :, None] * X; Pb, c = Bv.sum(0), np.linalg.norm(Cv.sum(0), axis=1); p = np.linalg.norm(Pb, axis=1); rr = np.sqrt((X ** 2).sum(2)); wt = np.linalg.norm(Bv, axis=2); de_ = (wt * rr).sum(0) / np.maximum(wt.sum(0), 1e-300); Me = p * de_ ** 2 / GSI; o = np.zeros((2, 3, X.shape[1], 3))
    for f, ft in enumerate(FEET):
        a0 = B.A0[ft]; t = np.minimum(c / a0, .999999); op = p > a0 * t * t / (1 - t)
        for k, X_ in enumerate((1, 10, 100)): o[f, k] = Pb * (np.where(op, B.law(p, a0) - p - c, 0) * (1 / (1 + X_ * 6.7e9 * (2 * math.pi * de_ ** 2 / 3) ** 1.5 / np.maximum(Me, 1))) ** 1.5 / np.maximum(p, 1e-300))[:, None]
    return o
if __name__ == "__main__":
    # quick: the vector sum for all discs. <part> <parts>: real balls in blocks: draws 0 to 3, then 4 to 7, of the discs in heavy.npy (brc3_discs.py weight), draws 0 to 3 of all discs, draws 8 to 23 of the heavy ones. join: one file.
    fq = os.path.join(B.SC, "quick.npz"); ND = 24
    if sys.argv[1] == "quick":
        Q = np.zeros((n, 2, 3, ND, 3), np.float32)
        for i in range(n):
            X, J = neighbours(i)
            if len(J): Q[i] = quick(i, X, J)
        np.savez(fq, Q=Q); print("vector sum: done for", n, "discs"); sys.exit()
    if sys.argv[1] == "join":
        o = dict(done=np.zeros((n, ND), bool), A1=np.zeros((n, ND, 2, 4, 1 + KG, 3), np.float32), A2=np.zeros((n, ND, 2, 2, 1 + KG, 3), np.float32), nb=np.zeros((n, ND), np.float32), bad=np.zeros(n, np.int32))
        for f in sorted(glob.glob(os.path.join(B.SC, "pull_*.npz"))):
            if f.endswith(".tmp.npz"): continue
            q = np.load(f); d = q["done"] & ~o["done"][q["idx"]]; a, c = np.where(d); i = q["idx"][a]; o["done"][i, c] = True; o["bad"][np.unique(i)] += q["bad"][np.unique(a)]
            for v in ("A1", "A2", "nb"): o[v][i, c] = q[v][a, c]
        np.savez(os.path.join(B.SC, "pull.npz"), **o); print("joined; draws done per disc:", dict(zip(*[v.tolist() for v in np.unique(o["done"].sum(1), return_counts=True)])), "failed searches", int(o["bad"].sum())); sys.exit()
    k, K = int(sys.argv[1]), int(sys.argv[2]); idx = np.random.default_rng(33).permutation(n)[k::K]; m = len(idx); REV = len(sys.argv) > 3; fn = os.path.join(B.SC, f"pull_{k}{'r' if REV else ''}.npz"); D = dict(idx=idx, done=np.zeros((m, ND), bool), A1=np.zeros((m, ND, 2, 4, 1 + KG, 3), np.float32), A2=np.zeros((m, ND, 2, 2, 1 + KG, 3), np.float32), nb=np.zeros((m, ND), np.float32), bad=np.zeros(m, np.int32))
    if os.path.exists(fn): D = {q: v for q, v in np.load(fn).items()}; assert (D["idx"] == idx).all()
    def save(): np.savez(fn + ".tmp.npz", **D); os.replace(fn + ".tmp.npz", fn)
    t0 = t1 = time.time(); c0 = time.process_time(); wk = 0
    hv = np.load(os.path.join(B.SC, "heavy.npy")); at = {i: a for a, i in enumerate(idx)}
    for bl, (d0, d1) in enumerate(((0, 4), (4, 8), (0, 4), (8, 24))):
        if REV and bl != 2: continue
        for i in (hv if bl != 2 else idx[::-1] if REV else idx):
            if REV and i in hv: continue
            if i not in at or D["done"][at[i], d0:d1].all(): continue
            a = at[i]
            X, J = neighbours(i)
            for d in range(d0, d1):
                if D["done"][a, d]: continue
                w = np.linalg.norm(X[:, d], axis=1) < RMAX if len(J) else np.zeros(0, bool)
                if w.any(): D["A1"][a, d], D["A2"][a, d], b, D["nb"][a, d] = real(i, X[w, d] * 1e3, J[w], h=H_); D["bad"][a] += b; wk += 1
                D["done"][a, d] = True
            if time.time() - t1 > 180: save(); t1 = time.time(); print(f"part {k}, block {bl}: {D['done'][:, d0:d1].all(1).sum()} of {np.isin(idx, hv).sum() if bl != 2 else m}, {t1-t0:.0f} s, {(time.process_time()-c0)/max(wk,1):.3f} s of work per draw, failed searches {D['bad'].sum()}", flush=True)
        save(); print(f"part {k}: block {bl} done, {time.time()-t0:.0f} s", flush=True)
