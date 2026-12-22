#!/usr/bin/env python3
"""ENV2 step 4: the list's rule played in the simulated universe (UniverseMachine on Bolshoi-Planck, z 0.1865, the files of NWT31R's mock_env.py, read only). Each real lens (list V8, real redshift) lends its redshift, photometric error, mass and
the completeness of its sky to a simulated galaxy of the same star mass (number per volume, 2,680 square degrees). Neighbours get brightness and photometric error from a real galaxy of their mass. The rule: nobody above a tenth of the mass within
3 Mpc of the photometric place. Then: who really has a neighbour above a tenth within 3 Mpc across and 500 km/s, and who is SEEN to have one once galaxies fainter than r 20 and those without a redshift (brightness, angle to the lens, crowding, sky) are gone.
nice -n 10 python3 -B env2_sim.py AXIS -> scratch sim_AXIS.npz.   python3 -B env2_sim.py table -> env2_sim.out, .json. No real lens is split, no shear read. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from env2_lib import *
from scipy.spatial import cKDTree
BOX, h, a = 250., .70, .842842; z0 = 1 / a - 1; E0 = np.sqrt(.307 * (1 + z0) ** 3 + .693); VH = 100 * E0 * a; AH = a / h; HC = 100 * h * E0 / CK; CH = os.path.join(NW, "NWT31R_blind_review", "cache"); B = np.load(os.path.join(CH, "bias.npz")); KAP = 1 + (1 - float(B["fb"])) / float(B["low"]); RCH = np.geomspace(.03, 7.5, 29); GM = np.arange(9., 12.01, .5); CL = ("all", "none", "comp", "every")
def main(ax):
    t0 = time.time(); c = load("comp"); p = load("pool"); rng = np.random.default_rng(40 + ax); g = np.load(os.path.join(CH, "um_gal.npz"))["G"].astype(float); T = [i for i in range(3) if i != ax]; w = lambda q: np.mod(q, BOX) * (1 - 1e-7)
    o = np.argsort(-g[:, 6], kind="stable"); M = np.empty(len(g)); M[o] = np.interp(np.log10((np.arange(len(g)) + .5) / (BOX / h) ** 3), c["lgn"][::-1], c["mk"][::-1]); L = BOX / h; gx = w(g[:, T]) / h; gs = np.mod(g[:, ax] + g[:, 3 + ax] / VH, BOX) / h; cen = g[:, 8] > 0; KS = float(c["KS"])     # comoving Mpc; a length in physical Mpc at the lens is (1 + z_lens) times longer here
    j = np.clip(np.searchsorted(c["tw_m"], M) + rng.integers(-300, 301, len(M)), 0, len(c["tw_m"]) - 1); q = c["tw_q"][j]; per = lambda d: d - L * np.round(d / L)
    r0 = q + 5 * np.log10(DLUM(z0)) + KS * z0; j = np.clip(np.searchsorted(c["tw_r"], np.minimum(r0, 19.95)) + rng.integers(-300, 301, len(M)), 0, len(c["tw_r"]) - 1); dz = c["tw_dz"][j]; los = dz * (1 + z0) / HC; gp = np.mod(gs + los, L); fz = 1 - CHI(z0) * HC / (1 + z0)                       # error along the sight line; the list measures chi/(1+z)
    f = np.flatnonzero(r0 < 20); t2 = cKDTree(gx[f], boxsize=L); n3 = t2.query_ball_point(gx, 3 / 60 * D2R * CHI(z0), return_length=True); ci = np.digitize(np.argsort(np.argsort(n3 + rng.random(len(n3)) * .5)) / len(n3), [1 / 3, 2 / 3])
    # lenses: every real lens in a mass bin finds a simulated galaxy of its mass
    lr = c["lrow"]; k = cb(p["lm"][lr]) >= 0; lr, cl = lr[k], c["cl"][k]; rep = 2; lr, cl = np.repeat(lr, rep), np.repeat(cl, rep); zl, lm, ml = p["zs"][lr], p["lm"][lr], p["lms"][lr]; dl = (p["zp"][lr] - zl) / (1 + zl); so = np.argsort(M); i = np.clip(np.searchsorted(M[so], ml) + rng.integers(-400, 401, len(lr)), 0, len(M) - 1); i = so[i]; low = ml < M.min() + .05
    lp = np.mod(gs[i] + dl * (1 + z0) / HC, L); R3 = 3 * (1 + zl); n = len(lr); iso = np.ones(n, bool); true = np.zeros((n, 4), bool); seen = true.copy(); XP = np.c_[gx, gp * fz]; tp = cKDTree(np.mod(XP, [L, L, L * fz]) * (1 - 1e-9), boxsize=[L, L, L * fz]); sv = 3. / (500 / VH / h)     # 500 km/s along the line, comoving Mpc -> 3
    ts = cKDTree(np.mod(np.c_[gx, gs * sv], [L, L, L * sv]) * (1 - 1e-9), boxsize=[L, L, L * sv]); LM = 2 * np.log10(DLUM(np.maximum(zl + dl * (1 + zl), .01)) / DLUM(zl)); lml = M[i] + LM; lml = np.where(low, lm, lml); mt = np.where(low, ml, M[i]); mag = lambda jj, zz: q[jj] + 5 * np.log10(DLUM(zz)) + KS * zz
    def flat(tr, X, rad, e): L_ = tr.query_ball_point(X, rad); nn = np.array([len(x) for x in L_]); jj = np.concatenate([np.asarray(x, int) for x in L_]); kk = np.repeat(e, nn); g_ = jj != i[kk]; return jj[g_], kk[g_]
    for b in range(0, n, 10000):
        e = np.arange(b, min(b + 10000, n)); jj, kk = flat(tp, np.mod(np.c_[gx[i[e]], lp[e] * fz], [L, L, L * fz]) * (1 - 1e-9), R3[e], e); zj = zl[kk] + dz[jj] * (1 + zl[kk]) + per(gs[jj] - gs[i[kk]]) * HC
        bad = (mag(jj, zl[kk]) < 20) & (M[jj] + 2 * np.log10(DLUM(np.maximum(zj, .01)) / DLUM(zl[kk])) > lml[kk] - 1); iso[np.unique(kk[bad])] = 0
        jj, kk = flat(ts, np.mod(np.c_[gx[i[e]], gs[i[e]] * sv], [L, L, L * sv]) * (1 - 1e-9), np.hypot(R3[e], 6.), e); rp = np.hypot(*per(gx[jj] - gx[i[kk]]).T) / (1 + zl[kk]); dv = np.abs(per(gs[jj] - gs[i[kk]])) * sv / 3 * 500; r_ = mag(jj, zl[kk])
        pr = np.clip(c["C"][(np.digitize(r_, c["RB"]) - 1).clip(0, len(c["RB"]) - 2), (np.digitize(rp / DA(zl[kk]), c["SB"]) - 1).clip(0, len(c["SB"]) - 2), ci[jj]] * cl[kk], 0, 1) * (r_ < 20); hit = rng.random(len(jj)) < pr
        for v, (V, d) in enumerate(((500, 1.), (1000, 1.), (300, 1.), (500, np.log10(3)))): s = (rp < 3) & (dv < V) & (M[jj] > mt[kk] - d); true[np.unique(kk[s]), v] = 1; seen[np.unique(kk[s & hit]), v] = 1
    print(f"axis {ax}: {n:,} lenses tried, {iso.mean():.3f} pass the photometric rule [{time.time() - t0:.0f} s]", flush=True)
    # matter and galaxies round the classes, in projection through 75 Mpc/h; lenses weighted to the same mass and redshift
    bn = cb(lm); cell = np.digitize(lm, np.arange(8.5, 11, .1)) * 100 + np.digitize(zl, np.arange(.05, .5, .04)); H = np.load(os.path.join(CH, "um_host.npz"))["H"]; H = H[H[:, 3] > 1e10]; Hx = w(H[:, T].astype(float)); Hs = (np.mod(H[:, ax], BOX) / 25).astype(int) % 10; lo = H[:, 3] < 1e11; kp = ~lo | (rng.random(len(lo)) < .25); H, Hx, Hs, lo = H[kp], Hx[kp], Hs[kp], lo[kp]; Hm = H[:, 3].astype(float) / h * np.where(lo, 4, 1); X0 = w(g[:, T]); ls = (np.mod(g[i, ax], BOX) / 25).astype(int) % 10; gsl = (np.mod(g[:, ax], BOX) / 25).astype(int) % 10
    A = BOX ** 2; sb = [Hm[~lo].sum() / A * .3, Hm[lo].sum() / A * .3]; O = {}; ref = np.bincount(cell[iso], minlength=4000); use = dict(all=iso, none=iso & ~seen[:, 0], comp=iso & seen[:, 0], every=np.ones(n, bool)); mj = np.digitize(M, GM) - 1; sg = [np.sum(mj == m) / A * .3 for m in range(6)]
    for nm, s in use.items():
        for b in range(4):
            v = np.flatnonzero(s & (bn == b)); N_ = np.bincount(cell[v], minlength=4000); wt = ref[cell[v]] / N_[cell[v]]; v = rng.choice(v, 8000, p=wt / wt.sum()); M2 = np.zeros((2, 2, len(RCH))); G2 = np.zeros((2, 6, len(RCH))); nn = np.zeros(2); mh = g[i[v], 7]; own = cen[i[v]]; hf = (X0[i[v], 0] < BOX / 2).astype(int)
            for sl in range(10):
                near = [(sl - 1) % 10, sl, (sl + 1) % 10]; rr = np.isin(Hs, near); key = ("t", sl)
                if key not in O: O[key] = [cKDTree(Hx[rr & m_], boxsize=BOX) for m_ in (~lo, lo)] + [Hm[rr & ~lo], Hm[rr & lo]] + [cKDTree(X0[np.isin(gsl, near) & (mj == m)], boxsize=BOX) for m in range(6)]
                tr = O[key]
                for hh in (0, 1):
                    u = np.flatnonzero((ls[v] == sl) & (hf == hh))
                    if not len(u): continue
                    tl = cKDTree(X0[i[v[u]]], boxsize=BOX); nn[hh] += len(u)
                    for m in (0, 1): sf = own[u] & ((mh[u] >= 1e11) if m == 0 else (mh[u] < 1e11) & (mh[u] > 1e10)); M2[hh, m] += tl.count_neighbors(tr[m], RCH, weights=(np.ones(len(u)), tr[2 + m])) - (mh[u][sf] / h).sum() - len(u) * sb[m] * np.pi * RCH ** 2
                    for m in range(6): G2[hh, m] += tl.count_neighbors(tr[4 + m], RCH) - np.sum(mj[i[v[u]]] == m) - len(u) * sg[m] * np.pi * RCH ** 2
            O[f"M_{nm}_{b}"] = (M2[:, 0] + KAP * M2[:, 1]); O[f"G_{nm}_{b}"] = G2; O[f"n_{nm}_{b}"] = nn; O[f"sat_{nm}_{b}"] = 1 - own.mean()
        print(f"   {nm} [{time.time() - t0:.0f} s]", flush=True)
    np.savez(os.path.join(W, f"sim_{ax}.npz"), lm=lm, zl=zl, lr=lr, iso=iso, true=true, seen=seen, low=low, sat=~cen[i], **{k_: v_ for k_, v_ in O.items() if isinstance(k_, str)})
def dsig(M): R = RCH * AH; return (M / (np.pi * R ** 2) - np.gradient(M, np.log(R), axis=-1) / (2 * np.pi * R ** 2)) / 1e12
def term(nm):
    """excess surface density of everything but the lens's own halo, Msun/pc^2 at RC, per mass bin; and its scatter over six half boxes"""
    Z = [np.load(os.path.join(W, f"sim_{x}.npz")) for x in range(3)]; o, e = [], []
    for b in range(4):
        y = np.array([dsig(z[f"M_{nm}_{b}"][q] / z[f"n_{nm}_{b}"][q]) for z in Z for q in (0, 1)]); v = np.array([np.interp(np.log(RC), np.log(RCH * AH), t) for t in y]); o.append(v.mean(0)); e.append(v.std(0, ddof=1) / np.sqrt(6))
    return np.array(o), np.array(e)
def table():
    P = Out("env2_sim"); Z = [np.load(os.path.join(W, f"sim_{x}.npz")) for x in range(3)]; R = {}; P("ENV2 step 4: the photometric rule in the simulated universe. Errors: scatter of the three sight lines (same box, so a floor). 'All' = every galaxy of like mass, before the rule.")
    P(f"share that passes the photometric rule: {np.mean([z['iso'].mean() for z in Z]):.3f}; per mass bin " + ", ".join(f"{np.mean([z['iso'][cb(z['lm']) == b].mean() for z in Z]):.3f}" for b in range(4)))
    names = ("500 km/s, a tenth", "1000 km/s, a tenth", "300 km/s, a tenth", "500 km/s, a third")
    for v, nn in enumerate(names):
        P(f"\n{nn}: share with a forbidden neighbour            all bins   |   bin 1 (above 9.9)   bin 2   bin 3   bin 4")
        for lab, S, K in (("really, lenses that pass", "true", 1), ("SEEN, lenses that pass", "seen", 1), ("really, thrown out", "true", 0), ("SEEN, thrown out", "seen", 0), ("really, any galaxy", "true", 2), ("SEEN, any galaxy", "seen", 2)):
            y = []
            for z in Z:
                s = (z["iso"] == K) if K < 2 else np.ones(len(z["lm"]), bool); bn = cb(z["lm"]); u = z[S][:, v]; f = (z["lm"] > 9.9) | (S == "seen"); wt = [np.sum(z["iso"] & (bn == b)) for b in range(4)]; q = [u[s & (bn == b) & f].mean() for b in range(4)]; y.append([np.dot(q, wt) / np.sum(wt)] + q)
            y = np.array(y); R[f"{nn}|{lab}"] = [y.mean(0), y.std(0, ddof=1)]; P(f"   {lab:28s} " + "   ".join(f"{m:.3f} +- {e:.3f}" for m, e in zip(*R[f'{nn}|{lab}'])))
        u = np.array([[np.mean(z["true"][:, v][z["iso"] & ~z["seen"][:, v] & (cb(z["lm"]) == b) & (z["lm"] > 9.9)]) for b in range(4)] for z in Z]).mean(0); R[f"{nn}|left"] = u; P("   none seen, but really with a neighbour: " + ", ".join(f"{x:.3f}" for x in u))
    P("\nshare of satellites, passing / none seen / company: " + "; ".join(f"bin {b + 1} " + " / ".join(f"{np.mean([z[f'sat_{c}_{b}'] for z in Z]):.3f}" for c in ("all", "none", "comp")) for b in range(4)))
    TT = {c: term(c) for c in CL}; P("\nneighbour term (everything but the lens's own halo), Msun/pc^2, mean of the rings in each range, inner | middle | outer")
    for c in CL: P(f"   {c:6s}" + "   ".join(f"bin {b + 1}: " + " | ".join(f"{TT[c][0][b][RIX[k]].mean():+.2f} +- {np.hypot.reduce(TT[c][1][b][RIX[k]]) / len(RIX[k]) ** .5:.2f}" for k in RANGES) for b in range(4)))
    R["term"] = {c: TT[c][0] for c in CL}; P.save(R)
if __name__ == "__main__": table() if sys.argv[1] == "table" else main(int(sys.argv[1]))
