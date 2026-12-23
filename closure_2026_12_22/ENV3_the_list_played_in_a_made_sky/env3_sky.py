#!/usr/bin/env python3
"""ENV3 step 2: the made sky for one viewing direction. Simulated galaxies get star masses by number per volume on the lens list's scale (after 0.10 dex of scatter), brightness and photometric errors from real galaxies (ENV2's lists).
ALL galaxies of KiDS (unmasked, 0.1 < photometric z < 0.5) lend their redshift, its error and their mass: 40,000 per mass bin, drawn from those with a DESI redshift so that mass and photometric redshift follow the whole sample. Then the rule of list V8: nobody above a tenth of the star mass
within 3 Mpc of the photometric place, both brighter than r 20, neighbours with photometric z below 0.5. Any galaxy can be a lens. Then per lens: excess surface density of all halos but its own (resolved and light ones apart), and of its own halo.
nice -n 10 python3 -B env3_sky.py AXIS lens|sur|own [cf] -> scratch sky_AXIS.npz, sur_AXIS_cf.npz, own_AXIS_cf.npz. No measured light bending is read. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from env3_lib import *
from scipy.spatial import cKDTree
NPB = 40000
def k2():
    """k of a lens at real redshift zs whose sources were chosen behind zp + 0.2 (calibrated redshift distribution of the sources)"""
    f = os.path.join(W, "k2.npz")
    if os.path.exists(f): z = np.load(f); return z["zs"], z["zp"], z["K"]
    x = np.load(os.path.join(NW, "NWT32_random_points", "cache", "src_D.npz")); zb = x["zb"]; w = x["w"]; k = (zb <= 1200) & (w > 0); hh = np.bincount(zb[k], weights=w[k], minlength=2100).astype(float); zz = np.arange(len(hh)) / 1e3; tb = Q32.tomo(zz); lo, hi, n = Q32.nz(); s = (lo[:, None] + (hi - lo)[:, None] * (np.arange(10) + .5) / 10).ravel(); n = np.repeat(n / 10, 10, 1)
    zs, zp = np.linspace(.01, .8, 159), np.linspace(.05, .55, 101); Wt = np.array([np.bincount(tb[(zz > p + .2)], hh[(zz > p + .2)], 5) for p in zp]); Wt /= Wt.sum(1)[:, None]; be = np.where(s[None] > zs[:, None], 1 - CHI(zs)[:, None] / np.maximum(CHI(s)[None], 1e-9), 0) @ n.T
    K = Q32.FOURPIG_C2 * (CHI(zs) / (1 + zs) * 1e6)[:, None] * (be @ Wt.T); np.savez(f, zs=zs, zp=zp, K=K); return zs, zp, K
def lenses(ax):
    P = Out(f"env3_sky_{ax}"); t0 = time.time(); c = E2.load("comp"); p = E2.load("pool"); U = load("um"); rng = np.random.default_rng(300 + ax); g = U["G"].astype(float); Tx = [i for i in range(3) if i != ax]; per = lambda d: d - BOX * np.round(d / BOX); wr = lambda q: np.mod(q, BOX) * (1 - 1e-9)
    o = np.argsort(-(g[:, 6] + rng.normal(0, .10, len(g))), kind="stable"); M = np.empty(len(g)); lg = np.log10((np.arange(len(g)) + .5) / BOX ** 3); mk, ln = c["mk"], c["lgn"]; s0 = (mk[4] - mk[0]) / (ln[4] - ln[0]); M[o] = np.where(lg > ln[0], mk[0] + s0 * (lg - ln[0]), np.interp(lg, ln[::-1], mk[::-1])); KS = float(c["KS"])
    X = wr(g[:, :3] / h); gx = X[:, Tx]; E0 = np.sqrt(E2B); gs = wr((g[:, ax] + g[:, 3 + ax] / (100 * E0 * AEXP)) / h); j = np.clip(np.searchsorted(c["tw_m"], M) + rng.integers(-300, 301, len(M)), 0, len(c["tw_m"]) - 1); q = c["tw_q"][j]
    # donors
    a = ~p["masked"] & (p["zp"] > .1) & (p["zp"] < .5) & (cb(np.nan_to_num(p["lm"])) >= 0); d = a & np.isfinite(p["zs"]) & np.isfinite(p["lms"]) & (p["zs"] > .04) & (p["zs"] < .6); ce = lambda r: np.digitize(p["lm"][r], np.arange(8.5, 11, .1)) * 100 + np.digitize(p["zp"][r], np.arange(.1, .5, .02)); A, D = np.flatnonzero(a), np.flatnonzero(d); nA, nD = np.bincount(ce(A), minlength=4000), np.bincount(ce(D), minlength=4000); w = nA[ce(D)] / nD[ce(D)]; P(f"donors {len(D):,} for {len(A):,} galaxies; share of galaxies in cells without a donor {nA[nD == 0].sum() / nA.sum():.4f}")
    b = cb(p["lm"][D]); dn = np.concatenate([rng.choice(D[b == q_], NPB, p=w[b == q_] / w[b == q_].sum()) for q_ in range(4)]); zs, zp, lm, ml = p["zs"][dn], p["zp"][dn], p["lm"][dn], p["lms"][dn]; so = np.argsort(M); i = so[np.clip(np.searchsorted(M[so], ml) + rng.integers(-400, 401, len(dn)), 0, len(M) - 1)]; P(f"lens mass less its simulated galaxy's: median {np.median(ml - M[i]):+.4f}, scatter {np.std(ml - M[i]):.4f}")
    dl = (zp - zs) / (1 + zs); iso = np.ones(len(dn), bool); ZE = np.r_[.03, np.arange(.1, .46, .04), .61]; lm2 = M[i] + 2 * np.log10(DLUM(zp) / DLUM(zs)); near = np.full(len(dn), 99.)
    for za, zb in zip(ZE[:-1], ZE[1:]):
        e = np.flatnonzero((zs >= za) & (zs < zb)); zc = float(np.median(zs[e])); Hc = H0 * EZ(zc) / CK; r0 = q + 5 * np.log10(DLUM(zc)) + KS * zc; u = np.flatnonzero((r0 < 20.3) & (M > lm2[e].min() - 1.6)); ju = np.clip(np.searchsorted(c["tw_r"], np.minimum(r0[u], 19.95)) + rng.integers(-300, 301, len(u)), 0, len(c["tw_r"]) - 1); dz = c["tw_dz"][ju]; fz = 1 - CHI(zc) * Hc / (1 + zc)
        gp = wr(gs[u] + dz * (1 + zc) / Hc) * fz; Bx = [BOX, BOX, BOX * fz]; T = cKDTree(np.mod(np.c_[gx[u], gp], Bx) * (1 - 1e-9), boxsize=Bx); lp = np.mod(gs[i[e]] + dl[e] * (1 + zc) / Hc, BOX) * fz
        for k0 in range(0, len(e), 5000):
            ee = e[k0:k0 + 5000]; L = T.query_ball_point(np.mod(np.c_[gx[i[ee]], lp[k0:k0 + 5000]], Bx) * (1 - 1e-9), 3 * (1 + zs[ee])); nn = np.array([len(x) for x in L]); jj = np.concatenate([np.asarray(x, int) for x in L]); kk = np.repeat(ee, nn); s = u[jj] != i[kk]; jj, kk = jj[s], kk[s]; uj = u[jj]
            zj = zs[kk] + dz[jj] * (1 + zs[kk]) + per(gs[uj] - gs[i[kk]]) * Hc; bad = (q[uj] + 5 * np.log10(DLUM(zs[kk])) + KS * zs[kk] < 20) & (zj > 0) & (zj < .5) & (M[uj] + 2 * np.log10(DLUM(np.maximum(zj, .01)) / DLUM(zs[kk])) > lm2[kk] - 1); iso[np.unique(kk[bad])] = 0
    bn = cb(lm); sat = U["sat"][i]; host = U["host"][i].astype("i8"); hd = np.zeros(len(i)); H = U["H"]; s = sat & (host >= 0); dd = X[i[s]] - H[host[s], :3] / h; hd[s] = np.sqrt((per(dd) ** 2).sum(1)); zz, zq, K = k2(); from scipy.interpolate import RegularGridInterpolator as RI; kk = RI((zz, zq), K); kr = kk(np.c_[zs, zp]) / kk(np.c_[zp, zp])
    P(f"axis {ax}: share that passes the rule, per bin {', '.join(f'{iso[bn == b].mean():.3f}' for b in range(4))}; satellites among all {', '.join(f'{sat[bn == b].mean():.3f}' for b in range(4))}, among those that pass {', '.join(f'{sat[iso & (bn == b)].mean():.3f}' for b in range(4))}; different galaxies used {len(np.unique(i)):,} [{time.time() - t0:.0f} s]")
    np.savez(os.path.join(W, f"sky_{ax}.npz"), i=i, dn=dn, zs=zs, zp=zp, lm=lm, ms=M[i], b=bn, iso=iso, sat=sat, host=host, hd=hd, mh=g[i, 7] / h, X=np.c_[gx[i], X[i, ax]], r1=RC[0] * DA(zs) / DA(zp) * (1 + zs), amp=(1 + zs) ** 2 * kr); P.save()
def surround(ax, cf):
    t0 = time.time(); S = load(f"sky_{ax}"); H = load("um")["H"].astype(float); Tx = [i for i in range(3) if i != ax]; HX = np.mod(H[:, Tx + [ax]] / h, BOX) * (1 - 1e-9); Mv = H[:, 3] / h; lo = H[:, 3] < 1e11; T, r = table(cf); own = np.where(S["sat"], -1, S["host"]); O = {}
    for nm, s in (("res", ~lo), ("light", lo)):
        if nm == "light" and cf != 1: O[nm] = load(f"sur_{ax}_1.0")[nm]; continue          # light hosts: the concentration rows keep them as they are (DEPARTURES D27)
        O[nm] = (pairs(S["X"], S["r1"], own, HX, Mv, s * 1., T, r) * S["amp"][:, None]).astype("f4"); print(f"axis {ax} cf {cf} {nm} [{time.time() - t0:.0f} s]", flush=True)
    np.savez(os.path.join(W, f"sur_{ax}_{cf}.npz"), **O)
RQ = EDGE[1] / EDGE[0]
def centred(T, m, r1):
    """per lens and ring, a halo of virial mass m seen on centre, per Msun"""
    mi = np.clip(np.round((np.log10(m) - MG[0]) / .05).astype(int), 0, len(MG) - 1)[:, None]; _, k, f = at(None, r1); C0 = T[:, :, 0]; return C0[mi, k] * (1 - f) + C0[mi, k + 1] * f
def at(T0, r1):
    """rows of a table in ln R at the fifteen rings of each lens"""
    x = np.maximum((np.log(r1) - LR0) / ST, 0); l = x.astype(int); f = (x - l)[:, None]; k = l[:, None] + RS * np.arange(NR); return T0, k, f
def ownhalo(ax, cf):
    """own halo of the lens (smooth part: halo less stars), stars at the centre; satellites: present mass, cut at the tidal radius rt = d (m(rt) / 2 M_host(d))^(1/3); also uncut"""
    S = load(f"sky_{ax}"); T, _ = table(cf); H = load("um")["H"]; n = len(S["b"]); mi = np.clip(np.round((np.log10(S["mh"]) - MG[0]) / .05).astype(int), 0, len(MG) - 1); _, k, f = at(None, S["r1"]); am = S["amp"][:, None]; C0 = T[:, :, 0]; unc = C0[mi[:, None], k] * (1 - f) + C0[mi[:, None], k + 1] * f; ms = 10 ** S["ms"]; smooth = np.maximum(S["mh"] - ms, 0)[:, None]
    R = S["r1"][:, None] * RQ ** np.arange(NR); star = ms[:, None] * 2 * np.log(RQ) / (np.pi * R ** 2 * (RQ - 1 / RQ)) / 1e12
    rt = np.full(n, 1e3); s = np.flatnonzero(S["sat"] & (S["host"] >= 0)); Mh = H[S["host"][s], 3].astype(float) / h; hm = np.clip(np.round((np.log10(Mh) - MG[0]) / .05).astype(int), 0, len(MG) - 1); g = np.geomspace(1e-5, 40, 1500); F3 = np.array([m3(g, halo(10 ** x, cf)) / 10 ** x for x in MG]); lg = np.log(g); Fi = lambda m_, r: F3[m_, np.clip(np.round((np.log(r) - lg[0]) / (lg[1] - lg[0])).astype(int), 0, len(g) - 1)]
    d = np.maximum(S["hd"][s], 1e-3); MH = Mh * Fi(hm, d); r = d.copy()
    for _ in range(60): r = .5 * r + .5 * np.minimum(d * (S["mh"][s] * Fi(mi[s], r) / (2 * MH)) ** (1 / 3), 1e3)
    rt[s] = r
    # table of cut halos: mass by 0.05 dex, cut radius in ln steps of 0.1
    cg = np.exp(np.arange(np.log(1e-3), np.log(3), .1)); mm = np.unique(mi[s]); TC = np.zeros((len(MG), len(cg), NLR), "f4"); q = np.exp(LR0 + ST * (np.arange(-120, NLR + RS)))
    t = np.linspace(0, 1, 121)[None]
    for m_ in mm:
        p = halo(10 ** MG[m_], cf)
        for ic, rc in enumerate(cg):
            z = np.sqrt(np.maximum(rc ** 2 - q ** 2, 0))[:, None]; l = np.sinh(t * np.arcsinh(z / q[:, None])) * q[:, None]; y = rho(np.hypot(q[:, None], l), p); sg = np.where(q < rc, np.sum((y[:, 1:] + y[:, :-1]) * np.diff(l, axis=1), 1), 0); f_ = 2 * np.pi * q ** 2 * sg; M = np.cumsum(np.r_[np.pi * q[0] ** 2 * sg[0] * 1.3, .5 * (f_[1:] + f_[:-1]) * ST]); M = np.where(q >= rc, m3(rc, p), np.minimum(M, m3(rc, p))); y = (M / (np.pi * q ** 2) - sg) * q ** 2; c = np.r_[0, np.cumsum(.5 * (y[1:] + y[:-1]) * ST)]; kk = 120 + np.arange(NLR); TC[m_, ic] = (c[kk + RS // 2] - c[kk - RS // 2]) / (q[kk + RS // 2] ** 2 / 2 - q[kk - RS // 2] ** 2 / 2) / 1e12 / 10 ** MG[m_]
    ci = np.clip(np.round((np.log(rt[s]) - np.log(cg[0])) / .1).astype(int), 0, len(cg) - 1); cut = unc.copy(); cut[s] = TC[mi[s][:, None], ci[:, None], k[s]] * (1 - f[s]) + TC[mi[s][:, None], ci[:, None], k[s] + 1] * f[s]
    np.savez(os.path.join(W, f"own_{ax}_{cf}.npz"), halo=(smooth * cut * am).astype("f4"), halo_uncut=(smooth * unc * am).astype("f4"), star=(star * am).astype("f4"), rt=rt); print(f"own {ax} {cf}: tidal radius over distance to the host's centre, median {np.median(rt[s] / d):.3f}; share of the present mass kept, median {np.median(Fi(mi[s], rt[s])):.3f}")
if __name__ == "__main__":
    a = int(sys.argv[1]); w = sys.argv[2]; cf = float(sys.argv[3]) if len(sys.argv) > 3 else 1.
    lenses(a) if w == "lens" else surround(a, cf) if w == "sur" else ownhalo(a, cf)
