#!/usr/bin/env python3
"""ENV2 second program, step 3: the simulated sky (UniverseMachine, z = 0.186). Star masses set by number per volume from the DESI group catalogue (its VMAX, about 2,640 square degrees), on the
KiDS lens scale; photometric errors drawn from the real ones; the photometric rule of the lens list applied; thinned by the real chance of a DESI redshift. Prints how many lenses are alone and
writes the pull of the neighbours for control 4.   s3_mock.py AXIS (0, 1, 2) -> cache/mock_AXIS.npz.  No shear, no split of real lenses. Information only."""
from lib2 import *
ax = int(sys.argv[1]); rng = np.random.default_rng(70 + ax); c = catalogue(); MZ, ML = survey_limit(c); lim = lambda z: np.interp(z, MZ, ML)
# --- star masses by number per volume
g = fits.open(os.path.join(REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"))[1].data; fl = np.array(g["Z_ASSIGNED_FLAG"]); lg = np.array(g["LOGMSTAR"]); V = np.array(g["VMAX"]); zg = np.array(g["Z"]); rg, dg = np.array(g["RA"]), np.array(g["DEC"])
print(f"VMAX largest {V.max():.3e}; volume to z 0.5 of 2,680 square degrees {4 / 3 * np.pi * (chi(0.5) * 0.7) ** 3 * 2680 / 41253:.3e} (Mpc/h)^3")
k = np.where(np.isin(fl, (0, -1)) & (dg < 5) & (dg > -6))[0]; s, j = cKDTree(uv(c["ra"], c["dec"])).query(uv(rg[k], dg[k]), distance_upper_bound=AS); ok = np.isfinite(s); k, j = k[ok], j[ok]; ok = np.isfinite(c["ls"][j]); k, j = k[ok], j[ok]; off = c["ls"][j] - lg[k]; ks = lg.copy()
for f in (0, -1):
    e = np.arange(8.6, 11.7, .3); m = [np.median(off[(fl[k] == f) & (lg[k] >= a) & (lg[k] < a + .3)]) for a in e]; ks += np.where((fl == -1) if f else (fl != -1), np.interp(lg, e + .15, m), 0); print(f"flag {f}: KiDS lens scale minus catalogue", " ".join(f"{x:+.2f}" for x in m))
w = (zg > 0.01) & (zg < 0.5) & (V > 0); o = np.argsort(-ks[w]); cum = np.cumsum(1 / V[w][o]); kso = ks[w][o]                      # number per (Mpc/h)^3 above a mass
G = np.load(os.path.join(REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT31R_blind_review", "cache", "um_gal.npz"))["G"].astype("f8"); HH = np.load(os.path.join(REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT31R_blind_review", "cache", "um_host.npz"))["H"]; HH = HH[HH[:, 3] > 1e10].astype("f8")
n = len(G); rk = np.empty(n); rk[np.argsort(-(G[:, 6] + rng.normal(0, 1e-4, n)))] = np.arange(n) + .5; lm = np.interp(rk / 250 ** 3, cum, kso)
strip = (c["dec"] > -4) & (c["dec"] < 3) & (c["ra"] > 128.5) & (c["ra"] < 237.5) & (c["masked"] == 0); q = (c["zp"] > .1) & (c["zp"] < .2) & (c["masked"] == 0); A_un = 773.
print("per (Mpc/h)^3 above 10.3, 10.6, 10.9: simulated " + " ".join(f"{(lm > a).sum() / 250 ** 3:.2e}" for a in (10.3, 10.6, 10.9)) + "; KiDS photometric 0.1-0.2, unmasked area taken as 773 square degrees " + " ".join(f"{(q & (c['lm'] > a)).sum() / (4 / 3 * np.pi * ((chi(.2) * .7) ** 3 - (chi(.1) * .7) ** 3) * A_un / 41253):.2e}" for a in (10.3, 10.6, 10.9)))
# --- places (comoving Mpc), sight line with velocities, brightness and photometric errors
h, zs0 = 0.678, 1 / .842842 - 1; HZ = 100 * h * np.sqrt(.307 * (1 + zs0) ** 3 + .693); BX = 250 / h; T = [i for i in range(3) if i != ax]; per = lambda x: np.mod(x, BX) * (1 - 1e-9)
P = per(G[:, T] / h); sz = G[:, ax] / h + G[:, 3 + ax] * (1 + zs0) / HZ
real = np.isfinite(c["ls"]) & strip & (c["zs"] > 0.03) & (c["zs"] < 0.5); dl = c["ls"] + 0.4 * (c["r"] - 20) - lim(c["zs"]); comp = real & (c["ls"] > lim(c["zs"])); de = np.zeros(n)
for a in np.arange(8.4, 12.2, .2): m = (lm >= a) & (lm < a + .2); pool = dl[(comp if a > 9 else real) & (c["ls"] >= a) & (c["ls"] < a + .2)]; pool = pool if len(pool) > 50 else dl[comp & (c["ls"] > 11)]; de[m] = rng.choice(pool, m.sum())
rmag = lambda j, z: 20 + (lim(z) + de[j] - lm[j]) / 0.4
rb = np.arange(15, 20.01, .25); st = strip & (c["r"] < 20); CR = np.array([np.isfinite(c["zs"][st & (c["r"] >= a) & (c["r"] < a + .25)]).mean() for a in rb[:-1]]); u1 = rng.random(n); er = (c["zp"] - c["zs"]) / (1 + c["zs"]); e = np.where(rng.random(n) < 2, rng.choice(er[real & (c["r"] > 18.5)], n), 0)
print(f"real photometric errors: scatter (from quantiles) {0.5 * np.diff(np.quantile(er[real], [.16, .84]))[0]:.4f}, median {np.median(er[real]):+.4f}, beyond 0.05: {np.mean(abs(er[real]) > .05):.4f}")
# --- lens candidates: a simulated galaxy takes the redshift of a real candidate of like mass
cand = np.where(real & (c["zp"] > .1) & (c["zp"] < .5) & (c["ls"] < 11.3))[0]; cand = cand[np.argsort(c["ls"][cand])]; i = np.where((lm > 8.6) & (lm < 11.3))[0]
NC = np.histogram(c["ls"][cand], np.arange(8.6, 11.31, .1))[0]; ib = np.clip(((lm[i] - 8.6) / .1).astype(int), 0, 26); p = NC[ib] / np.bincount(ib, minlength=27)[ib]; i = np.sort(rng.choice(i, 90000, replace=False, p=p / p.sum()))
kk = np.clip(np.searchsorted(c["ls"][cand], lm[i]) + rng.integers(-200, 200, len(i)), 0, len(cand) - 1); zl = c["zs"][cand[kk]]; ddl = lambda z: 2 / np.log(10) * (1 / z + 1 / (1 + z)) * (1 + z)          # d mass / d(photometric error), roughly; capped below
def dm(e, z): return 2 * np.log10(DLz(np.clip(z + e * (1 + z), .01, 1)) / DLz(z))
lp = lm[i] + dm(e[i], zl); zpi = zl + e[i] * (1 + zl); good = (bins(lp) >= 0) & (zpi > .1) & (zpi < .5); i, zl, lp, zpi = i[good], zl[good], lp[good], zpi[good]; b = bins(lp)
def around(sc, half, test):
    """number of galaxies j with test(j, k) in a cylinder: 3 physical Mpc across, half (comoving Mpc, per lens) along the coordinate sc"""
    R = 3 * (1 + zs0); f = R / half.max(); L = BX * f; X = np.c_[P, np.mod(sc * f, L) * (1 - 1e-9)]; tr = cKDTree(X, boxsize=[BX, BX, L]); out = np.zeros(len(i), int)
    for a in range(0, len(i), 5000):
        s = i[a:a + 5000]; l = tr.query_ball_point(X[s], R * np.sqrt(2)); k = a + np.repeat(np.arange(len(s)), [len(x) for x in l]); j = np.concatenate([np.array(x, int) for x in l]); d = abs(P[j] - P[i[k]]); d = np.minimum(d, BX - d); t = abs(sc[j] - sc[i[k]]) % BX; t = np.minimum(t, BX - t)
        y = (j != i[k]) & ((d ** 2).sum(1) < R * R) & test(j, k, (d ** 2).sum(1), t); out += np.bincount(k[y], minlength=len(i))
    return out
cH = CL / HZ; Dp = (DAz(zl + .001) - DAz(zl - .001)) / .002; hp = 3 / Dp * cH                                                    # 3 Mpc of angular-diameter distance as comoving depth in the photometric coordinate
sp = sz + e * (1 + zs0) * cH
nph = around(sp, hp, lambda j, k, d2, t: (d2 / (1 + zs0) ** 2 + (t * Dp[k] / cH) ** 2 < 9) & (rmag(j, zl[k]) < 20) & (lm[j] + dm(e[j], zl[k]) > lp[k] - 1)); iso = nph == 0
hv = np.full(len(i), 500 * (1 + zs0) / HZ); full = around(sz, hv, lambda j, k, d2, t: (t < hv[0]) & (lm[j] > lm[i[k]] - 1))
def seen_(j, k, d2, t): r = rmag(j, zl[k]); return (t < hv[0]) & (lm[j] > lm[i[k]] - 1) & (r < 20) & (u1[j] < np.interp(r, 0.5 * (rb[1:] + rb[:-1]), CR))
seen = around(sz, hv, seen_)
def sh(x, m): return f"{x[m].mean():.3f}+-{np.sqrt(x[m].mean() * (1 - x[m].mean()) / max(m.sum(), 1)):.3f}"
cen = G[i, 8] > 0; R = {}
print("bin | kept by the photometric rule | kept: truly alone, company seen | thrown out: truly alone, company seen | all: truly alone, company seen | kept, none seen: truly alone | satellites kept")
for x in (0, 1, 2, 3, None):
    m = np.ones(len(i), bool) if x is None else b == x; v = [sh(iso, m), sh(full == 0, m & iso), sh(seen > 0, m & iso), sh(full == 0, m & ~iso), sh(seen > 0, m & ~iso), sh(full == 0, m), sh(seen > 0, m), sh(full == 0, m & iso & (seen == 0)), sh(~cen, m & iso)]; print("all" if x is None else x + 1, "|", " | ".join(v), flush=True)
for a, z_ in ((.05, .15), (.15, .25), (.25, .35), (.35, .5)): m = iso & (zl >= a) & (zl < z_); print(f"  kept, z {a}-{z_}: truly alone {sh(full == 0, m)}, company seen {sh(seen > 0, m)}  ({m.sum()})")
# --- pull of everything that is not the lens's own halo: halos as NFW-smeared mass (one random shift per halo), physical Mpc and Msun/pc^2
M = HH[:, 3] / h; r2 = (3 * M / (4 * np.pi * 200 * 1.36e11 * .307 * (1 + zs0) ** 3 / .307 * .307)) ** (1 / 3); cc = 7.; tt = np.geomspace(1e-3, 1, 300); mu = np.log(1 + cc * tt) - cc * tt / (1 + cc * tt); rr = np.interp(rng.random(len(M)), mu / mu[-1], tt) * r2 * (1 + zs0); vv = rng.normal(size=(len(M), 3)); vv *= (rr / np.linalg.norm(vv, axis=1))[:, None]
Q = per(HH[:, T] / h + vv[:, :2]); q3 = np.mod(HH[:, ax] / h, BX); s, own = cKDTree(per(HH[:, :3] / h), boxsize=BX).query(per(G[i, :3] / h)); own = np.where(cen & (s < .01), own, -1); print("centrals whose own halo was found", np.mean(own[cen] >= 0))
E = np.geomspace(.03, 3, 61); gE = np.r_[0, E * (1 + zs0)]; ns = 10; sl = (np.mod(G[i, ax] / h, BX) / BX * ns).astype(int) % ns; hs = (q3 / BX * ns).astype(int) % ns
grp = {(x, y): (b == x) & iso & ((seen > 0) if y == "comp" else (seen == 0) if y == "none" else True) for x in range(4) for y in ("comp", "none", "all")}; Mc = {g_: np.zeros(61) for g_ in grp}; Mt = {g_: [] for g_ in grp}
for x in range(ns):
    t = cKDTree(Q[(m := np.isin(hs, [(x - 1) % ns, x, (x + 1) % ns]))], boxsize=BX)
    for g_, y in grp.items():
        if g_[1] == "all": continue
        l = np.where(y & (sl == x))[0]
        if len(l): Mc[g_] += cKDTree(P[i[l]], boxsize=BX).count_neighbors(t, gE[1:], weights=(np.ones(len(l)), M[m]))
for g_, y in grp.items():
    if g_[1] == "all": continue
    l = np.where(y & (own >= 0))[0]; d = abs(Q[own[l]] - P[i[l]]); d = np.hypot(*np.minimum(d, BX - d).T); Mc[g_] -= np.array([(M[own[l]] * (d < r_)).sum() for r_ in gE[1:]]); Mc[g_] /= max(y.sum(), 1)
def esd(m): f = m / (np.pi * E ** 2) / 1e12; e2 = E[::4]; return np.array([np.average(f[4 * k:4 * k + 5], weights=E[4 * k:4 * k + 5] ** 2 * np.array([.5, 1, 1, 1, .5])) - (m[4 * k + 4] - m[4 * k]) / (np.pi * (e2[k + 1] ** 2 - e2[k] ** 2)) / 1e12 for k in range(15)])
S = {g_: esd(v) for g_, v in Mc.items() if g_[1] != "all"}; print("pull of the surroundings, Msun/pc^2, rings", " ".join(f"{x:.2f}" for x in RC))
for x in range(4): print(x + 1, "company seen", " ".join(f"{v:6.2f}" for v in S[x, "comp"])); print("  none seen   ", " ".join(f"{v:6.2f}" for v in S[x, "none"]))
np.savez(os.path.join(C, f"mock_{ax}.npz"), comp=np.array([S[x, "comp"] for x in range(4)]), none=np.array([S[x, "none"] for x in range(4)]), seen=np.array([(seen > 0)[iso & (b == x)].mean() for x in range(4)]), n=np.array([(iso & (b == x)).sum() for x in range(4)]))
