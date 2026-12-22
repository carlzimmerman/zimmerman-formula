#!/usr/bin/env python3
"""CLD03: the XXL clusters' own shear, used linearly. Umetsu et al. (2020) list for each cluster the linear signal-to-noise: the mean excess density over 8 log bins in
0.3 to 3 Mpc/h (comoving), weighted by the shape noise, over the noise of that mean. The expected value for an NFW halo of given mass is computed here, so that a sample's
mass level can be fitted without priors on single clusters.
    python3 -I -B cld03_shear.py -> shear.json (expected signal-to-noise on a mass grid for the 136 clusters, the noise scale, known answer KA4, the mock of posterior means)
kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cld03_lib import *
from colossus.cosmology import cosmology; from colossus.halo import profile_nfw, concentration, mass_defs
C = cosmology.setCosmology("cld03", dict(flat=True, H0=70., Om0=.3, Ob0=.048, sigma8=.81, ns=.96)); H = .7; OUT = {}
NB = 8; ed = np.logspace(math.log10(.3), math.log10(3.), NB + 1); RC = np.sqrt(ed[1:] * ed[:-1]) / H; DLN = math.log(10) / NB                  # comoving Mpc
def ds(M, z, c=None, mdef="500c"):
    """excess surface density [M_sun / pc^2, physical] at the 8 radii"""
    Mh = M * H; c = concentration.concentration(Mh, mdef, z, model="diemer19") if c is None else c; return profile_nfw.NFWProfile(M=Mh, c=c, z=z, mdef=mdef).deltaSigma(RC / (1 + z) * 1e3 * H) * H * 1e-6
# ---------------- noise per cluster from the survey's geometry: 22.1 galaxies per square arcmin, n(z) ~ z^2 exp(-(z / z0)^1.5) with median 0.8, shear noise 0.28 per component, sources beyond z + 0.2
zs = np.linspace(.01, 6, 1200); pz = zs ** 2 * np.exp(-(zs / (.8 / 1.4124)) ** 1.5); pz /= pz.sum(); DM = lambda z: C.comovingDistance(0., z) / H; dm = np.array([DM(z) for z in zs])
def kz(z):
    dl = DM(z); b = zs > z + .2; inv = 4 * math.pi * 4.30091e-9 / 299792.458 ** 2 * (dl / (1 + z)) * (1 - dl / dm[b]); inv = inv * 1e12                  # Mpc^2 / M_sun -> pc^2 / M_sun
    A = 2 * math.pi * DLN / dl ** 2 * (10800 / math.pi) ** 2; return .28 / math.sqrt(22.1 * A * (pz[b] * inv ** 2).sum())                                  # sigma_j = k / R_j (comoving Mpc)
U = load_umetsu(); n = len(U["z"]); k = np.array([kz(z) for z in U["z"]]); W = RC ** 2; q = math.sqrt(W.sum())
sn_of = lambda d, kk: (W * d).sum(-1) / (kk * q)
# ---------------- noise scale from the clusters with signal-to-noise >= 3 and their own fitted masses
hi = np.flatnonzero(U["SN"] >= 3); r = np.array([sn_of(ds(U["M200"][i], U["z"][i], max(U["c200"][i], 1.), "200c"), k[i]) / U["SN"][i] for i in hi]); k0 = float(np.median(r)); ek = float(np.std(np.log(r)) / math.sqrt(len(r)) * 1.2533 * k0)
tr = np.polyfit(np.log10(1 + U["z"][hi]), np.log10(r), 1)[0]; print(f"noise scale: {k0:.3f} +- {ek:.3f} of the survey numbers, from {len(hi)} clusters (scatter {np.std(np.log10(r)):.3f} dex, slope with lg(1+z) {tr:+.2f})")
LM = np.arange(12.4, 15.81, .1); S = np.array([[sn_of(ds(10 ** x, U["z"][i]), k[i]) for x in LM] for i in range(n)])                                # at the survey noise; divide by k0
# ---------------- KA4: the paper's stack of all 136
w = 1 / (k * k0) ** 2; dbar = U["SN"] * k * k0 / q; st = (w * dbar).sum() / w.sum(); sst = 1 / math.sqrt((w * q ** 2).sum()); print(f"stack of 136: signal-to-noise {st / sst:.1f} (paper 15.6)")
def stack_model(M200): return (w * np.array([(W * ds(M200, z, None, "200c")).sum() / q ** 2 for z in U["z"]])).sum() / w.sum()
g = np.linspace(13.6, 14.6, 11); m = np.log10([stack_model(10 ** x) for x in g]); inv = lambda y: float(np.interp(math.log10(y), m, g)); M2 = 10 ** inv(st) * H / 1e13; e2 = (10 ** inv(st + sst) - 10 ** inv(st - sst)) / 2 * H / 1e13
wl = 1 / (U["eM200"] / U["M200"]) ** 2; print(f"M200 of the stack: {M2:.1f} +- {e2:.1f} e13 Msun/h, noise scale adds {abs(10 ** inv(st * 1.01) - 10 ** inv(st)) * H / 1e13 * 100 * ek / k0:.1f} (paper 8.7 +- 0.8)")
OUT.update(k0=k0, ek=ek, n_cal=len(hi), stack_SN=float(st / sst), M200_stack=float(M2), e_M200_stack=float(e2), ids=U["id"].tolist(), LM=LM.tolist(), S=S.tolist(), k=k.tolist())
OUT["KA4"] = bool(abs(M2 - 8.7) <= .8 and abs(k0 - 1) <= .25); print("KA4 as planned:", "PASS" if OUT["KA4"] else "FAIL (the plan's rule: M500,MT becomes the primary XXL mass)")
# ---------------- repair (DEPARTURES.md 1): the calibrators were chosen by their signal-to-noise, which biases them; use the published stack of all 136 instead, and test it on the two class stacks
def level(sel, kk, M):
    w = 1 / kk[sel] ** 2; o = (w * U["SN"][sel] * kk[sel] / q).sum() / w.sum(); return o, (w * np.array([(W * ds(M / H, z, None, "200c")).sum() / q ** 2 for z in U["z"][sel]])).sum() / w.sum(), 1 / math.sqrt((w * q ** 2).sum())
al = np.ones(n, bool); o, m1, _ = level(al, k, 8.7e13); ks = m1 / o; _, mp, _ = level(al, k, 9.5e13); eks = mp / m1 - 1; OUT.update(ks=float(ks), eks_rel=float(eks)); print(f"noise scale from the published stack: {ks:.3f} of the survey numbers, relative error {eks:.3f} (its 9 per cent in mass)")
for nm, cl, pub, ep in (("C1", 1, 9.7, 1.), ("C2", 2, 6.4, 1.1)):
    sel = U["Cl"] == cl; o, _, so = level(sel, k * ks, 8.7e13); G = 10 ** np.arange(13.4, 14.61, .1); v = np.log10([level(sel, k * ks, x)[1] for x in G]); mi = lambda y: 10 ** float(np.interp(math.log10(max(y, 1e-3)), v, np.log10(G))) / 1e13; OUT["stack_" + nm] = [mi(o), (mi(o + so) - mi(o - so)) / 2, pub, ep]
    print(f"stack of {sel.sum()} class {cl}: M200 {mi(o):.1f} +- {(mi(o + so) - mi(o - so)) / 2:.1f} (paper {pub} +- {ep})")
OUT["KA4b"] = bool(all(abs(OUT["stack_" + c][0] - OUT["stack_" + c][2]) <= OUT["stack_" + c][3] for c in ("C1", "C2"))); print("KA4b (class stacks within one published error):", "PASS" if OUT["KA4b"] else "FAIL"); json.dump(OUT, open(os.path.join(HERE, "shear.json"), "w"))
