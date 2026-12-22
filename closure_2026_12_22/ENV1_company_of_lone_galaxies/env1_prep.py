#!/usr/bin/env python3
"""ENV1 preparation: the sky catalogue on one star-mass scale, the footprint, random places, patches, the share of measured redshifts, the simulation's star masses on DESI's scale, and how deep each floor is complete.
No galaxy is counted round a lens here. nice -n 10 python3 -B env1_prep.py -> cache/prep.npz, env1_prep.out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
from scipy.ndimage import binary_dilation
from scipy.cluster.vq import kmeans2
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); CA = os.path.join(HERE, "cache" if os.environ.get("ENV1_FIRST") else "cache_A1"); C = 299792.458
SHADOW = os.path.join(REPO, "_external_data", "mss1", "shadow", "repo", "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits")   # MSS1's repaired copy: only LOGMSTAR of flag -1 differs
UM = os.path.join(REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT31R_blind_review", "cache", "um_gal.npz")
HB, AB = .678, .842842; ZB = 1 / AB - 1; LB = 250 / HB                                                                                 # box: comoving Mpc
_z = np.linspace(0, 1.2, 12001); _E = np.sqrt(.3 * (1 + _z) ** 3 + .7); _c = np.r_[0, np.cumsum(.5 * (1 / _E[1:] + 1 / _E[:-1]) * np.diff(_z))] * C / 70
chi = lambda z: np.interp(z, _z, _c); zof = lambda x: np.interp(x, _c, _z); Hz = lambda z: 70 * np.sqrt(.3 * (1 + z) ** 3 + .7)
unit = lambda ra, de: np.c_[np.cos(np.radians(de)) * np.cos(np.radians(ra)), np.cos(np.radians(de)) * np.sin(np.radians(ra)), np.sin(np.radians(de))]
FLOORS = {"10.0": (10.0, .05, .14), "10.4": (10.4, .05, .20), "9.6": (9.6, .05, .09)}                                                                             # floor, least and largest lens redshift (set from the completeness table below)
MB = np.arange(8.6, 12.41, .1); ZG = np.arange(.03, .3601, .015); TE = np.array([0, 30, 45, 60, 90, 120, 180, 240, 360, 600, 1200.])
PX = .05
def inmask(m, ra, de): return m[np.clip(((de + 90) / PX).astype(int), 0, m.shape[0] - 1), np.clip((np.mod(ra, 360) / PX).astype(int), 0, m.shape[1] - 1)]
def randoms(m, n, rng):
    o = []; k = 0
    while k < n:
        ra = rng.uniform(0, 360, 4 * n); de = np.degrees(np.arcsin(rng.uniform(np.sin(np.radians(-20)), 1, 4 * n))); q = inmask(m, ra, de); o.append(np.c_[ra[q], de[q]]); k += q.sum()
    return np.concatenate(o)[:n]
def remap(x, sc): p, t = sc; return np.where(x < p[0], t[0] + (x - p[0]), np.where(x > p[-1], t[-1] + (x - p[-1]), np.interp(x, p, t)))
def share(u, ms, rng, n=60000):
    """share of targets with a redshift against separation from a target that has one"""
    s = np.radians(1 / 3600); T = cKDTree(u); g = rng.choice(np.flatnonzero(ms), n, False); N = np.zeros((2, len(TE) - 1))
    for a in range(0, n, 3000):
        l = T.query_ball_point(u[g[a:a + 3000]], TE[-1] * s); k = np.repeat(g[a:a + 3000], [len(x) for x in l]); j = np.concatenate([np.asarray(x, int) for x in l]); q = j != k; j, k = j[q], k[q]
        t = np.searchsorted(TE, np.sqrt(((u[j] - u[k]) ** 2).sum(1)) / s, "right") - 1; q = t < len(TE) - 1; N[0] += np.bincount(t[q], minlength=len(TE) - 1); N[1] += np.bincount(t[q], ms[j[q]], len(TE) - 1)
    return N[1] / N[0]
AN = np.array([20, 40, 65, 100, 160, 300.])                                                                                             # arcsec
def around(u, at=None): T = cKDTree(u); n = np.array([T.query_ball_point(u if at is None else at, a / 206264.8, return_length=True) for a in AN]).T - (at is None); return np.c_[n[:, 0], np.diff(n, axis=1)].astype(float)
def feat(n): return np.c_[np.ones(len(n)), n, np.sqrt(n)]
RB = 17.45
def pmeas(n, b, r=None): return 1 / (1 + np.exp(-np.einsum("ij,j->i", feat(n), b))) if r is None else np.where(r < RB, pmeas(n, b[1]), pmeas(n, b[0]))      # b[0] faint, b[1] bright (ADDENDUM_A1)
#                                                         # chance of a measured redshift from the numbers of targets in six rings around
def pfit(n, ms):
    F = feat(n); b = np.zeros(F.shape[1])
    for _ in range(15): p = pmeas(n, b); W = p * (1 - p); b += np.linalg.solve(np.einsum("ij,i,ik->jk", F, W, F), np.einsum("ij,i->j", F, ms - p))
    return b
def crowd(u): return np.clip(cKDTree(u).query_ball_point(u, np.radians(100 / 3600), return_length=True) - 1, 0, 14)
if __name__ == "__main__":
    assert not os.environ.get('ENV1_FIRST'); os.makedirs(CA, exist_ok=True); t0 = time.time(); out = []; P = lambda s: (print(s, flush=True), out.append(str(s))); rng = np.random.default_rng(20261222)
    D = fits.open(SHADOW, memmap=True)[1].data; ra, de, z, lm, r = (np.array(D[k], float) for k in ("RA", "DEC", "Z", "LOGMSTAR", "APP_MAG_R")); fl = np.array(D["Z_ASSIGNED_FLAG"]).astype(int); red = np.array(D["QUIESCENT"]).astype(bool); ms = (fl == 0) | (fl == -1); u = unit(ra, de); MEAS = ms.mean()
    P(f"ENV1 preparation. targets {len(z):,}, with a measured redshift {ms.sum():,} (share {MEAS:.3f}), of them SDSS {(fl == -1).sum():,}")
    nd, nr = int(180 / PX), int(360 / PX); dd, rr = np.meshgrid(-90 + PX * (np.arange(nd) + .5), PX * (np.arange(nr) + .5), indexing="ij"); near = np.zeros((nd, nr), bool); near[((de + 90) / PX).astype(int), (ra / PX).astype(int)] = True
    near = binary_dilation(near, np.ones((5, 11)), iterations=2); q = np.flatnonzero(near.ravel()); T = cKDTree(u); w = np.cos(np.radians(dd)).ravel(); area = lambda m: float((w * m).sum()) * PX * PX; nn = {}
    for am in (3, 6, 10): n = np.zeros(nd * nr); n[q] = T.query_ball_point(unit(rr.ravel()[q], dd.ravel()[q]), np.radians(am / 60), return_length=True); nn[am] = n
    P("area where the targets lie (square degrees), by rule: " + "; ".join(f"{t} ({area(m):.0f}, holds {m[((de + 90) / PX).astype(int) * nr + (ra / PX).astype(int)].mean():.3f} of the targets)" for t, m in (("25 within 10 arcmin", nn[10] >= 25), ("37 within 10", nn[10] >= 37), ("13 within 6", nn[6] >= 13), ("25 within 10 and 1 within 3", (nn[10] >= 25) & (nn[3] >= 1)), ("13 within 6 and 1 within 3", (nn[6] >= 13) & (nn[3] >= 1)))))
    vm, k = np.array(D["VMAX"], float), (z > .4) & (z < .41); P(f"the catalogue's own VMAX asks for about {np.percentile(vm[k] / (4 * np.pi / 3 * (chi(z[k]) * .7) ** 3), 1) * 41252.96:.0f}; WFI2 used 3833")
    m = (nn[6] >= 13) & (nn[3] >= 1); P(f"taken: 13 within 6 arcmin (half of the mean inside) and 1 within 3: {area(m):.0f} square degrees, {len(z) * m[((de + 90) / PX).astype(int) * nr + (ra / PX).astype(int)].mean() / area(m):.0f} targets each")
    m = m.reshape(nd, nr); AR = area(m.ravel()); IN = inmask(m, ra, de); ms0 = ms; ms = ms & IN; P(f'targets counted below: only the {IN.sum():,} inside'); R = randoms(m, 600000, rng); uR = unit(R[:, 0], R[:, 1]); cen, _ = kmeans2(uR[:40000], 80, iter=40, minit="++", seed=5); cen /= np.linalg.norm(cen, axis=1)[:, None]; pR = cKDTree(cen).query(uR)[1]; k = np.bincount(pR, minlength=80); P(f"80 patches, share of random places in each {k.min() / len(R):.4f} to {k.max() / len(R):.4f}")
    cr = crowd(u); cc = np.bincount(cr, ms0, 15) / np.bincount(cr, minlength=15); ct = share(u, ms0, rng); P("share with a redshift against separation, arcsec: " + "  ".join(f"{a:.0f}-{b:.0f}: {x:.3f}" for a, b, x in zip(TE[:-1], TE[1:], ct))); P("share against number of targets within 100 arcsec (0, 1, ..): " + " ".join(f"{x:.2f}" for x in cc))
    na = around(u); pb = np.array([pfit(na[k], ms0[k]) for k in (r >= RB, r < RB)]); pt = pmeas(na, pb, r); fake = rng.random(len(pt)) < pt; P("chance of a redshift from the numbers of targets within 20, 40, 65, 100, 160, 300 arcsec (a fit). Shares it gives against separation: " + " ".join(f"{x:.3f}" for x in share(u, fake, rng)) + "; against number within 100 arcsec: " + " ".join(f"{x:.2f}" for x in np.bincount(cr, fake, 15) / np.bincount(cr, minlength=15)))
    P("the same by brightness and number within 100 arcsec (0, 1, 2, 3-4, 5-7, 8 and more), real / fit: " + "; ".join(f"r {a}-{b}: " + " ".join(f"{ms0[q].mean():.2f}/{pt[q].mean():.2f}" for q in ((r >= a) & (r < b) & (cr >= x) & (cr < y) for x, y in ((0, 1), (1, 2), (2, 3), (3, 5), (5, 8), (8, 99)))) for a, b in ((12, 16.5), (16.5, 17.45), (17.45, 18.5), (18.5, 19.6))))
    bg = around(u, unit(*randoms(m, 200000, rng).T))
    fq = np.bincount(np.clip(fl[~ms0], 0, 8), minlength=9) / (~ms0).sum(); P(f"targets without redshift: share with the redshift of a far galaxy {fq[0]:.2f}, of the nth nearest measured one (n 1 to 8) " + " ".join(f"{x:.2f}" for x in fq[1:]))
    V = lambda a, b: AR / 41252.96 * 4 * np.pi / 3 * (chi(b) ** 3 - chi(a) ** 3)
    P("\nHow deep is each floor complete? red galaxies per 1000 Mpc^3 (measured / share) in a slice 0.1 dex above the floor, against redshift; and the r that 99 per cent of them are brighter than (the catalogue ends at 19.5)"); zz = np.arange(.04, .261, .02); P("   z          " + " ".join(f"{a:.2f}-{a + .02:.2f}" for a in zz[:-1]))
    for f in (9.6, 9.8, 10.0, 10.1, 10.2, 10.3, 10.4, 10.5):
        x = [(ms & red & (lm >= f) & (lm < f + .1) & (z >= a) & (z < a + .02)) for a in zz[:-1]]; P(f"   {f:.1f}  n     " + " ".join(f"{1e3 * q.sum() / MEAS / V(a, a + .02):9.3f}" for q, a in zip(x, zz))); P(f"        r 99% " + " ".join(f"{np.percentile(r[q], 99) if q.sum() > 9 else np.nan:9.2f}" for q in x))
    G = np.load(UM)["G"].astype(float); am = np.sort(G[:, 6])[::-1]; SC, S = {}, {}
    for f, (lo, z0, z1) in FLOORS.items():                                                                                                # WFI2's way: number above x per volume, mean of all targets and of measured ones over their share
        q = IN & (z > z0) & (z < z1); t = np.arange(lo - .1, 11.76, .05); nn = np.array([np.sqrt((q & (lm > x)).sum() * (q & ms & (lm > x)).sum() / MEAS) for x in t]) / V(z0, z1) * LB ** 3; SC[f] = np.array([np.interp(nn, np.arange(1, len(am) + 1), am), t]); P(f"\nfloor {f}, lenses z {z0} to {z1}: simulated star mass that stands for DESI's " + "  ".join(f"{x:.2f}: {y:.2f}" for x, y in list(zip(SC[f][1], SC[f][0]))[::4]))
        l = remap(G[:, 6], SC[f]); nb = np.histogram(l, MB)[0] / LB ** 3; F = np.zeros((len(MB) - 1, len(ZG) - 1))
        for j in range(len(ZG) - 1): k = ms & (z >= ZG[j]) & (z < ZG[j + 1]); F[:, j] = np.histogram(lm[k], MB)[0] / MEAS / V(ZG[j], ZG[j + 1])
        F = np.clip(F / np.maximum(nb, 1e-12)[:, None], 0, 1); F[MB[:-1] >= lo + .29] = np.where(ZG[:-1] < z1, 1, F[MB[:-1] >= lo + .29]); i0 = MB[:-1] > lo - .01; F[np.ix_(i0, ZG[1:] < z1 + .016)] = 1.; S["F" + f] = F; S["SC" + f] = SC[f]
        P("   share of galaxies in the catalogue by star mass, at z " + " ".join(f"{(a + b) / 2:.2f}" for a, b in zip(ZG[:-1:2], ZG[1::2])));
        for i in range(4, 20, 2): P(f"     {MB[i]:.1f}: " + " ".join(f"{x:.2f}" for x in F[i, ::2]))
        mh = np.log10(G[:, 7] / HB); wb = np.r_[np.arange(9.6, 11.81, .1), 13.]; ib = np.searchsorted(wb, l, "right") - 1; wt = np.array([np.mean(10 ** mh[ib == i]) for i in range(len(wb) - 1)]); S["W" + f] = np.array([wb[:-1], wt]); P("   mean halo mass (own halo, 1e12 suns) by star mass: " + "  ".join(f"{a:.1f}: {x / 1e12:.2f}" for a, x in zip(wb[::2], wt[::2])))
    np.savez(os.path.join(CA, "prep.npz"), ra=ra, de=de, z=z, lm=lm, fl=fl, ms=ms0, IN=IN, red=red, mask=m, R=R, cen=cen, cc=cc, ct=ct, pb=pb, pt=pt, r=r, bg=bg, fq=fq, MEAS=MEAS, AR=AR, north=(de > 32.375), ngc=(ra > 80) & (ra < 300), **S); P(f"\n[{time.time() - t0:.0f} s]"); open(os.path.join(HERE, "env1_prep_A1.out"), "w").write("\n".join(out) + "\n")
