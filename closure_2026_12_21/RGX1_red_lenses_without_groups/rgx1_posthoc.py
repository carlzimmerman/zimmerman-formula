#!/usr/bin/env python3
"""RGX1 post hoc (written AFTER rgx1.out was read; sets no word). The red lensing climbs with crowding: is that real? Redshift errors, star-mass errors, redshift mix, companions' stars. python3 -B rgx1_posthoc.py -> rgx1_posthoc.out. Adopts nothing. kappa = 1/2 FITTED."""
import os, sys; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); s = open(os.path.join(HERE, "rgx1_grade.py")).read(); ns = {"__file__": os.path.join(HERE, "rgx1_grade.py")}; sys.argv = ["x"]; exec(compile(s[:s.index("if CONLY:")], "g", "exec"), ns); globals().update({k: v for k, v in ns.items() if not k.startswith("__")})
import numpy as np; from astropy.io import fits; from scipy.spatial import cKDTree
pm = lambda a: f"{a[0]:.2f} +- {je(a[1:]):.2f}"; LN_ = L; W_ = os.path.join(REPO, "_external_data", "rgx1"); Q = np.load(os.path.join(W_, "lens.npz")); HM = (mid >= 10.9) & (mid < 11.3); red = ur > 2.2
def uv(ra, de): r, d = np.radians(ra), np.radians(de); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
u = uv(Q["ra"], Q["dec"]); zs = F["zs"]; sp = np.isfinite(zs)
# crowding rank inside redshift slices of 0.05, so that every quarter has the same redshift mix; edges from the red lenses
rk = np.full(len(mid), np.nan)
for a in np.arange(.1, .5, .05):
    k = HM & (z >= a) & (z < a + .05); r = np.sort(lam[k & red]); rk[k] = np.searchsorted(r, lam[k]) / len(r)
qt = np.clip((rk * 4), 0, 3.999); qt = np.where(np.isfinite(rk), np.floor(qt), -1)
D = fits.open(os.path.join(REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; ok = (np.array(D["Z_ASSIGNED_FLAG"]) == 0) & (np.abs(np.array(D["DEC"])) < 40); dT = cKDTree(uv(np.array(D["RA"])[ok], np.array(D["DEC"])[ok])); dd, ii = dT.query(u, distance_upper_bound=np.radians(1 / 3600)); hv = np.isfinite(dd); lD = np.full(len(mid), np.nan); lD[hv] = np.array(D["LOGMSTAR"], "f8")[ok][ii[hv]]
P("1 redshift and star-mass quality by crowding quarter (quarters made inside redshift slices of 0.05)")
# raw match: any measured redshift within 1 arcsec, without the |dz| < 0.1 cut of M2
import glob, csv
X = np.concatenate([np.loadtxt(f, delimiter=",", skiprows=1, usecols=(1, 2, 3)) for f in sorted(glob.glob(os.path.join(REPO, "_external_data", "sls4_desi_dr1_kidsn_2026_11_20", "desi_dr1_zpix_*.csv")))]); dx, ix = cKDTree(uv(X[:, 0], X[:, 1])).query(u, distance_upper_bound=np.radians(1 / 3600)); hz = np.isfinite(dx); zr = np.full(len(mid), np.nan); zr[hz] = X[ix[hz], 2]; dz = (z - zr) / (1 + zr)
for c, nm in ((red, "red"), (~red, "blue")):
    for q in range(4): k = c & (qt == q); v = dz[k & hz]; m = (lD - mid)[k & hv]; m = m[np.isfinite(m)]; P(f"  {nm} quarter {q + 1}: n {k.sum():,}, z median {np.median(z[k]):.3f}, log M* {np.median(mid[k]):.3f}; photo-z minus measured {np.median(v):+.4f}, scatter {1.4826 * np.median(np.abs(v - np.median(v))):.4f}, wrong by more than 0.05: {np.mean(np.abs(v) > .05):.3f} (n {len(v)}); DESI minus our star mass {np.median(m):+.3f} +- {1.25 * m.std() / np.sqrt(max(len(m), 1)):.3f}")
def quarters(ft, extra, m=None, tag=""):
    p = Pair(ft, m=m, inside=extra); A = [p.sub(qt == q)[0] for q in range(4)]; R = np.array([a[0] for a in A]); B = np.array([a[1] for a in A]); t = np.arange(4) - 1.5; sr, sb = t @ R / 5, t @ B / 5
    P(f"  [{ft}] {tag}: red " + ", ".join(pm(x) for x in R) + "; blue " + ", ".join(pm(x) for x in B)); P(f"      climb per quarter: red {pm(sr)} ({sr[0] / je(sr[1:]):.1f} sigma), blue {pm(sb)} ({sb[0] / je(sb[1:]):.1f}), red minus blue {pm(sr - sb)} ({(sr - sb)[0] / je((sr - sb)[1:]):.1f}); gap in the two lonelier quarters {pm((R[0] + R[1] - B[0] - B[1]) / 2)}, in the two crowded {pm((R[2] + R[3] - B[2] - B[3]) / 2)}"); return p
ALL = np.ones(len(mid), bool); good = sp & (np.abs(zs - z) < .02 * (1 + z)); P("2 the climb, same redshift mix in every quarter")
for ft in FT:
    p = quarters(ft, ALL, tag="all lenses"); quarters(ft, good, tag=f"only lenses whose measured redshift agrees within 0.02 (n {int((good & HM).sum()):,})")
    for q in range(4): P(f"      N red, quarter {q + 1}: " + "{:.2f} [{:.2f}, {:.2f}]".format(*p.N(0, qt == q)) + ", blue " + "{:.2f} [{:.2f}, {:.2f}]".format(*p.N(1, qt == q)))
P("3 shuffled crowding (200 draws inside colour, mass and redshift cells): spread of the red climb"); rng = np.random.default_rng(7); p = Pair("canonical"); k = np.flatnonzero(HM & (qt >= 0)); cell = red[k] * 10 ** 6 + np.floor(mid[k] / .1).astype(int) * 1000 + np.floor(z[k] / .05).astype(int); o = np.argsort(cell, kind="stable"); sv = qt.copy(); cl = []; t = np.arange(4) - 1.5
for _ in range(200): qt[k[o]] = sv[k][np.lexsort((rng.random(len(k)), cell))]; cl.append(t @ np.array([p.sub(qt == q)[0][0][0] for q in range(4)]) / 5)
qt = sv; P(f"  mean {np.mean(cl):+.3f}, spread {np.std(cl):.3f}, largest {np.max(np.abs(cl)):.3f}")
# 4 stars in companions: light of the counted galaxies relative to the lens (same colour term), background taken off, times the lens's own mass-to-light ratio
b, go = np.load(os.path.join(W_, "mem_bright.npy")), np.load(os.path.join(W_, "mem_gold.npy")); M = np.c_[np.r_[b[0], go[0]], np.r_[b[1], go[1]], np.r_[b[2], go[2]], np.r_[b[3], go[3]]]; tol = np.r_[np.full(b.shape[1], .04), np.full(go.shape[1], .08)]; idm = np.r_[b[4].astype(int), np.full(go.shape[1], -1)]; um = uv(M[:, 0], M[:, 1]); TM = cKDTree(um)
def DC(z, n=4096): zz = np.linspace(0, 1.5, n); E = np.sqrt(.3 * (1 + zz) ** 3 + .7); return np.interp(z, zz, np.r_[0, np.cumsum(.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * 299792.458 / 70
app = np.load(os.path.join(REPO, "_external_data", "gap1", "gap1_sums_filled.npz"))["app"]; DA = DC(z) / (1 + z); P("4 stars of companions, in units of the lens's stars (r light of the counted galaxies, background from 1.5 to 3 Mpc, same mass-to-light ratio as the lens); inside 100 / 160 / 250 kpc"); rng = np.random.default_rng(3)
for c, nm in ((red, "red"), (~red, "blue")):
    for q in range(4):
        k = np.flatnonzero(c & (qt == q)); k = rng.permutation(k)[:4000]; v = np.zeros((len(k), 3)); lim = np.minimum(5 * np.log10(DC(z[k]) * (1 + z[k])) + 25 - 20.3 + 1.2 * z[k], 22.6)
        for i, l in enumerate(TM.query_ball_point(u[k], 2 * np.sin(3 / DA[k] / 2), workers=4)):
            j = k[i]; l = np.asarray(l, int); l = l[(M[l, 3] < lim[i]) & (np.abs(M[l, 2] - z[j]) < tol[l] * (1 + z[j])) & (idm[l] != Q["idx"][j])]; l = l[M[l, 3] > app[j] - .75]; d = 2 * np.arcsin(np.sqrt(((um[l] - u[j]) ** 2).sum(1)) / 2) * DA[j]; f = 10 ** (-.4 * (M[l, 3] - app[j])); bg = f[d > 1.5].sum() / (9 - 2.25); v[i] = [f[d < r].sum() - bg * r * r for r in (.1, .16, .25)]
        P(f"  {nm} quarter {q + 1}: {np.round(v.mean(0), 2)} +- {np.round(v.std(0) / np.sqrt(len(k)), 2)}")
P("5 the lonelier half, and what the crowded quarter could be supplied with"); n3 = lambda f: "{:.2f} [{:.2f}, {:.2f}]".format(*f)
for ft in FT:
    p = Pair(ft)
    for nm, keep in (("lonelier half", (qt >= 0) & (qt < 2)), ("lonelier three quarters", (qt >= 0) & (qt < 3)), ("most crowded quarter", qt == 3)): A, _ = p.sub(keep); P(f"  [{ft}] {nm}: red {pm(A[0])}, blue {pm(A[1])}, gap {pm(A[0] - A[1])}; N red {n3(p.N(0, keep))}, blue {n3(p.N(1, keep))}")
    M = 10 ** np.median(mid[red & (qt == 3)]); v = lambda x: (6.674e-11 * M * x * 1.989e30 * A0[ft]) ** .25 / 1e3; gas = .91 * 2; P(f"  [{ft}] crowded quarter: if ALL of HGR1's mean X-ray light of red galaxies (0.91 star masses of gas at the mean) came from it, light goes as gas squared, so its gas is at most {gas:.2f} star masses ({gas * 1.4:.2f} with HGR1's 40 per cent); with stars 1 and companions 0.89 the supply is at most {1.89 + gas:.2f} ({1.89 + gas * 1.4:.2f}); law speed on that {v(1.89 + gas):.0f} km/s, on the stars alone {v(1):.0f}")
P("6 heavy groups only: the contrast with the completeness of X-ray hosts, 0.80, instead of the smaller GAMA figure")
for ft in FT:
    for nm, f in (("all three markers", FL), ("crowding alone", lam >= line)): p = Pair(ft, fl=f); l, e = p.L(.8); P(f"  [{ft}] {nm}: contrast {l:+.2f} +- {e:.2f} ({l / e:+.1f} sigma), share of the gap {p.share(.8)[0]:+.2f} +- {p.share(.8)[1]:.2f}")
open(os.path.join(HERE, "rgx1_posthoc.out"), "w").write("\n".join(L) + "\nPost hoc: sets no word. kappa = 1/2 FITTED.\n")
