"""SYN14 step 1: the neighbours. python3 -B syn14_sources.py -> _external_data/syn14_warps/sources.npz and syn14_sources.out. Reads no measured warp.
Union of SGA-2020 (magnitudes, redshifts), SDSS redshifts, 2MRS and the discs themselves, z < 0.07; star masses scaled to the discs' own catalogue; groups by friends of friends. Information only; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, csv, glob, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, *[".."] * 3)); ED = os.path.join(REPO, "_external_data"); X = os.path.join(ED, "syn14_warps")
O = open(os.path.join(HERE, "syn14_sources.out"), "w")
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
C, H0 = 299792.458, 70.0                                       # the discs' own distances use cz/70 or close to it (checked below)
u = lambda a, d: np.stack([np.cos(np.radians(d)) * np.cos(np.radians(a)), np.cos(np.radians(d)) * np.sin(np.radians(a)), np.sin(np.radians(d))], -1)
arc = lambda s: 2 * math.sin(math.radians(s / 3600) / 2)
def fl(s):
    try: return float(s)
    except (TypeError, ValueError): return float("nan")
# the discs
N = np.load(X + "/measurement/measurement/new_w1.npz"); H = np.load(X + "/catalogue/catalogue/warp_halos.npy"); c = fits.open(X + "/catalogue/catalogue/warp_match.fits")[1].data[N["warp_match_row"]]
ART = [6, 1222, 1875, 3036, 4163, 4208, 4318]; fid = N["ok_r"] & (N["npix_med_r"] >= 3) & N["size_ok"]; fid[ART] = False; I = np.flatnonzero(fid)
dra, dde, dz, dD = np.asarray(c["RA"], float)[I], np.asarray(c["DEC"], float)[I], np.asarray(c["Z"], float)[I], H[I, 2]; hub = np.median(C * np.asarray(c["ZDIST"], float)[I] / dD); P(f"discs {len(I)}; c ZDIST / their distance: median {hub:.2f} km/s/Mpc (16 to 84: {np.percentile(C*np.asarray(c['ZDIST'],float)[I]/dD,[16,84]).round(1)})")
dM = np.log10(np.maximum(np.asarray(c["ELPETRO_MASS"], float)[I], 1e5) / 0.49)              # h = 1 in the catalogue; h = 0.7 here
dMs = np.log10(np.maximum(np.asarray(c["SERSIC_MASS"], float)[I], 1e5) / 0.49); P("lg M_star of the discs (elliptical Petrosian; h 0.7): " + str(np.percentile(dM, [1, 16, 50, 84, 99]).round(2)) + "; Sersic minus it: " + str(np.percentile(dMs - dM, [16, 50, 84]).round(2)))
# SGA
S = np.array([(fl(r["ra"]), fl(r["dec"]), fl(r["z_leda"]), 22.5 - 2.5 * math.log10(max(fl(r["flux_r"]), 1e-6)), 22.5 - 2.5 * math.log10(max(fl(r["flux_g"]), 1e-6)), fl(r["r_mag_sb26"]), fl(r["g_mag_sb26"]), fl(r["ebv"]), fl(r["d26"])) for r in csv.DictReader(open(ED + "/dtf1_desi_tf/sga.csv"))])
rm = np.where(S[:, 5] > 5, S[:, 5], S[:, 3]) - 2.165 * S[:, 7]; gm = np.where(S[:, 6] > 5, S[:, 6], S[:, 4]) - 3.214 * S[:, 7]; gr = np.clip(gm - rm, 0.1, 1.0); sz = S[:, 2].copy()
# SDSS, 2MRS, DESI redshifts
D = np.concatenate([np.loadtxt(f, delimiter=",", skiprows=2, usecols=(1, 2, 3), ndmin=2) for f in sorted(glob.glob(ED + "/lam1_sdss_specobj_2026_11_03/dyn_ra*.csv")) if sum(1 for _ in open(f)) > 2]); D = D[(D[:, 2] > 0.002) & (D[:, 2] < 0.075)]
g = fits.open(ED + "/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits", memmap=True)[1].data; gz = np.asarray(g["Z"]); k = (gz < 0.075) & (np.asarray(g["Z_ASSIGNED_FLAG"]) == 0); E = np.stack([np.asarray(g[n])[k] for n in ("RA", "DEC", "Z", "LOGMSTAR", "APP_MAG_R", "G_R", "M_HALO", "P_SAT")], -1)
T2 = np.array([(fl(r["RAJ2000"]), fl(r["DEJ2000"]), fl(r["cz"]) / C, fl(r["Ktmag"])) for r in csv.DictReader(open(os.path.join(REPO, "real_research/data/2mrs_catalog.csv")))]); T2 = T2[(T2[:, 2] > 0.002) & (T2[:, 2] < 0.075)]
ts = cKDTree(u(S[:, 0], S[:, 1]))
fill = {}
for nm, A, sep in (("SDSS", D, 10), ("DESI", E, 10), ("2MRS", T2, 20)):
    d, i = cKDTree(u(A[:, 0], A[:, 1])).query(u(S[:, 0], S[:, 1])); m = (d < arc(sep)) & ~(sz > 0); sz[m] = A[i[m], 2]; fill[nm] = int(m.sum())
P(f"SGA {len(S)}; redshift from its own table {np.mean(S[:,2]>0):.3f}, filled from other tables {fill}, with redshift now {np.mean(sz>0):.3f}")
ks = (sz > 0.002) & (sz < 0.07); cat = [np.stack([S[ks, 0], S[ks, 1], sz[ks], rm[ks], gr[ks], np.zeros(ks.sum())], -1)]
# redshifts without an SGA entry: SDSS and DESI; magnitude from DESI where there is one, else unknown
allz = np.concatenate([E[:, [0, 1, 2, 4, 5]], np.column_stack([D, np.full((len(D), 2), np.nan)])]); allz = allz[allz[:, 2] < 0.07]
d, i = ts.query(u(allz[:, 0], allz[:, 1])); far = d > np.maximum(arc(12), 2 * np.sin(np.radians(np.nan_to_num(S[i, 8]) / 60 / 2) / 2)); allz = allz[far]      # outside the 26th magnitude radius: pieces of large galaxies dropped
pr = cKDTree(u(allz[:, 0], allz[:, 1])).query_pairs(arc(8), output_type="ndarray"); drop = np.zeros(len(allz), bool); drop[pr[:, 1]] = True; allz = allz[~drop]
cat.append(np.column_stack([allz[:, :3], allz[:, 3], np.clip(np.where(np.isfinite(allz[:, 4]), allz[:, 4], 0.6), 0.1, 1.0), np.where(np.isfinite(allz[:, 3]), 1, 2)])); Q = np.concatenate(cat)
# the discs themselves: matched to the list or added
tq = cKDTree(u(Q[:, 0], Q[:, 1])); d, i = tq.query(u(dra, dde)); own = np.where((d < arc(20)) & (np.abs(Q[i, 2] - dz) < 0.003), i, -1); P(f"discs found in the list {np.mean(own>=0):.3f}, added {np.sum(own<0)}")
add = np.flatnonzero(own < 0); own[add] = len(Q) + np.arange(len(add)); Q = np.concatenate([Q, np.column_stack([dra[add], dde[add], dz[add], np.full(len(add), np.nan), np.full(len(add), 0.5), np.full(len(add), 3)])])
# star masses: lg M = a + b (g - r) - 0.4 (M_r - 4.65), a fitted to the discs' own masses, b from Bell et al. 2003 (1.097)
Dl = np.maximum(C * Q[:, 2] / H0, 1.0) * (1 + Q[:, 2] / 2); Mr = Q[:, 3] - 5 * np.log10(Dl) - 25; raw = 1.097 * Q[:, 4] - 0.4 * (Mr - 4.65); ok = np.isfinite(raw[own]) & (dM > 8.5); a = float(np.median((dM - raw[own])[ok])); rs = (dM - raw[own] - a)[ok]
P(f"mass scale: offset {a:+.3f} (Bell et al. 2003 with a Chabrier-like shift would be about -0.45), scatter {np.percentile(rs,[16,84]).round(2)} on {ok.sum()} discs"); lm = a + raw
td = cKDTree(u(E[:, 0], E[:, 1])); d, i = td.query(u(Q[:, 0], Q[:, 1])); m = (d < arc(5)) & np.isfinite(lm) & (np.abs(E[i, 2] - Q[:, 2]) < 0.001) & (E[i, 3] > 7); P(f"against DESI's own star masses: median {np.median(lm[m]-E[i[m],3]):+.2f} dex, 16 to 84 {np.percentile(lm[m]-E[i[m],3],[16,84]).round(2)} on {m.sum()} (its h convention not removed: +0.31 if it uses h = 1)")
un = ~np.isfinite(lm); rt = 17.2; typ = a + 1.097 * 0.6 - 0.4 * (rt - 5 * np.log10(Dl) - 25 - 4.65); kn = Q[:, 5] == 1; P(f"no magnitude: {un.sum()} of {len(Q)}; they get r = {rt} and g - r = 0.6 (galaxies with a DESI magnitude and no SGA entry have median r {np.nanmedian(Q[kn,3]):.2f}, SDSS limit 17.77)")
lm = np.where(un, typ, lm); lm[own] = dM; lm = np.clip(lm, 6.5, 12.0)
# friends of friends: link grows with the thinning of the list; line of sight in redshift space
z = Q[:, 2]; Dc = C * z / H0; ins = tq.query_ball_point(u(Q[:, 0], Q[:, 1]), 1e-9, return_length=True) if False else None
hh = np.histogram(Dc[(Q[:, 1] > 0) & (Q[:, 1] < 60) & (Q[:, 0] > 130) & (Q[:, 0] < 235)], np.arange(0, 301, 15)); om = np.radians(105) * (math.sin(math.radians(60))); vol = om / 3 * np.diff(hh[1] ** 3); nd = hh[0] / vol; mid = (hh[1][1:] + hh[1][:-1]) / 2
sep = lambda D: np.interp(D, mid, np.maximum(nd, 1e-5)) ** (-1 / 3); lp = np.clip(0.11 * sep(Dc), 0.15, 0.6); lv = np.clip(300 * lp / 0.3, 250, 600)
P("mean separation of listed galaxies in the main field at 50, 100, 150, 200, 250 Mpc: " + str(sep(np.array([50, 100, 150, 200, 250.])).round(1)) + "; link on the sky " + str(np.clip(0.11 * sep(np.array([50, 100, 150, 200, 250.])), .15, .6).round(2)) + " Mpc")
V = u(Q[:, 0], Q[:, 1]); tr = cKDTree(V); par = np.arange(len(Q))
def find(x):
    while par[x] != x: par[x] = par[par[x]]; x = par[x]
    return x
nb = tr.query_ball_point(V, lp / Dc)
for i, L in enumerate(nb):
    for j in L:
        if j > i and abs(z[i] - z[j]) * C < min(lv[i], lv[j]) and np.linalg.norm(V[i] - V[j]) * (Dc[i] + Dc[j]) / 2 < min(lp[i], lp[j]):
            a_, b_ = find(i), find(j)
            if a_ != b_: par[max(a_, b_)] = min(a_, b_)
gid = np.array([find(i) for i in range(len(Q))]); uq, gid, cnt = np.unique(gid, return_inverse=True, return_counts=True)
Mst = 10 ** lm; Mb = Mst * (1 + np.minimum(10 ** (6.63 - 0.69 * lm), 10)); gm_ = np.bincount(gid, Mb); gzc = np.bincount(gid, Mb * z) / gm_; cen = np.stack([np.bincount(gid, Mb * V[:, k]) for k in range(3)], -1); cen /= np.linalg.norm(cen, axis=1)[:, None]
sv = np.sqrt(np.bincount(gid, (C * (z - gzc[gid])) ** 2) / np.maximum(cnt - 1, 1)); rp = np.linalg.norm(V - cen[gid], axis=1) * C * gzc[gid] / H0; Rg = np.sqrt(np.bincount(gid, rp ** 2) / cnt)
b5 = cnt >= 5; P(f"list {len(Q)} galaxies, {len(uq)} groups; galaxies alone {np.mean(cnt[gid]==1):.2f}, in groups of 5 or more {np.mean(cnt[gid]>=5):.2f}; for those groups speed spread (16, 50, 84) {np.percentile(sv[b5],[16,50,84]).round(0)} km/s, size {np.percentile(Rg[b5],[16,50,84]).round(2)} Mpc; richest {np.sort(cnt)[-6:]}")
dg = gid[own]; P(f"discs: alone {np.mean(cnt[dg]==1):.2f}, pairs to 4 {np.mean((cnt[dg]>1)&(cnt[dg]<5)):.2f}, groups of 5 or more {np.mean(cnt[dg]>=5):.2f}, of 30 or more {np.mean(cnt[dg]>=30):.2f}; heaviest of its group {np.mean([Mb[o]>=Mb[gid==gd].max() for o,gd in zip(own[:600],dg[:600])]):.2f} (first 600)")
np.savez(X + "/sources.npz", ra=Q[:, 0], dec=Q[:, 1], z=z, lm=lm, Mb=Mb, known=~un, gid=gid, cnt=cnt, gz=gzc, gc=cen, gM=gm_, sv=sv, Rg=Rg, own=own, rows=I, dD=dD, src=Q[:, 5]); P("written")
