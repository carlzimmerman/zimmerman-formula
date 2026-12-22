"""Step 1: catalogues, one star-mass scale (A1), lone red hosts, pair list. Prints counts only, no companion speed."""
from b_common import *
from scipy.spatial import cKDTree
import time
t0 = time.time(); out = []
def P(s): print(s, flush=True); out.append(s)
c = read_desi(); w = read_wisc(); n = len(c["RA"])
P(f"DESI rows {n}, measured {c['meas'].sum()} ({c['meas'].mean():.3f}); flag 0 {(c['Z_ASSIGNED_FLAG']==0).sum()}, flag -1 {(c['Z_ASSIGNED_FLAG']==-1).sum()}")
u = unit(c["RA"], c["DEC"])
good = (w["Z"] > 0) & (w["Z"] < .5) & np.isfinite(w["RA"]) & (w["MSTELLAR_MEDIAN"] > 6)
gi = np.flatnonzero(good); uw = unit(w["RA"][gi], w["DEC"][gi])
# match every measured DESI-catalogue galaxy to the Wisconsin catalogue: 1.5 arcsec, 0.002 in z
T = cKDTree(uw); ms = np.flatnonzero(c["meas"] & (c["Z"] > .005) & (c["Z"] < .3))
dd, ii = T.query(u[ms], k=4, distance_upper_bound=chord(1.5))
wm = np.full(n, np.nan); wv = np.full(n, np.nan); wok = np.zeros(n, bool)
best = np.full(len(ms), -1)
for k in range(3, -1, -1):          # nearest one that also agrees in z and has WARNING 0; else nearest that agrees in z
    has = np.isfinite(dd[:, k]); j = np.where(has, gi[np.where(has, ii[:, k], 0)], 0)
    o = has & (np.abs(w["Z"][j] - c["Z"][ms]) < .002); best = np.where(o & ((w["WARNING"][j] == 0) | (best < 0)), j, best)
h = best >= 0; wm[ms[h]] = w["MSTELLAR_MEDIAN"][best[h]]; wv[ms[h]] = w["VDISP_MEDIAN"][best[h]]; wok[ms[h]] = w["WARNING"][best[h]] == 0
P(f"matched to the Wisconsin catalogue {h.sum()}, WARNING 0 {wok.sum()}")
f0 = c["Z_ASSIGNED_FLAG"] == 0; f1 = c["Z_ASSIGNED_FLAG"] == -1; red = c["QUIESCENT"] == 1; lm0 = c["LOGMSTAR"]
zr = (c["Z"] > .02) & (c["Z"] < .16)
for nm, col in (("red", red), ("blue", ~red)):
    k = f1 & col & zr & np.isfinite(wm) & wok; P(f"flag -1 {nm}: share with LOGMSTAR equal to Wisconsin's within 0.002: {np.mean(np.abs(lm0[k]-wm[k])<.002):.3f} of {k.sum()}")
# A1: d = DESI - Wisconsin, straight line in Wisconsin mass and z, per colour, flag 0, Wisconsin mass > 10, 4 sigma clip
lm = lm0.copy(); dfit = {}
for nm, col in (("red", red), ("blue", ~red)):
    k = np.flatnonzero(f0 & col & zr & np.isfinite(wm) & wok & (wm > 10) & (lm0 > 8)); y = lm0[k] - wm[k]; A = np.c_[np.ones(len(k)), wm[k] - 11, c["Z"][k] - .1]; g = np.ones(len(k), bool)
    for _ in range(20):
        B = np.linalg.lstsq(A[g], y[g], rcond=None)[0]; e = y - A @ B; s = e[g].std(); g2 = np.abs(e) < 4 * s
        if (g2 == g).all(): break
        g = g2
    dfit[nm] = B; m = f1 & col; lm[m] = lm0[m] + B[0] + B[1] * (lm0[m] - 11) + B[2] * (c["Z"][m] - .1)
    P(f"A1 {nm}: d = {B[0]:+.4f} {B[1]:+.4f} (Mw-11) {B[2]:+.4f} (z-0.1), scatter {s:.3f}, {g.sum()} galaxies of {len(k)}")
    P("   medians of DESI less Wisconsin in the six bins (flag 0): " + " ".join(f"{np.median(y[(lm0[k]>=a)&(lm0[k]<b)]):+.3f}" for a, b in zip(EDGES[:-1], EDGES[1:])))
z, ap = c["Z"], c["APP_MAG_R"]; da = dang(np.clip(z, 1e-4, None))
# candidate hosts: measured, z 0.02-0.16, star mass 10.0-12.1 (new scale), both colours
H = np.flatnonzero(c["meas"] & zr & (lm >= 10.0) & (lm < 12.1)); P(f"candidate hosts {len(H)} (red {red[H].sum()})")
S = np.flatnonzero(c["meas"] & (z > .003) & (z < .25)); TS = cKDTree(u[S]); U = np.flatnonzero(~c["meas"]); TU = cKDTree(u[U])
lone = np.zeros(len(H), bool); loneabs = lone.copy(); lone_m = lone.copy(); lone_m2 = lone.copy(); bright = lone.copy(); PI, PJ, PR, PD = [], [], [], []
for a in range(0, len(H), 5000):
    hh = H[a:a + 5000]; nb = TS.query_ball_point(u[hh], 1. / da[hh], workers=2); cnt = np.array([len(x) for x in nb]); i = np.repeat(np.arange(len(hh)), cnt); j = S[np.concatenate([np.asarray(x, int) for x in nb])]
    k = j != hh[i]; i, j = i[k], j[k]; dv = CKMS * (z[j] - z[hh[i]]) / (1 + z[hh[i]]); R = np.sqrt(((u[j] - u[hh[i]]) ** 2).sum(1)) * da[hh[i]] * 1e3
    k = np.abs(dv) < 8500; i, j, dv, R = i[k], j[k], dv[k], R[k]; w15 = np.abs(dv) < 1500
    def none(m): b = np.zeros(len(hh), bool); b[i[m]] = True; return ~b
    l1 = none(w15 & (ap[j] < ap[hh[i]] + 1)); l2 = none(w15 & (c["ABS_MAG_R"][j] < c["ABS_MAG_R"][hh[i]] + 1)); l3 = none(w15 & (lm[j] > lm[hh[i]] - .5)); l4 = none(w15 & (ap[j] < ap[hh[i]]))
    nu = TU.query_ball_point(u[hh], .3 / da[hh], workers=2); mu = np.array([ap[U[x]].min() if len(x) else 99. for x in nu])
    lone[a:a + 5000] = l1 & (mu >= ap[hh] + 1); loneabs[a:a + 5000] = l2 & (mu >= ap[hh] + 1); lone_m[a:a + 5000] = l3 & (mu >= ap[hh] + 1.25); lone_m2[a:a + 5000] = l3; bright[a:a + 5000] = l4 & (mu >= ap[hh])
    q = lone | loneabs | lone_m; q = q[a:a + 5000][i]
    PI.append(a + i[q]); PJ.append(j[q]); PR.append(R[q]); PD.append(dv[q])
PI, PJ, PR, PD = map(np.concatenate, (PI, PJ, PR, PD)); P(f"neighbours kept within 1 Mpc and 8500 km/s: {len(PI)}  [{time.time()-t0:.0f} s]")
P(f"lone: by apparent magnitude {lone.sum()} (red {(lone&red[H]).sum()}), by absolute magnitude {loneabs.sum()}, by star mass {lone_m.sum()} (red {(lone_m&red[H]).sum()})")
okv = wok[H] & (wv[H] > 0)
for nm, L in (("lone, magnitude", lone), ("lone, star mass", lone_m)):
    for t, x in (("all red", red[H] & L), ("with central speed", red[H] & L & okv)):
        P(f"{nm}, {t}: " + " ".join(str(((lm[H] >= a) & (lm[H] < b) & x).sum()) for a, b in zip(EDGES[:-1], EDGES[1:])))
P("share of flag -1 among red lone hosts with a central speed: " + " ".join(f"{f1[H][(lm[H]>=a)&(lm[H]<b)&red[H]&lone&okv].mean():.2f}" for a, b in zip(EDGES[:-1], EDGES[1:])))
np.savez(os.path.join(CACHE, "b1.npz"), H=H, ra=c["RA"][H], de=c["DEC"][H], z=z[H], lm=lm[H], lm0=lm0[H], wm=wm[H], wv=np.where(okv, wv[H], np.nan), red=red[H], f0=f0[H], ap=ap[H], ab=c["ABS_MAG_R"][H], gr=c["G_R"][H], lone=lone, loneabs=loneabs, lone_m=lone_m, bright=bright, PI=PI, PJ=PJ, PR=PR, PD=PD, plm=lm[PJ], pap=ap[PJ], pab=c["ABS_MAG_R"][PJ], pf0=f0[PJ], pred=red[PJ], dred=dfit["red"], dblue=dfit["blue"])
# MaNGA galaxies on the same scale
from astropy.io import fits
with fits.open(F_JAM) as h: J = h[1].data; mra, mde, mz = np.array(J["obj_ra"], float), np.array(J["obj_dec"], float), np.array(J["z"], float)
ok = np.isfinite(mra) & np.isfinite(mde); mra = np.where(ok, mra, 0); mde = np.where(ok, mde, 0); mi = np.flatnonzero(c["meas"] & (z > .003) & (z < .2)); d, i = cKDTree(u[mi]).query(unit(mra, mde), distance_upper_bound=chord(3.)); g = np.isfinite(d) & ok; idx = np.where(g, mi[np.where(g, i, 0)], -1); g &= np.abs(np.where(g, z[idx], 9) - mz) < .003
P(f"MaNGA rows {len(mra)}, matched to the DESI catalogue {g.sum()} ({len(np.unique(idx[g]))} galaxies), red {red[idx[g]].sum()}, flag 0 {f0[idx[g]].sum()}")
np.savez(os.path.join(CACHE, "b1_manga.npz"), ok=g, idx=idx, lm=np.where(g, lm[idx], np.nan), lm0=np.where(g, lm0[idx], np.nan), wm=np.where(g, wm[idx], np.nan), wv=np.where(g & wok[idx], wv[idx], np.nan), red=np.where(g, red[idx], False), f0=np.where(g, f0[idx], False), z=np.where(g, z[idx], np.nan))
P(f"done in {time.time()-t0:.0f} s"); open(os.path.join(CACHE, "b1_prep.txt"), "w").write("\n".join(out) + "\n")
