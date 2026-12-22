#!/usr/bin/env python3
"""LSC1, not in the frozen list: how much of a cluster's own shear does the per-tile PSF-leakage fit (X7's LK-T, M3A1's C4e) take out?
A noise-free halo signal (catalogue mass, times the level KiDS measures) is put on the real KiDS-Legacy galaxies around the record's 326 clusters; the per-tile
fit e_k = c + a PSF_e_k is redone on that signal alone; its template is stacked exactly like X7's. By linearity: per-tile template of the data =
what it takes from the signal + anything real.
    python3 -I lsc1_inject.py read K/N DIR [K1000]    (one of N readers of the catalogue, read only)    python3 -I lsc1_inject.py go DIR [K1000]
-> lsc1_inject.out/.json (KiDS-Legacy), lsc1_inject_K1000.out/.json (KiDS-1000, the catalogue X7, M3A1 and CSC1 used). kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, os, sys, glob
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "2"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); K1 = sys.argv[-1] == "K1000"; D0 = os.path.join(REPO, "real_research", "data", "lensing_rar"); TAG, LAB = ("_K1000", "KiDS-1000") if K1 else ("", "KiDS-Legacy")
CAT = os.path.join(D0, "KiDS_DR4.1_SOM_gold_WL_cat.fits") if K1 else os.path.join(D0, "klg1_kids_legacy", "KiDS_Legacy_NS_unblind_final.fits"); LEGP = os.path.join(REPO, "rebuild_2026_10_22", "X7_cluster_core_significance", "x7_measure_percluster.npz") if K1 else os.path.join(REPO, "closure_2026_12_09", "KLC1_kids_legacy_cluster_outer_shear_g13a", "set_LEGACY", "x7_measure_percluster.npz")
X = np.load(LEGP, allow_pickle=True); RA, DE, ZL = (np.asarray(X[k], float) for k in ("ra", "dec", "z")); from scipy.interpolate import PchipInterpolator
SRC = open(os.path.join(REPO, "rebuild_2026_10_22", "M3A1_outer_key_audit", "m3a1_audit.py")).read(); a = SRC.index("PCH = PchipInterpolator"); NAT = dict(np=np, PchipInterpolator=PchipInterpolator); exec(SRC[a:SRC.index("NZ = {}", a)], NAT); H = 0.686; DM = lambda z: NAT["DM"](z, "h0686"); DL = DM(ZL) / (1 + ZL); ED = np.logspace(np.log10(0.15), np.log10(3.0), 9)
def near(names):
    """tiles whose centre lies within the cluster's 3 Mpc circle plus 0.8 deg"""
    o = {}
    for n in names: q = n.decode().strip().split("_"); r, d = (float(x.replace("m", "-").replace("p", ".")) for x in q[1:3]); s = np.hypot(((RA - r + 180) % 360 - 180) * np.cos(np.radians(d)), DE - d); o[n] = bool((s < np.degrees(3.06 / DL) + 0.8).any())
    return o
if sys.argv[1] == "read":
    from astropy.io import fits
    k, n = map(int, sys.argv[2].split("/")); d = fits.open(CAT, memmap=True)[1].data; N = len(d); a0, b0 = N * k // n, N * (k + 1) // n; acc = {q: [] for q in ("ra", "dec", "e1", "e2", "w", "zb", "p1", "p2", "t")}; C = dict(ra="RAJ2000", dec="DECJ2000", e1="e1", e2="e2", w="weight", zb="Z_B", p1="PSF_e1", p2="PSF_e2")
    for a in range(a0, b0, 400000):
        r = np.asarray(d[a:min(a + 400000, b0)]); t = r["THELI_NAME"]; u, i = np.unique(t, return_inverse=True); nr = near(u); m = np.array([nr[x] for x in u])[i]; v = {q: r[c][m].astype(float) for q, c in C.items()}; ok = np.isfinite(v["ra"]) & np.isfinite(v["dec"]) & np.isfinite(v["e1"]) & np.isfinite(v["e2"]) & (v["w"] > 0) & (v["zb"] <= 1.2)
        for q in C: acc[q].append(v[q][ok].astype(float if q in ("ra", "dec") else np.float32))
        acc["t"].append(t[m][ok])
    np.savez(os.path.join(sys.argv[3], f"part{k}.npz"), **{q: np.concatenate(v) for q, v in acc.items()}); print(k, sum(len(x) for x in acc["ra"])); sys.exit()
OUT = []; RES = {}
def P(s=""): print(s, flush=True); OUT.append(s)
F = sorted(glob.glob(os.path.join(sys.argv[2], "part*.npz"))); D = [np.load(f) for f in F]; S = {q: np.concatenate([d[q] for d in D]) for q in ("ra", "dec", "e1", "e2", "w", "zb", "p1", "p2", "t")}; TN, tid = np.unique(S.pop("t"), return_inverse=True); o = np.argsort(tid, kind="stable"); S = {q: v[o] for q, v in S.items()}; tid = tid[o]; st = np.searchsorted(tid, np.arange(len(TN) + 1)); cen = np.array([[float(x.replace("m", "-").replace("p", ".")) for x in n.decode().strip().split("_")[1:3]] for n in TN]); NT = len(TN)
P(f"LSC1 injection test: {len(tid)} {LAB} galaxies in {NT} tiles around the record's clusters"); fin = np.isfinite(S["p1"]) & np.isfinite(S["p2"]); fit = fin & (S["zb"] > 0.1); p1, p2 = np.where(fin, S["p1"], 0).astype(float), np.where(fin, S["p2"], 0).astype(float); w = S["w"].astype(float); zb = S["zb"].astype(float); DMs = DM(zb)
def tilefit(e1, e2):
    c = []
    for p, e in ((p1, e1), (p2, e2)):
        b = lambda q: np.bincount(tid[fit], (w * q)[fit], NT); sw, sp, spp, se, sep = b(np.ones_like(p)), b(p), b(p * p), b(e), b(e * p); dt = sw * spp - sp ** 2; dt = np.where(dt > 0, dt, np.inf); c += [(spp * se - sp * sep) / dt, (sw * sep - sp * se) / dt]
    return c
sys.argv = ["x"]; UP = os.path.join(REPO, "closure_2026_11_19", "ESH1_erass1_independent_shear_outer", "esh1_grade.py"); q = open(UP).read(); E = {"__file__": UP, "__name__": "ro"}; exec(compile(q[:q.index("RES = dict(tag=TAG")], "esh1_ro", "exec"), E); hh = E["cosmo"].h; RG = np.logspace(-1.7, 1.0, 40); M5 = np.asarray(X["M500"], float) * 1e13
import warnings; warnings.filterwarnings("ignore"); LEV = 10 ** (-0.095 if K1 else -0.110)                                                      # the KiDS signal as in the record over the catalogue-mass halo (lsc1_scale.out, part A)
s1, s2 = np.zeros(len(tid)), np.zeros(len(tid)); geo = []; K = 4 * np.pi * 4.30091e-9 / 299792.458 ** 2 * 1e12
for i in range(len(ZL)):
    T = np.where(np.hypot(((cen[:, 0] - RA[i] + 180) % 360 - 180) * np.cos(np.radians(DE[i])), cen[:, 1] - DE[i]) < np.degrees(3.06 / DL[i]) + 1.6)[0]; ix = np.concatenate([np.arange(st[t], st[t + 1]) for t in T]) if len(T) else np.zeros(0, int); dr = np.radians((S["ra"][ix] - RA[i] + 180) % 360 - 180) * np.cos(np.radians(DE[i])); dd = np.radians(S["dec"][ix] - DE[i]); th = np.hypot(dr, dd); ph = np.arctan2(dd, dr); R = th * DL[i]
    isc = np.clip(K * DL[i] * (DMs[ix] - DM(ZL[i])) / DMs[ix], 0, None); ds = LEV * E["nfw_model"](M5[i], E["concentration"].concentration(M5[i] * hh, "500c", ZL[i], model="diemer19"), ZL[i], "500c", RG, False, 0.0, True); g = np.exp(np.interp(np.log(np.clip(R, RG[0], None)), np.log(RG), np.log(np.maximum(ds, 1e-6)))) * isc * (R < 10); s1[ix] -= g * np.cos(2 * ph); s2[ix] += g * np.sin(2 * ph)
    u = (zb[ix] > ZL[i] + 0.2) & (R < 3.0) & (R >= .15) & (isc > 0); geo.append((ix[u], isc[u], np.digitize(R[u], ED) - 1, np.cos(2 * ph[u]), np.sin(2 * ph[u])))
def stack(f1, f2):
    o = np.zeros((len(ZL), 2, 8))
    for i, (ix, isc, k, c, s) in enumerate(geo):
        ww = w[ix] * isc ** 2; den = np.bincount(k, ww, 8); ft, fx = -(f1[ix] * c - f2[ix] * s), -(f1[ix] * s + f2[ix] * c)
        for j, v in enumerate((ft, fx)): o[i, j] = np.where(den > 0, np.bincount(k, ww * v / isc, 8) / np.where(den > 0, den, 1), 0)
    return o
def templ(e1, e2): c1, a1, c2, a2 = tilefit(e1, e2); return stack(np.where(fin, c1[tid] + a1[tid] * p1, 0), np.where(fin, c2[tid] + a2[tid] * p2, 0))
LD, LS, DD, SS = templ(S["e1"].astype(float), S["e2"].astype(float)), templ(s1, s2), stack(S["e1"].astype(float), S["e2"].astype(float)), stack(s1, s2); EE = X["E"][:, 2]; W = np.where(EE < 1e8, 1 / EE ** 2, 0); mg = np.asarray(X["Mgas500"], float); T3 = np.digitize(mg, np.quantile(mg, [1 / 3, 2 / 3])); rng = np.random.default_rng(5)
def lvl(v, q, b): a = (W * v)[q][:, b].sum(1); ww = W[q][:, b].sum(1); i = rng.integers(0, len(a), (3000, len(a))); return float(a.sum() / ww.sum()), float(np.std(a[i].sum(1) / ww[i].sum(1)))
b = [6, 7]; k = W[:, b].sum(1) > 0; x, y = (W * X["D"][:, 2])[:, b].sum(1)[k] / W[:, b].sum(1)[k], (W * DD[:, 0])[:, b].sum(1)[k] / W[:, b].sum(1)[k]; x2, y2 = (W * X["leakT"][:, 1, 0])[:, b].sum(1)[k] / W[:, b].sum(1)[k], (W * LD[:, 0])[:, b].sum(1)[k] / W[:, b].sum(1)[k]; RES["check"] = [float(np.corrcoef(x, y)[0, 1]), float(np.corrcoef(x2, y2)[0, 1])]
P(f"check against the stored stacks, 1.42-3 Mpc, per cluster: shear correlation {RES['check'][0]:.3f}, per-tile template correlation {RES['check'][1]:.3f} (the stored ones have random points subtracted)")
for bn, b in (("0.46-1.42 Mpc", [3, 4, 5]), ("1.42-3 Mpc", [6, 7])):
    P(f"\n{bn} (M_sun/pc^2, h 0.686)"); RES[bn] = {}
    for t, tn in ((0, "light"), (1, "middle"), (2, "heavy")):
        q = (T3 == t) & (W[:, b].sum(1) > 0); r = {n: lvl(v, q, b) for n, v in (("shear", DD[:, 0]), ("injected", SS[:, 0]), ("tile_stored", X["leakT"][:, 1, 0]), ("tile_mine", LD[:, 0]), ("tile_from_signal", LS[:, 0]), ("tile_from_signal_cross", LS[:, 1]), ("left_over_stored", X["leakT"][:, 1, 0] - LS[:, 0]))}; RES[bn][tn] = r
        P(f"  {tn:6s} shear {r['shear'][0]:6.2f}+-{r['shear'][1]:.2f}, injected {r['injected'][0]:6.2f} | per-tile 'leakage': stored {r['tile_stored'][0]:+.2f}+-{r['tile_stored'][1]:.2f}, refitted here {r['tile_mine'][0]:+.2f}+-{r['tile_mine'][1]:.2f} | from the clusters' own signal alone {r['tile_from_signal'][0]:+.2f} (cross {r['tile_from_signal_cross'][0]:+.2f}) = {100 * r['tile_from_signal'][0] / r['injected'][0]:.1f} % of it | left over {r['left_over_stored'][0]:+.2f}+-{r['left_over_stored'][1]:.2f}")
json.dump(RES, open(os.path.join(HERE, f"lsc1_inject{TAG}.json"), "w"), indent=1); np.savez(os.path.join(HERE, "tmp", f"inject_templates{TAG}.npz"), LS=LS, LD=LD, SS=SS, DD=DD); open(os.path.join(HERE, f"lsc1_inject{TAG}.out"), "w").write("\n".join(OUT) + "\n")
