#!/usr/bin/env python3
"""NWT32R step 1 (blind): which stellar mass cuts the four published bins of Brouwer et al. 2021 (B21), and which mass did
the authors use for the pull? Own code; the isolation recipe follows the authors' public code as recorded in lane FN4c.
Inputs, read only: KiDS bright sample + LePhare table, B21 released profiles, KSY1 per-lens weights, GAMA DR4 masses.
  nice -n 10 python3 -B r32_blind.py   -> r32_blind.out / r32_blind.json, cache/iso.npz, cache/lists.npz
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import csv, json, math, os, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "1"
import numpy as np
from astropy.io import fits
from astropy.cosmology import LambdaCDM, FlatLambdaCDM
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar"); B21 = os.path.join(DATA, "brouwer2021_rar"); T0 = time.time()
os.makedirs(os.path.join(HERE, "cache"), exist_ok=True)
OUT = []; R = {}


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)


EDG = np.array([8.5, 10.3, 10.6, 10.8, 11.0]); PUB = np.array([10.14, 10.57, 10.78, 10.96])
BINS = list(zip(EDG[:-1], EDG[1:]))


def lmgal(lm):
    """log10 of stars + cold gas, the paper's formula (Boselli et al. 2014 relation)"""
    return lm + np.log10(1 + 10 ** (-0.69 * lm + 6.63))


def lmean(l, w=None):
    return float(np.log10(np.average(10 ** l, weights=w)))


# ------------------------------------------------ catalogue and masses
b = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample.fits"), memmap=True)[1].data
L = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True)[1].data
assert np.array_equal(np.asarray(b["ID"]), np.asarray(L["ID"]))
g = lambda t, c: np.array(t[c], "f8")
ra, dec, rmag, z = g(b, "RAJ2000"), g(b, "DECJ2000"), g(b, "MAG_AUTO_CALIB"), g(b, "zphot_ANNz2"); masked = np.array(b["masked"], int)
med, best, Mr, kr, zl = g(L, "MASS_MED"), g(L, "MASS_BEST"), g(L, "MAG_ABS_r"), g(L, "K_COR_r"), g(L, "REDSHIFT")
ur = g(L, "MAG_ABS_u") - Mr; med = np.where(med > 0, med, np.nan); best = np.where(best > 0, best, np.nan); N = len(z)
# flux scale: the r magnitude LePhare was fed, rebuilt from its own output; +0.0441 mag is FN4c's calibration on 45,672 measured GAaP magnitudes
ok = np.isfinite(Mr) & (Mr > -40) & (Mr < 0) & (zl > 0.002) & np.isfinite(kr); dm = np.full(N, np.nan)
dm[ok] = FlatLambdaCDM(H0=70, Om0=0.3).distmod(zl[ok]).value
fs = (Mr + dm + kr + 0.0441 - rmag) / 2.5; fs = np.where(np.isfinite(fs), fs, np.nanmedian(fs))
base = (masked == 0) & (z > 0.1) & (z < 0.5)
P(f"rows {N:,}; unmasked at 0.1 < z < 0.5: {base.sum():,}; of these MASS_MED blank: {np.mean(~np.isfinite(med[base])):.3f}")
q = lambda x: "/".join(f"{v:+.3f}" for v in np.nanpercentile(x, [16, 50, 84]))
P(f"flux scale (dex) 16/50/84 of the unmasked: {q(fs[base])};  MASS_BEST - MASS_MED: {q((best - med)[base])}")
DEF = {"MED": med, "MED+0.15 (repo cut)": med + 0.15, "MED+0.245 (repo pull)": med + 0.245, "BEST": best, "BEST+fs": best + fs,
       "BEST+fs+0.056 (B21 text)": best + fs + 0.056, "BEST+fs+0.095": best + fs + 0.095, "BEST+fs+0.151": best + fs + 0.151}
KEY = "BEST+fs+0.056 (B21 text)"; REPOCUT = "MED+0.15 (repo cut)"

# ------------------------------------------------ isolation (authors' conventions, one list per mass table; a constant zero point drops out)
r_, d_ = np.radians(ra), np.radians(dec); U = np.stack([np.cos(d_) * np.cos(r_), np.cos(d_) * np.sin(r_), np.sin(d_)], 1)
zz = np.linspace(0, 0.6, 6001); dc = np.interp(z, zz, LambdaCDM(H0=70, Om0=0.2793, Ode0=0.7207).comoving_distance(zz).value)


def isolated(lm):
    """no other pool galaxy above a tenth of the lens's mass within 3 Mpc (3D, angular-diameter coordinates); no top cut yet"""
    pool = np.isfinite(lm) & (z > 0) & (z < 0.5); ip = np.nonzero(pool)[0]; X = U[ip] * (dc[ip] / (1 + z[ip]))[:, None]; m = lm[ip]
    cand = np.nonzero(base[ip] & (m < 11.4) & (m > 7))[0]; tree = cKDTree(X); iso = np.zeros(len(cand), bool)
    for i0 in range(0, len(cand), 20000):
        c = cand[i0:i0 + 20000]; ls = tree.query_ball_point(X[c], 3.0); n = np.fromiter((len(x) for x in ls), int, len(ls))
        k = np.repeat(np.arange(len(c)), n); j = np.fromiter((v for x in ls for v in x), int, int(n.sum()))
        bad = (j != c[k]) & (m[j] > m[c[k]] - 1.0); f = np.ones(len(c), bool); f[np.unique(k[bad])] = False; iso[i0:i0 + 20000] = f
    o = np.zeros(N, bool); o[ip[cand[iso]]] = True
    return o


CF = os.path.join(HERE, "cache", "iso.npz")
if os.path.exists(CF):
    d = np.load(CF); ISO = {k: d[k] for k in ("med", "best", "bestfs")}
else:
    ISO = {"med": isolated(med), "best": isolated(best), "bestfs": isolated(best + fs)}; np.savez_compressed(CF, **ISO)
P(f"isolation lists made [{time.time() - T0:.0f} s]")
isof = lambda k: ISO["med"] if k.startswith("MED") else (ISO["bestfs"] if "fs" in k else ISO["best"])

# ------------------------------------------------ lensing weight per lens against redshift (KSY1 per-lens sums, 0.2 to 1.1 Mpc)
K = np.load(os.path.join(DATA, "ksy1_perlens_R.npz")); LN = np.load(os.path.join(DATA, "lr_lenses.npz")); re_ = K["R_edges"]
ir = [i for i in range(15) if re_[i] > 0.2 and re_[i + 1] < 1.2]; wl = K["WW"][:, ir].sum(1); ze = np.arange(0.1, 0.501, 0.02)
iz = np.digitize(LN["z"], ze) - 1; wz = np.array([wl[iz == i].mean() for i in range(len(ze) - 1)]); zc = 0.5 * (ze[1:] + ze[:-1])
Wz = lambda x: np.interp(x, zc, wz)
P("lensing weight per lens, relative, z 0.11/0.21/0.31/0.41/0.49: " + "/".join(f"{Wz(v) / Wz(0.21):.2f}" for v in (0.11, 0.21, 0.31, 0.41, 0.49)))

# ------------------------------------------------ what the released files say by themselves
load = lambda s: [np.loadtxt(os.path.join(B21, s.format(i))) for i in (1, 2, 3, 4)]
F3, F9, A4 = load("Fig-3_Lensing-rotation-curves_Massbin-{}.txt"), load("Fig-9_RAR-KiDS-isolated_Massbin-{}.txt"), load("Fig-A4_RAR-KiDS-all_Massbin-{}.txt")
P("column 1 of the released covariance files: Fig-9 " + open(os.path.join(B21, "Fig-9_RAR-KiDS-isolated_Massbins_covmatrix.txt")).readline().split()[1]
  + "; Fig-3 " + open(os.path.join(B21, "Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt")).readline().split()[1])
RE = np.geomspace(0.03, 3.0, 16); GE = np.geomspace(1e-15, 5e-12, 16); GN = 6.6743e-11 * 1.98847e30 / (3.0857e22) ** 2   # G Msun / Mpc^2, m/s^2
use = [i for i in range(15) if 0.18 < RE[i] and RE[i + 1] < 1.2]; wt = np.array([f[use, 6].sum() for f in F3]); shareP = wt / wt.sum()
P("published share of lensing weight per bin (Fig-3 wk2, 0.2 to 1.2 Mpc): " + " ".join(f"{v:.4f}" for v in shareP))
Mrel = []
for i in range(4):
    x_ = np.concatenate([[0], RE ** 2]); w0 = F3[i][0, 6] * RE[0] ** 2 / (RE[1] ** 2 - RE[0] ** 2); y_ = np.concatenate([[0, w0], w0 + np.cumsum(F3[i][:, 6])]); v = []
    for j in range(15):
        lo, hi = 9.0, 12.0
        for _ in range(60):
            mid = 0.5 * (lo + hi); R1, R2 = math.sqrt(GN * 10 ** mid / GE[j + 1]), math.sqrt(GN * 10 ** mid / GE[j])
            if np.interp(R2 ** 2, x_, y_) - np.interp(R1 ** 2, x_, y_) < F9[i][j, 6]:
                lo = mid
            else:
                hi = mid
        if R1 > 0.08 and R2 < 1.5:
            v.append(mid)
    Mrel.append((float(np.mean(v)), float(np.std(v)), len(v)))
P("lensing-weighted mean log M_gal the authors USED for the pull, from wk2 per g_bar bin (Fig-9) over wk2 per radius (Fig-3): "
  + " ".join(f"{a:.3f}(sd {s:.3f}, {n})" for a, s, n in Mrel))
R["released"] = dict(share_wk2=shareP.tolist(), logMgal_used_weighted=Mrel)

# ------------------------------------------------ the test, definition by definition
P("\nIsolated lenses, cut by each mass (M_gal from the same mass with the paper's gas formula)."
  "\nPublished: N 259,383; log<M*> 10.61; log<M_gal> 10.69; log<M_gal> per bin 10.14 10.57 10.78 10.96")
P(f"{'mass that cuts the bins':25s} {'N':>8s} {'<M*>':>6s} {'<Mgal>':>6s} | N per bin                       | log<M_gal> per bin        | weight share per bin        | rms  | weighted log<M_gal> per bin")
R["defs"] = {}


def cutstats(lm, s0):
    s = s0 & np.isfinite(lm) & (lm < 11.0) & (lm >= 8.5); bm = [s & (lm >= a) & (lm < c) for a, c in BINS]; lg = lmgal(lm)
    w = np.array([Wz(z[m]).sum() for m in bm]); sh = w / w.sum()
    return dict(N=int(s.sum()), n=[int(m.sum()) for m in bm], logMs=lmean(lm[s]), logMgal=lmean(lg[s]), bins=[lmean(lg[m]) for m in bm], share=sh.tolist(),
                rms_share_dex=float(np.sqrt(np.mean(np.log10(sh / shareP) ** 2))), weighted=[lmean(lg[m], Wz(z[m])) for m in bm],
                zmean=[float(z[m].mean()) for m in bm], fe=[float((ur[m] > 2).mean()) for m in bm])


for k, lm in DEF.items():
    c = R["defs"][k] = cutstats(lm, isof(k))
    P(f"{k:25s} {c['N']:8,d} {c['logMs']:6.3f} {c['logMgal']:6.3f} | " + " ".join(f"{x:7,d}" for x in c["n"]) + " | " + " ".join(f"{x:.3f}" for x in c["bins"]) + " | "
      + " ".join(f"{x:.4f}" for x in c["share"]) + f" | {c['rms_share_dex']:.3f} | " + " ".join(f"{x:.3f}" for x in c["weighted"]))
P("all candidates without the 1e11 cut, log<M*> (published 10.77): " + "; ".join(f"{k.split(' (')[0]} {lmean(lm[base & np.isfinite(lm)]):.3f}" for k, lm in DEF.items()))
for k in (KEY, REPOCUT):
    P(f"mean photo-z per bin [{k}]: " + " ".join(f"{x:.3f}" for x in R["defs"][k]["zmean"]) + "; early share (u - r > 2) " + " ".join(f"{x:.2f}" for x in R["defs"][k]["fe"]))
P("\nscan: bins cut in BEST + fs + c (same isolation list): c: rms of log share against wk2 / N / log<M_gal> of all")
sc = [(float(c), *[cutstats(best + fs + c, ISO["bestfs"])[x] for x in ("rms_share_dex", "N", "logMgal")]) for c in np.arange(-0.10, 0.2001, 0.02)]
P("  " + "  ".join(f"{c:+.2f}: {r:.3f}/{n:,}/{m:.3f}" for c, r, n, m in sc)); a = np.array(sc); i = int(np.argmin(a[:, 1])); cb = a[i, 0]
if 0 < i < len(a) - 1:
    pf = np.polyfit(a[i - 1:i + 2, 0], a[i - 1:i + 2, 1] ** 2, 2); cb = -pf[1] / (2 * pf[0])
cn = float(np.interp(-259383, -a[:, 2], a[:, 0]))
P(f"  zero point c preferred by the weight shares {cb:+.3f} dex; by the published number of lenses {cn:+.3f} dex (B21's text: +0.056)"); R["scan"] = dict(rows=sc, best_c_share=float(cb), best_c_count=cn)
s = isof(KEY) & (DEF[KEY] < 11.0) & (DEF[KEY] >= 8.5)
np.savez_compressed(os.path.join(HERE, "cache", "lists.npz"), idx=np.nonzero(s)[0], lm=DEF[KEY][s], z=z[s], typ=(ur[s] > 2.0).astype(int), med=med[s], ra=ra[s], dec=dec[s])

# ------------------------------------------------ GAMA total-light masses (GKV, DR4) against each definition
P("\nGAMA DR4 (GKV) mass minus each mass, matched within 1 arcsec, |dz| <= 0.05, 0.1 < z < 0.5")
tree = cKDTree(U); GK = []
for p in (os.path.join(REPO, "..", "_external_data", "gama_dr4_gkv", "gkv_stellarmass_g09.csv"), os.path.join(REPO, "_external_data", "sls3_gama_g23_2026_11_20", "gkv_stellarmass_g23.csv")):
    t = np.array([(float(r["RA"]), float(r["DEC"]), float(r["redshift"]), float(r["logmstar"])) for r in csv.DictReader(open(p, newline=""))]); a, d = np.radians(t[:, 0]), np.radians(t[:, 1])
    dd, j = tree.query(np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], 1), distance_upper_bound=math.radians(1 / 3600)); m = np.isfinite(dd); GK.append(np.c_[j[m], t[m, 2:]])
GK = np.vstack(GK); j = GK[:, 0].astype(int); m = (GK[:, 2] > 8) & base[j] & (np.abs(z[j] - GK[:, 1]) <= 0.05); j, zs, lg_ = j[m], GK[m, 1], GK[m, 2]; R["gkv"] = {}
dl = lambda x: np.interp(x, zz[1:], FlatLambdaCDM(H0=70, Om0=0.3).luminosity_distance(zz[1:]).value); zd = 2 * np.log10(dl(zs) / dl(z[j]))
for k in (REPOCUT, "MED+0.245 (repo pull)", "BEST+fs", KEY):
    lm = DEF[k][j]; f = np.isfinite(lm); a = f & (lm > 9.5) & (lm < 11.3); D = lg_ - lm; iso = isof(k)[j] & f; row = []
    for lo, hi in BINS:
        t = iso & (lm >= lo) & (lm < hi) & (lg_ > 8.5); row.append((lmean(lmgal(lg_[t])) - lmean(lmgal(lm[t])), int(t.sum()), float(np.median(D[t]))))
    R["gkv"][k] = dict(med_all=float(np.median(D[a])), med_all_dcorr=float(np.median((D - zd)[a])), sd=float(1.4826 * np.median(np.abs(D[a] - np.median(D[a])))), bins=row)
    P(f"  {k:25s} all: median {np.median(D[a]):+.3f} (photo-z removed {np.median((D - zd)[a]):+.3f}), scatter {R['gkv'][k]['sd']:.3f}, N {a.sum():,} | isolated, per bin: shift of log<M_gal> "
      + " ".join(f"{x:+.3f}({n})" for x, n, _ in row) + "; median " + " ".join(f"{y:+.3f}" for _, _, y in row))

# ------------------------------------------------ the gate's own lens list
lmS, lmG, ty = LN["logM"], np.log10(LN["Mgal"]), LN["typ"]; R["gate"] = {}
P("\nThe gate's lens list (lr_lenses.npz), log<M_gal> per bin; published 10.14 10.57 10.78 10.96")
for nm, dall, dimf in (("as catalogued (MED + 0.15)", 0, 0), ("+0.095", 0.095, 0), ("+0.095, early types +0.15 (CENTRAL)", 0.095, 0.15), ("+0.095, early types +0.24 (top)", 0.095, 0.24)):
    v = [lmean(lmG[(lmS >= a) & (lmS < c)] + dall + dimf * ty[(lmS >= a) & (lmS < c)]) for a, c in BINS]; R["gate"][nm] = v
    P(f"  {nm:38s} " + " ".join(f"{x:.3f}" for x in v) + "  minus published " + " ".join(f"{x - y:+.3f}" for x, y in zip(v, PUB)))
P("  lenses per bin " + " ".join(f"{x:,}" for x in np.histogram(lmS, EDG)[0])); w = np.array([Wz(LN["z"][(lmS >= a) & (lmS < c)]).sum() for a, c in BINS])
P("  weight share per bin " + " ".join(f"{x:.4f}" for x in w / w.sum()) + " against published " + " ".join(f"{x:.4f}" for x in shareP)); R["gate"]["share"] = (w / w.sum()).tolist()
P(f"done [{time.time() - T0:.0f} s]")
json.dump(R, open(os.path.join(HERE, "r32_blind.json"), "w"), indent=1); open(os.path.join(HERE, "r32_blind.out"), "w").write("\n".join(OUT) + "\n")
