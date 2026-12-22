#!/usr/bin/env python3
"""NWT30, added after the first numbers (DEPARTURES D3): which lens list is nearest to the published one, judged only by the noise it shares (cross shear) and by the pair weights, never by the signal.
Each list: neighbours heavier than a tenth of the lens within a distance, on V8's flux scale, one rule changed at a time; estimator 1a, Omega_m 0.2793.
   nice -n 10 python3 -W ignore -B nwt30_fp.py -> nwt30_fp.out / .json   (levels are printed last and choose nothing). No model is loaded. Information only."""
import json
import nwt30_stack as T
from nwt30_lib import *
from scipy.spatial import cKDTree
from astropy.io import fits
OUT = []; RES = {}
def P(s): print(s, flush=True); OUT.append(s)
L = T.LN; D = T.D; z, ra, dec, fs8, fs1, mb = (np.asarray(L[k]) for k in ("z", "ra", "dec", "fs8", "fs1", "mbest")); masked = np.array(fits.getdata(os.path.join(D, "KiDS_DR4_brightsample.fits"), 1)["masked"]); mmed = np.array(fits.getdata(os.path.join(D, "KiDS_DR4_brightsample_LePhare.fits"), 1)["MASS_MED"], "f8"); U = T.ns["unitvec"](ra, dec)
def lst(fs=fs8, mass=mb, om=0.2793, dist="DA", pool="all", gl=0.056, rad=3.0, los=1.0, zj=0.0, seed=1):
    lm = mass + fs; zz = z + (np.random.default_rng(seed).normal(0, zj, len(z)) * (1 + z) if zj else 0); ok = np.isfinite(lm) & (z > 0) & (z < 0.5)
    if pool == "unmasked": ok &= masked == 0
    ip = np.where(ok)[0]; c = T.dc(np.maximum(zz[ip], 1e-4), om); c = c / (1 + zz[ip]) if dist == "DA" else c; l = lm[ip]; il = np.where((masked[ip] == 0) & (z[ip] > 0.1) & (z[ip] < 0.5) & (l + gl < 11))[0]; iso = np.ones(len(il), bool)
    X = U[ip] * c[:, None]; t = cKDTree(X)
    for a in range(0, len(il), 20000):
        s = il[a:a + 20000]; q = t.query_ball_point(X[s], rad); n = np.array([len(x) for x in q]); k = np.repeat(np.arange(len(s)), n); j = np.concatenate([np.asarray(x, "i8") for x in q]); bad = (j != s[k]) & (l[j] > l[s[k]] - 1); iso[a + np.unique(k[bad])] = False
    g = ip[il[iso]]; return g, lm[g] + gl
LS = {"V8 as rebuilt here": {}, "neighbours unmasked only": dict(pool="unmasked"), "comoving distances": dict(dist="DC"), "Omega_m 0.3 distances": dict(om=0.3), "flux scale of B": dict(fs=fs1), "flux scale 0.18 for all": dict(fs=0.1823), "no flux scale": dict(fs=0.0), "MASS_MED": dict(mass=mmed), "4 Mpc": dict(rad=4.0), "2 Mpc": dict(rad=2.0), "redshifts jittered by 0.005(1+z)": dict(zj=0.005), "redshifts jittered by 0.01(1+z)": dict(zj=0.01), "redshifts jittered by 0.02(1+z)": dict(zj=0.02)}
g0 = None; X = {}
P("list                                 lenses   shared with V8   rho_x with published    wk2 published/ours per bin       | levels (choose nothing)")
for n, k in LS.items():
    g, l = lst(**k); g0 = g if g0 is None else g0; tag = "fp" + str(len(X)); T.JOBS[tag] = ("fp", 0.2793, 1, 1, ["tomo"]); old = T.positions; T.positions = lambda q, g=g, l=l: (ra[g], dec[g], z[g], T.mbin(l), None, l)
    so = sys.stdout; sys.stdout = open(os.devnull, "w"); T.run(tag); sys.stdout = so; T.positions = old; e = Est(tag, "tomo", "BrM_om", m="tomo"); X[n] = e; r, er = rho_of(e); a = agree(e); q = np.median((WK2 / e.W)[:, 3:], 1); sh = len(np.intersect1d(g, g0)) / np.sqrt(len(g) * len(g0)); x0 = X["V8 as rebuilt here"]; rv = np.corrcoef(e.x[IX] / e.sh[IX], x0.x[IX] / x0.sh[IX])[0, 1]
    P(f"{n:34s} {len(g):8,}   {sh:.3f} (noise {rv:+.2f})   {r:+.2f}+-{er:.2f}   " + " ".join(f"{v:.3f}" for v in q) + "   | " + " ".join(f"{v:.3f}" for v in a["L"]) + f"  shape {a['chi2']:.0f} p {a['p']:.1g}"); RES[n] = dict(N=len(g), shared=float(sh), noise=float(rv), rho=r, wk2=q.tolist(), L=a["L"].tolist(), chi2=a["chi2"], p=a["p"])
json.dump(RES, open(os.path.join(H, "nwt30_fp.json"), "w"), indent=1); open(os.path.join(H, "nwt30_fp.out"), "w").write("\n".join(OUT) + "\n")
