#!/usr/bin/env python3
"""CLD06 step 4: our own stacks (LSC1 part A, read only) split by radius, redshift and KiDS field, before and after the obscuration correction measured by the KiDS team (galaxies injected around the same
eRASS1 clusters, arXiv 2402.08456 v1 Sec. 3.3: detection = 1 / (1 + f(z) (lambda / 25)^0.264 exp(1 - R / Rs)), Rs = 0.734 (lambda / 25)^-0.146 Mpc, f(z) read off their figure).
    python3 -I cld06_stacks.py -> stacks.json, stacks.out     No theory of gravity enters except the halo template used as a relay.   kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D21 = os.path.dirname(os.path.dirname(HERE)); REPO = os.path.dirname(D21); LP = os.path.join(D21, "LSC1_one_lensing_scale", "lsc1_scale.py"); L = []; RES = {}; LN = math.log(10)
def P(s=""): print(s, flush=True); L.append(s)
src = open(LP).read(); src = src[:src.index("HA = {b: hsc_level(")]; src = src.replace('P(f"KA', 'pass; (f"KA').replace('P("LSC1 parts', 'pass; ("LSC1 parts'); G = {"__file__": LP, "__name__": "lsc1_ro"}; exec(compile(src, "lsc1_ro", "exec"), G)
E, KiDS, CAL, LEGP, K1P, TM, BANDS, RALL, use, Mh = (G[k] for k in ("E", "KiDS", "CAL", "LEGP", "K1P", "TM", "BANDS", "RALL", "use", "Mh")); NB = 2000; rng = np.random.default_rng(6); lo, hi = Mh.min(), Mh.max()
FZ = ((.1, .3, .5, .7), (.050, .138, .200, .198))                   # mean of their three high source bins, read off the figure
def obsc(M, z, r): lam = 40 * (M / 3e14) ** .9; return np.interp(z, *FZ) * (lam / 25) ** .264 * np.exp(1 - r / (.734 * (lam / 25) ** -.146))
k = KiDS(LEGP, CAL["LEGACY"]["bin"], corr=True); k1 = KiDS(K1P, CAL["K1000"]["bin"], corr=True); k0 = KiDS(LEGP, CAL["LEGACY"]["bin"]); r9 = RALL.reshape(8, 9); OB = np.array([((1 + obsc(M, z, r9)) * r9).sum(1) / r9.sum(1) for M, z in zip(k.M, k.z)]); X = np.load(LEGP, allow_pickle=True); dec = np.asarray(X["dec"], float) if "dec" in X.files else np.asarray(X["DEC"], float) if "DEC" in X.files else None
if dec is None:
    from astropy.io import fits
    D = fits.open(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"))[1].data; ix = {str(q).strip(): j for j, q in enumerate(D["NAME"])}; dec = np.array([float(D["DEC"][ix[str(q).strip()]]) for q in X["name"]])
HZ = {b: [c for c in E["ZB"][b] if c["M500cat"] > 0] for b in ("H_z1", "H_z2", "H_z3")}
def hsc(bins, a, b): return G["hsc_level"](E["model_lcdm_cat"], a, b, bins=bins)
def hscat(a, b, cl): r = np.exp(np.linspace(np.log(a), np.log(b), 12)); u = np.array([c["W"] * E["model_lcdm_wl"](c, r).mean() for c in cl]); v = np.array([c["W"] * E["model_lcdm_cat"](c, r).mean() for c in cl]); i = rng.integers(0, len(cl), (NB, len(cl))); return float(np.std(np.log10(u[i].sum(1) / v[i].sum(1)))), v
def kids(kk, nv, bins, msk, ref=None):
    """KiDS stack over the catalogue-mass halo, dex, with cluster bootstrap; ref = (mass, template weight) of the HSC clusters: reweighted in three mass bins as in LSC1"""
    I = np.where(msk & (kk.M >= lo) & (kk.M <= hi))[0]; N_, T_ = nv[I][:, bins].sum(1), (kk.WB * TM)[I][:, bins].sum(1)
    if ref is None: f = lambda ix: N_[ix].sum() / T_[ix].sum()
    else:
        m, w = ref; o = np.argsort(m); cu = np.cumsum(w[o]) / w.sum(); ed = [m[o][np.searchsorted(cu, q)] for q in (1 / 3, 2 / 3)]; hb = np.digitize(m, ed); sh = np.array([w[hb == j].sum() for j in range(3)]) / w.sum(); kb = np.digitize(kk.M[I], ed)
        def f(ix): B = kb[ix]; return sum(sh[j] * N_[ix][B == j].sum() / T_[ix][B == j].sum() for j in range(3))
    c = f(np.arange(len(I))); s = np.std([f(rng.integers(0, len(I), len(I))) for _ in range(NB)]) / c / LN; return math.log10(c), float(s), len(I)
zr = lambda a, b: (k.z > a) & (k.z <= b)
P("CLD06 step 4: KiDS-Legacy (calibrated, boost on the data) and HSC over the same catalogue-mass halo, dex. kappa = 1/2, 5.41 and L* FITTED; adopts nothing"); P("KA4 LSC1's own call: ", ) if False else None
bA = BANDS["ALL"]; HA = hsc(("H_z1", "H_z2"), *bA[:2]); hs, bH = hscat(*bA[:2], use); a0 = kids(k0, k0.nv, bA[2], zr(.1, .4), (Mh, bH)); d0 = HA[0] - a0[0]; e0 = math.sqrt(HA[1] ** 2 + hs ** 2 + a0[1] ** 2); P(f"KA4 LSC1's published relay, called again: HSC - KiDS {d0:+.4f} +- {e0:.4f} (stored +0.073 +- 0.037): {'PASS' if abs(d0 - .073) < .002 else 'FAIL'}")
RES["HSC"] = {}; RES["KiDS"] = {}
P("\nband                     HSC              KiDS             KiDS + obscuration      HSC - KiDS before / after")
RB = {"0.46-0.67": (.46, .674, [3]), "0.67-0.98": (.674, .98, [4]), "0.98-1.43": (.98, 1.426, [5]), "1.43-2.07": (1.426, 2.07, [6]), "2.07-3.0": (2.07, 3.05, [7])}
for b, (x, y, bn) in {**BANDS, **RB}.items():
    H = hsc(("H_z1", "H_z2"), x, y); sh, w = hscat(x, y, use); K = kids(k, k.nv, bn, zr(.1, .4), (Mh, w)); O = kids(k, k.nv * OB, bn, zr(.1, .4), (Mh, w)); eh = math.hypot(H[1], sh); RES["HSC"][b] = [H[0], eh]; RES["KiDS"][b] = [K[0], K[1], O[0], O[1]]; P(f"  {b:10s} Mpc   {H[0]:+.3f} +- {eh:.3f}   {K[0]:+.3f} +- {K[1]:.3f}   {O[0]:+.3f} +- {O[1]:.3f}      {H[0] - K[0]:+.3f} / {H[0] - O[0]:+.3f} +- {math.hypot(eh, K[1]):.3f}")
P("\nby cluster redshift, 0.46 to 3.05 Mpc (KiDS clusters of the same slice, HSC mass range)"); RES["z"] = {}
for b, (x, y) in {"H_z1": (.1, .2), "H_z2": (.2, .4), "H_z3": (.4, .8)}.items():
    cl = HZ[b]; zz = [c["cat_z"] for c in cl]; H = hsc((b,), *bA[:2]); sh, w = hscat(*bA[:2], cl); K = kids(k, k.nv, bA[2], zr(min(zz) - .01, max(zz) + .01)); O = kids(k, k.nv * OB, bA[2], zr(min(zz) - .01, max(zz) + .01)); eh = math.hypot(H[1], sh); RES["z"][b] = [float(np.mean(zz)), H[0], eh, K[0], K[1], O[0]]; P(f"  {b} z {min(zz):.2f}-{max(zz):.2f} (n {len(cl)}, KiDS n {K[2]}): HSC {H[0]:+.3f} +- {eh:.3f}, KiDS {K[0]:+.3f} +- {K[1]:.3f}, HSC - KiDS {H[0] - K[0]:+.3f} / with obscuration {H[0] - O[0]:+.3f} +- {math.hypot(eh, K[1]):.3f}")
P("\nKiDS north (HSC's sky) and south (DES's sky), 0.1 < z <= 0.4, same mass weights"); RES["NS"] = {}
for lab, kk in (("Legacy", k), ("KiDS-1000", k1)):
    for b in ("IN", "OUT", "ALL"):
        x, y, bn = BANDS[b]; sh, w = hscat(x, y, use); n_, s_ = kids(kk, kk.nv, bn, zr(.1, .4) & (dec > -15), (Mh, w)), kids(kk, kk.nv, bn, zr(.1, .4) & (dec < -15), (Mh, w)); RES["NS"][f"{lab}|{b}"] = [n_[0], n_[1], s_[0], s_[1]]; P(f"  {lab:10s} {b:3s}: north {n_[0]:+.3f} +- {n_[1]:.3f} (n {n_[2]}), south {s_[0]:+.3f} +- {s_[1]:.3f} (n {s_[2]}), north - south {n_[0] - s_[0]:+.3f} +- {math.hypot(n_[1], s_[1]):.3f}")
B = X["den"][:, 0].sum(0) / X["den_r"][:, 0].sum(0); X1 = np.load(K1P, allow_pickle=True); B1 = X1["den"][:, 0].sum(0) / X1["den_r"][:, 0].sum(0); wt = (k.WB * TM); mO = (wt * OB).sum(0) / wt.sum(0); P("\nper radial bin (0.15 to 3.0 Mpc): boost Legacy " + " ".join(f"{q:.3f}" for q in B) + "; KiDS-1000 " + " ".join(f"{q:.3f}" for q in B1) + "; 1 / detection " + " ".join(f"{q:.3f}" for q in mO)); RES["boost"] = [B.tolist(), B1.tolist(), mO.tolist()]
json.dump(RES, open(os.path.join(HERE, "stacks.json"), "w"), indent=1); open(os.path.join(HERE, "stacks.out"), "w").write("\n".join(L) + "\n")
