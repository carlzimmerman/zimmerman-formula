#!/usr/bin/env python3
"""CLD10 rows: per-cluster predictions, then the rows of PLAN.md. One part per call:
    python3 -I cld10_rows.py pred_hsc | pred_kids 0.672 | pred_kids 0.686 | nz | lcdm | read      (cache in the scratch folder; `read` writes rows.json, rows.out)"""
import os, sys, json, math; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import numpy as np
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE))); PART = sys.argv[1]
KL = os.path.join(REPO, "closure_2026_12_09", "KLC1_kids_legacy_cluster_outer_shear_g13a", "set_LEGACY"); FOFF = 10 ** 0.005
SCR = os.environ.get("CLD10_SCRATCH", os.path.join(__import__("tempfile").gettempdir(), "cld10")); sv = lambda n, **k: np.savez(os.path.join(SCR, n), **k); ld = lambda n: np.load(os.path.join(SCR, n + ".npz"), allow_pickle=True)
ED = np.geomspace(0.15, 3.0, 9); SUB = np.array([np.sqrt(ED[j] ** 2 + (np.arange(5) + .5) / 5 * (ED[j + 1] ** 2 - ED[j] ** 2)) for j in range(8)])       # equal-area points in each bin
VAR = {"base": {}, "rec": dict(outsk="off"), "p24": dict(outsk="P24"), "gas": dict(g=0.04), "star": dict(s=0.17609)}
CHI = None
def chi(z):    # comoving distance [Mpc], h 0.70, Omega_m 0.30
    global CHI
    if CHI is None: x = np.linspace(0, 6, 6001); CHI = (x, np.r_[0, np.cumsum(0.5 * (1 / np.sqrt(.3 * (1 + x[1:]) ** 3 + .7) + 1 / np.sqrt(.3 * (1 + x[:-1]) ** 3 + .7)) * np.diff(x))] * 2997.92458 / 0.7)
    return np.interp(z, *CHI)
def sinv(zl, zs):   # 1 / Sigma_cr [pc^2 / Msun], physical
    cl = chi(zl); cs = chi(np.maximum(zs, 1e-3)); return np.where(zs > zl, 4 * math.pi * 6.674e-11 / 2.998e8 ** 2 * cl / (1 + zl) * np.clip(1 - cl / cs, 0, None) * 3.0857e22 * 1.989e30 / 3.0857e16 ** 2, 0.0)
def kids():
    z = np.load(os.path.join(KL, "x7_measure_percluster.npz"), allow_pickle=True); x = np.load(os.path.join(KL, "x2_replay_percluster.npz"), allow_pickle=True)
    from astropy.io import fits
    c = fits.open(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"))[1].data; ix = {n.strip(): i for i, n in enumerate(c["NAME"])}
    KT = np.array([c["KT"][ix[n.strip()]] for n in z["name"]], float); return z, x, KT
def miscentre(R, ds, sg, d):     # azimuthal average of Sigma about a point d [Mpc] off centre, then dSigma
    if d < 0.01: return ds
    g = np.geomspace(0.004, 4.0, 90); th = (np.arange(24) + .5) / 24 * math.pi; rr = np.sqrt(g[:, None] ** 2 + d * d + 2 * g[:, None] * d * np.cos(th)[None])
    from cld10_model import ilog
    S = ilog(R, sg, np.maximum(rr, 0.002)).mean(1); cum = np.r_[S[0] * g[0] ** 2, S[0] * g[0] ** 2 + np.cumsum(0.5 * (S[1:] + S[:-1]) * np.diff(g ** 2))]; return np.interp(np.log(R), np.log(g), cum / g ** 2 - S)
if PART == "pred_hsc":
    import cld10_model as M; A = [c for c in M.E["A63"] if c["MGAS500"] > 0]; out = {}
    for h in (0.672, 0.686):
        for v, k in VAR.items():
            if h > .68 and v != "base": continue
            P = []
            for c in A:
                mg = c["MGAS500"] * 1e11 * FOFF; fs = M.mstar(c["M500cat"] * 1e13, c["cat_z"]) / (c["MGAS500"] * 1e11) * 10 ** k.get("s", 0.0)
                R, ds, sg, q = M.profile(mg * 10 ** k.get("g", 0.0), c["R500_kpc"] / 1e3, c["cat_z"], fs, h, k.get("outsk", "M1")); r = M.E["dset"]("H_z1")[0]
                P.append(M.ilog(R, ds, r) / (1 - c["Lz"] * M.ilog(R, sg, r)))
            out[f"{v}|{h}"] = np.array(P)
    d = [M.E["dset"](n) for n in ("H_z1", "H_z2", "H_z3")]; sv("hsc", r=d[0][0], d=np.array([x[1] for x in d]), s=np.array([x[2] for x in d]), rr=np.array([x[0] for x in d]), zc=np.array([c["z"] for c in A]), W=np.array([c["W"] for c in A]), **out); print("hsc done", len(A))
if PART == "pred_kids":
    import cld10_model as M; h = float(sys.argv[2]); z, x, KT = kids(); n = len(z["z"]); nzf = ld("nz"); Lz = np.interp(z["z"], nzf["zl"], nzf["Lz"]); DA = chi(z["z"]) / (1 + z["z"]); off = np.radians(x["off_deg"]) * DA; res = {}
    for v, k in VAR.items():
        if h > .68 and v != "base": continue
        P = np.zeros((n, 8)); P0 = np.zeros((n, 8)); fsv = np.zeros(n)
        for i in range(n):
            mg = float(x["Mgas500"][i]); fs = fsv[i] = M.mstar(float(z["M500"][i]) * 1e13, float(z["z"][i])) / mg * 10 ** k.get("s", 0.0)
            R, ds, sg, q = M.profile(mg * FOFF * 10 ** k.get("g", 0.0), float(x["R500"][i]), float(z["z"][i]), fs, h, k.get("outsk", "M1")); g = 1 / (1 - Lz[i] * M.ilog(R, sg, SUB))
            P0[i] = (M.ilog(R, ds, SUB) * g).mean(1)
            if v == "base": P[i] = (np.interp(np.log(SUB), np.log(R), miscentre(R, ds, sg, float(off[i]) if np.isfinite(off[i]) else 0.0)) * g).mean(1)
        res[v + "|c"] = P0; res["fs"] = fsv if v == "base" else res["fs"]
        if v == "base": res["base|m"] = P
        print(h, v, "done", flush=True)
    sv(f"kids_{h}", off=off, **res)
if PART == "nz":                                         # survey calibration as a factor per lens redshift (arXiv 2503.19441, table 1)
    from astropy.io import fits
    d = fits.open(os.path.join(REPO, "real_research/data/lensing_rar/klg1_kids_legacy/KiDS_Legacy_NS_unblind_final.fits"), memmap=True)[1].data[::400]
    zb = np.array(d["Z_B"], float); w = np.array(d["weight"], float); lo = np.array([.10, .42, .58, .71, .90, 1.14]); b = np.digitize(zb, lo[1:]); ok = (w > 0) & (zb > .1); zb, w, b = zb[ok], w[ok], b[ok]
    est = np.array([.335, .477, .587, .789, .940, 1.224]); dz = np.array([-2.6, 1.4, -.2, .8, -1.1, -5.4]) / 100; m = np.array([-2.3, -1.6, -1.1, 2.0, 3.0, 4.5]) / 100; zt = est - dz
    mean = np.array([np.average(zb[b == k], weights=w[b == k]) for k in range(6)]); print("weighted mean z_B", mean.round(3), "calibrated mean", zt.round(3), "n", len(zb)); zl = np.arange(.04, .95, .01); out = {}
    gh = np.polynomial.hermite_e.hermegauss(9); gw = gh[1] / gh[1].sum()
    for tag, sig, sgn, usem in (("K", .06, 1, 1), ("K_wide", .12, 1, 1), ("K_flip", .06, -1, 1), ("K_nom", .06, 1, 0)):
        sh = (est - sgn * dz) - mean; K = []; L = []
        for z0 in zl:
            s = (zb > z0 + .2) & (zb <= 1.2)
            if s.sum() < 20: K.append(np.nan); L.append(np.nan); continue
            sp = sinv(z0, zb[s]); zz = zb[s] + sh[b[s]]; st = sum(g * sinv(z0, zz + x * sig * (1 + zz)) for x, g in zip(gh[0], gw)); K.append((w[s] * sp * (1 + m[b[s]] * usem) * st).sum() / (w[s] * sp ** 2).sum() / 0.99); L.append((w[s] * sp * st).sum() / (w[s] * sp).sum())
        out[tag] = np.array(K); out["Lz"] = np.array(L) if tag == "K" else out["Lz"]
        print(tag, "factor on the prediction at z 0.1/0.2/0.3/0.4/0.5:", np.interp([.1, .2, .3, .4, .5], zl, out[tag]).round(4))
    sv("nz", zl=zl, **out)
if PART == "lcdm":
    import cld10_model as M; E = M.E; z, x, KT = kids(); nzf = ld("nz"); LzK = np.interp(z["z"], nzf["zl"], nzf["Lz"]); xx = np.geomspace(.01, 6, 1500); G = (1 + (xx / .15) ** 2) ** -1.0; G = np.where(xx > 1, (1 + 1 / .15 ** 2) ** -1.0 * xx ** -2.777, G); g = np.r_[0, np.cumsum(0.5 * (G[1:] * xx[1:] ** 2 + G[:-1] * xx[:-1] ** 2) * np.diff(xx))]; g /= np.interp(1, xx, g)
    def halo(mb, r5, zz):       # M500 with M_b(<R500) = 0.90 x 0.157 M500 (record's gas shape)
        rc = 3 * (70e3 / 3.0857e22) ** 2 * E["cosmo"].Ez(zz) ** 2 / (8 * math.pi * 6.674e-11) * 3.0857e22 ** 3 / 1.989e30; f = mb * g / (.9 * .157) - 500 * rc * 4 / 3 * math.pi * (xx * r5) ** 3; i = np.where((f[:-1] > 0) & (f[1:] <= 0) & (xx[1:] > .1))[0][-1]; return 500 * rc * 4 / 3 * math.pi * (xx[i] * r5) ** 3
    def pred(M5, zz, r, Lz, th=True):
        cc = E["concentration"].concentration(M5 * .7, "500c", zz, model="diemer19"); ds = E["nfw_model"](M5, cc, zz, "500c", r, False, 0.0, False); zz2 = round(round(zz / .02) * .02, 3)
        if th: M2, _, _ = E["mass_defs"].changeMassDefinition(M5 * .7, cc, zz, "500c", "200m"); ds = ds + E["hbias"].haloBias(M2, zz, "200m", model="tinker10") * E["ds_lin"](r, zz2)
        sg = E["profile_nfw"].NFWProfile(M=M5 * .7, c=cc, z=zz, mdef="500c").surfaceDensity(np.asarray(r) * 700.) * .7e-6; return ds / (1 - Lz * sg)
    out = {}; A = [c for c in E["A63"] if c["MGAS500"] > 0]; rH = E["dset"]("H_z1")[0]; fsK = ld("kids_0.672")["fs"]
    for h in (.672, .686):
        out[f"hsc|{h}"] = np.array([pred(halo(c["MGAS500"] * 1e11 * FOFF * (1 + M.mstar(c["M500cat"] * 1e13, c["cat_z"]) / (c["MGAS500"] * 1e11)) * F_ ** 1.5, c["R500_kpc"] / 1e3, c["cat_z"]), c["cat_z"], rH, c["Lz"]) for c in A for F_ in (M.F.qd(c["cat_z"], h),)])
        out[f"kids|{h}"] = np.array([pred(halo(float(x["Mgas500"][i]) * FOFF * (1 + fsK[i]) * M.F.qd(float(z["z"][i]), h) ** 1.5, float(x["R500"][i]), float(z["z"][i])), float(z["z"][i]), SUB.ravel(), LzK[i]).reshape(8, 5).mean(1) for i in range(len(z["z"]))]); print("lcdm", h, flush=True)
    sv("lcdm", **out)
