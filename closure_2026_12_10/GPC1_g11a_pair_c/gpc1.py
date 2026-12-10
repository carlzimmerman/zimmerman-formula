#!/usr/bin/env python3
"""GPC1 (FROZEN_CRITERIA.md, committed alone first): G11a gap pair C. The data and estimator assumptions behind the
fail: T1 covariance (decomposition on RAW11's raw stacks, model-free null calibration, C-AUG on B21's data vector),
T2 M* scatter / Eddington bias (Tweedie, sigma measured against DESI DR1 masses on disk), T3 hot CGM on the
registered chain. Form B (ISO1's chain, R6cX, CENTRAL) and LCDM (LFX1's L0) like for like.
    nice -n 15 python3 -I -B gpc1.py   -> gpc1.json / gpc1.out
Information only: adopts nothing, changes no gate word. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Cold dark energy is a gravitating field component. No network."""
import json, math, os, sys, time, zipfile, io, contextlib, resource, builtins
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.stats import chi2 as CHI2
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter1d
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
ISO = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection")
RAWD = os.path.join(REPO, "closure_2026_12_09", "RAW11_g11a_raw_kids")
LFX = os.path.join(REPO, "closure_2026_12_08", "LFX1_like_for_like_fail_ledger")
G11R = os.path.join(REPO, "closure_2026_12_09", "G11R1_g11a_grader_reconciliation")
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
DESI = os.path.join(REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits")
T0 = time.time(); LOG = []; RES = dict(lane="GPC1", checks={}, sigma={}, null={}, kappa={}, cells={}, raw={}, words={}, info={})
FOOTS = ("canonical", "alt")
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def jd(o):
    if hasattr(o, "tolist"): return o.tolist()
    if isinstance(o, (np.floating, np.integer)): return float(o)
    if isinstance(o, np.bool_): return bool(o)
    return str(o)
def save():
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, "gpc1.json"), "w"), indent=1, default=jd)
    open(os.path.join(HERE, "gpc1.out"), "w").write("\n".join(LOG) + "\n")
def rss_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9      # macOS: bytes
def guard(tag):
    g = rss_gb(); P(f"  [mem {tag}] peak RSS {g:.2f} GB  [{time.time() - T0:.0f} s]")
    if g > 4.0: P("peak RSS over 4 GB: stop (criteria section 4)"); RES["words"] = {f: "NOT EVALUABLE" for f in FOOTS}; save(); sys.exit(1)
def chk(name, ok, **kw):
    RES["checks"][name] = dict(pass_=bool(ok), **kw); P(f"CHECK {name}: {'PASS' if ok else 'FAIL'} {json.dumps(kw, default=jd)}")
P("GPC1. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing; changes no gate word.")

# ======================================================================== T2 inputs: sigma from DESI, the pool density
LN = np.load(os.path.join(DATA, "lr_lenses.npz")); NL = len(LN["ra"])
d = fits.open(DESI, memmap=True)[1].data
gRA, gDE = (np.asarray(d[k], "f8") for k in ("RA", "DEC")); gZAF = np.asarray(d["Z_ASSIGNED_FLAG"]).astype(np.int64)
gLM = np.asarray(d["LOGMSTAR"], "f8"); gSPEC = np.isin(gZAF, (0, -1)); del d
def unitvec(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec); return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]
ch1 = 2 * math.sin(math.radians(1.0 / 3600) / 2)
dd, gi = cKDTree(unitvec(gRA, gDE)).query(unitvec(LN["ra"], LN["dec"]), k=1, distance_upper_bound=ch1)
hit = np.isfinite(dd); gidx = np.where(hit, gi, 0)
ok = hit & gSPEC[gidx] & (gLM[gidx] > 0)
diff = LN["logM"][ok] - gLM[gidx[ok]]
mad = float(np.median(np.abs(diff - np.median(diff)))) * 1.4826
SIG_P = mad / math.sqrt(2); SIG_U = mad
RES["sigma"] = dict(n_matched=int(hit.sum()), n_used=int(ok.sum()), median_offset=float(np.median(diff)), nmad=mad, primary=SIG_P, upper=SIG_U,
                    sd=float(np.std(diff)))
P(f"T2 sigma: {int(ok.sum()):,} W10 lenses with a DESI DR1 spectroscopic mass; logM_KiDS - LOGMSTAR_DESI median {np.median(diff):+.3f}, "
  f"NMAD {mad:.3f} (sd {np.std(diff):.3f}) -> sigma PRIMARY {SIG_P:.3f}, upper {SIG_U:.3f}")
del gRA, gDE, gZAF, gLM, gSPEC
HB = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample.fits"), memmap=True); b = HB[1].data
HL = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True); Lp = HL[1].data
r_ = np.array(b["MAG_AUTO_CALIB"], "f8"); z_ = np.array(b["zphot_ANNz2"], "f8"); masked = np.array(b["masked"]).astype(np.int64)
lM_ = np.array(Lp["MASS_MED"], "f8") + 0.15
del b, Lp; HB.close(); HL.close()
pool = (r_ < 20) & (z_ > 0.1) & (z_ < 0.5) & (masked == 0) & np.isfinite(lM_) & (lM_ > 7)
XE = np.arange(6.5, 12.8001, 0.01); XC = 0.5 * (XE[1:] + XE[:-1])
def dlnp_of(sample):
    h, _ = np.histogram(sample, XE); hs = gaussian_filter1d(h.astype(float), 5.0) + 1e-3     # 0.05 dex kernel
    return np.gradient(np.log(hs), XC)
DLNP = dlnp_of(lM_[pool]); RES["sigma"]["pool_n"] = int(pool.sum())
def tweedie(x, sig, sign=1.0): return sign * sig ** 2 * np.interp(x, XC, DLNP)
P(f"pool (ISO1's parent selection): {int(pool.sum()):,} galaxies; Tweedie shift at log M* 10.0 / 10.5 / 10.9 (PRIMARY): "
  + ", ".join(f"{tweedie(x, SIG_P):+.3f}" for x in (10.0, 10.5, 10.9)))
# K1 Tweedie on a planted population
rng = np.random.default_rng(20261210)
xt = rng.choice(lM_[pool], 400000) + rng.uniform(-0.005, 0.005, 400000); xo = xt + rng.normal(0, 0.2, len(xt))
Dpl = dlnp_of(xo); dev = 0.0
for lo in np.arange(9.8, 11.1, 0.1):
    m = (xo >= lo) & (xo < lo + 0.1); xm = xo[m].mean()
    dev = max(dev, abs((xt[m].mean() - xm) - 0.04 * np.interp(xm, XC, Dpl)))
chk("K1_tweedie_planted", dev <= 0.02, max_dev=dev)
del r_, z_, masked, xt, xo
LDLT = {"P": tweedie(LN["logM"], SIG_P), "U": tweedie(LN["logM"], SIG_U), "E1": tweedie(LN["logM"], 0.1),
        "E2": tweedie(LN["logM"], 0.2), "E3": tweedie(LN["logM"], 0.3), "M": tweedie(LN["logM"], SIG_P, -1.0), "Z": np.zeros(NL)}
SIGS = {"P": (SIG_P, 1.0), "U": (SIG_U, 1.0), "E1": (0.1, 1.0), "E2": (0.2, 1.0), "E3": (0.3, 1.0), "M": (SIG_P, -1.0), "Z": (0.0, 1.0)}
for k, v in LDLT.items():
    if k != "Z": P(f"  lens shift {k}: median {np.median(v):+.4f}, bins 1-4 median " + ", ".join(
        f"{np.median(v[(LN['logM'] >= lo) & (LN['logM'] < hi)]):+.3f}" for lo, hi in ((8.5, 10.3), (10.3, 10.6), (10.6, 10.8), (10.8, 11.0))))
guard("T2 inputs")

# ======================================================================== the harness (ISO1's build) and LCDM's defs (LFX1)
src = open(os.path.join(ISO, "iso1_g11a.py")).read(); cut = src.index("# ---------------- reproduction with the old inputs (main mode only)")
I3 = {"__file__": os.path.join(ISO, "iso1_g11a.py"), "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [I3["__file__"], "main"]
exec(compile(src[:cut], I3["__file__"], "exec"), I3); sys.argv = _a; I3["LOG"].clear()
SRC_P0 = I3["SRC_P"]; LN_NEW = I3["LN_NEW"]; NEW_NB = os.path.join(ISO, "iso1_nb_iso.npz"); assert SRC_P0.count(LN_NEW) == 1
WG_OLD = 'wgM=np.bincount(np.clip(np.floor((lmG[m] - 9.6) / 0.1)'; assert SRC_P0.count(WG_OLD) == 1
PATCH = ("; import builtins as _GB; lmG0 = lmG.copy(); _xt = lmS + _GB.GPC_DLT[_MK]; "
         "lmG = np.log10(10 ** _xt * (1 + 10 ** (-0.69 * _xt + 6.63)) + _GB.GPC_FHOT * 10 ** _xt)")
LSRC = open(os.path.join(LFX, "lfx1_g11a.py")).read()
L_A = LSRC.index('H0, rhoc, MO, mstar_of_mgal = NS["H0"]'); L_B = LSRC.index("# K0(a'): the rebuilt L0")
LSEG = LSRC[L_A:L_B]
def build_cell(key, fhot):
    """key: None = ISO1's unpatched build; else the lens shift name (Z, P, U, E1-3, M). fhot: hot gas x M*."""
    if key is None:
        I3["SRC_P"] = SRC_P0
    else:
        builtins.GPC_DLT = LDLT[key]; builtins.GPC_FHOT = float(fhot)
        I3["SRC_P"] = SRC_P0.replace(LN_NEW, LN_NEW + PATCH).replace(WG_OLD, WG_OLD.replace("lmG[m]", "lmG0[m]"))
    with contextlib.redirect_stdout(io.StringIO()):
        NS = I3["build"](NEW_NB, np.ones(NL, bool))
    I3["SRC_P"] = SRC_P0
    if key is not None:                                   # neighbours: each MJ grid mass through the same map
        sig, sgn = SIGS[key]; MJ0 = NS["MJ"].copy(); Ms = np.array([NS["mstar_of_mgal"](m) for m in MJ0]); x = np.log10(Ms)
        xt = x + tweedie(x, sig, sgn) if sig > 0 else x
        NS["MJ"] = 10 ** xt * (1 + 10 ** (-0.69 * xt + 6.63)) + fhot * 10 ** xt
        if sig == 0 and fhot == 0: NS["MJ"] = MJ0                 # K2 path: exact identity on the neighbour grid
    G = {"NS": NS, "np": np, "math": math, "brentq": brentq, "MUT": False}
    exec(compile(LSEG, "lfx1_g11a.py", "exec"), G)
    return NS
def formB(NS, f, sup="R6cX"): return NS["assemble"](NS["components"]("B", f, 3, "central", sup), a="a1", cF=0.013)
def lcdm(NS, f): return NS["assemble"](NS["components"]("L", f, 2, "central"), a="a1", cF=0.013)

NS0 = build_cell(None, 0.0)
GROUPS = list(NS0["GROUPS"]); GIDX = NS0["GIDX"]; ALLIDX = NS0["ALLIDX"]; COVB = NS0["COV"]; dB21 = NS0["dvec"]; RR = NS0["RR"]
P(f"harness: ISO1 build (W1 counts, 181,477 lenses), KRR1 KA pass {NS0['KA_OK']}  [{time.time() - T0:.0f} s]")
NPATCH = 200
def hart(p): return (NPATCH - p - 2) / (NPATCH - 1)
def grade(model, d, C, hartlap=False, dof=None):
    out = {}; okk = True; hf = 1.0
    for g in GROUPS:
        ix = GIDX[g]; hf = hart(len(ix)) if hartlap else 1.0
        Ci = np.linalg.inv(C[np.ix_(ix, ix)]) * hf; m = model[ix]; w = m @ Ci @ m
        A = float(m @ Ci @ d[ix] / w); s = float(1 / math.sqrt(w)); p = abs(A - 1) <= 2 * s; okk &= p
        out[g] = dict(A=A, sigma=s, logA=float(math.log10(A)) if A > 0 else float("nan"), nsig=float((A - 1) / s), pass_=bool(p))
    ix = ALLIDX; r = d[ix] - model[ix]; c2 = float(r @ np.linalg.solve(C[np.ix_(ix, ix)], r)) * (hart(len(ix)) if hartlap else 1.0)
    n = len(ix) if dof is None else dof; pv = float(CHI2.sf(c2, n))
    out.update(chi2=c2, n=n, p=pv, groups_pass=bool(okk), chi2_pass=bool(pv >= 0.01), pass_=bool(okk and pv >= 0.01)); return out
INNER = [np.array([bb * 15 + i for i in range(15) if 0.08 <= RR[i] <= 0.45]) for bb in range(4)]
def levels(model, dd_, C):
    lam = np.ones(60)
    for bb in range(4):
        ix = INNER[bb]; Ci = np.linalg.inv(C[np.ix_(ix, ix)]); m = model[ix]; lam[bb * 15:(bb + 1) * 15] = float(m @ Ci @ dd_[ix]) / float(m @ Ci @ m)
    return lam
def grade_S(model, dd_, C, hartlap=True):
    lam = levels(model, dd_, C); g = grade(model, dd_ / lam, C / np.outer(lam, lam), hartlap=hartlap, dof=len(ALLIDX) - 4)
    g["lambda"] = [float(lam[bb * 15]) for bb in range(4)]; return g
def gline(g): return " ".join(f"{k} {g[k]['logA']:+.3f}({g[k]['nsig']:+.1f}s){'' if g[k]['pass_'] else '*'}" for k in GROUPS) + \
    f" | chi2 {g['chi2']:.2f}/{g['n']} p {g['p']:.2g} -> {'PASS' if g['pass_'] else 'FAIL'}"
def gsum(g):
    o = {k: dict(logA=g[k]["logA"], nsig=g[k]["nsig"], pass_=g[k]["pass_"]) for k in GROUPS}
    o.update({k: g[k] for k in ("chi2", "n", "p", "groups_pass", "chi2_pass", "pass_")})
    if "lambda" in g: o["lambda"] = g["lambda"]
    return o

# ---------------- K0: ISO1 199.1 / 195.8; KRR1 grade identity; LFX1 L0
ISOJ = json.load(open(os.path.join(ISO, "iso1_g11a.json"))); LFJ = json.load(open(os.path.join(LFX, "lfx1_g11a.json")))
G11J = json.load(open(os.path.join(G11R, "g11r1.json")))
VB, VL = {}, {}
for f in FOOTS:
    VB[f] = formB(NS0, f); VL[f] = lcdm(NS0, f)
    g = grade(VB[f], dB21, COVB); ref = ISOJ["regrade"][f"R6cX|{f}"]["CENTRAL"]["chi2"]; rel = abs(g["chi2"] / ref - 1)
    gk = NS0["grade"](VB[f]); idn = abs(gk["chi2"] - g["chi2"]) + max(abs(gk[k]["logA"] - g[k]["logA"]) for k in GROUPS)
    chk(f"K0_ISO1|{f}", rel <= 1e-9 and idn <= 1e-9, chi2=g["chi2"], ref=ref, rel=rel, krr1_grade_identity=idn)
    lv = np.asarray(LFJ["L0_central_model"][f]); dl = float(np.max(np.abs(VL[f] / lv - 1))); gl = grade(VL[f], dB21, COVB)
    refl = LFJ["runs"][f"L0|{f}"]["CENTRAL"]["chi2"]
    chk(f"K0_LFX1_L0|{f}", dl <= 1e-9 and abs(gl["chi2"] / refl - 1) <= 1e-9, max_rel_vec=dl, chi2=gl["chi2"], ref=refl)
P(f"models built  [{time.time() - T0:.0f} s]"); save(); guard("harness")

# ======================================================================== T1: raw stacks, nulls, kappa, C-AUG
def member(path, name):
    z = zipfile.ZipFile(path); info = z.getinfo(name + ".npy"); assert info.compress_type == zipfile.ZIP_STORED
    with open(path, "rb") as fh:
        fh.seek(info.header_offset); hdr = fh.read(30); nlen = int.from_bytes(hdr[26:28], "little"); elen = int.from_bytes(hdr[28:30], "little")
        fh.seek(info.header_offset + 30 + nlen + elen)
        ver = np.lib.format.read_magic(fh); shape, fo, dt = (np.lib.format.read_array_header_1_0 if ver == (1, 0) else np.lib.format.read_array_header_2_0)(fh); doff = fh.tell()
    return np.memmap(path, dtype=dt, mode="r", offset=doff, shape=shape, order="F" if fo else "C")
def small(path, name): return np.array(member(path, name))
def reps_of(Sx):
    tot = Sx.sum(-2); loo = tot[..., None, :] - Sx
    return np.concatenate([tot[None], np.moveaxis(loo, -2, 0)], 0)
def jk_cov(reps):
    x = reps[1:]; mu = x.mean(0); return (NPATCH - 1) / NPATCH * (x - mu).T @ (x - mu)
def load_raw(lab):
    sp = os.path.join(RAWD, "raw", f"raw11_stage_{lab}.npz")
    V = [str(x) for x in small(sp, "VARS")]; v = V.index("A|0.2|pt|none")
    lb, rb, lp, rp, KG = small(sp, "lbin"), small(sp, "rbin"), small(sp, "patch"), small(sp, "rpatch"), float(small(sp, "KG2SUN"))
    def grp(arr, bins, patches):
        okb = bins >= 0; idx = bins[okb] * NPATCH + patches[okb]; out = np.zeros((arr.shape[0], 4 * NPATCH, 15))
        for k in range(arr.shape[0]):
            a = arr[k][okb]
            for j in range(15): out[k, :, j] = np.bincount(idx, weights=a[:, j], minlength=4 * NPATCH)
        return out.reshape(arr.shape[0], 4, NPATCH, 15)
    Lm = member(sp, "L"); SL = grp(np.array(Lm[v]), lb, lp); del Lm
    Rm = member(sp, "Rn"); SR = grp(np.array(Rm[v]), rb, rp); del Rm
    Cm = member(sp, "CON"); CON0 = grp(np.array(Cm[0])[None], lb, lp)[0]; del Cm
    NLp = np.bincount(lb[lb >= 0] * NPATCH + lp[lb >= 0], minlength=4 * NPATCH).reshape(4, NPATCH).astype(float)
    NRp = np.bincount(rb * NPATCH + rp, minlength=4 * NPATCH).reshape(4, NPATCH).astype(float)
    def reps(comp, rand=True, boost=True):
        L_ = reps_of(SL); R_ = reps_of(SR)
        nl = np.concatenate([NLp.sum(1)[None], (NLp.sum(1)[:, None] - NLp).T], 0)[:, :, None]
        nr = np.concatenate([NRp.sum(1)[None], (NRp.sum(1)[:, None] - NRp).T], 0)[:, :, None]
        with np.errstate(divide="ignore", invalid="ignore"):
            eL = L_[:, comp] / L_[:, 2] * KG; eR = R_[:, comp] / R_[:, 2] * KG; B = (L_[:, 2] / nl) / (R_[:, 2] / nr)
        return np.nan_to_num(((B if boost else 1.0) * eL - (eR if rand else 0.0)).reshape(NPATCH + 1, 60))
    rt = reps(0); rx = reps(1)
    with np.errstate(divide="ignore", invalid="ignore"):
        rr = np.nan_to_num((reps_of(CON0) / reps_of(SL[2]) * KG).reshape(NPATCH + 1, 60))
    return dict(d=rt[0], Ct=jk_cov(rt), x=rx[0], Cx=jk_cov(rx), rot=rr[0], Crot=jk_cov(rr))
RAW = {}
for lab in ("K1000", "LEGACY"):
    RAW[lab] = load_raw(lab); P(f"[{lab}] raw stack loaded (tangential, cross, rotated; 200-patch jackknife)  [{time.time() - T0:.0f} s]"); guard(lab)
# K0 G11R1 W4
for f in FOOTS:
    g = grade_S(VB[f], RAW["K1000"]["d"], RAW["K1000"]["Ct"]); ref = G11J["walk"][f"K1000|D7_as_published|{f}"]["W4"]["chi2"]
    chk(f"K0_G11R1_W4|{f}", abs(g["chi2"] / ref - 1) <= 1e-8, chi2=g["chi2"], ref=ref)
# kappa_b (data only) and the nulls
def chi0(v, C, hartlap): ix = ALLIDX; c2 = float(v[ix] @ np.linalg.solve(C[np.ix_(ix, ix)], v[ix])) * (hart(len(ix)) if hartlap else 1.0); return c2, float(CHI2.sf(c2, len(ix)))
EAUG, J = {}, {}
for lab, R in RAW.items():
    kap = np.ones(60)
    for bb in range(4):
        ix = INNER[bb]; Ci = np.linalg.inv(COVB[np.ix_(ix, ix)]); dr = R["d"][ix]
        kap[bb * 15:(bb + 1) * 15] = float(dr @ Ci @ dB21[ix]) / float(dr @ Ci @ dr)
    RES["kappa"][lab] = [float(kap[bb * 15]) for bb in range(4)]
    CBs = COVB / np.outer(kap, kap)
    nl = {}
    for vn in ("x", "rot"):
        for cn, C, h in (("jk_tangential", R["Ct"], True), ("jk_own", R["Cx"] if vn == "x" else R["Crot"], True), ("B21_over_kappa2", CBs, False)):
            c2, pv = chi0(R[vn], C, h); nl[f"{vn}|{cn}"] = dict(chi2=c2, p=pv)
    RES["null"][lab] = nl
    sr = np.sqrt(np.diag(R["Crot"])) * kap; sb = np.sqrt(np.diag(COVB)); inn = np.concatenate(INNER)
    j1v = float(np.median(sr[inn] / sb[inn])); st = np.sqrt(np.diag(R["Ct"])) * kap
    E = np.outer(kap, kap) * (R["Ct"] - R["Crot"]); E = 0.5 * (E + E.T); w, U = np.linalg.eigh(E); E = (U * np.clip(w, 0, None)) @ U.T
    EAUG[lab] = E
    J[lab] = dict(J1_ratio=j1v, J1=bool(0.8 <= j1v <= 1.25), J2_p=nl["x|jk_tangential"]["p"], J2=bool(0.01 <= nl["x|jk_tangential"]["p"] <= 0.99),
                  sig_ratio_jk_over_B21=[float(np.median((st / sb)[GIDX[g]])) for g in GROUPS],
                  sig_ratio_rot_over_B21=[float(np.median((sr / sb)[GIDX[g]])) for g in GROUPS],
                  sig_ratio_aug_over_B21=[float(np.median((np.sqrt(np.diag(COVB + E)) / sb)[GIDX[g]])) for g in GROUPS])
    P(f"[{lab}] kappa_b {np.round(RES['kappa'][lab], 3).tolist()}; nulls: " + "; ".join(f"{k} chi2 {v['chi2']:.1f} p {v['p']:.3f}" for k, v in nl.items()))
    P(f"[{lab}] J1 median kappa sigma_rot / sigma_B21 (0.08-0.45 Mpc) {j1v:.3f} -> {J[lab]['J1']}; J2 cross under tangential jk p {J[lab]['J2_p']:.3f} -> {J[lab]['J2']}")
    P(f"[{lab}] sigma ratios per group (G100..G3M): jk/B21 {np.round(J[lab]['sig_ratio_jk_over_B21'], 2).tolist()}, rot/B21 "
      f"{np.round(J[lab]['sig_ratio_rot_over_B21'], 2).tolist()}, AUG/B21 {np.round(J[lab]['sig_ratio_aug_over_B21'], 2).tolist()}")
RES["info"]["J"] = J; AUG_OK = J["K1000"]["J1"] and J["K1000"]["J2"]
P(f"C-AUG (K1000) ALLOWED: {AUG_OK}")
COVS = {"REG": COVB, "AUG": COVB + EAUG["K1000"], "AUG_LEG": COVB + EAUG["LEGACY"]}
# K1 planted, K2 E x 0, MUTATE E x 4
ix1 = GIDX["G1M"]
for f in FOOTS:
    pl = VB[f].copy(); pl[ix1] *= 10 ** 0.1; dev = 0.0
    for C in (COVB, COVS["AUG"], RAW["K1000"]["Ct"]):
        g = grade(VB[f], pl, C); dev = max(dev, abs(g["G1M"]["logA"] - 0.1), *[abs(g[k]["logA"]) for k in GROUPS if k != "G1M"])
    g = grade_S(VB[f], pl, RAW["K1000"]["Ct"]); dev = max(dev, abs(g["G1M"]["logA"] - 0.1))
    chk(f"K1_planted_G1M|{f}", dev <= 1e-6, max_dev=dev)
    gz = grade(VB[f], dB21, COVB + 0 * EAUG["K1000"]); g0 = grade(VB[f], dB21, COVB)
    chk(f"K2_Ex0|{f}", abs(gz["chi2"] - g0["chi2"]) <= 1e-9, d=abs(gz["chi2"] - g0["chi2"]))
    g4 = grade(VB[f], dB21, COVB + 4 * EAUG["K1000"]); ga = grade(VB[f], dB21, COVS["AUG"])
    chk(f"MUTATE_Ex4_bites|{f}", abs(g4["chi2"] - ga["chi2"]) > 1.0, aug=ga["chi2"], x4=g4["chi2"])
# T1(a) decomposition (form B W1 and LCDM L0 on the raw stacks)
for lab, R in RAW.items():
    for f in FOOTS:
        for side, m in (("B", VB[f]), ("L", VL[f])):
            o = {"raw_B21cov_abs (W3r)": grade(m, R["d"], COVB), "raw_B21cov_levels (W3)": grade_S(m, R["d"], COVB, hartlap=False),
                 "raw_jk_abs_Hartlap (W-A)": grade(m, R["d"], R["Ct"], hartlap=True), "raw_jk_levels_Hartlap (W4)": grade_S(m, R["d"], R["Ct"]),
                 "raw_jk_levels_noHartlap": grade_S(m, R["d"], R["Ct"], hartlap=False)}
            RES["raw"][f"{lab}|{f}|{side}"] = {k: gsum(v) for k, v in o.items()}
            for k, v in o.items(): P(f"  T1a [{lab}|{f}|{side}] {k}: {gline(v)}")
save()
del RAW; guard("T1")

# ======================================================================== T2 / T3 cells on B21's data
CELLS = [("base", None, 0.0, True), ("K2_sigma0", "Z", 0.0, True), ("EDD_P", "P", 0.0, True), ("EDD_U", "U", 0.0, True),
         ("EDD_0.1", "E1", 0.0, True), ("EDD_0.2", "E2", 0.0, True), ("EDD_0.3", "E3", 0.0, True), ("MUT_EDD_flip", "M", 0.0, True),
         ("HOT_0.5", "Z", 0.5, False), ("HOT_1", "Z", 1.0, False), ("HOT_2", "Z", 2.0, False),
         ("EDD_P+HOT_0.5", "P", 0.5, False), ("EDD_P+HOT_1", "P", 1.0, False)]
MV = {}
for name, key, fh, dol in CELLS:
    NS = NS0 if key is None else build_cell(key, fh); MV[name] = {}
    for f in FOOTS:
        mb = VB[f] if key is None else formB(NS, f); MV[name][(f, "B")] = mb
        if dol: MV[name][(f, "L")] = VL[f] if key is None else lcdm(NS, f)
        r = {}
        for side in (("B", "L") if dol else ("B",)):
            m = MV[name][(f, side)]
            for cn, C in COVS.items():
                g = grade(m, dB21, C); r[f"{side}|{cn}"] = gsum(g); P(f"  [{name}|{f}|{side}|{cn}] {gline(g)}")
        # R_3 m / p on any form B pass under an allowed covariance
        for cn in ("REG", "AUG"):
            if r[f"B|{cn}"]["pass_"]:
                for sv in ("R6mX", "R6pX"):
                    g = grade(formB(NS, f, sv), dB21, COVS[cn]); r[f"B|{cn}|{sv}"] = gsum(g); P(f"    R_3 {sv}: {gline(g)}")
        RES["cells"][f"{name}|{f}"] = r
    if NS is not NS0:
        NS["_cache"].clear(); NS.clear(); del NS
    import gc; gc.collect()                                    # D1: memory only, no number changes
    save(); guard(name)
for f in FOOTS:
    c0 = RES["cells"][f"base|{f}"]; ck = RES["cells"][f"K2_sigma0|{f}"]
    chk(f"K2_sigma0_identity|{f}", all(abs(ck[k]["chi2"] - c0[k]["chi2"]) <= 1e-9 for k in c0), d=max(abs(ck[k]["chi2"] - c0[k]["chi2"]) for k in c0))
    dp = RES["cells"][f"EDD_P|{f}"]["B|REG"]["G1M"]["logA"] - c0["B|REG"]["G1M"]["logA"]
    dm = RES["cells"][f"MUT_EDD_flip|{f}"]["B|REG"]["G1M"]["logA"] - c0["B|REG"]["G1M"]["logA"]
    chk(f"MUTATE_tweedie_flip_bites|{f}", dp * dm < 0 and abs(dm) > 1e-3, d_primary=dp, d_flipped=dm)

# ======================================================================== words
CTRL = all(v["pass_"] for k, v in RES["checks"].items())
def word_for(f, side):
    if not CTRL: return "NOT EVALUABLE", {}
    covs = ["REG"] + (["AUG"] if AUG_OK else [])
    def passes(cell, cn):
        r = RES["cells"][f"{cell}|{f}"]; k = f"{side}|{cn}"
        if k not in r or not r[k]["pass_"]: return False
        if side == "L": return True
        return all(r.get(f"B|{cn}|{sv}", {}).get("pass_", False) for sv in ("R6mX", "R6pX"))
    data_cells = ["base", "EDD_P", "EDD_U"]
    closes = [(c, cn) for c in data_cells for cn in covs if passes(c, cn) and not (c == "base" and cn == "REG")]
    hot = [] if side == "L" else [(c, cn) for c in ("HOT_0.5", "HOT_1", "EDD_P+HOT_0.5", "EDD_P+HOT_1") for cn in covs if passes(c, cn)]
    b0 = RES["cells"][f"base|{f}"][f"{side}|REG"]; mv = []
    for c in data_cells:
        for cn in covs:
            if c == "base" and cn == "REG": continue
            r = RES["cells"][f"{c}|{f}"][f"{side}|{cn}"]
            mv.append(dict(cell=c, cov=cn, dG1M_toward0=abs(b0["G1M"]["logA"]) - abs(r["G1M"]["logA"]), chi2_ratio=r["chi2"] / b0["chi2"]))
    moved = any(x["dG1M_toward0"] >= 0.02 or x["chi2_ratio"] <= 0.8 for x in mv)
    w = "CLOSES" if closes else ("PARTIAL" if (hot or moved) else "DOES NOT MOVE")
    return w, dict(closes=closes, hot_passes=hot, moves=mv, moved=moved)
for f in FOOTS:
    for side in ("B", "L"):
        w, det = word_for(f, side); RES["words"][f"{f}|{side}"] = dict(word=w, **det)
        P(f"WORD G11a-DATA [{f}] {'form B' if side == 'B' else 'LCDM'}: {w}  closes {det.get('closes')} hot {det.get('hot_passes')} moved {det.get('moved')}")
P(f"done [{time.time() - T0:.0f} s], peak RSS {rss_gb():.2f} GB. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED.")
save()
