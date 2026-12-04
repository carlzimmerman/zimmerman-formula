#!/usr/bin/env python3
"""MWD1 design B: the run code of the frozen pre-registration (FROZEN_CRITERIA.md sha256 44fc61c4...afaf; DEPARTURES.md
C1-C9). Written before any row of design B's sample existed. The frozen files are hashed here and never edited.

kappa = 1/2 and the share 5.41 FITTED; footings never pooled; not theory closed. Self-built only; not blind to SB1's
curve; expected word LEVEL (preference chance about 0.14-0.18). The word is INFORMATION beside SB1's. Adopts nothing.

Steps, in the order of criteria section 9 (each writes run/<step>.out and run/<step>.json; bulky star tables go to
--work-dir, outside the repo; external paths come from the CLI or MWD1_EXT; only basenames and sha256 prefixes are printed):

  --zhang-index [--watch]  Zhang+23 positional index: every row with |b| < 16 deg, one .npz next to each finished HDF5
                           (a file counts as finished when the downloader's log prints its OK line); resumable
  --xmatch                 DR4 chunk files x Zhang index (J2017.5 -> J2016.0 with the DR4 proper motion, 0.5 arcsec,
                           nearest, a Zhang star claimed twice keeps the nearer); pmra / pmdec are read for the
                           propagation only and are not written; radial_velocity is not read at all
  --gate-g1                distance scale (criteria 6, G1); reads no velocity
  --gate-g2                known-answer mock on the real positions (criteria 6, G2; C8); reads no velocity
  --twins                  T1-T4 on the real positions (criteria 6); reads no velocity
  --curve                  reads DR4 pmra, pmdec, radial_velocity for the first time; refuses unless the G1, G2 and twin
                           outputs are already written
  --brackets               every bracket, FRAGILE variant and the random-only variant (criteria 7)
  --build-file             mwd1_dr4_mwb1.json (MWB1 schema), one file per FRAGILE bracket, the random-only variant
  --score                  LFL1 and MWB1 unchanged, as subprocesses, each file scored once; gates applied to the word;
                           post hoc odds of odds/mwd1_odds.py (information)
Before any data: --r1 (code-path rehearsal on SB1's own input, C9), --g2-rehearsal and --twins-rehearsal (on a STAND-IN:
SB1's Ou+24 sample positions and errors; the frozen G2 and twins run on the real positions later).
"""
import argparse, glob, hashlib, importlib.util, json, math, os, re, shutil, subprocess, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "2"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", ".."))
OUT = HERE                            # outputs; --out-dir moves them (smoke tests)
EXT = os.environ.get("MWD1_EXT") or os.path.normpath(os.path.join(REPO, "..", "_external_data"))


def rp(*p):
    return os.path.join(REPO, *p)


CRITERIA = os.path.join(LANE, "FROZEN_CRITERIA.md")
CRITERIA_SHA = "44fc61c4ac9753b79bd7eabea36f192594f8b9bd3794175c0c328c9a1ebcafaf"
DEPARTURES = os.path.join(LANE, "DEPARTURES.md")
SB1_PY = rp("closure_2026_11_25/SB1_self_built_dr4_curve/sb1_curve_a2.py")
SB1_SHA = "4b431be25cfdf0e84a4327b8faf38b35d69234ff1fc45fed66640d52a337ecfa"
SB1_JSON = rp("closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr4.json")
BUDGET_PY = os.path.join(LANE, "map/mwd1_budget.py")
BUDGET_SHA = "5c89514f5c1f7b0cd125ddd490e5927d079165d7f9269ce781a06d0d863b6923"
LFL1_PY = rp("closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py")
MWB1_PY = rp("closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py")
MWB1_SHA = "661cc415916148558b59ecbcf371cb5e79f9b86228614ce4702bef7ee962f6dd"
ODDS_PY = os.path.join(LANE, "odds/mwd1_odds.py")
DIAG_FILE = rp("dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/diag_h_fit_lt_34p5/sb1_dr4_mwb1.json")

# ------------------------------------------------------------------ frozen numbers (criteria sections 2-7)
SEED = 20261203                       # section 4: bootstrap seed (the MC shares the generator, in SB1's order)
NBOOT, NMC = 100, 50
RMIN, BINW, NMIN = 6.0, 0.5, 20       # bins widened outward until each holds >= 20 stars
HNU = 3.0
HFIT_RMAX, HFIT_NMIN = 27.5, 20       # repair 1
RSCORE = 27.5                         # only bins with R <= 27.5 kpc are passed to the scorers
VZ_MAX, ZMAX, TAN6, WEDGE = 100.0, 1.0, math.tan(math.radians(6.0)), 30.0
FEH_MIN, LOGG_LO, LOGG_HI, BPRP_MIN = -0.6, 0.0, 2.2, 1.0
QF_MAX, SNR_MIN = 8, 5.0
XM_ARCSEC, XM_DT_YR = 0.5, 1.5
G1_SNR, G1_LO, G1_HI, G1_NMIN = 10.0, 0.97, 1.03, 100
G2_SIG0, G2_SCALE, G2_PHI2, G2_ZR, G2_HNU, G2_NREAL = 35.0, 20.0, 0.5, 0.6, 3.0, 20
G2_H_TRUE = G2_SCALE / 2.0            # sigma_R^2 ~ exp(-2 R / 20 kpc) -> h = 10 kpc exactly
# AMENDMENT A1 (owner 2026-12-04 "Amend G2 first"; AMENDMENT_A1.md sha256 2865f411...534f): G2' sets A (calibration) and B (test)
G2A_NREAL, G2B_OFFSET, G2A_MIN_POOL = 50, 500, 30
AMEND_PATH = os.path.join(LANE, "AMENDMENT_A1.md")
AMEND_SHA = "2865f4115fb9353eb6108c5b4ebfca603c52c56e99a2749c757939d0eb34534f"
AMEND2_PATH = os.path.join(LANE, "AMENDMENT_A2.md")
AMEND2_SHA = "6e91bdd3ca4416e14e36215609213805e4e3d64dffb4dc03acd7b9ebec239f1f"
G1A_EDGES = [0.0, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.5, 5.0, float("inf")]   # A2.3, Zhang parallax in mas
DIAG_RND = rp("dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/diag_h_fit_lt_34p5/sb1_dr4_mwb1_random_only.json")
ZONES = [(6.0, 10.0, "6-10"), (10.0, 15.0, "10-15"), (15.0, 22.0, "15-22"), (22.0, 27.5, "22-27.5"), (27.5, 1e9, ">27.5")]   # map/BUDGET.md section 4
FREE_GB_MIN = 150.0
MAX_WORKERS = 6
FILE_ID = "MWD1 design B self-built (Gaia DR4 RVS giants, Zhang+23 XP distances)"
WORD_LINE = "self-built only; not blind to SB1's curve; expected word LEVEL (preference chance about 0.14-0.18)"
PARAM_LINES = ["form B: none fitted to a rotation curve;", "the predicted halo: none fitted to a rotation curve (best of four preset masses);",
               "both minimise the same census baryon scale;", "MWB1's NFW: two parameters fitted to DR3."]

XM_COLS = ["source_id", "ra", "dec", "l", "b", "parallax", "parallax_error", "tentative_parallax_bias", "pmra", "pmdec",
           "pmra_error", "pmdec_error", "pmra_pmdec_corr", "radial_velocity_error", "phot_g_mean_mag", "phot_bp_mean_mag",
           "phot_rp_mean_mag", "ruwe", "logg", "mh", "distance_gspphot"]          # radial_velocity is NOT in this list
XM_NOT_WRITTEN = ("pmra", "pmdec")      # read for the J2016 propagation only
VEL_COLS = ["source_id", "pmra", "pmdec", "radial_velocity"]


# ------------------------------------------------------------------ small helpers
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 24), b""):
            h.update(c)
    return h.hexdigest()


def tagf(p):
    return f"{os.path.basename(p)} sha256 {sha(p)[:16]}"


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (float, np.floating)):
        return float(o) if math.isfinite(float(o)) else None
    return o


class Log:
    def __init__(self, tag):
        self.tag, self.lines = tag, []

    def __call__(self, *a):
        s = " ".join(str(x) for x in a); print(s, flush=True); self.lines.append(s)

    def write(self, data=None):
        open(os.path.join(OUT, self.tag + ".out"), "w").write("\n".join(self.lines) + "\n")
        if data is not None:
            json.dump(clean(data), open(os.path.join(OUT, self.tag + ".json"), "w"), indent=1)


def disk_ok(path, P=None):
    free = shutil.disk_usage(path).free / 1e9
    if free < FREE_GB_MIN:
        msg = f"STOP: free disk {free:.0f} GB < {FREE_GB_MIN:.0f} GB (criteria section 9 stop rule)"
        (P or print)(msg); raise SystemExit(msg)
    return free


def header(P, what):
    cs = sha(CRITERIA)
    if cs != CRITERIA_SHA:
        raise SystemExit("REFUSED: FROZEN_CRITERIA.md is not the frozen file")
    P(f"MWD1 design B: {what}")
    P(f"criteria FROZEN_CRITERIA.md sha256 {cs[:8]}...{cs[-4:]} (matches); {tagf(DEPARTURES)}; {tagf(os.path.abspath(__file__))}")
    P("kappa = 1/2 and 5.41 FITTED; footings never pooled; not theory closed. Adopts nothing. Nothing here says the data favour the framework.")


def load_module(name, path, want=None):
    if want is not None and sha(path) != want:
        raise SystemExit(f"REFUSED: {os.path.basename(path)} is not the pinned file")
    argv = sys.argv; sys.argv = [argv[0]]
    try:
        spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    finally:
        sys.argv = argv
    return m


SB = load_module("sb1_frozen", SB1_PY, SB1_SHA)        # SB1's frame, to_cyl, slope (criteria section 2); hashed, never edited
R0, ZSUN, VSUN = SB.R0, SB.ZSUN, tuple(SB.VSUN)
assert (R0, ZSUN, VSUN) == (8.178, 0.0208, (5.1, 247.3, 7.8)), "SB1 frame constants differ from criteria section 2"
import astropy.units as u
from astropy.coordinates import SkyCoord, Galactocentric, CartesianDifferential, ICRS


def frame(r0=R0, zsun=ZSUN, vsun=VSUN):
    """SB1's frame() with its three constants as arguments (defaults = SB1's)."""
    return Galactocentric(galcen_distance=r0 * u.kpc, z_sun=zsun * u.kpc, galcen_v_sun=CartesianDifferential(list(vsun) * (u.km / u.s)))


def to_cyl(ra, dec, plx, pmra, pmdec, rv, fr):
    """SB1's to_cyl() line for line, with the frame passed in (R1 checks it against SB1's own function)."""
    c = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, distance=(1.0 / plx) * u.kpc, pm_ra_cosdec=pmra * u.mas / u.yr,
                 pm_dec=pmdec * u.mas / u.yr, radial_velocity=rv * u.km / u.s, frame="icrs").transform_to(fr)
    x, y, z = c.x.to_value(u.kpc), c.y.to_value(u.kpc), c.z.to_value(u.kpc)
    vx, vy, vz = c.v_x.to_value(u.km / u.s), c.v_y.to_value(u.km / u.s), c.v_z.to_value(u.km / u.s)
    R = np.hypot(x, y); phi = np.arctan2(y, x)
    vR = (x * vx + y * vy) / R
    vphi = -(x * vy - y * vx) / R
    return R, phi, z, vR, vphi, vz


def k2_check():
    fr = frame()
    s = SkyCoord(x=-R0 * u.kpc, y=0 * u.kpc, z=ZSUN * u.kpc, v_x=VSUN[0] * u.km / u.s, v_y=VSUN[1] * u.km / u.s, v_z=VSUN[2] * u.km / u.s, frame=fr)
    return max(abs(s.v_x.to_value(u.km / u.s) - VSUN[0]), abs(s.v_y.to_value(u.km / u.s) - VSUN[1]))


# ------------------------------------------------------------------ the estimator (criteria section 4)
CFG = dict(r0=R0, zsun=ZSUN, vsun=VSUN, hnu=HNU, wedge=WEDGE, zmode="flare", nmin=NMIN, repair1=True, tmode="sph",
           hfix=None, trim=0, dfac=1.0, mut=1.0, seed=SEED, nboot=NBOOT, nmc=NMC)
R1CFG = dict(CFG, nmin=SB.NMIN, repair1=False, tmode="off", seed=SB.SEED)     # repairs off, SB1's NMIN 5 and seed (C9)


def bins_for(R, nmin):
    """SB1's bins_for() with NMIN as an argument."""
    edges = list(np.arange(RMIN, R.max() + BINW, BINW)); out = []; i = 0
    while i < len(edges) - 1:
        j = i + 1
        while j < len(edges) - 1 and ((R >= edges[i]) & (R < edges[j])).sum() < nmin:
            j += 1
        if ((R >= edges[i]) & (R < edges[j])).sum() >= nmin:
            out.append((edges[i], edges[j]))
        i = j
    return [(float(a), float(b)) for a, b in out]


def labels_for(R, edges):
    lab = np.full(R.size, -1, dtype=np.int64)
    for i, (a, b) in enumerate(edges):
        lab[(R >= a) & (R < b)] = i
    return lab


def moments(lab, nb, R, vR, vphi, vz, z, C, need_a=False):
    """Per-bin moments. A stable sort by label keeps each bin's stars in input order, so every mean is the same
    floating-point operation as SB1's boolean-mask mean."""
    o = np.argsort(lab, kind="stable"); ls = lab[o]; ar = np.arange(nb)
    a0, a1 = np.searchsorted(ls, ar, "left"), np.searchsorted(ls, ar, "right")
    Rs, vRs, vps, vzs, zs = R[o], vR[o], vphi[o], vz[o], z[o]
    CRR, Cpp, Czz, CRz, snr = C["CRR"][o], C["Cpp"][o], C["Czz"][o], C["CRz"][o], C["snr"][o]
    M = {k: np.full(nb, np.nan) for k in ("R", "vR2", "vp2", "vz2", "a")}; M["N"] = (a1 - a0).astype(np.int64)
    for i in range(nb):
        s = slice(a0[i], a1[i])
        if a1[i] == a0[i]:
            continue
        M["R"][i] = Rs[s].mean()
        M["vR2"][i] = np.mean(vRs[s] ** 2) - np.mean(CRR[s])
        M["vp2"][i] = np.mean(vps[s] ** 2) - np.mean(Cpp[s])
        M["vz2"][i] = np.mean(vzs[s] ** 2) - np.mean(Czz[s])
        if need_a:     # repair 2 bracket: OLS slope of (v_R v_z - C_Rz) on z over the bin's stars with w/err >= 5 (map/mwd1_budget.py 2f)
            k = (snr[s] >= SNR_MIN); zz = zs[s][k]; yy = (vRs[s] * vzs[s] - CRz[s])[k]
            if zz.size >= 5 and np.ptp(zz) > 0:
                A = np.vstack([zz, np.ones_like(zz)]).T
                M["a"][i] = float(np.linalg.lstsq(A, yy, rcond=None)[0][0])
    return M


def fit_h(M, cfg):
    if cfg.get("hfix") is not None:
        return float(cfg["hfix"])
    ok = M["vR2"] > 0
    if cfg["repair1"]:
        ok = ok & (M["R"] <= HFIT_RMAX) & (M["N"] >= HFIT_NMIN)
    if ok.sum() < 2:
        return float("nan")
    A, B = np.polyfit(M["R"][ok], np.log(M["vR2"][ok]), 1)
    return -1.0 / A if A < 0 else float("inf")


def vc_from(M, h, hnu, tmode):
    vc2 = M["vp2"] - M["vR2"] * (1.0 - M["R"] / hnu - M["R"] / h)
    if tmode == "sph":
        vc2 = vc2 - (M["vR2"] - M["vz2"])            # repair 2 primary: spherical alignment
    elif tmode == "meas":
        vc2 = vc2 - M["R"] * M["a"]                  # repair 2 bracket: measured
    return np.sqrt(np.clip(vc2, 0, None))


def mc_cov(sel, fr, rng, nmc, mut=1.0, chunk=4_000_000):
    """SB1's 50-sample Monte Carlo per star, the draws made in SB1's order; the transform is done in star chunks."""
    n = sel["ra"].size
    e1 = rng.standard_normal((nmc, n)); e2 = rng.standard_normal((nmc, n))
    pa = sel["pmra"] + sel["epmra"] * e1
    pd = sel["pmdec"] + sel["epmdec"] * (sel["rho"] * e1 + np.sqrt(np.clip(1 - sel["rho"] ** 2, 0, None)) * e2)
    del e1, e2
    pl = sel["plx"] + sel["eplx"] * rng.standard_normal((nmc, n)); pl = np.where(pl > 0.01, pl, 0.01)
    rv = sel["rv"] + sel["erv"] * rng.standard_normal((nmc, n))
    out = {k: np.empty(n) for k in ("CRR", "Cpp", "CRz", "Czz")}
    step = max(1, chunk // nmc)
    for j0 in range(0, n, step):
        j1 = min(n, j0 + step); c = j1 - j0
        t = lambda A: np.broadcast_to(A[j0:j1], (nmc, c)).ravel()
        _, _, _, mR, mP, mZ = to_cyl(t(sel["ra"]), t(sel["dec"]), pl[:, j0:j1].ravel(), pa[:, j0:j1].ravel(), pd[:, j0:j1].ravel(), rv[:, j0:j1].ravel(), fr)
        mR, mP, mZ = mR.reshape(nmc, c), mP.reshape(nmc, c), mZ.reshape(nmc, c)
        if mut != 1.0:
            mP = mP * mut
        out["CRR"][j0:j1] = mR.var(axis=0); out["Cpp"][j0:j1] = mP.var(axis=0)
        out["CRz"][j0:j1] = ((mR - mR.mean(axis=0)) * (mZ - mZ.mean(axis=0))).mean(axis=0); out["Czz"][j0:j1] = mZ.var(axis=0)
    return out


def cut_masks(T, R, phi, z, vz, cfg):
    dphi = np.degrees(np.abs(np.angle(np.exp(1j * (phi - math.pi)))))          # the Sun sits at phi = pi
    zc = ((np.abs(z) < ZMAX) | (np.abs(z) / R < TAN6)) if cfg["zmode"] == "flare" else (np.abs(z) < 0.5)
    m = dict(chem=T["chem"], vz=np.abs(vz) < VZ_MAX, z=zc, wedge=dphi < cfg["wedge"], R=R > RMIN)
    allm = m["chem"] & m["vz"] & m["z"] & m["wedge"] & m["R"]
    seq, acc = [("input", int(R.size))], np.ones(R.size, bool)
    cum = [("input", acc.copy())]
    for k in ("chem", "vz", "z", "wedge", "R"):
        acc = acc & m[k]; seq.append((k, int(acc.sum()))); cum.append((k, acc.copy()))
    cut_masks.last = (R, cum)
    return allm, seq


def run_pipeline(T, cfg, edges=None, fixed=None, boot=True, keep=False):
    """One run of criteria section 4 on star table T. fixed = dict(disc, lab) keeps a run's stars in its bins (star-tagged)."""
    fr = frame(cfg["r0"], cfg["zsun"], cfg["vsun"])
    plx, eplx = T["plx"], T["eplx"]
    if cfg["dfac"] != 1.0:
        plx, eplx = plx / cfg["dfac"], eplx / cfg["dfac"]          # distances x dfac
    R, phi, z, vR, vphi, vz = to_cyl(T["ra"], T["dec"], plx, T["pmra"], T["pmdec"], T["rv"], fr)
    disc, seq = cut_masks(T, R, phi, z, vz, cfg)
    if fixed is not None:
        disc = fixed["disc"].copy(); seq = seq + [("star-tagged (fixed stars)", int(disc.sum()))]
    if edges is None:
        edges = bins_for(R[disc], cfg["nmin"])
    edges = [(float(a), float(b)) for a, b in edges]
    trimmed = 0
    if cfg["trim"]:
        snr_all = plx / eplx; idx = np.where(disc)[0]
        for a, b in edges:
            m = idx[(R[idx] >= a) & (R[idx] < b)]
            if m.size:
                lo = m[np.argsort(snr_all[m], kind="stable")[:cfg["trim"]]]; disc[lo] = False; trimmed += lo.size
        seq = seq + [(f"trim {cfg['trim']} lowest S/N per bin", int(disc.sum()))]
    sel = dict(ra=T["ra"][disc], dec=T["dec"][disc], plx=plx[disc], eplx=eplx[disc], pmra=T["pmra"][disc], pmdec=T["pmdec"][disc],
               epmra=T["epmra"][disc], epmdec=T["epmdec"][disc], rho=T["rho"][disc], rv=T["rv"][disc], erv=T["erv"][disc])
    Rs, zs, vRs, vps, vzs = R[disc], z[disc], vR[disc], vphi[disc], vz[disc]
    lab = labels_for(Rs, edges) if fixed is None else fixed["lab"][disc]
    if cfg["mut"] != 1.0:
        vps = vps * cfg["mut"]
    rng = np.random.default_rng(cfg["seed"]); n = Rs.size
    C = mc_cov(sel, fr, rng, cfg["nmc"], cfg["mut"]); C["snr"] = sel["plx"] / sel["eplx"]
    nb = len(edges)
    M = moments(lab, nb, Rs, vRs, vps, vzs, zs, C, need_a=True)
    h = fit_h(M, cfg); V = vc_from(M, h, cfg["hnu"], cfg["tmode"])
    out = dict(edges=edges, R=M["R"], V=V, h=h, M=M, N=M["N"], n=n, trimmed=trimmed, cuts=seq)
    if boot:
        Vb = np.empty((cfg["nboot"], nb)); hb = np.empty(cfg["nboot"])
        for b in range(cfg["nboot"]):
            ii = rng.integers(0, n, n)
            Cb = {k: v[ii] for k, v in C.items()}
            Mb = moments(lab[ii], nb, Rs[ii], vRs[ii], vps[ii], vzs[ii], zs[ii], Cb, need_a=(cfg["tmode"] == "meas"))
            hb[b] = fit_h(Mb, cfg); Vb[b] = vc_from(Mb, hb[b], cfg["hnu"], cfg["tmode"])
        out.update(boots=Vb, h_boot=hb, lo=np.nanpercentile(Vb, 16, axis=0), hi=np.nanpercentile(Vb, 84, axis=0))
        out["half"] = 0.5 * (out["hi"] - out["lo"])
    if keep:
        lab_all = np.full(disc.size, -1, dtype=np.int64); lab_all[np.where(disc)[0]] = lab
        out.update(disc=disc, lab_all=lab_all)
    return out


def est_variant(P, cfg, **kw):
    """An estimator-only change (HNU, h, cross term) on a run's stored moments: no new draw."""
    c = dict(cfg, **kw); h = fit_h(P["M"], c)
    return vc_from(P["M"], h, c["hnu"], c["tmode"]), h


def bin_to_bin(T, cfg, P, boot=False):
    """criteria 7: sigma_stat's systematic = quadrature of half |V_a - V_b| over three pairs (edges held)."""
    if boot:      # full reruns (same seed and stars -> the same draws; their bootstraps feed the FRAGILE files)
        runs = {k: run_pipeline(T, dict(cfg, **kw), edges=P["edges"]) for k, kw in
                (("cross0", dict(tmode="off")), ("crossM", dict(tmode="meas")), ("hnu2.5", dict(hnu=2.5)), ("hnu3.5", dict(hnu=3.5)))}
    else:
        runs = {k: dict(V=est_variant(P, cfg, **kw)[0]) for k, kw in
                (("cross0", dict(tmode="off")), ("crossM", dict(tmode="meas")), ("hnu2.5", dict(hnu=2.5)), ("hnu3.5", dict(hnu=3.5)))}
    runs["wedge15"] = run_pipeline(T, dict(cfg, wedge=15.0), edges=P["edges"], boot=boot)
    runs["wedge45"] = run_pipeline(T, dict(cfg, wedge=45.0), edges=P["edges"], boot=boot)
    pairs = dict(cross=("cross0", "crossM"), wedge=("wedge15", "wedge45"), hnu=("hnu2.5", "hnu3.5"))
    half = {g: 0.5 * np.abs(runs[a]["V"] - runs[b]["V"]) for g, (a, b) in pairs.items()}
    sysv = np.sqrt(sum(v ** 2 for v in half.values()))
    return sysv, half, runs


def coherent(T, cfg, P, boot=False):
    """criteria 7: norm_frac = quadrature of the median over bins (R <= 27.5) of each coherent pair's relative half-range.
    R0 and distance pairs are star-tagged (each star kept in its primary bin), as map/BUDGET.md's primary choice."""
    tagged = dict(disc=P["disc"], lab=P["lab_all"])
    vy = lambda r0: VSUN[1] * r0 / R0                    # keep the solar angular velocity v_y / R0
    h16, h84 = float(np.nanpercentile(P["h_boot"], 16)), float(np.nanpercentile(P["h_boot"], 84))
    spec = {"R0_8.122": (dict(r0=8.122, vsun=(VSUN[0], vy(8.122), VSUN[2])), tagged), "R0_8.275": (dict(r0=8.275, vsun=(VSUN[0], vy(8.275), VSUN[2])), tagged),
            "vy+3": (dict(vsun=(VSUN[0], VSUN[1] + 3.0, VSUN[2])), tagged), "vy-3": (dict(vsun=(VSUN[0], VSUN[1] - 3.0, VSUN[2])), tagged),
            "dist1.02": (dict(dfac=1.02), tagged), "dist0.98": (dict(dfac=0.98), tagged)}
    runs = {k: run_pipeline(T, dict(cfg, **kw), edges=P["edges"], fixed=fx, boot=boot) for k, (kw, fx) in spec.items()}
    if boot:
        runs["h16"] = run_pipeline(T, dict(cfg, hfix=h16), edges=P["edges"]); runs["h84"] = run_pipeline(T, dict(cfg, hfix=h84), edges=P["edges"])
    else:
        runs["h16"] = dict(V=est_variant(P, cfg, hfix=h16)[0]); runs["h84"] = dict(V=est_variant(P, cfg, hfix=h84)[0])
    pairs = dict(R0=("R0_8.122", "R0_8.275"), vy=("vy+3", "vy-3"), h=("h16", "h84"), dist=("dist1.02", "dist0.98"))
    sc = (P["R"] <= RSCORE) & np.isfinite(P["V"]) & (P["V"] > 0)
    med = {}
    for g, (a, b) in pairs.items():
        rel = 0.5 * np.abs(runs[a]["V"] - runs[b]["V"]) / P["V"]
        med[g] = float(np.nanmedian(rel[sc]))
    nf = math.sqrt(sum(v ** 2 for v in med.values()))
    return nf, med, runs, (h16, h84)


def measurement_file(R, V, sig, nf, r0, ident, info):
    R, V, sig = map(np.asarray, (R, V, sig))
    keep = (R <= RSCORE) & np.isfinite(R) & np.isfinite(V) & np.isfinite(sig) & (sig > 0)
    dropped = [dict(R=float(r), V=float(v), sigma=float(s)) for r, v, s, k in zip(R, V, sig, keep) if not k]
    info = dict(info, dropped_bins=dropped, note="information; MWB1 and LFL1 do not read this key")
    return {"id": ident, "R0_kpc": float(r0), "gaia_release": "DR4", "published": time.strftime("%Y-%m-%d"),
            "ref": "MWD1 (this record), FROZEN_CRITERIA.md 44fc61c4", "mwd1_info": info,
            "curve": {"R": [float(x) for x in R[keep]], "V": [float(x) for x in V[keep]], "sigma_stat": [float(x) for x in sig[keep]],
                      "norm_frac": float(nf), "R_stretch_frac": 0.0}}


# ------------------------------------------------------------------ scorers, unchanged, as subprocesses
def run_scorer(which, path, mutate="0"):
    py = LFL1_PY if which == "LFL1" else MWB1_PY
    env = dict(os.environ); env["LFL1_MUTATE"] = mutate if which == "LFL1" else "0"; env["MWB1_MUTATE"] = "0"
    p = subprocess.run([sys.executable, "-B", py, "--score", path], capture_output=True, text=True, env=env, cwd=os.path.dirname(py))
    if p.returncode != 0:
        raise SystemExit(f"{which} failed on {os.path.basename(path)}: {p.stderr[-2000:]}")
    out = p.stdout; common = None
    for ln in out.splitlines():
        if ln.startswith("COMMON: "):
            common = json.loads(ln[len("COMMON: "):])
    res = dict(common=common, stdout=out)
    if which == "LFL1":
        res["delta"], res["chi2"] = {}, {}
        for foot in ("canonical", "alt"):
            m = re.search(rf"\[{foot}\] vector: N (\d+); chi2 form B ([-\d.e+]+) \(s ([\d.]+)\); predicted halo ([\d. /]+) for M200.*?\(best ([\d.]+)\); Delta ([+-]?[\d.]+);", out)
            if m:
                res["delta"][foot] = float(m.group(6)); res["chi2"][foot] = dict(N=int(m.group(1)), form_B=float(m.group(2)), s_F=float(m.group(3)),
                                                                                  halo=[float(x) for x in m.group(4).split(" / ")], halo_best=float(m.group(5)))
        res["words"] = {f: common[f]["vector"] for f in common}
    return res


# ------------------------------------------------------------------ inputs: SB1's own (R1 and the stand-in) and design B's
def sb1_input(ou, pm):
    """SB1's load() and its A2.10 proper-motion merge and 'finite' cut, as frozen; returns a star table."""
    D = SB.load(ou)
    pmd = np.genfromtxt(pm, delimiter=",", names=True)
    with open(pm, encoding="utf-8") as fh:
        col = fh.readline().strip().split(",").index("source_id")
        ids = [int(ln.split(",")[col]) for ln in fh if ln.strip()]
    if len(ids) != np.atleast_1d(pmd["pmra"]).size:
        raise SystemExit("A2.10: identifier rows do not match the proper-motion rows")
    idx = {s: i for i, s in enumerate(ids)}
    take = np.array([idx.get(int(s), -1) for s in D["sid"]])
    for k in ("pmra", "pmdec"):
        D[k] = np.where(take >= 0, pmd[k][np.clip(take, 0, None)], np.nan); D["e" + k] = np.where(take >= 0, pmd[k + "_error"][np.clip(take, 0, None)], np.nan)
    D["rho"] = np.where(take >= 0, pmd["pmra_pmdec_corr"][np.clip(take, 0, None)], np.nan)
    good = np.isfinite(D["plx"]) & (D["plx"] > 0) & np.isfinite(D["pmra"]) & np.isfinite(D["pmdec"]) & np.isfinite(D["rv"]) & np.isfinite(D["alpha"])
    T = {k: v[good] for k, v in D.items()}
    T["chem"] = T["alpha"] < SB.ALPHA_MAX
    return T, int(D["ra"].size), int(good.sum())


def dr4_files(d):
    fs = []
    for pat in ("*.csv", "*.csv.gz", "*.ecsv", "*.ecsv.gz"):
        fs += glob.glob(os.path.join(d, pat))
    fs = sorted(f for f in set(fs) if not re.search(r"(count|log|manifest)", os.path.basename(f), re.I))
    if not fs:
        raise SystemExit(f"no DR4 chunk files (*.csv, *.csv.gz, *.ecsv) in --dr4-dir {os.path.basename(d.rstrip('/'))}")
    return fs


def read_dr4(files, cols, colmap, P):
    import pandas as pd
    inv = {colmap.get(c, c): c for c in cols}
    parts, rows = [], 0
    for f in files:
        df = pd.read_csv(f, usecols=lambda c: c in inv, comment="#", low_memory=False)
        miss = [c for c in cols if colmap.get(c, c) not in df.columns]
        if miss:
            raise SystemExit(f"{os.path.basename(f)}: columns missing {miss} (pass --colmap from ESA's data model)")
        df = df.rename(columns={a: b for a, b in inv.items()})
        P(f"  DR4 chunk {tagf(f)}: {len(df)} rows")
        rows += len(df); parts.append(df)
    df = pd.concat(parts, ignore_index=True)
    n0 = len(df); df = df.drop_duplicates("source_id", keep="first")
    P(f"  DR4 rows read {rows}; duplicate source_id removed {n0 - len(df)} (chunk halves overlap only by transport)")
    out = {c: df[c].to_numpy(dtype=np.int64 if c == "source_id" else np.float64) for c in cols}
    return out


def colmap_from(args, P):
    cm = {}
    if args.colmap:
        cm = json.load(open(args.colmap)); P(f"column map {tagf(args.colmap)}: {cm} (mapped by meaning from ESA's data model; logged)")
    else:
        P("column map: none (every frozen column name is expected as published)")
    return cm


def sample_from_xmatch(X, logg_src="dr4", qf="lt8", dist="zhang", P=None):
    """criteria section 3 items 1-3 (+ the [Fe/H] flag of item 5 as 'chem'); no velocity is touched."""
    n = X["source_id"].size; m = np.ones(n, bool); seq = [("cross-matched (item 1)", n)]
    with np.errstate(divide="ignore", invalid="ignore"):
        steps = [("Zhang quality_flags " + ("< 8" if qf == "lt8" else "== 0"), (X["z_qf"] < QF_MAX) if qf == "lt8" else (X["z_qf"] == 0)),
                 ("Zhang w > 0", X["z_w"] > 0), ("Zhang w / err >= 5", X["z_w"] / X["z_werr"] >= SNR_MIN)]
        lg = X["logg"] if logg_src == "dr4" else X["z_logg"]
        steps += [(("DR4" if logg_src == "dr4" else "Zhang") + " logg non-null, 0 <= logg <= 2.2", np.isfinite(lg) & (lg >= LOGG_LO) & (lg <= LOGG_HI)),
                  ("BP - RP >= 1.0", (X["bp"] - X["rp"]) >= BPRP_MIN)]
        for name, s in steps:
            m &= s; seq.append((name, int(m.sum())))
        if dist == "gspphot":
            g = np.isfinite(X["distance_gspphot"]) & (X["distance_gspphot"] > 0); m &= g; seq.append(("DR4 distance_gspphot present", int(m.sum())))
    T = {k: X[k][m] for k in X}
    if dist == "zhang":
        T["plx"], T["eplx"] = T["z_w"].astype(np.float64), T["z_werr"].astype(np.float64)
    else:   # distance_gspphot (pc) -> parallax (mas); its error: Zhang's fractional parallax error (no gspphot error column is fetched)
        T["plx"] = 1000.0 / T["distance_gspphot"]; T["eplx"] = T["plx"] * (T["z_werr"] / T["z_w"])
    T["epmra"], T["epmdec"], T["rho"], T["erv"] = T["pmra_error"], T["pmdec_error"], T["pmra_pmdec_corr"], T["radial_velocity_error"]
    T["chem"] = T["z_feh"] >= FEH_MIN
    return T, seq


# ------------------------------------------------------------------ G2 mock (criteria 6, C8)
def truth_curves(amended=False):
    L1 = load_module("lfl1_score", LFL1_PY)
    S = L1.MW.Sealed(L1.MW.load_sealed()); H = L1.Halo(S)
    assert abs(S.s[2] - 1.0) < 1e-12 and abs(S.s[0] - 0.895) < 1e-4 and abs(L1.MASSES[2] - 1.17e12) < 1
    fB = S.curve_at_s("RMv", "canonical")[2]          # form B canonical, s = 1
    fL = H.tab[2][0]                                   # predicted halo 1.17e12 at s = S.s[0] = 0.89503 (the tabulated 0.895)
    D = json.load(open(DIAG_FILE))["curve"]; Rd, Vd = np.array(D["R"]), np.array(D["V"])
    sc = 8.122 / R0                                    # the scorers read the sealed curves at R x 8.122 / R0
    if not amended:
        return {"formB_canonical_s1": lambda R: np.interp(np.asarray(R) * sc, S.Rc, fB),
                "halo_1.17e12_s0.895": lambda R: np.interp(np.asarray(R) * sc, S.Rc, fL),
                "SB1_DR4_diag_shape": lambda R: np.interp(np.asarray(R), Rd, Vd)}, S, H, L1
    # A1.2: the third truth is a weighted cubic of the diagnostic curve (R <= 27.5); every truth flat beyond 27.5 kpc
    Dr = json.load(open(DIAG_RND))["curve"]; Rr, Vr, er = (np.array(Dr[k], float) for k in ("R", "V", "sigma_stat"))
    m = (Rr <= RSCORE) & np.isfinite(Vr) & (er > 0)
    cub = np.polyfit(Rr[m], Vr[m], 3, w=1.0 / er[m])  # np.polyfit's w multiplies residuals: 1/sigma -> chi2 weights 1/sigma^2
    cl = lambda R: np.minimum(np.asarray(R, float), RSCORE)
    return {"formB_canonical_s1": lambda R: np.interp(cl(R) * sc, S.Rc, fB),
            "halo_1.17e12_s0.895": lambda R: np.interp(cl(R) * sc, S.Rc, fL),
            "SB1_DR4_diag_smooth_cubic": lambda R: np.polyval(cub, cl(R))}, S, H, L1


def mock_table(Tpos, vfun, seed, tilt=False):
    """Positions and errors of the sample (no velocity); true parallax drawn so that the observed w scatters by its error
    about it; Gaussian ellipsoid, Jeans-consistent mean (section 4 with T = 0, nu ~ exp(-R / 3 kpc)); each star's noise."""
    g = np.random.default_rng(seed); n = Tpos["ra"].size
    wt = Tpos["plx"] + Tpos["eplx"] * g.standard_normal(n)
    for _ in range(200):
        bad = wt <= 0.0
        if not bad.any():
            break
        wt[bad] = Tpos["plx"][bad] + Tpos["eplx"][bad] * g.standard_normal(int(bad.sum()))
    wt = np.where(wt > 0, wt, Tpos["plx"])
    fr = frame()
    c = SkyCoord(ra=Tpos["ra"] * u.deg, dec=Tpos["dec"] * u.deg, distance=(1.0 / wt) * u.kpc, frame="icrs").transform_to(fr)
    x, y, z = c.x.to_value(u.kpc), c.y.to_value(u.kpc), c.z.to_value(u.kpc); R = np.hypot(x, y)
    sR = G2_SIG0 * np.exp(-(R - R0) / G2_SCALE); sP = math.sqrt(G2_PHI2) * sR; sZ = G2_ZR * sR
    Vt = vfun(R)
    if not tilt:                                                         # the frozen G2 (C8), draw order unchanged
        vbar = np.sqrt(np.clip(Vt ** 2 + sR ** 2 * (1.0 - R / G2_HNU - R / G2_H_TRUE) - sP ** 2, 0, None))
        vR = sR * g.standard_normal(n); vphi = vbar + sP * g.standard_normal(n); vz = sZ * g.standard_normal(n)
    else:                                                                # A1.1: spherical alignment; mean with the estimator's own T = sR^2 - sZ^2
        vbar = np.sqrt(np.clip(Vt ** 2 + sR ** 2 * (1.0 - R / G2_HNU - R / G2_H_TRUE) - sP ** 2 + (sR ** 2 - sZ ** 2), 0, None))
        aa = sR * g.standard_normal(n); vphi = vbar + sP * g.standard_normal(n); bb = sZ * g.standard_normal(n)
        al = np.arctan2(z, R)
        vR = aa * np.cos(al) - bb * np.sin(al); vz = aa * np.sin(al) + bb * np.cos(al)
    cs, sn = x / R, y / R
    vx, vy = cs * vR + sn * vphi, sn * vR - cs * vphi                   # inverse of SB1's v_R, v_phi (v_phi > 0 = rotation)
    o = SkyCoord(x=x * u.kpc, y=y * u.kpc, z=z * u.kpc, v_x=vx * u.km / u.s, v_y=vy * u.km / u.s, v_z=vz * u.km / u.s, frame=fr).transform_to(ICRS())
    pmra, pmdec, rv = o.pm_ra_cosdec.to_value(u.mas / u.yr), o.pm_dec.to_value(u.mas / u.yr), o.radial_velocity.to_value(u.km / u.s)
    e1, e2, e3 = g.standard_normal(n), g.standard_normal(n), g.standard_normal(n)
    T = dict(Tpos)
    T["pmra"] = pmra + Tpos["epmra"] * e1
    T["pmdec"] = pmdec + Tpos["epmdec"] * (Tpos["rho"] * e1 + np.sqrt(np.clip(1 - Tpos["rho"] ** 2, 0, None)) * e2)
    T["rv"] = rv + Tpos["erv"] * e3
    return T


def mock_seed(k, r):
    return SEED + 1000 * (k + 1) + r


def g2_run(Tpos, P, label, nreal=G2_NREAL):
    truths, S, H, L1 = truth_curves()
    P(f"G2 known-answer mock ({label}); C8: agama is not installed, so this is the WEAKER test (Gaussian ellipsoid, Jeans-consistent mean).")
    P(f"  ellipsoid: sigma_R = {G2_SIG0} km/s exp(-(R - {R0}) / {G2_SCALE} kpc), sigma_phi^2/sigma_R^2 = {G2_PHI2}, sigma_z = {G2_ZR} sigma_R, no tilt;"
      f" mean v_phi from section 4 with T = 0, HNU {G2_HNU} kpc, h = {G2_H_TRUE} kpc (exact for this sigma_R)")
    P(f"  realisations {nreal} per truth" + ("" if nreal == G2_NREAL else f"  (NOT THE FROZEN {G2_NREAL}: a debugging run)") + f"; mock seeds {SEED} + 1000 (truth + 1) + realisation")
    P(f"  positions: {Tpos['ra'].size} stars (items 1-3 and the [Fe/H] flag; the disc cuts are applied by the pipeline to the mock velocities)")
    P("  claimed sigma_stat = bootstrap half-width (+) bin-to-bin systematic (cross term 0 vs measured, wedge 15 vs 45, HNU 2.5 vs 3.5), as the file would carry")
    res = {}
    for k, (tname, fn) in enumerate(truths.items()):
        rows = []; t0 = time.time()
        for r in range(nreal):
            Tm = mock_table(Tpos, fn, mock_seed(k, r))
            Pm = run_pipeline(Tm, CFG, keep=True)
            sysv, half, _ = bin_to_bin(Tm, CFG, Pm)
            sig = np.hypot(Pm["half"], sysv)
            V0, _ = est_variant(Pm, CFG, tmode="off")
            rows.append(dict(edges=Pm["edges"], R=Pm["R"], V=Pm["V"], Vt=fn(Pm["R"]), sig=sig, half=Pm["half"], sys=sysv, V_T0=V0, N=Pm["N"], h=Pm["h"],
                             sys_parts={g: v for g, v in half.items()}))
        res[tname] = g2_eval(rows, tname, P, time.time() - t0)
    passes = [res[t]["PASS"] for t in res]
    word = "PASS" if all(passes) else "FAIL"
    P(f"G2 ({label}): " + "; ".join(f"{t}: {'PASS' if res[t]['PASS'] else 'FAIL'}" for t in res) + f" -> {word}"
      + ("" if word == "PASS" else " -> NO VERDICT (KNOWN ANSWER), with the as-computed word printed after it"))
    return dict(word=word, truths=res, nreal=nreal)


def g2_eval(rows, tname, P, dt):
    keys = sorted({tuple(e) for rw in rows for e in rw["edges"]})
    per = []
    for key in keys:
        d = dict(rel=[], abs=[], sig=[], R=[], pull=[], pull_boot=[], rel_T0=[], N=[])
        for rw in rows:
            for i, e in enumerate(rw["edges"]):
                if tuple(e) == key and np.isfinite(rw["V"][i]):
                    vt = rw["Vt"][i]
                    d["rel"].append((rw["V"][i] - vt) / vt); d["abs"].append(rw["V"][i] - vt); d["sig"].append(rw["sig"][i]); d["R"].append(rw["R"][i])
                    d["pull"].append((rw["V"][i] - vt) / rw["sig"][i]); d["pull_boot"].append((rw["V"][i] - vt) / rw["half"][i])
                    d["rel_T0"].append((rw["V_T0"][i] - vt) / vt); d["N"].append(rw["N"][i])
        if not d["rel"]:
            continue
        Rb = float(np.mean(d["R"])); mrel = float(np.mean(d["rel"])); mabs = float(np.mean(d["abs"])); msig = float(np.mean(d["sig"]))
        ok = abs(mrel) <= 0.005 if Rb < 22.0 else abs(mabs) <= msig / 3.0
        per.append(dict(edges=key, R=Rb, n_real=len(d["rel"]), N=float(np.mean(d["N"])), bias_pct=100 * mrel, bias_kms=mabs, sig_kms=msig,
                        bias_ok=bool(ok), rule="|bias| <= 0.5 % of V" if Rb < 22.0 else "|bias| <= sigma_stat / 3", bias_T0_pct=100 * float(np.mean(d["rel_T0"])),
                        pulls=d["pull"], pulls_boot=d["pull_boot"]))
    zones = []
    for lo, hi, zn in ZONES:
        sel = [p for p in per if lo <= p["R"] < hi]
        pl = [x for p in sel for x in p["pulls"]]; pb = [x for p in sel for x in p["pulls_boot"]]
        if len(pl) >= 2:
            sd = float(np.std(pl, ddof=1)); ok = 0.8 <= sd <= 1.25
            zones.append(dict(zone=zn, bins=len(sel), n=len(pl), pull_mean=float(np.mean(pl)), pull_sd=sd, pull_ok=bool(ok),
                              pull_sd_boot_only_info=float(np.std(pb, ddof=1)), bias_ok_all=all(p["bias_ok"] for p in sel)))
        else:
            zones.append(dict(zone=zn, bins=len(sel), n=len(pl), pull_ok=None, note="no bins in this zone: not evaluable, not counted"))
    bias_pass = all(p["bias_ok"] for p in per); pull_pass = all(z["pull_ok"] for z in zones if z["pull_ok"] is not None)
    scored = [p for p in per if p["R"] <= RSCORE]
    P(f"  truth {tname}: {len(per)} bins, {len(rows)} realisations ({dt:.0f} s)")
    P("     R     N   bias %   bias km/s  sigma km/s  rule-ok   [info: bias % with T = 0]")
    for p in per:
        P(f"   {p['R']:6.2f} {p['N']:6.0f} {p['bias_pct']:+7.3f} {p['bias_kms']:+9.3f} {p['sig_kms']:9.3f}   {'ok' if p['bias_ok'] else 'FAIL':4s}     [{p['bias_T0_pct']:+7.3f}]")
    for z in zones:
        if z["pull_ok"] is None:
            P(f"   zone {z['zone']:>8s}: {z['note']}")
        else:
            P(f"   zone {z['zone']:>8s}: bins {z['bins']:2d}, pulls {z['n']:4d}, mean {z['pull_mean']:+.2f}, sd {z['pull_sd']:.2f} (0.8-1.25: {'ok' if z['pull_ok'] else 'FAIL'}); "
              f"bias rule in zone: {'ok' if z['bias_ok_all'] else 'FAIL'}   [info: pull sd with the bootstrap half-width alone {z['pull_sd_boot_only_info']:.2f}]")
    PASS = bias_pass and pull_pass
    P(f"   -> truth {tname}: bias rule {'PASS' if bias_pass else 'FAIL'}, pull rule {'PASS' if pull_pass else 'FAIL'} -> {'PASS' if PASS else 'FAIL'}"
      f"   [info, scored bins only (R <= 27.5): bias rule {'PASS' if all(p['bias_ok'] for p in scored) else 'FAIL'}]")
    for p in per:
        p.pop("pulls"); p.pop("pulls_boot")
    return dict(PASS=PASS, bias_pass=bias_pass, pull_pass=pull_pass, bins=per, zones=zones)


# ------------------------------------------------------------------ G2' (AMENDMENT A1)
def smock_lookup(table):
    """A1.4 / A1.5: the pooled set-A fractional scatter for a bin: same edges, else interpolated in R (edge midpoints)."""
    ek = {tuple(round(x, 9) for x in e): f for e, f in zip(table["edges"], table["frac_sd"])}
    Rm, Fs = np.array(table["R_mid"], float), np.array(table["frac_sd"], float)
    def f(edges, R):
        out = np.interp(np.asarray(R, float), Rm, Fs)
        if edges is not None:
            for i, e in enumerate(edges):
                key = tuple(round(x, 9) for x in e)
                if key in ek:
                    out[i] = ek[key]
        return out
    return f


def g2a_run(Tpos, P, label, na=G2A_NREAL):
    if sha(AMEND_PATH) != AMEND_SHA:
        raise SystemExit("REFUSED: AMENDMENT_A1.md is not the committed amendment")
    truths, S, H, L1 = truth_curves(amended=True)
    P(f"G2' (AMENDMENT A1, sha256 {AMEND_SHA[:12]}) known-answer mock ({label}); C8's weaker test with the A1.1 tilt (spherical alignment).")
    P(f"  truths: {', '.join(truths)} (A1.2: third = weighted cubic of SB1's DR4 diagnostic curve; all flat beyond {RSCORE} kpc)")
    P(f"  set A (calibration) {na} and set B (test) {na} realisations per truth; seeds {SEED} + 1000 (truth + 1) [+ {G2B_OFFSET} for B] + r")
    P(f"  positions: {Tpos['ra'].size} stars")
    rows = {}
    for k, (tname, fn) in enumerate(truths.items()):
        t0 = time.time()
        for setn, off in (("A", 0), ("B", G2B_OFFSET)):
            rr = []
            for r in range(na):
                Tm = mock_table(Tpos, fn, SEED + 1000 * (k + 1) + off + r, tilt=True)
                Pm = run_pipeline(Tm, CFG, keep=True)
                sysv, _, _ = bin_to_bin(Tm, CFG, Pm)
                rr.append(dict(edges=Pm["edges"], R=Pm["R"], V=Pm["V"], Vt=fn(Pm["R"]), half=Pm["half"], sys=sysv))
            rows[(tname, setn)] = rr
        P(f"  truth {tname}: sets A and B done ({time.time() - t0:.0f} s)")
    acc, accR = {}, {}
    for tname in truths:
        for rw in rows[(tname, "A")]:
            for i, e in enumerate(rw["edges"]):
                if np.isfinite(rw["V"][i]):
                    key = tuple(round(x, 9) for x in e)
                    acc.setdefault(key, []).append((rw["V"][i] - rw["Vt"][i]) / rw["Vt"][i])
    keys = sorted(acc); Rk = np.array([0.5 * (a + b) for a, b in keys])
    sd = np.array([np.std(acc[kk], ddof=1) if len(acc[kk]) >= G2A_MIN_POOL else np.nan for kk in keys])
    good = np.isfinite(sd); sdf = sd.copy()
    if (~good).any() and good.any():
        sdf[~good] = np.interp(Rk[~good], Rk[good], sd[good])
    table = dict(edges=[list(kk) for kk in keys], R_mid=Rk.tolist(), frac_sd=sdf.tolist(), n=[len(acc[kk]) for kk in keys], interpolated=(~good).tolist())
    P("  sigma_mock (set A, pooled over truths; % of V) at edge midpoints: " + ", ".join(f"{r:.2f}:{100 * s:.2f}{'*' if not g else ''}" for r, s, g in zip(Rk, sdf, good))
      + "   (* = interpolated, fewer than 30 pooled values)")
    look = smock_lookup(table); res = {}
    for tname in truths:
        res[tname] = g2a_eval(rows[(tname, "A")] + rows[(tname, "B")], rows[(tname, "B")], look, tname, P)
    word = "PASS" if all(res[t]["PASS"] for t in res) else "FAIL"
    P(f"G2' ({label}): " + "; ".join(f"{t}: {'PASS' if res[t]['PASS'] else 'FAIL'}" for t in res) + f" -> {word}"
      + ("" if word == "PASS" else " -> NO VERDICT (KNOWN ANSWER), with the as-computed word printed after it"))
    return dict(word=word, truths=res, sigma_mock=table, nA=na, nB=na, amendment_sha=AMEND_SHA)


def g2a_eval(rows_all, rows_b, look, tname, P):
    def collect(rows):
        out = {}
        for rw in rows:
            srand = np.maximum(rw["half"], look(rw["edges"], rw["R"]) * rw["V"])
            for i, e in enumerate(rw["edges"]):
                if np.isfinite(rw["V"][i]):
                    key = tuple(round(x, 9) for x in e); vt = rw["Vt"][i]
                    d = out.setdefault(key, dict(rel=[], abs=[], R=[], sig=[], pull=[]))
                    d["rel"].append((rw["V"][i] - vt) / vt); d["abs"].append(rw["V"][i] - vt); d["R"].append(rw["R"][i])
                    d["sig"].append(math.hypot(srand[i], rw["sys"][i])); d["pull"].append((rw["V"][i] - vt) / srand[i])
        return out
    A, B = collect(rows_all), collect(rows_b); per = []
    for key in sorted(A):
        d = A[key]; Rb = float(np.mean(d["R"])); mrel = float(np.mean(d["rel"])); mabs = float(np.mean(d["abs"])); msig = float(np.mean(d["sig"]))
        ok = abs(mrel) <= 0.005 if Rb < 22.0 else abs(mabs) <= msig / 3.0
        per.append(dict(edges=list(key), R=Rb, n_real=len(d["rel"]), bias_pct=100 * mrel, bias_kms=mabs, sig_kms=msig, bias_ok=bool(ok),
                        pulls=B.get(key, {}).get("pull", [])))
    zones = []
    for lo, hi, zn in ZONES:
        sel = [p for p in per if lo <= p["R"] < hi]; pl = [x for p in sel for x in p["pulls"]]
        if len(pl) >= 2:
            sdv = float(np.std(pl, ddof=1)); zones.append(dict(zone=zn, bins=len(sel), n=len(pl), pull_mean=float(np.mean(pl)), pull_sd=sdv, pull_ok=bool(0.8 <= sdv <= 1.25)))
        else:
            zones.append(dict(zone=zn, bins=len(sel), n=len(pl), pull_ok=None, note="no bins in this zone: not evaluable, not counted"))
    bias_pass = all(p["bias_ok"] for p in per); pull_pass = all(z["pull_ok"] for z in zones if z["pull_ok"] is not None)
    P(f"  truth {tname}: {len(per)} bins; bias over sets A+B, pulls over set B against sigma_rand = max(bootstrap, sigma_mock x V)")
    P("     R   n_real   bias %   bias km/s  sigma km/s  rule-ok")
    for p in per:
        P(f"   {p['R']:6.2f} {p['n_real']:6d} {p['bias_pct']:+7.3f} {p['bias_kms']:+9.3f} {p['sig_kms']:9.3f}   {'ok' if p['bias_ok'] else 'FAIL'}")
    for z in zones:
        P(f"   zone {z['zone']:>8s}: " + (z["note"] if z["pull_ok"] is None else f"bins {z['bins']:2d}, pulls {z['n']:4d}, mean {z['pull_mean']:+.2f}, sd {z['pull_sd']:.2f} (0.8-1.25: {'ok' if z['pull_ok'] else 'FAIL'})"))
    PASS = bias_pass and pull_pass
    P(f"   -> truth {tname}: bias rule {'PASS' if bias_pass else 'FAIL'}, pull rule {'PASS' if pull_pass else 'FAIL'} -> {'PASS' if PASS else 'FAIL'}")
    for p in per:
        p.pop("pulls")
    return dict(PASS=PASS, bias_pass=bias_pass, pull_pass=pull_pass, bins=per, zones=zones)


# ------------------------------------------------------------------ twins (criteria 6)
def twins_run(Tpos, P, label, files_dir):
    truths, S, H, L1 = truth_curves()
    os.makedirs(files_dir, exist_ok=True)
    out = {}
    names = list(truths)
    mocks = {}
    for k in (0, 1):
        Tm = mock_table(Tpos, truths[names[k]], mock_seed(k, 0)); Pm = run_pipeline(Tm, CFG, keep=True)
        sysv, half, _ = bin_to_bin(Tm, CFG, Pm); nf, med, _, hh = coherent(Tm, CFG, Pm)
        sig = np.hypot(Pm["half"], sysv)
        A = measurement_file(Pm["R"], Pm["V"], sig, nf, R0, f"SYNTHETIC MWD1 T1 mock ({names[k]}, realisation 0, {label})",
                             dict(truth=names[k], norm_terms=med, h=Pm["h"]))
        path = os.path.join(files_dir, f"T1_mock_{'formB' if k == 0 else 'halo'}.json"); json.dump(A, open(path, "w"), indent=1)
        mocks[k] = (Tm, Pm, path, nf, med)
    # T1
    P("T1: the form B mock file must not read PREDICTED HALO PREFERRED; the halo mock must not read FORM B PREFERRED (LFL1 unchanged, subprocess)")
    t1 = {}
    for mut in ("0", "1"):
        for k, forbid in ((0, "PREDICTED HALO PREFERRED"), (1, "FORM B PREFERRED")):
            r = run_scorer("LFL1", mocks[k][2], mut)
            bad = [f for f, w in r["words"].items() if w == forbid]
            t1[f"{names[k]}|LFL1_MUTATE={mut}"] = dict(words=r["words"], delta=r["delta"], ok=not bad)
            P(f"   [{'LFL1' if mut == '0' else 'LFL1_MUTATE=1'}] {names[k]} mock (norm_frac {mocks[k][3]:.4f}): " + "; ".join(f"{f} {w} (Delta {r['delta'].get(f, float('nan')):+.2f})" for f, w in r["words"].items())
              + f" -> {'ok' if not bad else 'FORBIDDEN WORD'}")
    T1 = all(v["ok"] for kk, v in t1.items() if kk.endswith("=0")); T1bite = not all(v["ok"] for kk, v in t1.items() if kk.endswith("=1"))
    P(f"   T1 {'PASS' if T1 else 'FAIL'}; bite (LFL1_MUTATE=1 produces a forbidden word): {'YES' if T1bite else 'NO (both mocks read LEVEL-type words; T1 cannot bite on these mocks)'}")
    out["T1"] = dict(PASS=T1, bites=T1bite, detail=t1)
    # T2
    Tm, Pm = mocks[0][0], mocks[0][1]
    Pmut = run_pipeline(Tm, dict(CFG, mut=1.02), edges=Pm["edges"], boot=False)
    d = 100 * (Pmut["V"] / Pm["V"] - 1.0); ok = np.isfinite(d) & (np.abs(d - 2.0) <= 0.2)
    T2 = bool(ok.all())
    P(f"T2: MUTATE v_phi x 1.02 (and the MC v_phi, as SB1): every bin's V must move 2.0 +- 0.2 %: {len(d)} bins, min {np.nanmin(d):.3f} %, max {np.nanmax(d):.3f} %, "
      f"median {np.nanmedian(d):.3f} % -> {'PASS' if T2 else 'FAIL'}")
    out["T2"] = dict(PASS=T2, dV_pct=d)
    # T3
    out["T3"] = t3_run(Tm, Pm, P)
    # T4
    Rb = Pm["R"][(Pm["R"] <= RSCORE) & np.isfinite(Pm["V"])]
    VF = np.interp(Rb * 8.122 / R0, S.Rc, S.curve_at_s("RMv", "canonical")[0])
    A = {"id": f"SYNTHETIC MWD1 T4 noise-free form B canonical s = {S.s[0]:.5f} on this sample's bins ({label})", "R0_kpc": R0, "gaia_release": "DR4",
         "published": time.strftime("%Y-%m-%d"), "ref": "MWD1 twin T4", "curve": {"R": list(map(float, Rb)), "V": list(map(float, VF)), "sigma_stat": list(map(float, 0.01 * VF)), "norm_frac": 0.0, "R_stretch_frac": 0.0}}
    path = os.path.join(files_dir, "T4_formB_noisefree.json"); json.dump(A, open(path, "w"), indent=1)
    r0_ = run_scorer("LFL1", path, "0"); r1_ = run_scorer("LFL1", path, "1")
    T4a = r0_["words"].get("canonical") == "FORM B PREFERRED"; T4b = r1_["words"].get("canonical") == "PREDICTED HALO PREFERRED"
    P(f"T4: noise-free form B canonical (s = {S.s[0]:.5f}) on {Rb.size} bins, 1 % errors, norm_frac 0: LFL1 " + "; ".join(f"{f} {w} (Delta {r0_['delta'].get(f, float('nan')):+.2f})" for f, w in r0_["words"].items())
      + f"; with LFL1_MUTATE=1 " + "; ".join(f"{f} {w} (Delta {r1_['delta'].get(f, float('nan')):+.2f})" for f, w in r1_["words"].items()))
    P(f"   T4 (the canonical footing, whose curve was injected): FORM B PREFERRED {'yes' if T4a else 'NO'}; swap detected {'yes' if T4b else 'NO'} -> {'PASS' if T4a and T4b else 'FAIL'}")
    bite = r1_["words"].get("canonical") == "PREDICTED HALO PREFERRED"
    P(f"   [T1's rule on a decisive file] the T4 form B file under LFL1_MUTATE=1 reads the word T1 forbids for a form B mock: {'yes, the T1 rule bites' if bite else 'NO'}")
    out["T1"]["rule_bites_on_T4_file"] = bool(bite)
    out["T4"] = dict(PASS=bool(T4a and T4b), words=r0_["words"], words_mutate=r1_["words"], delta=r0_["delta"], delta_mutate=r1_["delta"], nbins=int(Rb.size))
    allp = all(out[t]["PASS"] for t in ("T1", "T2", "T3", "T4"))
    P(f"TWINS ({label}): " + ", ".join(f"{t} {'PASS' if out[t]['PASS'] else 'FAIL'}" for t in ("T1", "T2", "T3", "T4")) + f" -> {'ALL PASS' if allp else 'NOT ALL PASS'}")
    out["ALL_PASS"] = allp
    return out


def t3_run(Tm, Pm, P):
    """A 5-star bin injected at R = 60 kpc: repair 1 must keep every bin at R <= 27.5 within 0.2 km/s; the frozen SB1 rule fails."""
    fr = frame(); g = np.random.default_rng(SEED + 99)
    phi = math.pi + np.radians(np.array([-4.0, -2.0, 0.0, 2.0, 4.0])); Rinj = 60.0
    x, y, z = Rinj * np.cos(phi), Rinj * np.sin(phi), np.full(5, 0.1)
    vR = np.array([250.0, -250.0, 220.0, -220.0, 240.0]); vphi = np.full(5, 200.0); vz = np.zeros(5)
    cs, sn = np.cos(phi), np.sin(phi); vx, vy = cs * vR + sn * vphi, sn * vR - cs * vphi
    o = SkyCoord(x=x * u.kpc, y=y * u.kpc, z=z * u.kpc, v_x=vx * u.km / u.s, v_y=vy * u.km / u.s, v_z=vz * u.km / u.s, frame=fr).transform_to(ICRS())
    inj = dict(ra=o.ra.deg, dec=o.dec.deg, plx=1.0 / o.distance.to_value(u.kpc), pmra=o.pm_ra_cosdec.to_value(u.mas / u.yr), pmdec=o.pm_dec.to_value(u.mas / u.yr),
               rv=o.radial_velocity.to_value(u.km / u.s))
    inj["eplx"] = 0.02 * inj["plx"]; inj["epmra"] = np.full(5, 0.005); inj["epmdec"] = np.full(5, 0.005); inj["rho"] = np.zeros(5); inj["erv"] = np.full(5, 0.5)
    inj["chem"] = np.ones(5, bool)
    keys = ("ra", "dec", "plx", "eplx", "pmra", "pmdec", "epmra", "epmdec", "rho", "rv", "erv", "chem")
    Ti = {k: np.concatenate([Tm[k], inj[k]]) for k in keys}; Tb = {k: Tm[k] for k in keys}
    E0 = Pm["edges"]; E1 = E0 + [(59.75, 60.25)]
    res = {}
    for name, rep in (("repair 1 (MWD1)", True), ("frozen SB1 rule (h over every bin)", False)):
        c = dict(CFG, repair1=rep)
        a = run_pipeline(Tb, c, edges=E1, boot=False); b = run_pipeline(Ti, c, edges=E1, boot=False)
        sc = np.array([e[1] <= RSCORE + 1e-9 for e in E1]) & np.isfinite(a["V"]) & (a["R"] <= RSCORE)
        dv = np.abs(b["V"] - a["V"])[sc]
        res[name] = dict(max_dV=float(np.nanmax(dv)), h_without=a["h"], h_with=b["h"], N_inj_bin=int(b["N"][-1]), R_inj_bin=float(b["R"][-1]), ok=bool(np.nanmax(dv) <= 0.2))
        P(f"T3 [{name}]: 5-star bin at R {b['R'][-1]:.2f} kpc (N {int(b['N'][-1])}) injected; h {a['h']:.2f} -> {b['h']:.2f} kpc; largest |dV| at R <= 27.5: "
          f"{np.nanmax(dv):.4f} km/s (<= 0.2: {'yes' if np.nanmax(dv) <= 0.2 else 'NO'})")
    Pn = run_pipeline(Ti, CFG, boot=False)
    P(f"   [info] with MWD1's own binning (NMIN 20) and no forced bin, the 5 stars form no bin: last bin R {Pn['R'][-1]:.2f} kpc, bins {len(Pn['edges'])} (without injection {len(E0)})")
    T3 = res["repair 1 (MWD1)"]["ok"] and not res["frozen SB1 rule (h over every bin)"]["ok"]
    P(f"   T3 {'PASS' if T3 else 'FAIL'} (repair 1 holds every scored bin within 0.2 km/s and the frozen SB1 rule fails, so the twin bites)")
    return dict(PASS=T3, detail=res)


# ------------------------------------------------------------------ steps
def step_r1(a):
    P = Log("r1"); header(P, "R1, code-path rehearsal on SB1's own input (criteria 6, C9): repairs 1-3 off, SB1's NMIN 5 and seed")
    P(f"inputs: {tagf(a.ou)}; {tagf(a.pm)}; reference {tagf(SB1_JSON)}; frozen SB1 script {tagf(SB1_PY)} (pinned 4b431be2..., imported for load/frame/to_cyl/slope, never edited, not run)")
    T, n0, ng = sb1_input(a.ou, a.pm); P(f"rows {n0}; finite astrometry, parallax > 0, rv, alpha: {ng} (SB1: 120309 / 120293)")
    k2 = k2_check(); P(f"K2 frame round trip of the solar velocity: {k2:.3g} km/s -> {'PASS' if k2 <= 0.01 else 'FAIL'}")
    c1 = SB.to_cyl(T["ra"], T["dec"], T["plx"], T["pmra"], T["pmdec"], T["rv"]); c2 = to_cyl(T["ra"], T["dec"], T["plx"], T["pmra"], T["pmdec"], T["rv"], frame())
    dmax = max(float(np.max(np.abs(x - y))) for x, y in zip(c1, c2)); P(f"this file's to_cyl vs SB1's own to_cyl on every row: max |difference| {dmax:.3g}")
    t0 = time.time(); Pp = run_pipeline(T, R1CFG, keep=True); P(f"run: disc {Pp['n']}, bins {len(Pp['edges'])}, h {Pp['h']:.4g} kpc ({time.time() - t0:.0f} s)")
    ref = json.load(open(SB1_JSON))
    sl = SB.slope(Pp["R"], Pp["V"]); sle = float(np.nanstd(np.array([SB.slope(Pp["R"], bb) for bb in Pp["boots"]]))); sl22 = SB.slope(Pp["R"], Pp["V"], 15.0, 22.0)
    cmp = {}
    def d(name, x, y):
        x, y = np.asarray(x, float), np.asarray(y, float)
        if x.shape != y.shape:
            cmp[name] = float("inf"); return
        both = np.isfinite(x) & np.isfinite(y); same_nan = np.array_equal(np.isfinite(x), np.isfinite(y))
        cmp[name] = float(np.max(np.abs(x[both] - y[both]))) if both.any() else 0.0
        if not same_nan:
            cmp[name] = float("inf")
    d("edges", np.array(Pp["edges"]), np.array(ref["edges"])); d("R", Pp["R"], ref["R"]); d("vc", Pp["V"], ref["vc"]); d("lo", Pp["lo"], ref["lo"]); d("hi", Pp["hi"], ref["hi"])
    hd = 0.0 if (math.isinf(Pp["h"]) and (ref["h_vR2"] is None or (isinstance(ref["h_vR2"], float) and math.isinf(ref["h_vR2"])))) else abs(Pp["h"] - float(ref["h_vR2"]))
    cmp["h_vR2"] = hd; cmp["n_disc"] = abs(Pp["n"] - ref["n_disc"]); cmp["slope_15_27p5"] = abs(sl - ref["slope_15_27p5"]); cmp["slope_err"] = abs(sle - ref["slope_err"]); cmp["slope_15_22"] = abs(sl22 - ref["slope_15_22"])
    for k, v in cmp.items():
        P(f"  {k:14s} max |difference| {v:.3g}")
    worst_kms = max(cmp["vc"], cmp["lo"], cmp["hi"])
    ok = worst_kms <= 1e-6 and cmp["edges"] == 0 and cmp["R"] <= 1e-9 and cmp["n_disc"] == 0 and cmp["h_vR2"] <= 1e-9
    P(f"R1: largest velocity difference (v_c, 16th, 84th percentiles, {len(ref['vc'])} bins) {worst_kms:.3g} km/s (<= 1e-6) -> {'PASS' if ok else 'FAIL'}")
    P(f"   h printed as SB1 prints it: {Pp['h']} (SB1 json h_vR2 {ref['h_vR2']}); disc {Pp['n']} (SB1 {ref['n_disc']})")
    P.write(dict(PASS=ok, worst_kms=worst_kms, diffs=cmp, n_disc=Pp["n"], nbins=len(Pp["edges"]), inputs=[os.path.basename(a.ou), os.path.basename(a.pm)], to_cyl_vs_sb1=dmax))
    return 0 if ok else 1


def standin_positions(a, P):
    T, n0, ng = sb1_input(a.ou, a.pm)
    P(f"STAND-IN positions (a rehearsal: the frozen G2 / twins run on design B's real positions after the cross-match): {tagf(a.ou)}; {tagf(a.pm)}")
    P(f"  SB1's Ou+24 rows {n0}, finite {ng}; used: sky positions, Ou+24 spectrophotometric parallax and its error, DR4 proper-motion errors and correlation, "
      "APOGEE RV errors; the stand-in's chemistry flag is SB1's [alpha/Fe] < 0.12 (design B uses Zhang [Fe/H] >= -0.6); its velocities are NOT used; "
      "magnitudes are not used by the mock")
    keys = ("ra", "dec", "plx", "eplx", "epmra", "epmdec", "rho", "erv", "chem")
    ok = T["plx"] / T["eplx"] >= SNR_MIN
    P(f"  design B's parallax S/N cut (C5, w / err >= 5) applied to the stand-in as well: {int(ok.sum())} of {ok.size} kept "
      "(without it, a few S/N < 1 stars dominate the Monte Carlo covariance of their bins)")
    return {k: T[k][ok] for k in keys}


def step_g2_rehearsal(a):
    P = Log("g2_rehearsal"); header(P, "G2 REHEARSAL on a STAND-IN (SB1's Ou+24 sample positions and errors); not the frozen G2, which runs on the real positions")
    Tpos = standin_positions(a, P)
    r = g2_run(Tpos, P, "REHEARSAL ON A STAND-IN", a.nreal)
    P("This is a rehearsal on a stand-in. The frozen G2 runs on design B's cross-matched positions (--gate-g2) before any velocity is read.")
    P.write(dict(rehearsal_on_standin=True, **r))
    return 0


def step_twins_rehearsal(a):
    P = Log("twins"); header(P, "TWINS T1-T4 (criteria 6) on synthetic samples built on a STAND-IN (SB1's Ou+24 positions and errors)")
    Tpos = standin_positions(a, P)
    r = twins_run(Tpos, P, "REHEARSAL ON A STAND-IN", os.path.join(OUT, "twin_files_standin"))
    P("T1 and T4 are re-run on design B's real positions (--twins) before any velocity is read; T2 and T3 need only a synthetic sample.")
    P.write(dict(rehearsal_on_standin=True, **r))
    return 0


def zhang_done(logp, zdir):
    done = set()
    if os.path.exists(logp):
        for ln in open(logp, errors="replace"):
            if re.search(r"\bOK\b", ln) and not re.search(r"NOT OK|FAIL|MISMATCH|ERROR|BAD", ln, re.I):
                done.update(re.findall(r"stellar_params_catalog_\d\d\.h5", ln))
    return sorted(os.path.join(zdir, f) for f in done if os.path.exists(os.path.join(zdir, f)))


ICRS2GAL = np.array([[-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
                     [+0.4941094278755837, -0.4448296299600112, +0.7469822444972189],
                     [-0.8676661490190047, -0.1980763734312015, +0.4559837761750669]])
SIN_B16 = math.sin(math.radians(16.0))
ZCHUNK = 4_000_000


def zhang_index_one(h5):
    import h5py
    base = os.path.splitext(os.path.basename(h5))[0]; d = os.path.dirname(h5)
    out, meta = os.path.join(d, base + "_idx_b16.npz"), os.path.join(d, base + "_idx_b16.json")
    size = os.path.getsize(h5)
    if os.path.exists(meta) and os.path.exists(out):
        mm = json.load(open(meta))
        if mm.get("complete") and mm.get("src_size") == size:
            mm["skipped"] = True; return mm
    t0 = time.time(); cnt = dict(rows=0, b16=0, b16_qf_lt8=0, b16_w_pos=0, b16_snr5=0, b16_all_three=0, b16_all_three_qf0=0)
    cols = {k: [] for k in ("ra", "dec", "sid", "w", "w_err", "feh", "logg", "E", "qf")}
    with h5py.File(h5, "r") as f:
        n = f["ra"].shape[0]; cnt["rows"] = int(n)
        for j0 in range(0, n, ZCHUNK):
            j1 = min(n, j0 + ZCHUNK)
            ra = f["ra"][j0:j1].astype(np.float64); dec = f["dec"][j0:j1].astype(np.float64)
            rr, dd = np.radians(ra), np.radians(dec); cd = np.cos(dd)
            sinb = ICRS2GAL[2, 0] * cd * np.cos(rr) + ICRS2GAL[2, 1] * cd * np.sin(rr) + ICRS2GAL[2, 2] * np.sin(dd)
            m = np.abs(sinb) < SIN_B16
            est = f["stellar_params_est"][j0:j1][m]; err = f["stellar_params_err"][j0:j1][m]
            qf = f["quality_flags"][j0:j1][m]; sid = f["gdr3_source_id"][j0:j1][m]
            w, we = est[:, 4], err[:, 4]
            with np.errstate(divide="ignore", invalid="ignore"):
                q1, q2, q3 = qf < QF_MAX, w > 0, (w / we) >= SNR_MIN
            cnt["b16"] += int(m.sum()); cnt["b16_qf_lt8"] += int(q1.sum()); cnt["b16_w_pos"] += int(q2.sum()); cnt["b16_snr5"] += int(q3.sum())
            cnt["b16_all_three"] += int((q1 & q2 & q3).sum()); cnt["b16_all_three_qf0"] += int(((qf == 0) & q2 & q3).sum())
            for k, v in (("ra", ra[m]), ("dec", dec[m]), ("sid", sid.astype(np.int64)), ("w", w), ("w_err", we), ("feh", est[:, 1]), ("logg", est[:, 2]), ("E", est[:, 3]), ("qf", qf)):
                cols[k].append(v)
    tmp = out + ".tmp"
    with open(tmp, "wb") as fh:
        np.savez(fh, **{k: np.concatenate(v) for k, v in cols.items()})
    os.replace(tmp, out)
    mm = dict(src=os.path.basename(h5), src_size=size, index=os.path.basename(out), complete=True, counts=cnt, seconds=time.time() - t0,
              note="every Zhang row with |b| < 16 deg is kept (quality applied after the cross-match, criteria 3 order)")
    json.dump(mm, open(meta, "w"), indent=1)
    return mm


def step_zhang_index(a):
    from multiprocessing import get_context
    P = Log("zhang_index"); header(P, "Zhang+23 positional index (|b| < 16 deg; DR4 query is |b| < 15)")
    P(f"index files go next to the HDF5 files (outside the repo); log read: {os.path.basename(a.zhang_log)}; workers <= {min(a.workers, MAX_WORKERS)}; nice inherited")
    allstat = {}
    while True:
        disk_ok(a.zhang_dir, P)
        done = zhang_done(a.zhang_log, a.zhang_dir)
        todo = [h for h in done if not os.path.exists(os.path.splitext(h)[0] + "_idx_b16.json")]
        P(f"{time.strftime('%H:%M:%S')}: finished downloads per the log: {len(done)} of 10; to index now: {len(todo)}")
        if done:
            with get_context("spawn").Pool(min(a.workers, MAX_WORKERS, max(1, len(done)))) as pool:
                for mm in pool.imap_unordered(zhang_index_one, done):
                    allstat[mm["src"]] = mm
                    c = mm["counts"]
                    P(f"  {mm['src']}: rows {c['rows']}, |b|<16 {c['b16']}, of which qf<8 {c['b16_qf_lt8']}, w>0 {c['b16_w_pos']}, w/err>=5 {c['b16_snr5']}, "
                      f"all three {c['b16_all_three']} (" + ("already indexed" if mm.get("skipped") else f"{mm['seconds']:.0f} s") + ")")
        if len(allstat) >= 10 or not a.watch:
            break
        time.sleep(60)
    tot = {k: sum(m["counts"][k] for m in allstat.values()) for k in ("rows", "b16", "b16_all_three", "b16_all_three_qf0")} if allstat else {}
    P(f"indexed files {len(allstat)} of 10; totals {tot}" + ("" if len(allstat) >= 10 else " -- INCOMPLETE: rerun --zhang-index (resumable) after the downloads finish"))
    P.write(dict(files={k: v for k, v in allstat.items()}, n_indexed=len(allstat), totals=tot))
    return 0


def step_xmatch(a):
    from scipy.spatial import cKDTree
    P = Log("xmatch"); header(P, "cross-match DR4 x Zhang+23 (criteria 3.1; C4). No velocity is read or written.")
    disk_ok(a.work_dir, P)
    idx = sorted(glob.glob(os.path.join(a.zhang_dir, "stellar_params_catalog_*_idx_b16.npz")))
    P(f"Zhang index files {len(idx)} of 10")
    if len(idx) < 10 and not a.allow_partial_zhang:
        P("REFUSED: the Zhang index is incomplete; a partial index would drop matches silently (finish --zhang-index first)"); P.write(dict(refused=True)); return 2
    cm = colmap_from(a, P)
    files = dr4_files(a.dr4_dir)
    D = read_dr4(files, XM_COLS, cm, P)
    n = D["source_id"].size
    cosd = np.cos(np.radians(D["dec"])); okpm = np.isfinite(D["pmra"]) & np.isfinite(D["pmdec"])
    ra16 = D["ra"] - np.where(okpm, XM_DT_YR * D["pmra"] / cosd / 3.6e6, 0.0)
    dec16 = D["dec"] - np.where(okpm, XM_DT_YR * D["pmdec"] / 3.6e6, 0.0)
    P(f"DR4 rows {n}; propagated J2017.5 -> J2016.0 with the DR4 proper motion (pmra = mu_alpha* / cos dec): {int(okpm.sum())}; no proper motion (kept at J2017.5): {int((~okpm).sum())}")
    U = np.column_stack([np.cos(np.radians(dec16)) * np.cos(np.radians(ra16)), np.cos(np.radians(dec16)) * np.sin(np.radians(ra16)), np.sin(np.radians(dec16))])
    chord = 2 * math.sin(math.radians(XM_ARCSEC / 3600.0) / 2)
    bd = np.full(n, np.inf); bf = np.full(n, -1, np.int64); bj = np.full(n, -1, np.int64)
    for fi, f in enumerate(idx):
        Z = np.load(f); zr, zd = Z["ra"], Z["dec"]
        tree = cKDTree(np.column_stack([np.cos(np.radians(zd)) * np.cos(np.radians(zr)), np.cos(np.radians(zd)) * np.sin(np.radians(zr)), np.sin(np.radians(zd))]),
                       leafsize=32, balanced_tree=False, compact_nodes=False)
        dd, jj = tree.query(U, k=1, distance_upper_bound=chord, workers=min(a.workers, MAX_WORKERS))
        better = dd < bd; bd[better] = dd[better]; bf[better] = fi; bj[better] = jj[better]
        P(f"  {os.path.basename(f)}: {zr.size} Zhang rows; DR4 rows with a candidate here {int(np.isfinite(dd).sum())}")
        del tree, Z
    has = bf >= 0
    P(f"DR4 rows with a Zhang star within {XM_ARCSEC} arcsec (nearest): {int(has.sum())}; no match (dropped): {int((~has).sum())}")
    key = bf * (1 << 40) + bj; cand = np.where(has)[0]
    o = cand[np.lexsort((bd[cand], key[cand]))]; first = np.ones(o.size, bool); first[1:] = key[o][1:] != key[o][:-1]
    keep = np.sort(o[first])
    P(f"Zhang stars claimed by two or more DR4 rows: the nearer kept; DR4 rows dropped {int(o.size - keep.size)}; kept {keep.size}")
    X = {c: D[c][keep] for c in XM_COLS if c not in XM_NOT_WRITTEN}
    X = {("bp" if c == "phot_bp_mean_mag" else "rp" if c == "phot_rp_mean_mag" else "g" if c == "phot_g_mean_mag" else c): v for c, v in X.items()}
    X["sep_arcsec"] = np.degrees(2 * np.arcsin(bd[keep] / 2)) * 3600.0; X["propagated"] = okpm[keep]
    zc = {k: np.empty(keep.size, dt) for k, dt in (("z_sid", np.int64), ("z_ra", np.float64), ("z_dec", np.float64), ("z_w", np.float64), ("z_werr", np.float64),
                                                     ("z_feh", np.float64), ("z_logg", np.float64), ("z_E", np.float64), ("z_qf", np.int64))}
    for fi, f in enumerate(idx):
        mk = bf[keep] == fi
        if not mk.any():
            continue
        Z = np.load(f); jj = bj[keep][mk]
        for k, src in (("z_sid", "sid"), ("z_ra", "ra"), ("z_dec", "dec"), ("z_w", "w"), ("z_werr", "w_err"), ("z_feh", "feh"), ("z_logg", "logg"), ("z_E", "E"), ("z_qf", "qf")):
            zc[k][mk] = Z[src][jj]
    X.update(zc)
    os.makedirs(a.work_dir, exist_ok=True)
    outp = os.path.join(a.work_dir, "mwd1_xmatch.npz"); tmp = outp + ".tmp"
    with open(tmp, "wb") as fh:
        np.savez(fh, **X)
    os.replace(tmp, outp)
    T, seq = sample_from_xmatch(X)
    P("counts (criteria 3 items 1-3):"); [P(f"  {k:45s} {v}") for k, v in seq]
    P(f"  [Fe/H] >= -0.6 among them (applied with the disc cuts): {int(T['chem'].sum())}")
    P(f"wrote {tagf(outp)} (outside the repo): ids, positions, parallaxes, logg, colour, magnitudes, error columns, Zhang columns; NO velocity")
    P(f"separation median {np.median(X['sep_arcsec']):.3f} arcsec, 99th pct {np.percentile(X['sep_arcsec'], 99):.3f}")
    P.write(dict(n_dr4=n, n_matched=int(has.sum()), n_kept=int(keep.size), counts=seq, xmatch_file=os.path.basename(outp), dr4_files=[os.path.basename(f) for f in files],
                 zhang_index_files=[os.path.basename(f) for f in idx], partial_zhang=len(idx) < 10))
    return 0


def load_xmatch(a):
    p = os.path.join(a.work_dir, "mwd1_xmatch.npz")
    if not os.path.exists(p):
        raise SystemExit("no cross-match file in --work-dir (run --xmatch)")
    Z = np.load(p); return {k: Z[k] for k in Z.files}, p


def step_g1(a):
    P = Log("g1_dr4_frozen"); header(P, "G1 AS FROZEN, distance scale (criteria 6), printed first (A2.6). No velocity column is read.")
    X, p = load_xmatch(a); P(f"input {tagf(p)}")
    T, seq = sample_from_xmatch(X)
    P("sample (criteria 3 items 1-3, before any disc cut and before any velocity):"); [P(f"  {k:45s} {v}") for k, v in seq]
    tpb = T["tentative_parallax_bias"]; sgn = -1.0 if a.plx_bias_sign == "subtract" else +1.0
    P(f"tentative_parallax_bias applied as parallax {'-' if sgn < 0 else '+'} bias (--plx-bias-sign {a.plx_bias_sign}; ESA's gaia_source text as read in products/PRODUCTS_SCAN.md: 'to be subtracted from parallax')")
    pc = T["parallax"] + sgn * tpb
    nb = int((~np.isfinite(tpb)).sum()); P(f"rows with null tentative_parallax_bias (no corrected parallax; not used by G1): {nb}")
    with np.errstate(divide="ignore", invalid="ignore"):
        m = np.isfinite(pc) & np.isfinite(T["parallax_error"]) & (pc / T["parallax_error"] > G1_SNR)
        ratio = pc[m] * (1.0 / T["z_w"][m])
    N = int(m.sum()); med = float(np.median(ratio)) if N else float("nan")
    if N < G1_NMIN:
        word = "NOT EVALUABLE"
    else:
        word = "PASS" if G1_LO <= med <= G1_HI else "FAIL"
    P(f"G1: stars with corrected parallax / parallax_error > 10: {N}; median (corrected parallax x d) {med:.4f} (in [{G1_LO}, {G1_HI}]) -> {word}"
      + ("" if word == "PASS" else " -> NO VERDICT (DISTANCE SCALE), with the as-computed word printed after it"))
    P("Stated: Zhang's parallax uses the DR3 parallax as a measurement, so this gate is partly circular. It checks the scale, not independence.")
    if N:
        q = np.percentile(ratio, [16, 50, 84]); P(f"  [info] 16/50/84th pct of the ratio {q[0]:.4f} / {q[1]:.4f} / {q[2]:.4f}")
    P.write(dict(word=word, N=N, median=med, sign=a.plx_bias_sign, null_bias=nb, counts=seq))
    # G1' (AMENDMENT A2): no cut on the DR4 parallax or its S/N; overall and per Zhang-parallax bin
    if sha(AMEND2_PATH) != AMEND2_SHA:
        raise SystemExit("REFUSED: AMENDMENT_A2.md is not the committed amendment")
    Q = Log("g1_dr4"); header(Q, f"G1' (AMENDMENT A2, sha256 {AMEND2_SHA[:12]}): the distance-scale gate that decides. No velocity column is read.")
    Q(f"G1 as frozen (printed first): {word} (median {med:.4f} on {N} stars with DR4 S/N > {G1_SNR:g})")
    with np.errstate(divide="ignore", invalid="ignore"):
        ma = np.isfinite(pc) & np.isfinite(T["parallax_error"])
        ra = pc[ma] * (1.0 / T["z_w"][ma]); wz = T["z_w"][ma]
    Na = int(ma.sum()); meda = float(np.median(ra)) if Na else float("nan")
    Q(f"A2.1-A2.2: stars with a finite corrected parallax and error, NO cut on the DR4 parallax or its S/N: {Na}; median (corrected parallax x d) {meda:.4f} (in [{G1_LO}, {G1_HI}])")
    bins, okb = [], True
    for lo, hi in zip(G1A_EDGES[:-1], G1A_EDGES[1:]):
        k = (wz >= lo) & (wz < hi); n = int(k.sum())
        mb = float(np.median(ra[k])) if n else float("nan"); used = n >= G1_NMIN
        inb = bool(used and G1_LO <= mb <= G1_HI)
        if used and not inb:
            okb = False
        bins.append(dict(w_lo=lo, w_hi=hi, n=n, median=mb, counted=used, inside=inb))
        Q(f"  A2.3 w_Z [{lo:5.2f},{hi:6.2f}) mas  n {n:8d}  median {mb:.4f}  " + ("in window" if inb else "OUTSIDE" if used else "not counted (< 100 stars)"))
    if Na < G1_NMIN:
        worda = "NOT EVALUABLE"
    else:
        worda = "PASS" if (G1_LO <= meda <= G1_HI and okb) else "FAIL"
    Q(f"G1' (Amendment A2): overall {'in' if G1_LO <= meda <= G1_HI else 'OUTSIDE'} window; every counted bin in window: {okb} -> {worda}"
      + ("" if worda == "PASS" else " -> NO VERDICT (DISTANCE SCALE), with the as-computed word printed after it"))
    Q(f"G1 as frozen: {word}; G1' (Amendment A2): {worda}")
    Q("Disclosed (A2): written after these numbers were seen in DEPARTURES D5 (bins 0.1-5 mas), before any velocity; the end bins [0, 0.1) and [5, inf) were not looked at.")
    Q("Stated: Zhang's parallax uses the DR3 parallax as a measurement, so this gate is partly circular. It checks the scale, not independence.")
    Q.write(dict(word=worda, as_frozen_word=word, as_frozen=dict(N=N, median=med), N=Na, median=meda, bins=bins, sign=a.plx_bias_sign, amendment_sha=AMEND2_SHA, counts=seq))
    return 0


def real_positions(a, P):
    X, p = load_xmatch(a); P(f"input {tagf(p)}")
    T, seq = sample_from_xmatch(X)
    P("positions sample (criteria 3 items 1-3; [Fe/H] flag): "); [P(f"  {k:45s} {v}") for k, v in seq]
    keys = ("ra", "dec", "plx", "eplx", "epmra", "epmdec", "rho", "erv", "chem")
    ok = np.ones(T["ra"].size, bool)
    for k in ("epmra", "epmdec", "rho", "erv"):
        ok &= np.isfinite(T[k])
    P(f"  finite proper-motion and RV errors (needed by the mock's noise): {int(ok.sum())}")
    return {k: T[k][ok] for k in keys}


def step_g2(a):
    Tpos = None
    P0 = Log("g2_dr4_frozen"); header(P0, "G2 AS FROZEN on design B's real positions (criteria 6; C8), printed first (A1.7). No velocity column is read.")
    Tpos = real_positions(a, P0)
    r0 = g2_run(Tpos, P0, "design B real positions, as frozen", a.nreal); P0.write(r0)
    P = Log("g2_dr4"); header(P, "G2' (AMENDMENT A1) on design B's real positions: the gate that decides. No velocity column is read.")
    r = g2a_run(Tpos, P, "design B real positions")
    r["as_frozen_word"] = r0["word"]; P(f"G2 as frozen: {r0['word']}; G2' (Amendment A1): {r['word']}")
    P.write(r); return 0


def step_g2a_rehearsal(a):
    P = Log("g2a_rehearsal"); header(P, "G2' (AMENDMENT A1) REHEARSAL ON A STAND-IN (SB1's Ou+24 positions); not design B's sample")
    r = g2a_run(standin_positions(a, P), P, "STAND-IN")
    P("This is a rehearsal on a stand-in, run after AMENDMENT_A1.md was committed. The real G2' runs on design B's positions (--gate-g2).")
    P.write(r); return 0


def step_twins(a):
    P = Log("twins_dr4"); header(P, "TWINS T1-T4 on design B's real positions (criteria 6). No velocity column is read.")
    r = twins_run(real_positions(a, P), P, "design B real positions", os.path.join(OUT, "twin_files_dr4"))
    P.write(r); return 0


def build_star_table(a, P, X, logg_src="dr4", qf="lt8", dist="zhang"):
    V = np.load(os.path.join(a.work_dir, "mwd1_vel.npz"))
    T, seq = sample_from_xmatch(X, logg_src, qf, dist)
    pos = {s: i for i, s in enumerate(V["source_id"].tolist())}
    take = np.array([pos.get(int(s), -1) for s in T["source_id"]])
    for k in ("pmra", "pmdec", "radial_velocity"):
        T[k] = np.where(take >= 0, V[k][np.clip(take, 0, None)], np.nan)
    T["rv"] = T["radial_velocity"]
    ok = np.ones(T["ra"].size, bool)
    for k in ("pmra", "pmdec", "rv", "epmra", "epmdec", "rho", "erv", "plx", "eplx"):
        ok &= np.isfinite(T[k])
    seq = seq + [("finite DR4 pm, RV and their errors (item 4)", int(ok.sum()))]
    return {k: v[ok] for k, v in T.items()}, seq


def gates_written(P):
    need = ["g1_dr4.json", "g2_dr4.json", "twins_dr4.json"]
    miss = [f for f in need if not os.path.exists(os.path.join(OUT, f))]
    if miss:
        P(f"REFUSED: the gates before any velocity (criteria 6) are not all written: missing {miss}"); return False
    for f in need:
        P(f"  gate output present: {tagf(os.path.join(OUT, f))}")
    return True


def step_curve(a):
    P = Log("curve"); header(P, "the curve (criteria 3 items 4-5, section 4). Velocities are read here for the first time.")
    if not gates_written(P):
        P.write(dict(refused=True)); return 2
    X, p = load_xmatch(a); P(f"input {tagf(p)}")
    cm = colmap_from(a, P)
    D = read_dr4(dr4_files(a.dr4_dir), VEL_COLS, cm, P)
    want = set(X["source_id"].tolist()); m = np.array([s in want for s in D["source_id"].tolist()])
    velp = os.path.join(a.work_dir, "mwd1_vel.npz"); tmp = velp + ".tmp"
    with open(tmp, "wb") as fh:
        np.savez(fh, **{k: D[k][m] for k in VEL_COLS})
    os.replace(tmp, velp)
    T, seq = build_star_table(a, P, X)
    k2 = k2_check(); P(f"K2 frame round trip of the solar velocity: {k2:.3g} km/s -> {'PASS' if k2 <= 0.01 else 'FAIL'}")
    t0 = time.time(); Pp = run_pipeline(T, CFG, keep=True)
    P("counts at every cut:"); [P(f"  {k:45s} {v}") for k, v in seq + Pp["cuts"][1:]]
    R_, phi_, z_, _, _, vz_ = to_cyl(T["ra"], T["dec"], T["plx"], T["pmra"], T["pmdec"], T["rv"], frame())
    cut_masks(T, R_, phi_, z_, vz_, CFG); R_, cum = cut_masks.last
    per_bin = {name: [int(((R_ >= e0) & (R_ < e1) & mk).sum()) for e0, e1 in Pp["edges"]] for name, mk in cum}
    P("counts per bin at every cumulative cut (stars with R in the bin's range): " + "; ".join(f"{k}" for k in per_bin))
    for i, (e0, e1) in enumerate(Pp["edges"]):
        P(f"  [{e0:.1f},{e1:.1f})  " + "  ".join(f"{k} {per_bin[k][i]}" for k in per_bin))
    P(f"bins {len(Pp['edges'])}; repair 1 h = {Pp['h']:.3f} kpc" + (" (slope >= 0: h = infinity)" if math.isinf(Pp["h"]) else "") + f" ({time.time() - t0:.0f} s)")
    for i, (e0, e1) in enumerate(Pp["edges"]):
        P(f"  R {Pp['R'][i]:6.2f} [{e0:.1f},{e1:.1f})  v_c {Pp['V'][i]:7.2f}  +{Pp['hi'][i] - Pp['V'][i]:5.2f} -{Pp['V'][i] - Pp['lo'][i]:5.2f}  N {int(Pp['N'][i])}"
          + ("" if Pp["R"][i] <= RSCORE else "  (R > 27.5: not passed to the scorers)"))
    P.write(dict(edges=Pp["edges"], R=Pp["R"], V=Pp["V"], lo=Pp["lo"], hi=Pp["hi"], half=Pp["half"], N=Pp["N"], h=Pp["h"], h_boot=Pp["h_boot"], n=Pp["n"], counts=seq + Pp["cuts"][1:], counts_per_bin=per_bin,
                 vel_file=os.path.basename(velp)))
    return 0


def step_brackets(a):
    P = Log("brackets"); header(P, "brackets, FRAGILE variants and the random-only variant (criteria 7)")
    cur = json.load(open(os.path.join(OUT, "curve.json")))
    X, p = load_xmatch(a); T, seq = build_star_table(a, P, X)
    Pp = run_pipeline(T, CFG, keep=True)
    same = np.allclose(np.nan_to_num(Pp["V"]), np.nan_to_num(np.array(cur["V"], dtype=float)), rtol=0, atol=1e-9)
    P(f"primary rerun equals curve.json: {same}")
    if not same:
        raise SystemExit("primary rerun differs from curve.json")
    out = dict(primary=dict(R=Pp["R"], V=Pp["V"], half=Pp["half"], N=Pp["N"], h=Pp["h"]), variants={})
    def rec(name, r, note=""):
        out["variants"][name] = dict(R=r["R"], V=r["V"], half=r.get("half"), N=r.get("N"), h=r.get("h"), n=r.get("n"), note=note, r0=r.get("r0", R0))
        P(f"  {name:12s} n {r.get('n', 0):7d}  h {r.get('h', float('nan')):8.3f}  dV median {np.nanmedian(r['V'] - Pp['V']):+7.3f} km/s  {note}")
    sysv, half, b2b = bin_to_bin(T, CFG, Pp, boot=True)
    for k, r in b2b.items():
        rec(k, r)
    nf, med, coh, hh = coherent(T, CFG, Pp, boot=True)
    for k, r in coh.items():
        if k.startswith("R0_"):
            r["r0"] = float(k.split("_")[1])
        rec(k, r)
    P(f"bin-to-bin systematic per pair, median over scored bins (km/s): " + ", ".join(f"{g} {np.nanmedian(v[Pp['R'] <= RSCORE]):.3f}" for g, v in half.items()))
    P(f"norm_frac = {nf:.5f} from medians " + ", ".join(f"{g} {v:.5f}" for g, v in med.items()) + f"; h bootstrap 16/84 % = {hh[0]:.3f} / {hh[1]:.3f} kpc")
    for name, kw, tsrc in (("z0.5", dict(zmode="z0.5"), {}), ("trim5", dict(trim=5), {})):
        rec(name, run_pipeline(T, dict(CFG, **kw), edges=Pp["edges"]))
    for name, src in (("gspphot", dict(dist="gspphot")), ("zhang_logg", dict(logg_src="zhang")), ("qf0", dict(qf="eq0"))):
        Tv, sv = build_star_table(a, P, X, **src)
        rec(name, run_pipeline(Tv, CFG, edges=Pp["edges"]), note=f"sample {sv[-1][1]}" + (" (distance error: Zhang's fractional parallax error; no gspphot error column is fetched)" if name == "gspphot" else ""))
    out.update(sys=sysv, sys_half=half, norm_frac=nf, norm_medians=med, h16_84=hh)
    P.write(out); return 0


def step_build_file(a):
    P = Log("build_file"); header(P, "measurement files in MWB1's schema (criteria 7)")
    cur = json.load(open(os.path.join(OUT, "curve.json"))); B = json.load(open(os.path.join(OUT, "brackets.json")))
    f = lambda x: np.array([np.nan if v is None else v for v in x], dtype=float)
    R, V, half, sysv = f(cur["R"]), f(cur["V"]), f(cur["half"]), f(B["sys"])
    g2 = json.load(open(os.path.join(OUT, "g2_dr4.json"))); look = smock_lookup(g2["sigma_mock"])     # A1.5: sigma_rand = max(bootstrap, sigma_mock x V)
    srand = lambda edges, Rx, Vx, hx: np.maximum(hx, look(edges, Rx) * Vx)
    half_boot = half; half = srand(cur.get("edges"), R, V, half_boot)
    P(f"A1.5: random error = max(bootstrap, set-A mock scatter x V); raised in {int(np.sum(half > half_boot))} of {half.size} bins "
      f"(median ratio {np.nanmedian(half / half_boot):.3f})")
    sig = np.hypot(half, sysv); nf = B["norm_frac"]
    info = dict(N=cur["N"], h=cur["h"], n_disc=cur["n"], norm_medians=B["norm_medians"], counts=cur["counts"], word_line=WORD_LINE)
    prim = measurement_file(R, V, sig, nf, R0, FILE_ID, info)
    path = os.path.join(OUT, "mwd1_dr4_mwb1.json"); json.dump(prim, open(path, "w"), indent=1)
    P(f"wrote {tagf(path)}: {len(prim['curve']['R'])} bins (R <= 27.5), norm_frac {nf:.5f}, dropped {len(prim['mwd1_info']['dropped_bins'])}")
    rnd = measurement_file(R, V, half, nf, R0, FILE_ID + ", random errors only (variant, no weight)", dict(info, variant="random errors only"))
    p2 = os.path.join(OUT, "mwd1_dr4_mwb1_random_only.json"); json.dump(rnd, open(p2, "w"), indent=1); P(f"wrote {tagf(p2)}")
    fd = os.path.join(OUT, "fragile"); os.makedirs(fd, exist_ok=True)
    for name, v in B["variants"].items():
        Rv, Vv = f(v["R"]), f(v["V"]); hv = srand(None, Rv, Vv, f(v["half"])) if v.get("half") is not None else half
        A = measurement_file(Rv, Vv, np.hypot(hv, sysv), nf, v.get("r0", R0), FILE_ID + f", FRAGILE bracket {name} (no weight)", dict(info, variant=name))
        pp = os.path.join(fd, f"mwd1_dr4_mwb1_{name}.json"); json.dump(A, open(pp, "w"), indent=1)
        P(f"  FRAGILE file {os.path.basename(pp)}: {len(A['curve']['R'])} bins")
    P("FRAGILE files carry the variant's R and V, sigma_stat = the variant's bootstrap half-width (+) the primary's bin-to-bin systematic, and the primary's norm_frac.")
    P.write(dict(primary=os.path.basename(path), n_bins=len(prim["curve"]["R"]), norm_frac=nf)); return 0


def step_score(a):
    P = Log("score"); header(P, "scores (criteria 1, 7, 8): LFL1 and MWB1 unchanged, each file scored once")
    P(WORD_LINE); [P("  " + s) for s in PARAM_LINES]
    path = os.path.join(OUT, "mwd1_dr4_mwb1.json"); P(f"primary file {tagf(path)}; LFL1 {tagf(LFL1_PY)}; MWB1 {tagf(MWB1_PY)}")
    L = run_scorer("LFL1", path); M = run_scorer("MWB1", path)
    for ln in L["stdout"].splitlines():
        if ln.startswith("  ["):
            P("  LFL1 " + ln.strip())
    P(f"  MWB1 rows: {json.dumps(M['common'])}")
    g1 = json.load(open(os.path.join(OUT, "g1_dr4.json"))); g2 = json.load(open(os.path.join(OUT, "g2_dr4.json"))); tw = json.load(open(os.path.join(OUT, "twins_dr4.json")))
    r1p = os.path.join(OUT, "r1.json"); r1 = json.load(open(r1p)) if os.path.exists(r1p) else dict(PASS=None)
    frag = {}
    for fp in sorted(glob.glob(os.path.join(OUT, "fragile", "*.json"))):
        r = run_scorer("LFL1", fp); m2 = run_scorer("MWB1", fp)
        frag[os.path.basename(fp)] = dict(words=r["words"], delta=r["delta"], mwb1_P2=m2["common"])
    rnd = run_scorer("LFL1", os.path.join(OUT, "mwd1_dr4_mwb1_random_only.json"))
    words = {}
    for foot in ("canonical", "alt"):
        w = L["words"][foot]; changed = [k for k, v in frag.items() if v["words"].get(foot) != w]
        fr = " FRAGILE (changed by " + ", ".join(changed) + ")" if changed else " (not FRAGILE)"
        pre = []
        if g1["word"] != "PASS":
            pre.append("NO VERDICT (DISTANCE SCALE)")
        if g2["word"] != "PASS":
            pre.append("NO VERDICT (KNOWN ANSWER)")
        final = (" / ".join(pre) + f"; as computed: {w}" if pre else w) + fr
        words[foot] = dict(final=final, as_computed=w, fragile=changed, delta=L["delta"].get(foot))
        gl = f"G1 as frozen: {g1.get('as_frozen_word', 'not run')}; G1' (Amendment A2): {g1['word']}; G2 as frozen: {g2.get('as_frozen_word', 'not run')}; G2' (Amendment A1): {g2['word']}"
        words[foot]["gate_line"] = gl
        P(f"[{foot}] WORD: {final}; Delta {L['delta'].get(foot)}; random-only variant (no weight): {rnd['words'].get(foot)}  [{gl}]")
    P(f"G1 as frozen: {g1.get('as_frozen_word', 'not run')}; G1' (Amendment A2): {g1['word']}")
    P(f"G2 as frozen: {g2.get('as_frozen_word', 'not run')}; G2' (Amendment A1): {g2['word']}")
    P(f"gates: G1' {g1['word']}; G2' {g2['word']}; twins {'ALL PASS' if tw.get('ALL_PASS') else 'NOT ALL PASS'}; R1 {'not found in the output folder' if r1.get('PASS') is None else 'PASS' if r1['PASS'] else 'FAIL'}")
    try:
        OD = load_module("mwd1_odds", ODDS_PY)
        A = json.load(open(path)); c = A["curve"]
        w = {"uniform over the four masses": [0.25] * 4}
        g = np.exp(-0.5 * ((np.array(OD.MASSES) - 1.08e12) / 0.18e12) ** 2); w["mass-informed (Gaussian 1.08 +- 0.18 e12)"] = list(g / g.sum())
        R = np.array(c["R"]) * 8.122 / R0; V = np.array(c["V"]); st = np.array(c["sigma_stat"]); kk = (R >= OD.S.Rc[0]) & (R <= OD.S.Rc[-1])
        odds = {foot: OD.odds_block(R[kk], V[kk], st[kk], float(c["norm_frac"]), foot, w) for foot in ("canonical", "alt")}
        for foot, o in odds.items():
            P(f"[{foot}] POST HOC odds (information): profile LR(F:L) {o['profile_LR_F_over_L']:.3g}; " + "; ".join(f"{k} {v:.3g}" for k, v in o.items() if k.startswith("BF_")))
    except Exception as e:     # information only
        odds = dict(error=str(e)); P(f"post hoc odds not computed: {e}")
    P(WORD_LINE)
    P.write(dict(words=words, lfl1=dict(words=L["words"], delta=L["delta"], chi2=L["chi2"]), mwb1=M["common"], fragile=frag, random_only=rnd["words"], odds=odds,
                 gates=dict(G1=g1["word"], G1_as_frozen=g1.get("as_frozen_word"), G2=g2["word"], G2_as_frozen=g2.get("as_frozen_word"), twins=tw.get("ALL_PASS"), R1=r1.get("PASS"))))
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for s in ("zhang-index", "xmatch", "gate-g1", "gate-g2", "twins", "curve", "brackets", "build-file", "score", "r1", "g2-rehearsal", "g2a-rehearsal", "twins-rehearsal"):
        ap.add_argument("--" + s, action="store_true")
    ap.add_argument("--watch", action="store_true", help="with --zhang-index: poll the download log every 60 s until all ten files are indexed")
    ap.add_argument("--zhang-dir", default=os.path.join(EXT, "mwd1_zhang23"))
    ap.add_argument("--zhang-log", default=os.path.join(EXT, "mwd1_zhang23_download.log"))
    ap.add_argument("--dr4-dir", default=os.path.join(EXT, "mwd1_dr4"))
    ap.add_argument("--work-dir", default=os.path.join(EXT, "mwd1_work"))
    ap.add_argument("--colmap", default=None, help="JSON {frozen name: published name}, written from ESA's data model by the fetching session")
    ap.add_argument("--plx-bias-sign", choices=("subtract", "add"), default="subtract")
    ap.add_argument("--ou", default=os.path.join(EXT, "ou24_supplement", "spec_plx_dr17_kin_output_new_solar6d_all_AP.fits"))
    ap.add_argument("--pm", default=os.path.join(EXT, "sb1_dr4", "sb1_pm_dr4.csv"))
    ap.add_argument("--workers", type=int, default=MAX_WORKERS)
    ap.add_argument("--nreal", type=int, default=G2_NREAL, help="G2 realisations per truth (frozen: 20; other values are debugging runs and say so)")
    ap.add_argument("--allow-partial-zhang", action="store_true")
    ap.add_argument("--out-dir", default=None, help="write .out/.json and files here instead of run/ (smoke tests only)")
    a = ap.parse_args()
    global OUT
    if a.out_dir:
        OUT = os.path.abspath(a.out_dir); os.makedirs(OUT, exist_ok=True)
    steps = [("zhang_index", step_zhang_index), ("xmatch", step_xmatch), ("gate_g1", step_g1), ("gate_g2", step_g2), ("twins", step_twins), ("curve", step_curve),
             ("brackets", step_brackets), ("build_file", step_build_file), ("score", step_score), ("r1", step_r1), ("g2_rehearsal", step_g2_rehearsal), ("g2a_rehearsal", step_g2a_rehearsal),
             ("twins_rehearsal", step_twins_rehearsal)]
    rc = 0; ran = False
    for k, fn in steps:
        if getattr(a, k):
            ran = True; rc = max(rc, fn(a) or 0)
    if not ran:
        ap.print_help(); return 2
    return rc


if __name__ == "__main__":
    sys.exit(main())
