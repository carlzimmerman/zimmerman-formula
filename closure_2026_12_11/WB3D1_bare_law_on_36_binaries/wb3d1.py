#!/usr/bin/env python3
# Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
"""WB3D1 numbers: the bare law, binary by binary, on the public 36-binary sample with 3-D velocities.

Implements FROZEN_CRITERIA.md (commit ee0bbd1050) literally. Run with `python3 -I wb3d1.py --stage S [...]`.

Stages (binding order, section 3 of the criteria):
  mock      (--worker k --nworkers n)  mock data, likelihood templates, per-binary mock statistics -> wb3d1_parts/
  forecast  known answers K0-K7 + distributions of T + power forecast -> wb3d1_forecast.out / .json.
            The loader WITHHOLDS the velocity values (vp, vr, v, vp/vc, e, e0, e1, RV_A, RV_B are never parsed);
            only s, masses, positions, ids, vp_err, vr_err and the file's vc (K5) are parsed.
  real      (--worker k --nworkers n)  refuses to run unless wb3d1_forecast.json exists with every known answer
            passing; only then the loader parses vp and vr (and RV_A, RV_B for the sign convention check).
  final     words, labels, brackets, beside rows, combination row, mutations -> wb3d1.out/.json, wb3d1_MUT.out/.json

Numerics (fixed before any velocity value is read):
  * Draw library: N_LIB = 3,000,000 draws per library (seed 1; K7's second library seed 2). A draw: e from
    (1+alpha) e^alpha on (0.001, 0.999) by inverse CDF; mean anomaly uniform; Kepler's equation by Newton's iteration
    started at E = pi (converged to |E - e sin E - M| < 1e-12, checked); orbit point (a = 1, GM = 1) rotated by a
    uniform random rotation (unit quaternion from 4 Gaussians); line of sight = +z (away from the observer).
    Per draw: u_p = |v_sky| sqrt(s_d), u_r = v_z sqrt(s_d) (units of v_c at the draw's own projected separation s_d),
    r/s_d, cos(theta) = z/r, sin(theta) = s_d/r, fM ~ N(0, sigma_M) dex; u_p, u_r multiplied by 10^(fM/2).
  * Per binary i, footing f: x = (r/s_d) (s_i / r_M,i,f) / 10^(fM/2), r_M nominal sqrt(G M_tot / a0_f);
    mu = sin(theta) (e_AB . g_hat) + cos(theta) (e_los . g_hat); B = interp2 on the solver's table (1601 x 201,
    x 1e-4..1e4, mu -1..1). Speeds scale by sqrt(max(0, 1 + lambda (B - 1))).
  * Likelihood template per (binary, footing, lambda): nearest-grid-point histogram of the library in (u_p, u_r) with
    bins h_p = sigma_p / 4 and h_r = sigma_r / 4 (finer than a third of that binary's errors, so the rule of section 2
    holds for every binary by construction), convolved exactly at each datum with the two Gaussians over a window of
    +-32 bins (+-8 sigma). Outside the window Z_bound = 0 (real data: exact log-sum over the library used instead,
    flagged). Z_out: (3 u_p / 250) on the 5 v_c half-disc convolved with the same Gaussians, by 257-point trapezoid in
    u_p and the exact normal CDF in u_r. ln Z = log((1 - f_out) Z_bound + f_out Z_out).
  * The effective sample size of the library at each real datum is also computed (direct weights) and printed.
  * Mocks: fresh draws (independent seeds, never the likelihood library); outlier with probability f_out: speed
    5 U^(1/3), isotropic direction; Gaussian noise with the binary's errors. 2,000 calibration mocks per binary per
    truth per footing; 2,000 held-out per truth (K6); distributions of T from 100,000 sums of independent per-binary
    draws (fixed seed 20261211). The first 300 calibration mocks per binary (S36) are evaluated on the whole lambda grid
    for K1/K2.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1"); os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
import sys
sys.dont_write_bytecode = True
import math, json, time, signal, hashlib, csv, argparse, resource
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import ndtr, log_ndtr, logsumexp, ndtri

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(LANE))
DATA = os.path.join(REPO, "_external_data", "wb3d_zenodo_22803893")
CORR = "gaia_purewb_3D_valueadded_basic75_corrected.csv"
UNCORR = "gaia_purewb_3D_valueadded_basic75.csv"
PARTS = os.path.join(LANE, "wb3d1_parts")
ARA5 = os.path.join(REPO, "closure_2026_12_03", "ARA5_dr4_shape_test", "ara5.py")
TAG = "Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."

G = 6.6743e-11; MSUN = 1.9884e30; AU = 1.496e11
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FOOTS = ["canonical", "alt"]
GOBS = 1.778e-10; GOBS_B6 = 2.078e-10
ETA_PIPE = {"canonical": 1.4647, "alt": 1.1513}
GC_RA, GC_DEC = 266.4051, -28.9362
N_LIB = 3_000_000
LAM = np.round(np.linspace(-1.0, 3.0, 81), 10); I0 = 20; I1 = 40
GAM = np.round(np.linspace(-0.3, 0.5, 161), 10)
F_OUT = 0.05; ALPHA = 1.0; MSIG = 0.021
BPS = 4; KW = 32                     # bins per sigma; half window in bins (8 sigma)
NMOCK = 2000; NHAT = 300; NSUM = 100_000; SUMSEED = 20261211
L3, L2 = 0.00135, 0.02275
Z_DR4 = {"canonical": 2.19, "alt": 2.75}
assert abs(LAM[I0]) < 1e-12 and abs(LAM[I1] - 1) < 1e-12

# variants: name -> (model id for mock seeds, alpha, msig, lib seed, eta kind, Bkind, error file, weighted)
VARIANTS = {
    "base": dict(mid=0, alpha=1.0, msig=0.021, seed=1, eta="actual", bkind="mu", efile=CORR, w=False),
    "lib2": dict(mid=0, alpha=1.0, msig=0.021, seed=2, eta="actual", bkind="mu", efile=CORR, w=False),
    "B1a0": dict(mid=2, alpha=0.0, msig=0.021, seed=1, eta="actual", bkind="mu", efile=CORR, w=False),
    "B1a139": dict(mid=3, alpha=1.39, msig=0.021, seed=1, eta="actual", bkind="mu", efile=CORR, w=False),
    "B3": dict(mid=4, alpha=1.0, msig=0.042, seed=1, eta="actual", bkind="mu", efile=CORR, w=False),
    "B4": dict(mid=5, alpha=1.0, msig=0.021, seed=1, eta="actual", bkind="mu", efile=CORR, w=True),
    "B5": dict(mid=6, alpha=1.0, msig=0.021, seed=1, eta="actual", bkind="mu", efile=UNCORR, w=False),
    "B6pipe": dict(mid=7, alpha=1.0, msig=0.021, seed=1, eta="pipe", bkind="mu", efile=CORR, w=False),
    "B6g2078": dict(mid=8, alpha=1.0, msig=0.021, seed=1, eta="g2078", bkind="mu", efile=CORR, w=False),
    "B7": dict(mid=9, alpha=1.0, msig=0.021, seed=1, eta="actual", bkind="avg", efile=CORR, w=False),
}
BRACKETS = ["B1a0", "B1a139", "B3", "B4", "B5", "B6pipe", "B6g2078", "B7"]  # B2 handled from base templates
DROP_ORDER = ["B5", "B4", "B3"]
PURPOSE = {"calN": 1, "calL": 2, "heldN": 3, "heldL": 4, "f0N": 5, "f0L": 6, "f15N": 7, "f15L": 8}

STOP = False
def _term(sig, frm):
    global STOP; STOP = True
signal.signal(signal.SIGTERM, _term)

def peak_mb():
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / 1e6 if sys.platform == "darwin" else r / 1e3

# ------------------------------------------------------------------ data
def read_sample():
    rows = []
    with open(os.path.join(LANE, "sample_ids.csv")) as fh:
        lines = [l for l in fh if not l.startswith("#")]
    rd = csv.DictReader(lines)
    for r in rd: rows.append(r)
    return rows

CFG_COLS = {"s_kau": "s[kau]", "MA": "M_A[Msun]", "MB": "M_B[Msun]", "RAA": "RA_A[deg]", "DECA": "DEC_A[deg]",
            "RAB": "RA_B[deg]", "DECB": "DEC_B[deg]", "vp_err": "vp_err[km/s]", "vr_err": "vr_err[km/s]",
            "vc_file": "vc[km/s]"}
VEL_COLS = {"vp": "vp[km/s]", "vr": "vr[km/s]", "RV_A": "RV_A[km/s]", "RV_B": "RV_B[km/s]"}

def load(fname, withhold=True):
    """Configuration loader. withhold=True: the velocity value columns are never parsed."""
    with open(os.path.join(DATA, fname), newline="") as fh:
        rd = list(csv.reader(fh))
    head, body = rd[0], rd[1:]
    assert len(body) == 75
    out = {"idA": [r[0] for r in body], "idB": [r[1] for r in body]}
    for k, c in CFG_COLS.items():
        j = head.index(c); out[k] = np.array([float(r[j]) for r in body])
    if not withhold:
        for k, c in VEL_COLS.items():
            j = head.index(c); out[k] = np.array([float(r[j]) for r in body])
    M = out["MA"] + out["MB"]; s = out["s_kau"] * 1e3 * AU
    out["Mtot"] = M; out["vc"] = np.sqrt(G * M * MSUN / s) / 1e3
    out["sp"] = out["vp_err"] / out["vc"]; out["sr"] = out["vr_err"] / out["vc"]
    out["q"] = {f: s / np.sqrt(G * M * MSUN / A0[f]) for f in FOOTS}
    def uv(ra, de):
        ra, de = np.radians(ra), np.radians(de)
        return np.stack([np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)], -1)
    pA, pB = uv(out["RAA"], out["DECA"]), uv(out["RAB"], out["DECB"])
    elos = pA + pB; elos /= np.linalg.norm(elos, axis=1)[:, None]
    d = pB - pA; d -= (d * elos).sum(1)[:, None] * elos; eab = d / np.linalg.norm(d, axis=1)[:, None]
    gh = uv(np.array([GC_RA]), np.array([GC_DEC]))[0]
    out["a_ab"] = eab @ gh; out["b_los"] = elos @ gh
    if not withhold:
        out["dp"] = out["vp"] / out["vc"]
    return out

# ------------------------------------------------------------------ solver (record's ARA5 / CW1 block, exec'd from source)
_NS = None
def solver_ns():
    global _NS
    if _NS is None:
        src = open(ARA5).read().splitlines()
        block = "\n".join(src[76:130])
        h = hashlib.sha256(block.encode()).hexdigest()
        assert h.startswith("9d4a912cc3bddfd8"), "ARA5 solver block changed: " + h[:16]
        ns = dict(np=np, math=math, CubicSpline=CubicSpline); exec(block, ns); ns["_sha"] = h[:16]; _NS = ns
    return _NS

def nu_bare(y):
    y = np.asarray(y, float); return 0.5 + np.sqrt(0.25 + 1 / np.maximum(y, 1e-300))

def eta_of(kind, foot):
    if kind == "actual": x = GOBS / A0[foot]; return x * x / (1 + x)
    if kind == "g2078": x = GOBS_B6 / A0[foot]; return x * x / (1 + x)
    if kind == "pipe": return ETA_PIPE[foot]
    raise ValueError(kind)

_TAB = {}
def bfun(var, foot, nu1=False):
    v = VARIANTS[var]; key = (v["eta"], v["bkind"], foot, nu1)
    if key not in _TAB:
        ns = solver_ns(); eta = eta_of(v["eta"], foot)
        nu = (lambda y: np.ones_like(np.asarray(y, float))) if nu1 else nu_bare
        sv = ns["Solver"](eta, nu)
        if v["bkind"] == "mu":
            tx, tm, T = sv.table(); f = (lambda x, mu, tx=tx, tm=tm, T=T: ns["interp2"](tx, tm, T, x, mu))
        else:
            tx = np.geomspace(1e-4, 1e4, 1601); ta = sv.gamma_avg(tx); ltx = np.log(tx)
            f = (lambda x, mu, ltx=ltx, ta=ta: np.interp(np.log(np.clip(x, 1e-4, 1e4)), ltx, ta))
        _TAB[key] = (f, sv)
    return _TAB[key]

# ------------------------------------------------------------------ orbits
def kepler(M, e):
    E = np.full_like(M, math.pi)
    for _ in range(100):
        dE = (E - e * np.sin(E) - M) / (1 - e * np.cos(E)); E -= dE
        if np.max(np.abs(dE)) < 1e-15: break
    res = np.max(np.abs(E - e * np.sin(E) - M)) if M.size else 0.0
    assert res < 1e-12, "Kepler not converged %g" % res
    return E

def plane_orbit(e, Mn):
    E = kepler(Mn, e); r = 1 - e * np.cos(E); se = np.sqrt(1 - e * e)
    return np.cos(E) - e, se * np.sin(E), -np.sin(E) / r, se * np.cos(E) / r, r

def rot_parts(qt):
    qt = qt / np.linalg.norm(qt, axis=1)[:, None]; w, a, b, c = qt.T
    R00 = 1 - 2 * (b * b + c * c); R01 = 2 * (a * b - c * w)
    R10 = 2 * (a * b + c * w); R11 = 1 - 2 * (a * a + c * c)
    R20 = 2 * (a * c - b * w); R21 = 2 * (b * c + a * w)
    return R00, R01, R10, R11, R20, R21

def draws(rng, n, alpha, msig, keep=False):
    Ue = rng.random(n); Mn = rng.random(n) * 2 * math.pi; qt = rng.normal(size=(n, 4)); fz = rng.normal(size=n)
    lo, hi, p = 0.001, 0.999, alpha + 1
    e = (lo ** p + Ue * (hi ** p - lo ** p)) ** (1 / p)
    x, y, vx, vy, r = plane_orbit(e, Mn)
    R00, R01, R10, R11, R20, R21 = rot_parts(qt)
    X = R00 * x + R01 * y; Y = R10 * x + R11 * y; Z = R20 * x + R21 * y
    VX = R00 * vx + R01 * vy; VY = R10 * vx + R11 * vy; VZ = R20 * vx + R21 * vy
    sd = np.maximum(np.hypot(X, Y), 1e-300); fM = msig * fz; mf = 10 ** (fM / 2)
    d = dict(up=np.hypot(VX, VY) * np.sqrt(sd) * mf, ur=VZ * np.sqrt(sd) * mf, ros=r / sd, cth=Z / r, sth=sd / r,
             mf=mf, w=sd ** 0.6)  # w = (a/s)^-0.6 with a = 1
    if keep: d.update(e=e, Mn=Mn, x=x, y=y, vx=vx, vy=vy, r=r, X=X, Y=Y, Z=Z, VX=VX, VY=VY, VZ=VZ, sd=sd, fM=fM)
    return d

_LIB = {}
def library(var):
    v = VARIANTS[var]; key = (v["seed"], v["alpha"], v["msig"])
    if key not in _LIB:
        _LIB.clear(); _LIB[key] = draws(np.random.default_rng(v["seed"]), N_LIB, v["alpha"], v["msig"])
    return _LIB[key]

def boost(d, var, foot, cfg, row, nu1=False):
    i = row - 1; f, _ = bfun(var, foot, nu1)
    x = d["ros"] * cfg["q"][foot][i] / d["mf"]
    mu = d["sth"] * cfg["a_ab"][i] + d["cth"] * cfg["b_los"][i]
    return f(x, mu)

# ------------------------------------------------------------------ likelihood pieces
def log_zout(dp, dr, sp, sr, npt=257):
    dp = np.atleast_1d(dp).astype(float); dr = np.atleast_1d(dr).astype(float)
    lo = np.clip(dp - 9 * sp, 0, 5 - sp); hi = np.clip(dp + 9 * sp, lo + sp, 5.0)
    t = np.linspace(0, 1, npt)[None, :]; up = lo[:, None] + (hi - lo)[:, None] * t
    w = np.sqrt(np.maximum(25 - up * up, 0))
    a = (w - dr[:, None]) / sr; b = (-w - dr[:, None]) / sr
    def ldiff(x, y):  # log(Phi(x) - Phi(y)), x >= y
        lx, ly = log_ndtr(x), log_ndtr(y)
        with np.errstate(divide="ignore", invalid="ignore"):
            return lx + np.log1p(-np.exp(np.minimum(ly - lx, 0)))
    with np.errstate(divide="ignore", invalid="ignore"):
        lphi = np.where(b > 0, ldiff(-b, -a), ldiff(a, b))
        li = np.log(3 * up / 250) - 0.5 * ((dp[:, None] - up) / sp) ** 2 - math.log(math.sqrt(2 * math.pi) * sp) + lphi
    tw = np.full(npt, 1.0); tw[0] = tw[-1] = 0.5
    lw = np.log(tw)[None, :] + np.log((hi - lo) / (npt - 1))[:, None]
    return logsumexp(li + lw, axis=1)

class Template:
    def __init__(s, d, B, sp, sr, lams):
        s.sp, s.sr = sp, sr; s.hp, s.hr = sp / BPS, sr / BPS
        sm = np.ones_like(B)
        for lam in lams: sm = np.maximum(sm, np.sqrt(np.maximum(1 + lam * (B - 1), 0)))
        s.np_ = int(math.ceil(np.max(d["up"] * sm) / s.hp)) + 2
        s.nrh = int(math.ceil(np.max(np.abs(d["ur"]) * sm) / s.hr)) + 2; s.nr = 2 * s.nrh
        s.P = 2 * KW + 2; s.d, s.B = d, B
        s.offs = np.arange(-KW, KW + 1)
    def build(s, lam, weights=None):
        f = 1 + lam * (s.B - 1); s.neg = int(np.sum(f < 0)); sc = np.sqrt(np.maximum(f, 0))
        ip = (s.d["up"] * sc / s.hp).astype(np.int64)
        jr = np.floor(s.d["ur"] * sc / s.hr).astype(np.int64) + s.nrh
        assert ip.max() < s.np_ and jr.min() >= 0 and jr.max() < s.nr
        H = np.bincount(ip * s.nr + jr, weights=weights, minlength=s.np_ * s.nr).astype(float)
        H /= H.sum()
        Hp = np.zeros((s.np_ + 2 * s.P, s.nr + 2 * s.P)); Hp[s.P:s.P + s.np_, s.P:s.P + s.nr] = H.reshape(s.np_, s.nr)
        s.Hp = Hp; s.sc = sc
    def zb(s, dp, dr, chunk=1500):
        dp = np.atleast_1d(dp); dr = np.atleast_1d(dr); out = np.empty(dp.size)
        c0 = 1 / (math.sqrt(2 * math.pi) * s.sp); c1 = 1 / (math.sqrt(2 * math.pi) * s.sr)
        for a in range(0, dp.size, chunk):
            p, r = dp[a:a + chunk], dr[a:a + chunk]
            ip = np.clip(np.floor(p / s.hp).astype(np.int64), -KW - 1, s.np_ + KW)
            jr = np.clip(np.floor(r / s.hr).astype(np.int64) + s.nrh, -KW - 1, s.nr + KW)
            I = ip[:, None] + s.offs; J = jr[:, None] + s.offs
            kp = c0 * np.exp(-0.5 * ((p[:, None] - (I + 0.5) * s.hp) / s.sp) ** 2)
            kr = c1 * np.exp(-0.5 * ((r[:, None] - (J - s.nrh + 0.5) * s.hr) / s.sr) ** 2)
            sub = s.Hp[(I + s.P)[:, :, None], (J + s.P)[:, None, :]]
            out[a:a + chunk] = np.einsum("mi,mij,mj->m", kp, sub, kr)
        return out

def direct_logzb(d, B, lam, dp, dr, sp, sr, weights=None):
    sc = np.sqrt(np.maximum(1 + lam * (B - 1), 0))
    l = -0.5 * ((dp - d["up"] * sc) / sp) ** 2 - 0.5 * ((dr - d["ur"] * sc) / sr) ** 2
    lw = 0.0 if weights is None else np.log(weights)
    lt = logsumexp(l + lw) - (math.log(len(B)) if weights is None else math.log(np.sum(weights)))
    w = np.exp(l - l.max()) * (1 if weights is None else weights); ess = w.sum() ** 2 / np.sum(w * w)
    return lt - math.log(2 * math.pi * sp * sr), float(ess)

def lnz(lzb, lzo, f):
    with np.errstate(divide="ignore"):
        if f == 0: return lzb
        return np.logaddexp(math.log(1 - f) + lzb, math.log(f) + lzo)

# ------------------------------------------------------------------ mocks
def gen_mocks(var, foot, row, purpose, lam_true, f_out, n, cfg, sp, sr):
    v = VARIANTS[var]
    rng = np.random.default_rng([7, v["mid"], FOOTS.index(foot), row, PURPOSE[purpose]])
    if v["w"]:
        keep = {k: [] for k in ("up", "ur", "ros", "cth", "sth", "mf")}; got = 0
        wmax = 2.0 ** 0.6
        while got < n:
            d = draws(rng, 3 * n, v["alpha"], v["msig"]); acc = rng.random(3 * n) < d["w"] / wmax
            for k in keep: keep[k].append(d[k][acc])
            got += int(acc.sum())
        d = {k: np.concatenate(keep[k])[:n] for k in keep}
    else:
        d = draws(rng, n, v["alpha"], v["msig"])
    B = boost(d, var, foot, cfg, row)
    sc = np.sqrt(np.maximum(1 + lam_true * (B - 1), 0)); up, ur = d["up"] * sc, d["ur"] * sc
    out = rng.random(n) < f_out; spd = 5 * rng.random(n) ** (1 / 3); c = rng.uniform(-1, 1, n)
    up = np.where(out, spd * np.sqrt(1 - c * c), up); ur = np.where(out, spd * c, ur)
    return up + sp * rng.normal(size=n), ur + sr * rng.normal(size=n)

# ------------------------------------------------------------------ jobs
def s36_rows(samp): return [int(r["row"]) for r in samp if r["clean"] == "1"]
def s34_rows(samp): return [int(r["row"]) for r in samp if r["clean"] == "1" and r["two_named"] == "0"]

def job_list(stage, samp, drop=()):
    S36 = s36_rows(samp); jobs = []
    for f in FOOTS:
        for row in range(1, 76): jobs.append(("base", f, row))
    for var in ["lib2"] + [b for b in BRACKETS if b not in drop]:
        if stage == "real" and var == "lib2": continue
        for f in FOOTS:
            for row in S36: jobs.append((var, f, row))
    return jobs

def part_name(stage, var, foot, row): return os.path.join(PARTS, "%s_%s_%s_%02d.npz" % (stage, var, foot, row))

def save_part(path, **kw):
    tmp = path + ".tmp"
    with open(tmp, "wb") as fh: np.savez(fh, **kw)
    os.replace(tmp, path)

def run_mock_job(var, foot, row, samp, cfgs):
    v = VARIANTS[var]; cfg = cfgs[v["efile"]]; i = row - 1; sp, sr = cfg["sp"][i], cfg["sr"][i]
    S36 = s36_rows(samp); d = library(var); B = boost(d, var, foot, cfg, row); wts = d["w"] if v["w"] else None
    sets = {}
    if var == "lib2":
        for pu, lt in (("heldN", 0), ("heldL", 1)):
            dp, dr = gen_mocks("base", foot, row, pu, lt, F_OUT, NMOCK, cfg, sp, sr); sets[pu] = (dp[:1], dr[:1])
    else:
        for pu, lt in (("calN", 0), ("calL", 1)): sets[pu] = gen_mocks(var, foot, row, pu, lt, F_OUT, NMOCK, cfg, sp, sr)
        if var == "base":
            for pu, lt, fo in (("heldN", 0, F_OUT), ("heldL", 1, F_OUT), ("f0N", 0, 0.0), ("f0L", 1, 0.0),
                               ("f15N", 0, 0.15), ("f15L", 1, 0.15)):
                sets[pu] = gen_mocks(var, foot, row, pu, lt, fo, NMOCK, cfg, sp, sr)
    full = (var == "base" and row in S36)
    lams = list(LAM) if full else [0.0, 1.0]
    tp = Template(d, B, sp, sr, lams); res = {}
    for k, (dp, dr) in sets.items():
        res["lzo_" + k] = log_zout(dp, dr, sp, sr); res["lzb_" + k] = np.full((dp.size, 2), np.nan)
        if full and k in ("calN", "calL"): res["lzg_" + k] = np.full((NHAT, LAM.size), np.nan)
    for li, lam in enumerate(lams):
        tp.build(lam, wts)
        if tp.neg: print("  note: %d draws with 1 + lambda (B - 1) < 0 at lambda %g (clipped to 0)" % (tp.neg, lam))
        for k, (dp, dr) in sets.items():
            if lam in (0.0, 1.0):
                with np.errstate(divide="ignore"): res["lzb_" + k][:, int(lam)] = np.log(tp.zb(dp, dr))
            if full and k in ("calN", "calL"):
                with np.errstate(divide="ignore"): res["lzg_" + k][:, li] = np.log(tp.zb(dp[:NHAT], dr[:NHAT]))
    return res

def run_real_job(var, foot, row, samp, cfgs):
    v = VARIANTS[var]; cfg = cfgs[v["efile"]]; i = row - 1; sp, sr = cfg["sp"][i], cfg["sr"][i]
    d = library(var); B = boost(d, var, foot, cfg, row); wts = d["w"] if v["w"] else None
    dp0, dr0 = cfg["dp"][i], cfg["dr"][i]
    dp = np.array([dp0, 1.5 * dp0, 0.7 * dp0]); dr = np.array([dr0, 1.5 * dr0, 0.7 * dr0])
    lams = list(LAM) if var == "base" else [0.0, 1.0]
    tp = Template(d, B, sp, sr, lams); lzb = np.full((3, len(lams)), np.nan); fb = np.zeros((3, len(lams)), bool)
    for li, lam in enumerate(lams):
        tp.build(lam, wts); z = tp.zb(dp, dr)
        for k in range(3):
            if z[k] > 0: lzb[k, li] = math.log(z[k])
            else:
                lzb[k, li] = direct_logzb(d, B, lam, dp[k], dr[k], sp, sr, wts)[0]; fb[k, li] = True
    out = dict(lams=np.array(lams), lzb=lzb, fallback=fb, lzo=log_zout(dp, dr, sp, sr))
    if var == "base":
        dz = []; ess = []
        for lam in (0.0, 1.0):
            a, b = direct_logzb(d, B, lam, dp0, dr0, sp, sr); dz.append(a); ess.append(b)
        out["direct_lzb01"] = np.array(dz); out["ess01"] = np.array(ess)
        if foot == "canonical":   # constant boost (footing independent): direct sums
            o = np.argsort(d["up"]); ups, urs = d["up"][o], d["ur"][o]; cg = []
            for c in list(10 ** GAM) + [math.sqrt(1.4)]:
                lo_, hi_ = np.searchsorted(ups, [(dp0 - 9 * sp) / c, (dp0 + 9 * sp) / c])
                l = -0.5 * ((dp0 - c * ups[lo_:hi_]) / sp) ** 2 - 0.5 * ((dr0 - c * urs[lo_:hi_]) / sr) ** 2
                cg.append((logsumexp(l) if l.size else -np.inf) - math.log(N_LIB * 2 * math.pi * sp * sr))
            out["lzb_gam"] = np.array(cg)
    return out

def worker(stage, k, n, drop):
    samp = read_sample(); withhold = (stage == "mock")
    if stage == "real":
        fj = os.path.join(LANE, "wb3d1_forecast.json")
        assert os.path.exists(fj), "forecast not written: real stage refused"
        fc = json.load(open(fj)); assert fc.get("all_known_answers_pass") is True, "known answers did not pass: refused"
        drop = fc.get("dropped_brackets", [])
    cfgs = {CORR: load(CORR, withhold), UNCORR: load(UNCORR, withhold)}
    if stage == "real":
        for c in cfgs.values(): c["dr"] = SIGN_VR(cfgs[CORR]) * c["vr"] / c["vc"]
    os.makedirs(PARTS, exist_ok=True)
    jobs = job_list(stage, samp, drop)
    # order: group by variant so libraries are reused
    mine = [j for idx, j in enumerate(jobs) if idx % n == k]
    t0 = time.time(); done = 0
    for (var, foot, row) in mine:
        if STOP: print("SIGTERM: clean stop after %d jobs" % done); return
        pth = part_name(stage, var, foot, row)
        if os.path.exists(pth): continue
        t1 = time.time()
        res = (run_mock_job if stage == "mock" else run_real_job)(var, foot, row, samp, cfgs)
        save_part(pth, **res); done += 1
        print("%s %s %s row %02d  %.1fs  (peak %.0f MB, elapsed %.0fs)" % (stage, var, foot, row, time.time() - t1,
              peak_mb(), time.time() - t0), flush=True)
    print("worker %d/%d done: %d jobs, %.0fs, peak %.0f MB" % (k, n, done, time.time() - t0, peak_mb()))

def SIGN_VR(cfg):
    """Model convention: u_r = line-of-sight component (away from observer) of v_B - v_A, separation B - A.
    Fixed before reading: the vr column is mapped onto RV_B - RV_A by the sign that matches the RV columns."""
    dpos = np.abs(cfg["vr"] - (cfg["RV_B"] - cfg["RV_A"])); dneg = np.abs(cfg["vr"] + (cfg["RV_B"] - cfg["RV_A"]))
    npos = int(np.sum(dpos < dneg)); nneg = int(np.sum(dneg < dpos))
    SIGN_VR.counts = (npos, nneg)
    return 1.0 if npos >= nneg else -1.0

# ------------------------------------------------------------------ statistics
def label(p): return "EXCLUDED" if p <= L3 else ("DISFAVOURED" if p <= L2 else "ALLOWED")
def word(lL, lN):
    if lL == "ALLOWED":
        return {"EXCLUDED": "SEPARATES ON THE BARE LAW'S SIDE", "DISFAVOURED": "LEANS TO THE BARE LAW, NOT SEPARATED",
                "ALLOWED": "NOT SEPARATED"}[lN]
    if lN == "ALLOWED":
        return "LEANS TO NEWTON, NOT SEPARATED" if lL == "DISFAVOURED" else "SEPARATES ON NEWTON'S SIDE"
    return "NEITHER FITS"

class Dist:
    def __init__(s, T):
        s.T = np.sort(T); s.m = float(T.mean()); s.sd = float(T.std(ddof=1)); s.n = T.size
    def p_ge(s, t):
        t = np.atleast_1d(t); c = s.n - np.searchsorted(s.T, t, "left"); p = c / s.n
        g = c < 5; p = np.where(g, 1 - ndtr((t - s.m) / s.sd), p); return p, g
    def p_le(s, t):
        t = np.atleast_1d(t); c = np.searchsorted(s.T, t, "right"); p = c / s.n
        g = c < 5; p = np.where(g, ndtr((t - s.m) / s.sd), p); return p, g

def sums(tmat, seed=SUMSEED):
    """tmat: (n_rows, NMOCK) per-binary mock statistics -> NSUM sums of independent per-binary draws."""
    rng = np.random.default_rng(seed); idx = rng.integers(0, tmat.shape[1], size=(NSUM, tmat.shape[0]))
    return tmat[np.arange(tmat.shape[0])[None, :], idx].sum(1)

def lamhat(curve):
    j = int(np.argmax(curve)); m = curve[j]; inside = np.where(2 * (m - curve) <= 1)[0]
    return float(LAM[j]), float(LAM[inside.min()]), float(LAM[inside.max()]), bool(np.all(np.diff(inside) == 1))

def load_part(stage, var, foot, row):
    return dict(np.load(part_name(stage, var, foot, row)))

# ------------------------------------------------------------------ known answers (no velocity read)
def k0():
    rng = np.random.default_rng(101); d = draws(rng, 1000, 1.0, 0.021, keep=True)
    v2 = d["VX"] ** 2 + d["VY"] ** 2 + d["VZ"] ** 2; R = np.sqrt(d["X"] ** 2 + d["Y"] ** 2 + d["Z"] ** 2)
    visviva = float(np.max(np.abs(v2 - (2 / R - 1))))
    Lx = d["Y"] * d["VZ"] - d["Z"] * d["VY"]; Ly = d["Z"] * d["VX"] - d["X"] * d["VZ"]; Lz = d["X"] * d["VY"] - d["Y"] * d["VX"]
    angm = float(np.max(np.abs(np.sqrt(Lx ** 2 + Ly ** 2 + Lz ** 2) - np.sqrt(1 - d["e"] ** 2))))
    # direct two-body integration (own RK4), relative coordinates, GM = 1, a = 1, from pericentre to t = M
    es = np.array([0.3, 0.6, 0.9]); Ms = np.array([1.3, 3.9, 5.5])
    x, y, vx, vy, r = plane_orbit(es, Ms)
    nst = 400000; h = Ms / nst
    st = np.stack([1 - es, 0 * es, 0 * es, np.sqrt((1 + es) / (1 - es))], 1)
    def f(s):
        rr = np.sqrt(s[:, 0] ** 2 + s[:, 1] ** 2) ** 3
        return np.stack([s[:, 2], s[:, 3], -s[:, 0] / rr, -s[:, 1] / rr], 1)
    hh = h[:, None]
    for _ in range(nst):
        k1 = f(st); k2 = f(st + 0.5 * hh * k1); k3 = f(st + 0.5 * hh * k2); k4 = f(st + hh * k3)
        st = st + hh / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    dpos = np.hypot(st[:, 0] - x, st[:, 1] - y) / np.hypot(x, y); dvel = np.hypot(st[:, 2] - vx, st[:, 3] - vy) / np.hypot(vx, vy)
    lib = library("base"); m2 = float(np.mean(lib["up"] ** 2 + lib["ur"] ** 2))
    e2 = (0.999 ** 2 + 0.001 ** 2) / 2; ref = math.pi / 4 * (1 - e2 / 2) * math.exp((0.021 * math.log(10)) ** 2 / 2)
    ok = visviva <= 1e-10 and angm <= 1e-10 and float(dpos.max()) <= 1e-8 and float(dvel.max()) <= 1e-8 and abs(m2 / ref - 1) <= 0.002
    return dict(pass_=ok, visviva_maxdev=visviva, angmom_maxdev=angm, integ_pos_rel=dpos.tolist(), integ_vel_rel=dvel.tolist(),
                mean_u2=m2, mean_u2_ref=ref, mean_u2_reldev=m2 / ref - 1)

def k3(samp, cfg):
    S36 = s36_rows(samp); d = library("base"); mx = 0.0; bdev = 0.0
    for row in S36:
        i = row - 1; sp, sr = cfg["sp"][i], cfg["sr"][i]
        B = boost(d, "base", "canonical", cfg, row, nu1=True)
        dp, dr = gen_mocks("base", "canonical", row, "calL", 0, F_OUT, 50, cfg, sp, sr)
        tp = Template(d, B, sp, sr, [0.0, 1.0]); lo = log_zout(dp, dr, sp, sr); z = []
        for lam in (0.0, 1.0):
            tp.build(lam); z.append(lnz(np.log(tp.zb(dp, dr)), lo, F_OUT))
        mx = max(mx, float(np.max(np.abs(z[1] - z[0])))); bdev = max(bdev, float(np.max(np.abs(B - 1))))
    return dict(pass_=mx <= 1e-12, max_abs_t=mx, max_abs_B_minus_1=bdev)

def k4():
    ns = solver_ns(); out = {"pass_": True}
    ref = {"canonical": [1.0049, 1.0958, 1.1781, 1.1813, 1.1815], "alt": [1.0049, 1.0969, 1.2097, 1.2176, 1.2180]}
    etaref = {"canonical": 1.2444, "alt": 0.9606}; xs = np.array([0.1, 0.5, 1, 2, 3])
    rng = np.random.default_rng(5)
    for f in FOOTS:
        eta = eta_of("actual", f); fn, sv = bfun("base", f); vb = np.sqrt(sv.gamma_avg(xs))
        dv = float(np.max(np.abs(vb - np.array(ref[f])))); de = abs(eta - etaref[f])
        xt = 10 ** rng.uniform(-1, 2, 2000); mt = rng.uniform(-1, 1, 2000)
        tab_dev = float(np.max(np.abs(fn(xt, mt) / sv.gamma(xt, mt) - 1)))
        mug, wg = np.polynomial.legendre.leggauss(48)
        avg_dev = float(np.max([abs(0.5 * np.sum(wg * fn(np.full(48, xx), mug)) / sv.gamma_avg(np.array([xx]))[0] - 1) for xx in xs]))
        out[f] = dict(eta=eta, eta_dev=de, sqrtBavg=vb.tolist(), max_dev=dv, table_vs_solver_maxrel=tab_dev,
                      table_sphere_avg_vs_gamma_avg_maxrel=avg_dev)
        out["pass_"] &= (de <= 1e-4) and (dv <= 5e-4)
    sv = ns["Solver"](1e-6, nu_bare); x3 = np.array([10 ** 0.5, 1.0, 10 ** -0.5]); ga = sv.gamma_avg(x3); nv = nu_bare(1 / x3 ** 2)
    dd = float(np.max(np.abs(ga - nv))); out["eta1e-6"] = dict(Bavg=ga.tolist(), nu=nv.tolist(), max_dev=dd)
    out["pass_"] &= dd <= 1e-3; out["solver_block_sha256_16"] = ns["_sha"]
    return out

def k5(cfg):
    rel = cfg["vc"] / cfg["vc_file"] - 1
    return dict(pass_=bool(np.max(np.abs(rel)) <= 0.005), max_abs_rel=float(np.max(np.abs(rel))), min_rel=float(rel.min()), max_rel=float(rel.max()))

def ids_check(samp, cfg):
    return all(r["source_id_A"] == cfg["idA"][int(r["row"]) - 1] and r["source_id_B"] == cfg["idB"][int(r["row"]) - 1] for r in samp)

# ------------------------------------------------------------------ forecast stage
def mock_tables(samp):
    """Collect per-binary mock statistics from the mock parts."""
    S36 = s36_rows(samp); tab = {}
    for f in FOOTS:
        for row in range(1, 76):
            p = load_part("mock", "base", f, row)
            for k in ("calN", "calL", "heldN", "heldL", "f0N", "f0L", "f15N", "f15L"):
                fo = 0.0 if k.startswith("f0") else (0.15 if k.startswith("f15") else F_OUT)
                l1 = lnz(p["lzb_" + k][:, 1], p["lzo_" + k], fo); l0 = lnz(p["lzb_" + k][:, 0], p["lzo_" + k], fo)
                tab[("base", f, row, k)] = l1 - l0
            if row in S36:
                for k in ("calN", "calL"):
                    tab[("grid", f, row, k)] = lnz(p["lzg_" + k], p["lzo_" + k][:NHAT, None], F_OUT)
        for var in BRACKETS:
            for row in S36:
                pth = part_name("mock", var, f, row)
                if not os.path.exists(pth): continue
                p = dict(np.load(pth))
                for k in ("calN", "calL"):
                    tab[(var, f, row, k)] = lnz(p["lzb_" + k][:, 1], p["lzo_" + k], F_OUT) - lnz(p["lzb_" + k][:, 0], p["lzo_" + k], F_OUT)
        for row in S36:
            pth = part_name("mock", "lib2", f, row)
            if os.path.exists(pth):
                p = dict(np.load(pth))
                for k in ("heldN", "heldL"):
                    tab[("lib2", f, row, k)] = lnz(p["lzb_" + k][:, 1], p["lzo_" + k], F_OUT) - lnz(p["lzb_" + k][:, 0], p["lzo_" + k], F_OUT)
    return tab

def calib(tab, var, f, rows):
    kN, kL = ("f0N", "f0L") if var == "B2f0" else (("f15N", "f15L") if var == "B2f15" else ("calN", "calL"))
    v = "base" if var.startswith("B2") else var
    TN = sums(np.array([tab[(v, f, r, kN)] for r in rows])); TL = sums(np.array([tab[(v, f, r, kL)] for r in rows]))
    return Dist(TN), Dist(TL)

def forecast(samp):
    t0 = time.time(); lines = []; P = lambda s="": lines.append(s)
    cfg = load(CORR, True); cfgu = load(UNCORR, True)
    S36, S34 = s36_rows(samp), s34_rows(samp); S75 = list(range(1, 76))
    fc = dict(tag=TAG, velocity_values_read=False, numerics=__doc__.split("Numerics (fixed before any velocity value is read):")[1].strip(),
              N_LIB=N_LIB, bins_per_sigma=BPS, half_window_bins=KW, NMOCK=NMOCK, NSUM=NSUM, NHAT=NHAT)
    P("WB3D1 forecast (mock stage; written before any velocity value is read)"); P(TAG); P()
    P("Numerics: " + " ".join(fc["numerics"].split())); P()
    ok_ids = ids_check(samp, cfg) and ids_check(samp, cfgu)
    P("sample ids match the data rows (both files): %s; S36 %d rows, S34 %d rows" % (ok_ids, len(S36), len(S34)))
    K = {}
    K["K0"] = k0(); K["K4"] = k4(); K["K5"] = k5(cfg); K["K3"] = k3(samp, cfg)
    tab = mock_tables(samp)
    # K1/K2
    for f in FOOTS:
        for kk, k, truth in (("K1", "calN", 0.0), ("K2", "calL", 1.0)):
            curves = np.sum([tab[("grid", f, r, k)] for r in S36], axis=0)
            hats = [lamhat(c) for c in curves]; lh = np.array([h[0] for h in hats])
            cov = float(np.mean([(h[1] <= truth + 1e-9) and (h[2] >= truth - 1e-9) for h in hats]))
            edge = int(np.sum([(h[1] <= -1 + 1e-9) or (h[2] >= 3 - 1e-9) for h in hats])); ncont = int(np.sum([not h[3] for h in hats]))
            K.setdefault(kk, {"pass_": True})[f] = dict(mean_lamhat=float(lh.mean()), sd_lamhat=float(lh.std()), coverage=cov,
                                                        n_interval_at_grid_edge=edge, n_noncontiguous=ncont)
            K[kk]["pass_"] &= abs(lh.mean() - truth) <= 0.3 and cov >= 0.55
    # distributions
    dist = {}
    for f in FOOTS:
        for nm, rows in (("S36", S36), ("S34", S34), ("S75", S75)):
            dist[(f, nm)] = calib(tab, "base", f, rows)
    # K6
    K["K6"] = {"pass_": True}
    for f in FOOTS:
        dN, dL = dist[(f, "S36")]
        Th_N = np.sum([tab[("base", f, r, "heldN")] for r in S36], axis=0); Th_L = np.sum([tab[("base", f, r, "heldL")] for r in S36], axis=0)
        fN = float(np.mean(dN.p_ge(Th_N)[0] <= L2)); fL = float(np.mean(dL.p_le(Th_L)[0] <= L2))
        K["K6"][f] = dict(frac_newton_heldout_pN_le_2sig=fN, frac_law_heldout_pL_le_2sig=fL)
        K["K6"]["pass_"] &= fN <= 0.05 and fL <= 0.05
    # K7
    K["K7"] = {"pass_": True}
    for f in FOOTS:
        dN, _ = dist[(f, "S36")]; r7 = {}
        for k in ("heldN", "heldL"):
            t1 = float(np.sum([tab[("base", f, r, k)][0] for r in S36])); t2 = float(np.sum([tab[("lib2", f, r, k)][0] for r in S36]))
            r7[k] = dict(T_seed1=t1, T_seed2=t2, absdiff=abs(t1 - t2), line=0.25 * dN.sd)
            K["K7"]["pass_"] &= abs(t1 - t2) <= 0.25 * dN.sd
        K["K7"][f] = r7
    allpass = all(K[k]["pass_"] for k in ("K0", "K1", "K2", "K3", "K4", "K5", "K6", "K7")) and ok_ids
    P(); P("Known answers (all before vp or vr is read):")
    k0r = K["K0"]
    P("  K0 %s: vis-viva max dev %.3e, |L| max dev %.3e (lines 1e-10); RK4 integration rel. pos %s, vel %s (line 1e-8);"
      % ("PASS" if k0r["pass_"] else "FAIL", k0r["visviva_maxdev"], k0r["angmom_maxdev"],
         ", ".join("%.2e" % v for v in k0r["integ_pos_rel"]), ", ".join("%.2e" % v for v in k0r["integ_vel_rel"])))
    P("      library mean u_p^2 + u_r^2 = %.6f vs %.6f, rel. dev %+.5f (line 0.002)" % (k0r["mean_u2"], k0r["mean_u2_ref"], k0r["mean_u2_reldev"]))
    for kk in ("K1", "K2"):
        P("  %s %s: " % (kk, "PASS" if K[kk]["pass_"] else "FAIL") + "; ".join(
            "%s mean lambda-hat %+.4f (sd %.3f), coverage %.4f, interval at grid edge %d, non-contiguous %d" % (
                f, K[kk][f]["mean_lamhat"], K[kk][f]["sd_lamhat"], K[kk][f]["coverage"], K[kk][f]["n_interval_at_grid_edge"],
                K[kk][f]["n_noncontiguous"]) for f in FOOTS))
    P("  K3 %s: nu = 1 gives max |ln Z(1) - ln Z(0)| = %.3e over 36 x 50 mock data (line 1e-12); max |B - 1| from the table %.1e" % ("PASS" if K["K3"]["pass_"] else "FAIL", K["K3"]["max_abs_t"], K["K3"]["max_abs_B_minus_1"]))
    for f in FOOTS:
        r = K["K4"][f]
        P("  K4 %s: eta_N %.6f (dev %.2e); sqrt(B_avg) at x 0.1/0.5/1/2/3 = %s (max dev %.2e, line 5e-4); table vs solver max rel %.2e; "
          "table sphere avg vs gamma_avg max rel %.2e" % (f, r["eta"], r["eta_dev"], " ".join("%.5f" % v for v in r["sqrtBavg"]), r["max_dev"],
                                                         r["table_vs_solver_maxrel"], r["table_sphere_avg_vs_gamma_avg_maxrel"]))
    r = K["K4"]["eta1e-6"]
    P("  K4 eta 1e-6: B_avg %s vs nu(1/x^2) %s, max dev %.2e (line 1e-3); K4 %s; solver block sha256 %s" % (
        " ".join("%.5f" % v for v in r["Bavg"]), " ".join("%.5f" % v for v in r["nu"]), r["max_dev"], "PASS" if K["K4"]["pass_"] else "FAIL",
        K["K4"]["solver_block_sha256_16"]))
    P("  K5 %s: v_c(SI) / vc(file) - 1 in [%+.5f, %+.5f] (line 0.005)" % ("PASS" if K["K5"]["pass_"] else "FAIL", K["K5"]["min_rel"], K["K5"]["max_rel"]))
    for f in FOOTS:
        r = K["K6"][f]
        P("  K6 %s: held-out Newton S36 fraction p_N <= 0.02275: %.4f; held-out bare-law fraction p_L <= 0.02275: %.4f (line 0.05)" % (f, r["frac_newton_heldout_pN_le_2sig"], r["frac_law_heldout_pL_le_2sig"]))
    for f in FOOTS:
        P("  K7 %s: " % f + "; ".join("%s T seed1 %.5f seed2 %.5f |diff| %.5f (line %.5f)" % (k, v["T_seed1"], v["T_seed2"], v["absdiff"], v["line"]) for k, v in K["K7"][f].items()))
    P("  K6 %s, K7 %s" % ("PASS" if K["K6"]["pass_"] else "FAIL", "PASS" if K["K7"]["pass_"] else "FAIL"))
    P("ALL KNOWN ANSWERS PASS: %s" % allpass)
    P(); P("Forecast (distributions of T from %d sums of independent per-binary mock draws; %d mocks per binary per truth)" % (NSUM, NMOCK))
    fc["forecast"] = {}
    for f in FOOTS:
        for nm in ("S36", "S34", "S75"):
            dN, dL = dist[(f, nm)]
            pN_of_L, gN = dN.p_ge(dL.T); pL_of_N, gL = dL.p_le(dN.T)
            r = dict(meanT_newton=dN.m, sdT_newton=dN.sd, meanT_law=dL.m, sdT_law=dL.sd, sep_sigma_newton_sd=(dL.m - dN.m) / dN.sd,
                     sep_sigma_law_sd=(dL.m - dN.m) / dL.sd, P_law_sample_gives_newton_EXCLUDED=float(np.mean(pN_of_L <= L3)),
                     P_newton_sample_gives_law_EXCLUDED=float(np.mean(pL_of_N <= L3)),
                     P_law_sample_gives_newton_DISFAVOURED_or_worse=float(np.mean(pN_of_L <= L2)),
                     P_newton_sample_gives_law_DISFAVOURED_or_worse=float(np.mean(pL_of_N <= L2)),
                     T_newton_quantile_0_99865=float(np.quantile(dN.T, 1 - L3)), T_law_quantile_0_00135=float(np.quantile(dL.T, L3)))
            fc["forecast"]["%s_%s" % (f, nm)] = r
            P("  [%s %s] T Newton %+.3f +- %.3f; T bare law %+.3f +- %.3f; separation %.2f sigma (Newton sd) / %.2f (law sd); "
              "P(law sample -> Newton EXCLUDED) %.4f; P(Newton sample -> law EXCLUDED) %.4f; (DISFAVOURED or worse: %.4f / %.4f)" % (
                  f, nm, dN.m, dN.sd, dL.m, dL.sd, r["sep_sigma_newton_sd"], r["sep_sigma_law_sd"], r["P_law_sample_gives_newton_EXCLUDED"],
                  r["P_newton_sample_gives_law_EXCLUDED"], r["P_law_sample_gives_newton_DISFAVOURED_or_worse"], r["P_newton_sample_gives_law_DISFAVOURED_or_worse"]))
    fc["underpowered"] = {f: fc["forecast"]["%s_S36" % f]["P_law_sample_gives_newton_EXCLUDED"] < 0.5 for f in FOOTS}
    for f in FOOTS:
        P("  %s: UNDER-POWERED printed beside every word: %s" % (f, fc["underpowered"][f]))
    P(); P("Bracket calibrations (S36, information):")
    fc["bracket_calib"] = {}
    present = [b for b in BRACKETS if all(os.path.exists(part_name("mock", b, f, r)) for f in FOOTS for r in S36)]
    fc["dropped_brackets"] = [b for b in BRACKETS if b not in present]
    for var in ["B2f0", "B2f15"] + present:
        for f in FOOTS:
            dN, dL = calib(tab, var, f, S36)
            fc["bracket_calib"]["%s_%s" % (var, f)] = dict(meanT_newton=dN.m, sdT_newton=dN.sd, meanT_law=dL.m, sdT_law=dL.sd)
            P("  %s %s: T Newton %+.3f +- %.3f; bare law %+.3f +- %.3f" % (var, f, dN.m, dN.sd, dL.m, dL.sd))
    P("  dropped brackets: %s" % (fc["dropped_brackets"] or "none"))
    fc["known_answers"] = K; fc["ids_match"] = ok_ids; fc["all_known_answers_pass"] = bool(allpass)
    fc["written_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()); fc["wall_s"] = time.time() - t0; fc["peak_MB"] = peak_mb()
    P(); P("written %s; forecast stage wall %.0f s; peak %.0f MB" % (fc["written_utc"], fc["wall_s"], fc["peak_MB"]))
    def clean(o):
        if isinstance(o, dict): return {str(k).replace("pass_", "pass"): clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)): return [clean(v) for v in o]
        if isinstance(o, (np.bool_,)): return bool(o)
        if isinstance(o, (np.floating,)): return float(o)
        if isinstance(o, (np.integer,)): return int(o)
        return o
    fc = clean(fc)
    with open(os.path.join(LANE, "wb3d1_forecast.out"), "w") as fh: fh.write("\n".join(lines) + "\n")
    with open(os.path.join(LANE, "wb3d1_forecast.json"), "w") as fh: json.dump(fc, fh, indent=1)
    print("\n".join(lines))

def jclean(o):
    if isinstance(o, dict): return {str(k): jclean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [jclean(v) for v in o]
    if isinstance(o, np.ndarray): return jclean(o.tolist())
    if isinstance(o, (np.bool_,)): return bool(o)
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, (np.integer,)): return int(o)
    return o

# ------------------------------------------------------------------ final stage
def final(samp):
    t0 = time.time()
    fc = json.load(open(os.path.join(LANE, "wb3d1_forecast.json"))); assert fc["all_known_answers_pass"] is True
    cfg = load(CORR, False); cfgu = load(UNCORR, False); sgn = SIGN_VR(cfg); cnt = SIGN_VR.counts
    sgnu = SIGN_VR(cfgu); cntu = SIGN_VR.counts
    cfg["dr"] = sgn * cfg["vr"] / cfg["vc"]; cfgu["dr"] = sgn * cfgu["vr"] / cfgu["vc"]
    S36, S34 = s36_rows(samp), s34_rows(samp); S75 = list(range(1, 76)); SETS = {"S36": S36, "S34": S34, "S75": S75}
    tab = mock_tables(samp); drop = fc.get("dropped_brackets", [])
    L = []; P = lambda s="": L.append(s); M = []; PM = lambda s="": M.append(s)
    res = dict(tag=TAG, sign_vr=dict(corrected=dict(sign=sgn, n_match_plus=cnt[0], n_match_minus=cnt[1]),
                                     uncorrected=dict(sign=sgnu, n_match_plus=cntu[0], n_match_minus=cntu[1])))
    real = {}
    for f in FOOTS:
        for row in S75: real[("base", f, row)] = load_part("real", "base", f, row)
        for var in BRACKETS:
            if var in drop: continue
            for row in S36: real[(var, f, row)] = load_part("real", var, f, row)
    nfb = sum(int(np.sum(p["fallback"])) for p in real.values())
    def tvec(var, f, rows, k=0, fo=F_OUT):
        out = []
        for r in rows:
            p = real[(var, f, r)]; li0 = int(np.argmin(np.abs(p["lams"] - 0))); li1 = int(np.argmin(np.abs(p["lams"] - 1)))
            out.append(lnz(p["lzb"][k, li1], p["lzo"][k], fo) - lnz(p["lzb"][k, li0], p["lzo"][k], fo))
        return np.array(out)
    def curve(f, rows, k=0):
        return np.sum([lnz(real[("base", f, r)]["lzb"][k], real[("base", f, r)]["lzo"][k], F_OUT) for r in rows], axis=0)
    def grade(var, f, rows, k=0):
        fo = 0.0 if var == "B2f0" else (0.15 if var == "B2f15" else F_OUT); v = "base" if var.startswith("B2") else var
        T = float(np.sum(tvec(v, f, rows, k, fo))); dN, dL = calib(tab, var, f, rows)
        pN, gN = dN.p_ge(T); pL, gL = dL.p_le(T)
        lN, lL = label(pN[0]), label(pL[0])
        return dict(T=T, p_N=float(pN[0]), p_L=float(pL[0]), p_N_gauss_tail=bool(gN[0]), p_L_gauss_tail=bool(gL[0]),
                    label_newton=lN, label_law=lL, word=word(lL, lN), meanT_N=dN.m, sdT_N=dN.sd, meanT_L=dL.m, sdT_L=dL.sd)
    res["grades"] = {}; res["words"] = {}
    P("WB3D1 result (real data; velocity values first read in the real stage after the forecast was written)"); P(TAG); P()
    P("vr sign convention: model u_r = l.o.s. component of v_B - v_A; vr column matches RV_B - RV_A on %d rows, -(RV_B - RV_A) on %d rows -> "
      "sign %+d (uncorrected file %d / %d -> %+d)" % (cnt[0], cnt[1], sgn, cntu[0], cntu[1], sgnu))
    P("real-data template fallbacks (datum beyond the +-8 sigma window; exact log-sum used): %d" % nfb)
    for f in FOOTS:
        P(); P("==== footing %s ====" % f)
        for nm, rows in SETS.items():
            g = grade("base", f, rows); c = curve(f, rows); lh = lamhat(c)
            g.update(lamhat=lh[0], lam_lo=lh[1], lam_hi=lh[2], interval_contiguous=lh[3], lnL_curve=c)
            if nm != "S75":
                g["z_N"] = float(ndtri(1 - g["p_N"])) if g["p_N"] > 0 else float("inf")
                g["combination_z"] = (Z_DR4[f] + g["z_N"]) / math.sqrt(2)
            res["grades"]["%s_%s" % (f, nm)] = g
            P("[%s] T = %.6f; p_N = %.6g%s (%s); p_L = %.6g%s (%s); lambda-hat %+.2f [%+.2f, %+.2f]%s; -> %s" % (
                nm, g["T"], g["p_N"], " (Gaussian tail)" if g["p_N_gauss_tail"] else "", g["label_newton"], g["p_L"],
                " (Gaussian tail)" if g["p_L_gauss_tail"] else "", g["label_law"], g["lamhat"], g["lam_lo"], g["lam_hi"],
                "" if g["interval_contiguous"] else " (non-contiguous set; extent printed)", g["word"]))
            P("      mocks: T Newton %+.3f +- %.3f, bare law %+.3f +- %.3f" % (g["meanT_N"], g["sdT_N"], g["meanT_L"], g["sdT_L"]))
        # brackets
        base_word = res["grades"]["%s_S36" % f]["word"]; changed = []
        P("  brackets on S36:")
        bl = ["B2f0", "B2f15"] + [b for b in BRACKETS if b not in drop]
        for var in bl:
            g = grade(var, f, S36); res["grades"]["%s_S36_%s" % (f, var)] = g
            ch = g["word"] != base_word
            if ch: changed.append(var)
            P("    %-8s T %.6f p_N %.6g%s (%s) p_L %.6g%s (%s) -> %s%s" % (var, g["T"], g["p_N"], "*" if g["p_N_gauss_tail"] else "", g["label_newton"],
                                                                      g["p_L"], "*" if g["p_L_gauss_tail"] else "", g["label_law"], g["word"], "  [CHANGES THE WORD]" if ch else ""))
        P("    (* Gaussian tail used: fewer than 5 mock samples beyond T)")
        suf = []
        if res["grades"]["%s_S34" % f]["word"] != base_word: suf.append("RESTS ON TWO SYSTEMS")
        if changed: suf.append("FRAGILE")
        if drop: suf.append("BRACKETS INCOMPLETE")
        if fc["underpowered"][f]: suf.append("UNDER-POWERED")
        res["words"][f] = dict(word=base_word, suffixes=suf, brackets_changing_word=changed)
        P("  WORD (%s, S36): %s%s" % (f, base_word, "".join(" / " + s for s in suf)))
    # per-binary table
    P(); P("Per binary (row; s/r_M can/alt; sqrt(B_avg(s/r_M)) can/alt; t = ln Z(1) - ln Z(0) can/alt; outlier responsibility N/L can, N/L alt; "
           "ESS at datum lambda 0/1 can; in S36)")
    res["per_binary"] = []
    for row in S75:
        i = row - 1; rec = dict(row=row, in_S36=row in S36, in_S34=row in S34)
        for f in FOOTS:
            p = real[("base", f, row)]; _, sv = bfun("base", f); q = cfg["q"][f][i]
            rec["s_over_rM_" + f] = float(q); rec["sqrtBavg_at_s_" + f] = float(math.sqrt(sv.gamma_avg(np.array([q]))[0]))
            l0 = lnz(p["lzb"][0, I0], p["lzo"][0], F_OUT); l1 = lnz(p["lzb"][0, I1], p["lzo"][0], F_OUT)
            rec["t_" + f] = float(l1 - l0)
            rec["resp_out_N_" + f] = float(np.exp(math.log(F_OUT) + p["lzo"][0] - l0)); rec["resp_out_L_" + f] = float(np.exp(math.log(F_OUT) + p["lzo"][0] - l1))
            rec["template_minus_direct_lnZb_" + f] = (p["lzb"][0, [I0, I1]] - p["direct_lzb01"]).tolist(); rec["ess01_" + f] = p["ess01"].tolist()
            rec["fallback_" + f] = bool(np.any(p["fallback"]))
        u3 = math.hypot(cfg["dp"][i], cfg["dr"][i])
        rec["exceeds_sqrt2_newton"] = bool(u3 > math.sqrt(2))
        for f in FOOTS: rec["exceeds_sqrt2Bavg_law_" + f] = bool(u3 > math.sqrt(2) * rec["sqrtBavg_at_s_" + f])
        res["per_binary"].append(rec)
        P("%2d  %.3f %.3f  %.4f %.4f  %+.4f %+.4f  %.3f/%.3f %.3f/%.3f  %.0f/%.0f  %s" % (
            row, rec["s_over_rM_canonical"], rec["s_over_rM_alt"], rec["sqrtBavg_at_s_canonical"], rec["sqrtBavg_at_s_alt"], rec["t_canonical"], rec["t_alt"],
            rec["resp_out_N_canonical"], rec["resp_out_L_canonical"], rec["resp_out_N_alt"], rec["resp_out_L_alt"], rec["ess01_canonical"][0], rec["ess01_canonical"][1],
            "S36" if row in S36 else ""))
    essmin = {f: min(min(r["ess01_" + f]) for r in res["per_binary"] if r["in_S36"]) for f in FOOTS}
    nlow = {f: sum(1 for r in res["per_binary"] if r["in_S36"] and min(r["ess01_" + f]) < 1000) for f in FOOTS}
    dev = max(abs(x) for r in res["per_binary"] for f in FOOTS for x in r["template_minus_direct_lnZb_" + f])
    P("ESS at the real datum (S36): min %.0f canonical, %.0f alt; binaries with ESS < 1000 (information; the bins rule holds for all): %d / %d"
      % (essmin["canonical"], essmin["alt"], nlow["canonical"], nlow["alt"]))
    P("template vs direct-sum ln Z_bound at the real datum, max |diff| over 75 rows, both footings, lambda 0 and 1: %.4f" % dev)
    res["ess_min"] = essmin; res["n_ess_below_1000_S36"] = nlow; res["template_direct_maxdiff"] = dev
    # beside rows: counts
    P(); P("Count of systems with 3-D speed above sqrt(2 B_avg(s/r_M)) v_c (counted, never cut):")
    res["exceed_counts"] = {}
    for nm, rows in SETS.items():
        rr = [r for r in res["per_binary"] if r["row"] in rows]
        c = dict(newton=sum(r["exceeds_sqrt2_newton"] for r in rr), law_canonical=sum(r["exceeds_sqrt2Bavg_law_canonical"] for r in rr),
                 law_alt=sum(r["exceeds_sqrt2Bavg_law_alt"] for r in rr))
        res["exceed_counts"][nm] = c
        P("  %s: Newton %d, bare law canonical %d, alt %d; rows above Newton: %s" % (nm, c["newton"], c["law_canonical"], c["law_alt"],
                                                                                    [r["row"] for r in rr if r["exceeds_sqrt2_newton"]]))
    # constant boost
    P(); P("Constant boost G_eff/G_N = 10^(2 Gamma) (direct sums, footing independent, f_out 0.05):")
    res["constant_boost"] = {}
    for nm in ("S36", "S34"):
        rows = SETS[nm]; cur = np.zeros(GAM.size + 1)
        for r in rows:
            p = real[("base", "canonical", r)]; cur += lnz(p["lzb_gam"], p["lzo"][0], F_OUT)
        c = cur[:-1]; j = int(np.argmax(c)); ins = np.where(2 * (c[j] - c) <= 1)[0]
        lnN = c[int(np.argmin(np.abs(GAM)))]
        cb = dict(Gamma_hat=float(GAM[j]), lo=float(GAM[ins.min()]), hi=float(GAM[ins.max()]), contiguous=bool(np.all(np.diff(ins) == 1)),
                  Geff_hat=float(10 ** (2 * GAM[j])), dlnL_14_minus_newton=float(cur[-1] - lnN), dlnL_best_minus_newton=float(c[j] - lnN))
        res["constant_boost"][nm] = cb
        P("  %s: Gamma-hat %.3f [%.3f, %.3f] (G_eff/G_N %.3f); ln L(1.4) - ln L(Newton) = %+.4f; ln L(best) - ln L(Newton) = %+.4f" % (
            nm, cb["Gamma_hat"], cb["lo"], cb["hi"], cb["Geff_hat"], cb["dlnL_14_minus_newton"], cb["dlnL_best_minus_newton"]))
    P("  paper (acceleration cut, velocity direction used; not this lane's statistic): 36: 0.102 (+0.028, -0.021); without the two: 0.042 (+0.027, -0.024)")
    # combination
    P(); P("Combination row (information only, no word; the DR4 label stays UNDECIDED):")
    for f in FOOTS:
        for nm in ("S36", "S34"):
            g = res["grades"]["%s_%s" % (f, nm)]
            P("  %s %s: z_N = %.4f, z_DR4 = %+.2f -> (z_DR4 + z_N)/sqrt2 = %.4f" % (f, nm, g["z_N"], Z_DR4[f], g["combination_z"]))
    # mutations
    PM("WB3D1 mutations (one-sided)"); PM(TAG); PM()
    mut = {}
    for f in FOOTS:
        dN, dL = calib(tab, "base", f, S36)
        T1 = float(np.sum(tvec("base", f, S36, 1))); T2 = float(np.sum(tvec("base", f, S36, 2)))
        p1, g1 = dN.p_ge(T1); p2, g2 = dL.p_le(T2)
        mut[f] = dict(M1=dict(T=T1, p_N=float(p1[0]), gauss_tail=bool(g1[0]), line=L3, bites=bool(p1[0] <= L3)),
                      M2=dict(T=T2, p_L=float(p2[0]), gauss_tail=bool(g2[0]), line=L2, bites=bool(p2[0] <= L2)))
        PM("%s M1 (vp, vr x 1.5): T = %.6f, p_N = %.6g%s (line <= 0.00135): %s" % (f, T1, p1[0], " (Gaussian tail)" if g1[0] else "", "BITES" if p1[0] <= L3 else "DOES NOT BITE"))
        PM("%s M2 (vp, vr x 0.7): T = %.6f, p_L = %.6g%s (line <= 0.02275): %s" % (f, T2, p2[0], " (Gaussian tail)" if g2[0] else "", "BITES" if p2[0] <= L2 else "DOES NOT BITE"))
    allbite = all(mut[f][m]["bites"] for f in FOOTS for m in ("M1", "M2"))
    PM("ALL MUTATIONS BITE: %s" % allbite)
    res["mutations_all_bite"] = allbite
    if not allbite:
        for f in FOOTS: res["words"][f]["suffixes"].append("NOT EVALUABLE (a mutation does not bite)")
    P(); P("FINAL WORDS (S36, per footing; never pooled):")
    for f in FOOTS:
        w = res["words"][f]; P("  %s: %s%s" % (f, w["word"], "".join(" / " + s for s in w["suffixes"])))
    res["wall_s"] = time.time() - t0; res["peak_MB"] = peak_mb()
    P(); P("final stage wall %.0f s, peak %.0f MB" % (res["wall_s"], res["peak_MB"]))
    with open(os.path.join(LANE, "wb3d1.out"), "w") as fh: fh.write("\n".join(L) + "\n")
    with open(os.path.join(LANE, "wb3d1.json"), "w") as fh: json.dump(jclean(res), fh, indent=1)
    with open(os.path.join(LANE, "wb3d1_MUT.out"), "w") as fh: fh.write("\n".join(M) + "\n")
    with open(os.path.join(LANE, "wb3d1_MUT.json"), "w") as fh: json.dump(jclean(dict(tag=TAG, mutations=mut, all_bite=allbite)), fh, indent=1)
    print("\n".join(L)); print("\n".join(M))

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--stage", required=True, choices=["mock", "forecast", "real", "final", "time"])
    ap.add_argument("--worker", type=int, default=0); ap.add_argument("--nworkers", type=int, default=1)
    ap.add_argument("--drop", default="")
    a = ap.parse_args(); samp = read_sample()
    if a.stage in ("mock", "real"): worker(a.stage, a.worker, a.nworkers, [x for x in a.drop.split(",") if x])
    elif a.stage == "forecast": forecast(samp)
    elif a.stage == "final": final(samp)
    elif a.stage == "time":
        cfg = load(CORR, True); t = time.time(); library("base"); print("library %.1fs" % (time.time() - t))
        for job in [("base", "canonical", 1), ("B1a0", "alt", 1)]:
            t = time.time(); r = run_mock_job(*job, samp, {CORR: cfg, UNCORR: load(UNCORR, True)}); print(job, "%.1fs" % (time.time() - t), "peak %.0f MB" % peak_mb())
