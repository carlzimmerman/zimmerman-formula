#!/usr/bin/env python3
"""GFC2 (FROZEN_CRITERIA.md, origin 41456a1bfd). Globular-cluster outer / inner dispersion ratio against King Newton,
regressed on form B's predicted excess x_i, with an anchored cluster + field mixture (PM, parallax, CMD) and a REML
between-cluster scatter. Gates K0, K1, T1, T2, T4, M1, M2; T3 information; variants V1-V5 information.
kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 and P9 stay ADOPTED; adopts nothing.
Usage: python3 -B gfc2_run.py <cone dir> [--k0-only] [--mock-only]"""
import os, sys, json, math, re, hashlib
import numpy as np
from astropy.io import fits
from scipy.optimize import minimize_scalar, brentq
from scipy.integrate import solve_ivp
from scipy.special import erf
from scipy.ndimage import uniform_filter, gaussian_filter

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
DRX = os.path.join(ROOT, "closure_2026_12_02", "DRX1_dr4_reframing_search")
GFC1 = os.path.join(ROOT, "closure_2026_12_03", "GFC1_globular_field_contrast")
CONES = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("--") else None
exec(open(os.path.join(DRX, "survey_newton_model_spread.py")).read().split("for Re,rt,lab")[0])   # Plummer model(), V1
SAMPLE = ["NGC 104", "NGC 3201", "NGC 4372", "BH 140", "NGC 4833", "NGC 5139", "NGC 6121", "NGC 6171", "NGC 6218",
          "NGC 6254", "NGC 6266", "NGC 6304", "NGC 6352", "HP 1", "Ter 1", "NGC 6397", "Ter 5", "Ter 9", "NGC 6540",
          "VVV-CL160", "NGC 6544", "NGC 6553", "IC 1276", "NGC 6626", "NGC 6656", "NGC 6752", "NGC 6809"]
NMIN, STATMAX, FLOOR, ERRINF, BOOT, NCORE, EMIT, EMTOL = 40, 0.10, 0.02, 1.1, 100, 30, 30, 1e-4
PLXSYS, CB, GB, CMDFLOOR = 0.02, 0.025, 0.10, 0.01      # parallax floor (mas); CMD cells (mag); uniform floor share
A0 = dict(can=9.36e-11, alt=1.13e-10)
lines = []
def P(s=""): print(s, flush=True); lines.append(s)
def num(x): return float(x.split("+-")[0].strip())

# ------------------------------------------------------------------ catalogue, forecast
par, rat_all, rtrh_all = {}, [], []
for l in open(os.path.join(ROOT, "real_research/data/globular_clusters/baumgardt_gc_parameters.tsv")):
    if l.startswith("#") or l.startswith("ClusterName"): continue
    c = l.rstrip("\n").split("\t"); nm = c[0].strip()
    try: rat_all.append(float(c[12]) / float(c[11])); rtrh_all.append(float(c[13]) / float(c[11]))
    except (ValueError, ZeroDivisionError, IndexError): pass
    for s in SAMPLE:
        if nm == s or nm.startswith(s + " "):
            par[s] = dict(ra=float(c[1]), dec=float(c[2]), Rsun=num(c[3]), RGC=num(c[4]), rhl=float(c[11]),
                          rhm=float(c[12]), rt=float(c[13]), sig0=float(c[21]))
xpred = {}
for l in open(os.path.join(DRX, "survey_gc_forecast.out")):
    if "| can " not in l: continue
    nm = l[:15].strip(); t = l.split("| can ")[1]
    xpred[nm] = dict(can=math.log(min(float(v) for v in t.split(" L0")[0].split("/"))),
                     alt=math.log(min(float(v) for v in t.split("; alt ")[1].split(" L0")[0].split("/"))))
SHA = {}
for l in open(os.path.join(GFC1, "fetch", "gfc1_fetch_log.txt")):
    m = re.search(r"Z (.+?): rows \d+, sha256 ([0-9a-f]{64})", l)
    if m: SHA[m.group(1).strip()] = m.group(2)

# ------------------------------------------------------------------ King (1966)
def _rho(W):
    W = np.maximum(W, 0.0); sW = np.sqrt(W)
    return np.exp(W) * erf(sW) - np.sqrt(4 * W / np.pi) * (1 + 2 * W / 3)
_KC = {}
def king(W0):
    """Isotropic King model in units r0 = 1, s = 1. Returns dict with rt, Rh (projected half mass), sigp(R) callable,
    and checks."""
    key = round(W0, 5)
    if key in _KC: return _KC[key]
    r0 = 1e-5; rc0 = _rho(np.array([W0]))[0]
    f = lambda r, y: [y[1], -9 * _rho(np.array([y[0]]))[0] / rc0 - 2 * y[1] / r]
    ev = lambda r, y: y[0]; ev.terminal = True; ev.direction = -1
    sol = solve_ivp(f, [r0, 1e6], [W0 - 1.5 * r0 ** 2, -3 * r0], events=ev, rtol=1e-10, atol=1e-12, dense_output=True)
    rt = float(sol.t_events[0][0])
    r = np.concatenate([np.geomspace(r0, rt * 0.5, 1500), np.linspace(rt * 0.5, rt, 1500)[1:]])
    W, dW = sol.sol(r); W = np.maximum(W, 0)
    rh = _rho(W) / rc0
    Wt = np.linspace(0, W0, 20001); Pt = np.concatenate([[0], np.cumsum(0.5 * (_rho(Wt[1:]) + _rho(Wt[:-1])) * np.diff(Wt))]) / rc0
    Pr = np.interp(W, Wt, Pt)                                     # rho sigma^2 (isotropic 1-D), units s^2
    Mint = 9 * np.trapz(rh * r ** 2, r); Mpois = -rt ** 2 * float(sol.sol(rt)[1])
    Rg = np.concatenate([np.geomspace(1e-3, rt * 0.5, 300), np.linspace(rt * 0.5, rt * 0.9999, 300)[1:]])
    Sig, SP = np.zeros_like(Rg), np.zeros_like(Rg)
    u = np.linspace(0, 1, 801)
    for i, R in enumerate(Rg):
        zmax = math.sqrt(rt ** 2 - R ** 2); z = zmax * u ** 2               # dz concentrated near z = 0
        rr = np.sqrt(R ** 2 + z ** 2); Sig[i] = 2 * np.trapz(np.interp(rr, r, rh), z); SP[i] = 2 * np.trapz(np.interp(rr, r, Pr), z)
    sigp = np.sqrt(np.maximum(SP / np.maximum(Sig, 1e-300), 0))
    Mp = np.concatenate([[0], np.cumsum(0.5 * (2 * np.pi * Rg[1:] * Sig[1:] + 2 * np.pi * Rg[:-1] * Sig[:-1]) * np.diff(Rg))])
    Rh = float(np.interp(0.5 * Mp[-1], Mp, Rg))
    out = dict(W0=W0, rt=rt, Rh=Rh, c=math.log10(rt), Mint=Mint, Mpois=Mpois, Rg=Rg, sigp=sigp, sig_center=sigp[0])
    _KC[key] = out; return out

_WMAX = None
def king_for(rt_over_rh):
    """D1: r_t / R_h of a mass-follows-light King model rises with W0 to a maximum (about 13 near W0 8) and then falls,
    so the match is made on the rising branch W0 in [1, W0max]; a target above the maximum is clamped at W0max
    (the nearest King model), a target below W0 = 1's value at W0 = 1. Flagged either way."""
    global _WMAX
    g = lambda W0: math.log(king(W0)["rt"] / king(W0)["Rh"]) - math.log(rt_over_rh)
    if _WMAX is None:
        _WMAX = minimize_scalar(lambda W0: -king(W0)["rt"] / king(W0)["Rh"], bounds=(6.0, 10.0), method="bounded",
                                options=dict(xatol=1e-3)).x
    lo, hi = g(1.0), g(_WMAX)
    if lo > 0: return king(1.0), "CLAMPED W0=1"
    if hi < 0: return king(_WMAX), f"CLAMPED W0max={_WMAX:.2f}"
    return king(brentq(g, 1.0, _WMAX, xtol=1e-4)), ""

def sigp_at(K, Rphys, rhl):
    """Projected 1-D dispersion (arbitrary units) at physical radii, model scaled so Rh = rh_l."""
    x = np.asarray(Rphys) / rhl * K["Rh"]
    return np.interp(np.minimum(x, K["Rg"][-1]), K["Rg"], K["sigp"])

def QN_king(K, rhl, R, w, b):
    s2 = sigp_at(K, R, rhl) ** 2
    return math.sqrt(np.sum((w * s2)[b == 1]) / np.sum(w[b == 1]) / (np.sum((w * s2)[b == 0]) / np.sum(w[b == 0])))

def QN_plummer(s, R, w, b, shift=0.0):
    p = par[s]; m = model(gam=4, Re=p["rhl"], am_stretch=p["rhm"] / (1.305 * p["rhl"]) + shift)
    grid = np.geomspace(0.45 * p["rhl"], 1.01 * R.max(), 80); pg = np.interp(R, grid, np.array([m(x) for x in grid])) ** 2
    return math.sqrt(np.sum((w * pg)[b == 1]) / np.sum(w[b == 1]) / (np.sum((w * pg)[b == 0]) / np.sum(w[b == 0])))

def K0():
    ok = True
    for W0, lit in ((3, 0.67), (6, 1.26), (9, 2.12)):
        K = king(W0); dm = abs(K["Mint"] / K["Mpois"] - 1); edge = K["sigp"][-1] / K["sig_center"]
        good = dm < 0.01 and edge < 0.10; ok &= good
        P(f"K0 W0 {W0}: c = log10(rt/r0) {K['c']:.3f} (literature approx {lit}), mass Poisson vs integral {dm*100:.3f} %"
          f" (< 1 %), sigma_p(0.9999 rt)/sigma_p(0) {edge:.3f} (< 0.10), rt/Rh {K['rt']/K['Rh']:.2f} -> {'PASS' if good else 'FAIL'}")
    P(f"K0 {'PASS' if ok else 'FAIL'}"); return ok

# ------------------------------------------------------------------ data
def load(s):
    p = par[s]; fn = os.path.join(CONES, "gfc1_" + s.replace(" ", "_") + ".fits")
    h = hashlib.sha256(open(fn, "rb").read()).hexdigest()
    if SHA.get(s) != h: return None
    t = fits.getdata(fn)
    ra0, de0 = math.radians(p["ra"]), math.radians(p["dec"]); ra, de = np.radians(t["ra"]), np.radians(t["dec"])
    cosc = np.sin(de0) * np.sin(de) + np.cos(de0) * np.cos(de) * np.cos(ra - ra0)
    xi = np.cos(de) * np.sin(ra - ra0) / cosc; eta = (np.cos(de0) * np.sin(de) - np.sin(de0) * np.cos(de) * np.cos(ra - ra0)) / cosc
    R = np.hypot(xi, eta) * p["Rsun"] * 1000.; k = 4.74047 * p["Rsun"]
    v = np.stack([t["pmra"], t["pmdec"]], 1).astype(float) * k
    e = np.stack([t["pmra_error"], t["pmdec_error"]], 1).astype(float) * k * ERRINF
    plx, eplx = np.asarray(t["parallax"], float), np.asarray(t["parallax_error"], float) * ERRINF
    G, C = np.asarray(t["phot_g_mean_mag"], float), np.asarray(t["bp_rp"], float)
    U = np.stack([xi, eta], 1); U = U / np.maximum(np.linalg.norm(U, axis=1), 1e-30)[:, None]
    ok = np.isfinite(v).all(1) & np.isfinite(e).all(1) & np.isfinite(plx) & np.isfinite(eplx) & np.isfinite(G)
    out_hi = min(4 * p["rhl"], 0.3 * p["rt"])
    bi = (R >= 0.5 * p["rhl"]) & (R <= 1.5 * p["rhl"]); bo = (R >= 2 * p["rhl"]) & (R <= out_hi)
    D = dict(R=R, v=v, e=e, plx=plx, eplx=eplx, G=G, C=C, U=U)
    sel = ok & (bi | bo)
    data = {kk: vv[sel] for kk, vv in D.items()}; data["b"] = bo[sel].astype(int)
    core = {kk: vv[ok & (R < 0.5 * p["rhl"])] for kk, vv in D.items()}; core_r = 0.5
    if len(core["R"]) < NCORE: core = {kk: vv[ok & (R < 1.0 * p["rhl"])] for kk, vv in D.items()}; core_r = 1.0
    box = (np.nanmin(C[ok & np.isfinite(C)]) - 0.1, np.nanmax(C[ok & np.isfinite(C)]) + 0.1, np.nanmin(G[ok]) - 0.3, 19.5 + 0.3)
    return dict(data=data, core=core, core_r=core_r, k=k, box=box)

class CMD:
    def __init__(s, box):
        s.cx = np.arange(box[0], box[1] + CB, CB); s.gy = np.arange(box[2], box[3] + GB, GB)
        s.area = (s.cx[-1] - s.cx[0]) * (s.gy[-1] - s.gy[0])
    def density(s, C, G, w):
        m = np.isfinite(C); h, _, _ = np.histogram2d(C[m], G[m], bins=[s.cx, s.gy], weights=w[m])
        h = gaussian_filter(h, (0.05 / CB, 0.20 / GB), mode="constant")
        tot = h.sum() * CB * GB; s.last_tot = tot
        d = (h / tot if tot > 0 else h) * (1 - CMDFLOOR) + CMDFLOOR / s.area
        return d
    def self_term(s, w):
        """D3 (review 5): each star's own kernel contribution to a weighted density, to be subtracted."""
        imp = np.zeros((41, 41)); imp[20, 20] = 1.0
        g0 = gaussian_filter(imp, (0.05 / CB, 0.20 / GB), mode="constant")[20, 20]
        return (1 - CMDFLOOR) * w * g0 / max(s.last_tot, 1e-300)
    def at(s, d, C, G):
        out = np.ones(len(C)); m = np.isfinite(C)
        i = np.clip(np.searchsorted(s.cx, C[m]) - 1, 0, len(s.cx) - 2); j = np.clip(np.searchsorted(s.gy, G[m]) - 1, 0, len(s.gy) - 2)
        out[m] = d[i, j]; return out, m

def anchor(s, L):
    c = L["core"]; k = L["k"]; vm = c["v"] / k; em = c["e"] / k
    if len(vm) < NCORE: return None
    lo, hi = vm.min(0), vm.max(0)
    h, xe, ye = np.histogram2d(vm[:, 0], vm[:, 1], bins=[np.arange(lo[0], hi[0] + 0.1, 0.1), np.arange(lo[1], hi[1] + 0.1, 0.1)])
    h = uniform_filter(h, 3, mode="constant"); i, j = np.unravel_index(np.argmax(h), h.shape)
    mu = np.array([xe[i] + 0.05, ye[j] + 0.05])
    rad = 3 * max(par[s]["sig0"], 2.0) / k + 3 * float(np.median(np.hypot(em[:, 0], em[:, 1])))
    for _ in range(3):
        m = np.hypot(*(vm - mu).T) < rad
        if m.sum() < 3: return None
        mu = vm[m].mean(0)
    m = np.hypot(*(vm - mu).T) < rad
    wp = 1 / c["eplx"][m] ** 2; plx_c = float(np.sum(wp * c["plx"][m]) / wp.sum())
    cm = CMD(L["box"]); Kc = cm.density(c["C"][m], c["G"][m], np.ones(m.sum()))
    return dict(mu=mu * k, plx=plx_c, cmd=cm, Kc=Kc, n=int(m.sum()))

# ------------------------------------------------------------------ mixture (EM)
def _lpm_c(d, mu, sb):
    vc = sb[:, None] ** 2 + d["e"] ** 2
    return -0.5 * np.sum(np.log(2 * np.pi * vc) + (d["v"] - mu) ** 2 / vc, 1)
def _lpm_f(d, mf, S):
    a = S[0, 0] + d["e"][:, 0] ** 2; c = S[1, 1] + d["e"][:, 1] ** 2; bb = S[0, 1]; det = a * c - bb ** 2
    dx, dy = d["v"][:, 0] - mf[0], d["v"][:, 1] - mf[1]
    return -0.5 * (np.log((2 * np.pi) ** 2 * det) + (c * dx ** 2 - 2 * bb * dx * dy + a * dy ** 2) / det)
def _lg(x, m, v): return -0.5 * (np.log(2 * np.pi * v) + (x - m) ** 2 / v)

def em(d, A, sig0, th=None, use_plx=True, use_cmd=True, iters=EMIT):
    b = d["b"]; N = len(b); cm = A["cmd"]
    if th is None:
        mf = np.median(d["v"], 0); sf = 1.48 * np.median(np.abs(d["v"] - mf), 0)
        th = dict(s=np.array([0.7, 0.7]) * sig0, f=np.array([0.5, 0.5]), mf=mf, S=np.diag(np.maximum(sf, 0.1) ** 2),
                  pm=float(np.median(d["plx"])), ps=max(1.48 * float(np.median(np.abs(d["plx"] - np.median(d["plx"])))), 0.05))
    th = {kk: (vv.copy() if hasattr(vv, "copy") else vv) for kk, vv in th.items()}
    lKc, mC = cm.at(A["Kc"], d["C"], d["G"]); lKc = np.log(lKc)
    lpc_plx = _lg(d["plx"], A["plx"], d["eplx"] ** 2 + PLXSYS ** 2) if use_plx else 0.0
    conv = False; q = None
    for it in range(iters):
        old = np.r_[th["s"], th["f"], th["mf"], th["S"][0, 0], th["S"][0, 1], th["S"][1, 1], th["pm"], th["ps"]]
        if use_cmd:
            wf = np.ones(N) if q is None else 1 - q
            Kf = cm.density(d["C"], d["G"], wf); kf, mf_ = cm.at(Kf, d["C"], d["G"])
            kf = np.where(mf_, np.maximum(kf - cm.self_term(wf), CMDFLOOR / cm.area), 1.0); lKf = np.log(kf)
        else: lKf = lKc = 0.0
        la = np.log(th["f"][b]) + _lpm_c(d, A["mu"], th["s"][b]) + lpc_plx + (lKc if use_cmd else 0.0)
        lb = np.log1p(-th["f"][b]) + _lpm_f(d, th["mf"], th["S"]) + (_lg(d["plx"], th["pm"], th["ps"] ** 2 + d["eplx"] ** 2) if use_plx else 0.0) + lKf
        q = 1 / (1 + np.exp(np.clip(lb - la, -700, 700)))
        # M-step
        for bb_ in (0, 1):
            m = b == bb_; th["f"][bb_] = float(np.clip(q[m].mean(), 1e-6, 1 - 1e-6))
            vv, ee, qq = d["v"][m], d["e"][m], q[m]
            fn = lambda ls: -np.sum(qq * _lpm_c(dict(v=vv, e=ee), A["mu"], np.full(len(qq), math.exp(ls))))
            th["s"][bb_] = math.exp(minimize_scalar(fn, bounds=(math.log(0.05), math.log(300.)), method="bounded", options=dict(xatol=1e-6)).x)
        r = 1 - q; S = th["S"]; mf = th["mf"]                           # extreme deconvolution step, field PM
        a = S[0, 0] + d["e"][:, 0] ** 2; c = S[1, 1] + d["e"][:, 1] ** 2; bb = S[0, 1]; det = a * c - bb ** 2
        Ti = np.stack([np.stack([c / det, -bb / det], 1), np.stack([-bb / det, a / det], 1)], 1)   # (N,2,2) inverse
        dv = d["v"] - mf; gain = np.einsum("ij,njk->nik", S, Ti)
        bi = mf + np.einsum("nij,nj->ni", gain, dv); Bi = S[None] - np.einsum("nij,jk->nik", gain, S)
        mf = np.sum(r[:, None] * bi, 0) / r.sum(); db = bi - mf
        th["mf"] = mf; th["S"] = (np.einsum("n,ni,nj->ij", r, db, db) + np.einsum("n,nij->ij", r, Bi)) / r.sum()
        if use_plx:
            vt = th["ps"] ** 2 + d["eplx"] ** 2; g = th["ps"] ** 2 / vt
            bp = th["pm"] + g * (d["plx"] - th["pm"]); Bp = th["ps"] ** 2 * (1 - g)
            th["pm"] = float(np.sum(r * bp) / r.sum()); th["ps"] = float(math.sqrt(max(np.sum(r * ((bp - th["pm"]) ** 2 + Bp)) / r.sum(), 1e-6)))
        new = np.r_[th["s"], th["f"], th["mf"], th["S"][0, 0], th["S"][0, 1], th["S"][1, 1], th["pm"], th["ps"]]
        if np.all(np.abs(new - old) < EMTOL * np.maximum(np.abs(old), 0.1)): conv = True; break
    return th, q, conv, it + 1

# ------------------------------------------------------------------ slope with REML scatter
def gls(x, y, e, s):
    w = 1 / (e ** 2 + s ** 2); X = np.stack([np.ones_like(x), x], 1); C = np.linalg.inv(X.T @ (w[:, None] * X))
    a, b = C @ (X.T @ (w * y)); return a, b, C, w
def reml(x, y, e):
    def nl(s):
        a, b, C, w = gls(x, y, e, s); r = y - a - b * x
        return 0.5 * (np.sum(np.log(e ** 2 + s ** 2)) - np.log(np.linalg.det(C)) + np.sum(w * r ** 2))
    best = minimize_scalar(nl, bounds=(0.0, 1.0), method="bounded", options=dict(xatol=1e-6))
    return 0.0 if nl(0.0) <= best.fun else float(best.x)
def slope(x, y, e, s=None):
    x, y, e = map(np.asarray, (x, y, e)); s = reml(x, y, e) if s is None else s
    a, b, C, w = gls(x, y, e, s); chi2 = float(np.sum(w * (y - a - b * x) ** 2))
    return dict(a=float(a), sa=math.sqrt(C[0, 0]), b=float(b), sb=math.sqrt(C[1, 1]), s_int=s, chi2=chi2, dof=len(x) - 2)
def word(b, sb):
    if b > 0 and b >= 2 * sb and abs(b - 1) < 2 * sb: return "REST FOLLOWED"
    if abs(b) < 2 * sb and (1 - b) >= 2 * sb: return "NEWTON FOLLOWED"
    if (b - 1) >= 2 * sb or b <= -2 * sb: return "NEITHER"
    return "UNDECIDED"

# ------------------------------------------------------------------ per-cluster measurement
def measure(s, d, A, K, boot=True, seed=1, use_plx=True, use_cmd=True):
    th, q, conv, nit = em(d, A, par[s]["sig0"], use_plx=use_plx, use_cmd=use_cmd)
    si, so = th["s"]; Nb = np.bincount(d["b"], minlength=2)
    res = dict(th=th, q=q, conv=conv, nit=nit, si=si, so=so, Q=so / si, Nb=Nb, nc=th["f"] * Nb)
    if boot:
        rng = np.random.default_rng(seed); lq, ls, nconv = [], [], 0
        for _ in range(BOOT):
            ii = rng.integers(0, len(d["b"]), len(d["b"])); db = {kk: vv[ii] for kk, vv in d.items()}
            tb, _, cb, _ = em(db, A, par[s]["sig0"], th=th, use_plx=use_plx, use_cmd=use_cmd); nconv += cb
            lq.append(math.log(tb["s"][1] / tb["s"][0])); ls.append(math.log(tb["s"][1]))
        res["stat"], res["so_err"], res["boot_conv"] = float(np.std(lq, ddof=1)), float(np.std(ls, ddof=1)), nconv
    return res

def mock(s, L, A, res, K, rhl, fac_out, rng):
    """Mock cone (D4): real radii; cluster members from King scaled to the fitted sigma_in (outer bin x fac_out), with
    each star's own errors, colour (jittered by the kernel widths) taken from a clipped core star, the real share of
    members without colour; field stars are REAL stars with membership probability < 0.1 resampled whole (velocity,
    errors, parallax, colour, G), only their radius kept. Labels from the posterior (bins) / inner fraction (core)."""
    d = L["data"]; c = L["core"]; th = res["th"]; q = res["q"]; out = {}
    fpool = np.where(q < 0.1)[0]
    w_in = q * (d["b"] == 0); s2 = sigp_at(K, d["R"], rhl) ** 2
    scale = res["si"] / math.sqrt(np.sum(w_in * s2) / np.sum(w_in))
    nocol = float(np.sum(q * ~np.isfinite(d["C"])) / np.sum(q))
    for name, D in (("data", d), ("core", c)):
        N = len(D["R"])
        isc = rng.random(N) < (q if name == "data" else np.full(N, th["f"][0]))
        sp = sigp_at(K, D["R"], rhl) * scale
        if name == "data": sp = np.where(d["b"] == 1, sp * fac_out, sp)
        v = A["mu"] + rng.standard_normal(D["e"].shape) * np.sqrt(sp[:, None] ** 2 + D["e"] ** 2)
        e = D["e"].copy(); plx = A["plx"] + rng.standard_normal(N) * np.sqrt(D["eplx"] ** 2 + PLXSYS ** 2); eplx = D["eplx"].copy()
        idc = rng.integers(0, len(A["corepos"][0]), N)
        C = A["corepos"][0][idc] + 0.05 * rng.standard_normal(N); G = A["corepos"][1][idc] + 0.20 * rng.standard_normal(N)
        C = np.where(rng.random(N) < nocol, np.nan, C)
        fi = ~isc
        if len(fpool) >= 20:
            j = fpool[rng.integers(0, len(fpool), fi.sum())]
            v[fi], e[fi], plx[fi], eplx[fi], C[fi], G[fi] = d["v"][j], d["e"][j], d["plx"][j], d["eplx"][j], d["C"][j], d["G"][j]
        else:
            Lc = np.linalg.cholesky(th["S"]); nf = fi.sum()
            v[fi] = th["mf"] + rng.standard_normal((nf, 2)) @ Lc.T + rng.standard_normal((nf, 2)) * e[fi]
            plx[fi] = th["pm"] + rng.standard_normal(nf) * np.sqrt(eplx[fi] ** 2 + th["ps"] ** 2)
            j = rng.choice(len(d["R"]), nf, p=(1 - q) / (1 - q).sum()); C[fi], G[fi] = d["C"][j], d["G"][j]
        out[name] = dict(D, v=v, e=e, plx=plx, eplx=eplx, C=C, G=G)
    return dict(L, data=out["data"], core=out["core"])

def screen(s, r):
    """The frozen drop screens that apply without a bootstrap (D4: used on every mock cluster)."""
    return r["conv"] and 0.4 <= r["si"] / par[s]["sig0"] <= 1.5 and r["nc"].min() >= NMIN

# ------------------------------------------------------------------ main
if __name__ == "__main__":
    P("GFC2 (criteria origin 41456a1bfd). King Newton reference; anchored mixture (PM + parallax + CMD); REML s_int.")
    k0 = K0()
    if "--k0-only" in sys.argv: sys.exit(0)
    k1 = re.findall(r"1e-06 (?:can|alt): combined ([\d.]+) sigma", open(os.path.join(GFC1, "forecast", "gfc1_forecast.out")).read())
    k1ok = k1 == ["2.25", "2.68"]; P(f"K1 forecast reproduces DRX1a ceiling: {' / '.join(k1)} -> {'PASS' if k1ok else 'FAIL'}")
    rows, keep = {}, {}
    P(); P("Per cluster (N inner/outer; anchor; f; sigma_in vs sigma0; EM iterations; Q; Q_N King; y; x)")
    for s in SAMPLE:
        L = load(s)
        if L is None: P(f"{s:10s} DROPPED: DATA CHANGED (sha256)"); continue
        d = L["data"]; Nb = np.bincount(d["b"], minlength=2)
        if Nb.min() < NMIN: P(f"{s:10s} DROPPED: stars inner {Nb[0]}, outer {Nb[1]} (< {NMIN})"); continue
        A = anchor(s, L)
        if A is None: P(f"{s:10s} DROPPED: ANCHOR (core stars {len(L['core']['R'])} < {NCORE})"); continue
        c = L["core"]; k = L["k"]; vm = c["v"] / k
        rad = 3 * max(par[s]["sig0"], 2.0) / k + 3 * float(np.median(np.hypot(*(c["e"] / k).T)))
        mm = np.hypot(*(vm - A["mu"] / k).T) < rad; fin = mm & np.isfinite(c["C"])
        A["corepos"] = (c["C"][fin], c["G"][fin]) if fin.sum() > 0 else (c["C"][mm], c["G"][mm])
        K, flag = king_for(par[s]["rt"] / par[s]["rhl"])
        r = measure(s, d, A, K, seed=SAMPLE.index(s) + 1)
        ratio = r["si"] / par[s]["sig0"]; keep[s] = (L, A, r, K)
        tag = (f"{s:10s} N {Nb[0]:5d}/{Nb[1]:5d} core<{L['core_r']}rh {A['n']:4d} f {r['th']['f'][0]:.2f}/{r['th']['f'][1]:.2f}"
               f" sig_in {r['si']:6.2f} (x{ratio:.2f} sigma0) sig_out {r['so']:6.2f} EM {r['nit']:2d}{'' if r['conv'] else ' NOT CONVERGED'}"
               f" W0 {K['W0']:.2f}{(' ' + flag) if flag else ''}")
        if not r["conv"]: P(tag + "  DROPPED: EM NOT CONVERGED"); continue
        if not (0.4 <= ratio <= 1.5): P(tag + "  DROPPED: MEMBERSHIP FAILED (sigma_in / sigma0)"); continue
        if r["nc"].min() < NMIN: P(tag + f"  DROPPED: expected members {r['nc'][0]:.0f}/{r['nc'][1]:.0f} (< {NMIN})"); continue
        if r["so_err"] > STATMAX: P(tag + f"  DROPPED: outer-dispersion stat {r['so_err']:.3f} > {STATMAX}"); continue
        q0 = QN_king(K, par[s]["rhl"], d["R"], r["q"], d["b"])
        Kl = king_for(0.8 * par[s]["rt"] / par[s]["rhl"])[0]; Kh = king_for(1.25 * par[s]["rt"] / par[s]["rhl"])[0]
        mass = abs(math.log(QN_king(Kh, par[s]["rhl"], d["R"], r["q"], d["b"]) / QN_king(Kl, par[s]["rhl"], d["R"], r["q"], d["b"]))) / 2
        y = math.log(r["Q"] / q0); err = math.sqrt(r["stat"] ** 2 + mass ** 2 + FLOOR ** 2)
        rows[s] = dict(N=Nb.tolist(), f=r["th"]["f"].tolist(), sig_in=r["si"], sig_out=r["so"], ratio=ratio, Qobs=r["Q"], QN=q0,
                       y=y, stat=r["stat"], mass=mass, err=err, xcan=xpred[s]["can"], xalt=xpred[s]["alt"], RGC=par[s]["RGC"],
                       W0=K["W0"], kingflag=flag, em_iter=r["nit"], boot_conv=r["boot_conv"])
        P(tag + f"  Q {r['Q']:.3f} Q_N {q0:.3f} y {y:+.3f} +- {err:.3f}  x can {xpred[s]['can']*100:.1f}% alt {xpred[s]['alt']*100:.1f}%")

    names = list(rows); P(); P(f"clusters in the fit: {len(names)}: {', '.join(names)}")
    lo = sum(rows[n]["xcan"] < math.log(1.02) for n in names); hi = sum(rows[n]["xcan"] > math.log(1.04) for n in names)
    ev = len(names) >= 12 and lo >= 4 and hi >= 4
    P(f"evaluability: N {len(names)} (>= 12), < 2 %: {lo} (>= 4), > 4 %: {hi} (>= 4) -> {'EVALUABLE' if ev else 'NOT EVALUABLE'}")
    out = dict(evaluable=ev, clusters=rows, K0=k0, K1=k1ok)
    Y = np.array([rows[n]["y"] for n in names]); E = np.array([rows[n]["err"] for n in names])
    fits_ = {}
    for ft in ("can", "alt"):
        X = np.array([rows[n]["x" + ft] for n in names]); f_ = slope(X, Y, E); f_["word"] = word(f_["b"], f_["sb"]); fits_[ft] = f_; out[ft] = f_
        P(f"[{ft}] slope b {f_['b']:+.3f} +- {f_['sb']:.3f} (REML s_int {f_['s_int']:.4f}), intercept a {f_['a']:+.4f} +- {f_['sa']:.4f},"
          f" chi2 {f_['chi2']:.1f}/{f_['dof']} at s_int; from REST's 1: {(1-f_['b'])/f_['sb']:+.1f} sigma, from 0: {f_['b']/f_['sb']:+.1f} sigma"
          f"  rule word: {f_['word']}" + ("" if ev else "  (NOT EVALUABLE: information only)"))
    ww = 1 / E ** 2; P(f"weighted mean y {np.sum(ww*Y)/ww.sum():+.4f} +- {ww.sum()**-0.5:.4f} (King Newton 0)")

    # ---------------- variants (information)
    P(); P("Variants (information, never change a word)")
    medrt = float(np.median(rtrh_all)); Km = king_for(medrt)[0]
    for ft in ("can", "alt"):
        X = np.array([rows[n]["x" + ft] for n in names])
        y1 = [math.log(rows[n]["Qobs"] / QN_plummer(n, keep[n][0]["data"]["R"], keep[n][2]["q"], keep[n][0]["data"]["b"])) for n in names]
        f1 = slope(X, y1, E); P(f"V1 [{ft}] Plummer Q_N (GFC1 reference): b {f1['b']:+.3f} +- {f1['sb']:.3f}, s_int {f1['s_int']:.4f} -> {word(f1['b'], f1['sb'])}")
        y2 = [math.log(rows[n]["Qobs"] / QN_king(Km, par[n]["rhl"], keep[n][0]["data"]["R"], keep[n][2]["q"], keep[n][0]["data"]["b"])) for n in names]
        f2 = slope(X, y2, E); P(f"V2 [{ft}] King at catalogue-median r_t/rh_l {medrt:.1f}: b {f2['b']:+.3f} +- {f2['sb']:.3f}, s_int {f2['s_int']:.4f} -> {word(f2['b'], f2['sb'])}")
    for lab in ("radial", "tangential"):
        yv = []
        for n in names:
            L, A, r, K = keep[n]; d = L["data"]; U = d["U"]; Dv = U if lab == "radial" else np.stack([-U[:, 1], U[:, 0]], 1)
            vc = np.sum((d["v"] - A["mu"]) * Dv, 1); ec = np.sqrt(np.sum((d["e"] * Dv) ** 2, 1)); sg = []
            for bb_ in (0, 1):
                m = d["b"] == bb_; qq = r["q"][m]
                fn = lambda ls: np.sum(qq * 0.5 * (np.log(math.exp(2 * ls) + ec[m] ** 2) + vc[m] ** 2 / (math.exp(2 * ls) + ec[m] ** 2)))
                sg.append(math.exp(minimize_scalar(fn, bounds=(math.log(0.05), math.log(300.)), method="bounded").x))
            yv.append(math.log(sg[1] / sg[0] / rows[n]["QN"]))
        for ft in ("can", "alt"):
            X = np.array([rows[n]["x" + ft] for n in names]); f3 = slope(X, yv, E)
            P(f"V3 {lab} [{ft}]: b {f3['b']:+.3f} +- {f3['sb']:.3f}, s_int {f3['s_int']:.4f} -> {word(f3['b'], f3['sb'])}")
    for ft in ("can", "alt"):
        g = np.array([math.log((230e3) ** 2 / (rows[n]["RGC"] * 3.0857e19) / A0[ft]) for n in names]); f4 = slope(g, Y, E)
        P(f"V4 [{ft}] y vs ln(g_ext/a0): slope {f4['b']:+.4f} +- {f4['sb']:.4f} ({f4['b']/f4['sb']:+.1f} sigma); form B REST expects negative")
        X = np.array([rows[n]["x" + ft] for n in names]); f5 = slope(X, Y, E, s=0.0)
        P(f"V5 [{ft}] s_int fixed 0 (GFC1 error model): b {f5['b']:+.3f} +- {f5['sb']:.3f}, chi2 {f5['chi2']:.1f}/{f5['dof']} -> {word(f5['b'], f5['sb'])}")

    # ---------------- mutants
    P(); rngm = np.random.default_rng(20261204)
    for ft in ("can", "alt"):
        cnt = 0; xs = np.array([rows[n]["x" + ft] for n in names])
        for _ in range(10):
            fm = slope(rngm.permutation(xs), Y, E); cnt += word(fm["b"], fm["sb"]) == "REST FOLLOWED"
        out["M1_" + ft] = cnt; P(f"M1 [{ft}] shuffled x: REST FOLLOWED {cnt}/10 (<= 2) -> {'PASS' if cnt <= 2 else 'FAIL'}")
    dm = []
    for n in names:
        L, A, r, K = keep[n]; r2 = measure(n, L["data"], A, K, boot=False, use_plx=False, use_cmd=False); dm.append(abs(r2["Q"] / r["Q"] - 1))
    out["M2"] = float(max(dm)); P(f"M2 PM-only mixture (no parallax, no CMD): largest Q change {max(dm)*100:.2f} % (> 1 %) -> {'PASS' if max(dm) > 0.01 else 'FAIL'}")

    # ---------------- twins
    def run_twin(planted, scatter, ft, seed):
        rng = np.random.default_rng(seed); yv, ev_ = [], []
        sint = fits_[ft]["s_int"] if scatter else 0.0
        for n in names:
            L, A, r, K = keep[n]; xi_ = rows[n]["x" + ft] if planted else 0.0
            fac = math.exp(xi_ + (rng.standard_normal() * sint if scatter else 0.0))
            Lm = mock(n, L, A, r, K, par[n]["rhl"], fac, rng)
            Am = anchor(n, Lm)
            if Am is None: continue
            Am["corepos"] = A["corepos"]
            rm = measure(n, Lm["data"], Am, K, boot=False)
            if not screen(n, rm): continue
            q0 = QN_king(K, par[n]["rhl"], Lm["data"]["R"], rm["q"], Lm["data"]["b"])
            yv.append(math.log(rm["Q"] / q0)); ev_.append(n)
        X = np.array([rows[n]["x" + ft] for n in ev_]); Ee = np.array([math.sqrt(rows[n]["stat"] ** 2 + FLOOR ** 2) for n in ev_])
        return slope(X, np.array(yv), Ee)
    tw = {}
    for ft in ("can", "alt"):
        for lab, planted, scatter in (("T1", True, True), ("T2", False, True), ("T3", True, False)):
            res_ = [run_twin(planted, scatter, ft, 7000 + 100 * ("T1", "T2", "T3").index(lab) + sd) for sd in range(10)]
            bs = np.array([z["b"] for z in res_]); sbs = np.array([z["sb"] for z in res_]); wd = [word(z["b"], z["sb"]) for z in res_]
            if lab == "T1":
                n1 = int(np.sum(np.abs(bs - 1) < 2 * sbs)); bias = abs(bs.mean() - 1) < 0.5 * sbs.mean(); ok = n1 >= 8 and bias
                P(f"T1 [{ft}] planted REST + s_int: |b-1| < 2 sb in {n1}/10 (>= 8), mean b {bs.mean():+.3f} (|mean-1| < 0.5 x mean sb {sbs.mean():.3f}: {bias}) -> {'PASS' if ok else 'FAIL'}")
            elif lab == "T2":
                n1 = int(np.sum(np.abs(bs) < 2 * sbs)); nr = sum(w_ != "REST FOLLOWED" for w_ in wd); ok = n1 >= 8 and nr >= 9
                P(f"T2 [{ft}] planted Newton + s_int: |b| < 2 sb in {n1}/10 (>= 8), not REST FOLLOWED {nr}/10 (>= 9), mean b {bs.mean():+.3f} -> {'PASS' if ok else 'FAIL'}")
            else:
                ok = None; P(f"T3 [{ft}] planted REST, no scatter (information): REST FOLLOWED {wd.count('REST FOLLOWED')}/10, mean b {bs.mean():+.3f} +- mean sb {sbs.mean():.3f}")
            tw[f"{lab}_{ft}"] = dict(b=bs.tolist(), sb=sbs.tolist(), words=wd, ok=ok)
    out["twins"] = tw
    t4ok = True
    for n in ("NGC 104", "NGC 5139", "NGC 6752"):
        if n not in keep: P(f"T4 {n}: no fit (dropped before the mixture) -> FAIL"); t4ok = False; continue
        L, A, r, K = keep[n]; good = 0
        for sd in range(10):
            rng = np.random.default_rng(9000 + sd); Lm = mock(n, L, A, r, K, par[n]["rhl"], 1.0, rng); Am = anchor(n, Lm)
            if Am is None: continue
            rm = measure(n, Lm["data"], Am, K, boot=False); good += bool(rm["conv"]) and abs(rm["si"] / r["si"] - 1) < 0.15
        t4ok &= good >= 9; P(f"T4 {n}: sigma_in recovered within 15 % in {good}/10 (>= 9) -> {'PASS' if good >= 9 else 'FAIL'}")
    out["T4"] = t4ok

    P()
    for ft in ("can", "alt"):
        gates = dict(K0=k0, K1=k1ok, T1=tw[f"T1_{ft}"]["ok"], T2=tw[f"T2_{ft}"]["ok"], T4=t4ok, M1=out["M1_" + ft] <= 2, M2=out["M2"] > 0.01)
        if not ev: fin = "NOT EVALUABLE"
        elif all(gates.values()): fin = fits_[ft]["word"]
        else: fin = "NO WORD"
        out[ft]["gates"] = gates; out[ft]["final"] = fin
        P(f"GFC2 WORD [{ft}]: {fin}   gates " + ", ".join(f"{k_} {'PASS' if v_ else 'FAIL'}" for k_, v_ in gates.items())
          + ("" if fin == fits_[ft]["word"] else f"   (rule alone: {fits_[ft]['word']})"))
    json.dump(out, open(os.path.join(HERE, "gfc2_results.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    P("kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 and P9 stay ADOPTED; adopts nothing.")
    P("No line here says the data confirm, support or rule out a theory.")
    open(os.path.join(HERE, "gfc2_results.out"), "w").write("\n".join(lines) + "\n")
