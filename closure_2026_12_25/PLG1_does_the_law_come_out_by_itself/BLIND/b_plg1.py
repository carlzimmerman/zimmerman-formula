"""PLG1, second program, written blind to the first. Usage: b_plg1.py checks | A | B  (stages, in that order).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, pickle, glob
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np, pandas as pd
from scipy.special import i0, i1, k0, k1
from scipy.optimize import brentq, minimize_scalar
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); X = os.path.join(REPO, "_external_data")
G = 4.30091e-6; SI = 1e6 / 3.0856776e19; RHO = 136.; FOOT = dict(canonical=9.3603e-11, alt=1.1312e-10); CB = 5.41
mu = lambda x: np.log1p(x) - x / (1 + x)
T0 = ("checks", "A", "B")

# ---------- halos and light
def conc(M, dc=0.): return 10 ** (.905 - .101 * (np.log10(M) - 12 + np.log10(.7)) + dc)
def rad(M, dens=200 * RHO): return (M / (4 / 3 * np.pi * dens)) ** (1 / 3)
def halo_v2(lgM, b, dc=0.):
    M = 10. ** lgM; c = conc(M, dc); R = rad(M); return G * M * mu(c * b / R) / mu(c) / b
def squeeze(h, own): return h * (.45 + .38 * (CB * own / h + 1.16) ** .53)
def nfw_ds(M, c, R):
    """excess surface density, Msun/pc^2; M, c (n), R (m) -> (n, m). Wright and Brainerd 2000"""
    rs = rad(M) / c; x = R[None] / rs[:, None]; rhos = M / (4 * np.pi * rs ** 3 * mu(c)); u = np.abs(1 - x * x); s = np.sqrt(u)
    a = np.where(x < 1, 2 / s * np.arctanh(np.sqrt(np.abs(1 - x) / (1 + x))), 2 / s * np.arctan(np.sqrt(np.abs(x - 1) / (1 + x))))
    sig = 2 * (1 - a) / (x * x - 1); bar = 4 * (a + np.log(x / 2)) / x ** 2
    return (rhos * rs)[:, None] * (bar - sig) / 1e6

L = np.load(os.path.join(HERE, "..", "plg1_light.npz")); EF, LM, RM = L["EF"], L["lm"], L["RM"]
GRID = np.arange(9.5, 14.8, .01)
def model(dc=0.): m = nfw_ds(10 ** GRID, conc(10 ** GRID, dc), RM); return (m[:, ::2] + m[:, 1::2]) / 2            # (grid, ring)
AREA1 = ((1 / (np.pi * RM ** 2))[::2] + (1 / (np.pi * RM ** 2))[1::2]) / 2 / 1e6                                       # a point of one solar mass

def noise_k(rings=slice(2, 7)):
    """variance of a ring = k(survey) / weight, from the patches' scatter"""
    s0, s2 = L["S0"][:, :, rings], L["S2"][:, :, rings]; m = s0.sum(-1, keepdims=True) / s2.sum(-1, keepdims=True)
    d = np.where(s2 > 0, s0 / np.where(s2 > 0, s2, 1) - m, 0.); return (s2 * d * d).sum((1, 2, 3)) / ((s2 > 0).sum((1, 2, 3)) - s2.shape[1] * s2.shape[2])
KN = noise_k()
def stack(drop=None):
    """signal and variance [survey, class, ring]; drop = (survey, patch) left out"""
    k = np.ones((2, 1, 1, 20));
    if drop: k[drop[0], 0, 0, drop[1]] = 0
    s2 = (L["S2"] * k).sum(-1); return (L["S0"] * k).sum(-1) / s2 - (L["R0"] * k).sum(-1) / (L["R2"] * k).sum(-1), KN[:, None, None] / s2

def chi_curves(sig, var, own, mod, surveys=(0, 1), rings=range(2, 7)):
    """(class, grid)"""
    out = np.zeros((6, len(GRID))); r = list(rings)
    for s in surveys:
        d = sig[s][:, r] - own[:, None] * AREA1[r]; w = 1 / var[s][:, r]
        out += (w * d * d).sum(1)[:, None] - 2 * (w * d) @ mod[:, r].T + w @ (mod[:, r] ** 2).T
    return out
def fit_line(chi, lm=LM):
    """log M = a + b (lm - 10.4), all classes at once (departure D1)"""
    a0, b0, da, db = 11.8, 1.2, 1.6, 2.2
    for _ in range(7):
        A, B = np.meshgrid(np.linspace(a0 - da, a0 + da, 41), np.linspace(b0 - db, b0 + db, 41), indexing="ij"); t = 0.
        for i in range(6): t = t + np.interp(A + B * (lm[i] - 10.4), GRID, chi[i])
        j = np.unravel_index(np.argmin(t), t.shape); a0, b0 = A[j], B[j]; da /= 4; db /= 4
    return a0, b0
def fit_each(chi): return GRID[np.argmin(chi, 1)]

# ---------- the discs
D = pd.read_pickle(os.path.join(X, "lsp1", "spinners.pkl")); RAD_ = (D.kind == "radio").values; lmd = D.lmd.values; mb0 = D.mb.values
BR = np.where(RAD_, 1.10 * 10 ** (.506 * D.lmhi.fillna(9).values - 3.293) / 2, D.rk.fillna(5).values); VOBS = np.where(RAD_, D.lv.fillna(0).values, D.lvo.fillna(0).values)
def disc(M, h, b): y = b / 2 / h; return 2 * G * M / h * y * y * (i0(y) * k0(y) - i1(y) * k1(y))
def own_v2(dms=0., lms=None):
    s = 10 ** ((D.lms.values if lms is None else lms) + dms); h = D.h.fillna(3).values
    return np.where(RAD_, G * (1.12 * s + 1.28 * 1.33 * 10 ** D.lmhi.fillna(9).values) / BR, disc(s, h, BR) + disc(10 ** D.lmg.fillna(9).values, 2 * h, BR))
def mb_of(dms=0., lms=None): return np.log10(np.maximum(10 ** mb0 - 10 ** D.lms.values + 10 ** ((D.lms.values if lms is None else lms) + dms), 1e7))
def lens_own(mb):
    """own mass per class: middle mb of the discs within 0.1 of the class's star mass, radio and optical half each (log)"""
    return np.array([10 ** np.mean([np.median(mb[(np.abs(lmd - m) < .1) & k]) for k in (RAD_, ~RAD_)]) for m in LM])
KINDS = (RAD_, ~RAD_)
def law_g(go, a0): return (go + np.sqrt(go * go + 4 * go * a0)) / 2
def read_a0(lv, own, sel=None, kinds=KINDS):
    """log10 a0 (m/s^2): the medians of log speed less the law's, averaged over the kinds, are zero"""
    q = [np.flatnonzero(k if sel is None else k & sel) for k in kinds]; q = [i for i in q if len(i)]; dat = [(lv[i], own[i] / BR[i], BR[i]) for i in q]
    f = lambda la: np.mean([np.median(l - .5 * np.log10(law_g(g, 10 ** la / SI) * b)) for l, g, b in dat])
    lo, hi = -14., -7.
    if f(lo) <= 0: return lo
    return brentq(f, lo, hi, xtol=1e-5)
CL = np.digitize(lmd, EF) - 1
def climb(lv, own, mb, kinds=KINDS):
    a = [read_a0(lv, own, CL == i, kinds) for i in range(6)]; m = [np.mean([np.median(mb[(CL == i) & k]) for k in kinds]) for i in range(6)]
    return np.polyfit(m, a, 1)[0], np.array(a)
def huber(A, y, k=1.345):
    w = np.ones(len(y))
    for _ in range(60):
        p = np.linalg.lstsq(A * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None)[0]; r = y - A @ p; s = 1.4826 * np.median(np.abs(r - np.median(r))) + 1e-12; n = np.minimum(1, k * s / np.maximum(np.abs(r), 1e-15))
        if np.max(np.abs(n - w)) < 1e-6: break
        w = n
    return p
def gas_slope(lv, own, la, mb):
    k = RAD_ & (mb >= 9) & (mb < 11.5); y = (lv - .5 * np.log10(law_g(own / BR, 10 ** la / SI) * BR))[k]; j = np.floor((mb[k] - 9) / .25).astype(int); u = np.unique(j)
    A = np.column_stack([(j == q).astype(float) for q in u] + [mb[k] - (9 + .25 * j + .125), D.x.values[k]]); return huber(A, y)[-1]

# ---------- SPARC
def sparc():
    rows = []
    for ln in open(os.path.join(REPO, "real_research/data/SPARC_Lelli2016c.mrt")).read().split("\n")[98:]:
        t = ln.split()
        if len(t) < 18: continue
        try: inc, lum, q = float(t[5]), float(t[7]), int(t[17])
        except ValueError: continue
        ms = np.log10(.5 * lum * 1e9) - .284
        if q > 2 or inc < 30 or not 9.6 <= ms <= 11.2: continue
        r = np.loadtxt(os.path.join(REPO, "real_research/data/sparc_data", t[0] + "_rotmod.dat"), ndmin=2)
        go = (r[:, 3] * abs(r[:, 3]) + .5 * r[:, 4] * abs(r[:, 4]) + .7 * r[:, 5] * abs(r[:, 5])); k = (r[:, 1] > 0) & (r[:, 2] / np.maximum(r[:, 1], 1e-9) < .1) & (go > 0) & (r[:, 0] > 0)
        rows += [(len(rows), ms, a, b * b, c) for a, b, c in zip(r[k, 0], r[k, 1], go[k])]; NG.add(t[0])
    return np.array(rows)
NG = set(); SP = sparc(); sm, sr, sv, so = SP[:, 1], SP[:, 2], SP[:, 3], SP[:, 4]
def rms_law(lg, dms=0.):
    """best law by least squares in log pull -> (log a0, rms)"""
    f = lambda la: np.sqrt(np.mean((lg - np.log10(law_g(so / sr, 10 ** la / SI))) ** 2)); o = minimize_scalar(f, bounds=(-12.5, -8.5), method="bounded", options=dict(xatol=1e-5)); return o.x, o.fun
def l4(halo, dc, mode):
    lh = halo(sm); h = halo_v2(lh, sr, dc); b, s = np.log10((so + h) / sr), np.log10((so + squeeze(h, so)) / sr); f = dict(mid=(b + s) / 2, bare=b, squeezed=s)[mode]; g = np.log10(sv / sr)
    af, rf = rms_law(f); am, rm = rms_law(g); return dict(ratio1=rf / rm, ratio2=float(np.sqrt(np.mean((g - f) ** 2)) / rm), a0_fore=10 ** af, a0_meas=10 ** am, rms_fore=rf, rms_meas=rm, bias=float(np.mean(g - f)))

# ---------- part A
def halo_fn(chi, line=True, rev=False):
    if rev: chi = chi[::-1]
    a, b = fit_line(chi); ln = lambda m: a + b * (m - 10.4)
    if line: return ln, (a, b)
    e = fit_each(chi); return (lambda m: np.where((m >= EF[0]) & (m < EF[-1]), e[np.clip(np.digitize(m, EF) - 1, 0, 5)], ln(m))), (a, b)
def forecast(halo, own, dc, mode):
    h = halo_v2(halo(lmd), BR, dc); return [.5 * np.log10(own + q) for q in ([h] if mode == "bare" else [squeeze(h, own)] if mode == "squeezed" else [h, squeeze(h, own)])]
def one(sig, var, dms=0., dc=0., cfg={}, full=True):
    """a0 from light, climb, gas slope for one state of things -> per mode arrays"""
    lms = lmd if cfg.get("light") else None; own = own_v2(dms, lms); mb = mb_of(dms, lms); dc = dc + cfg.get("dc", 0.); kinds = cfg.get("kinds", KINDS)
    chi = chi_curves(sig, var, lens_own(mb), MOD(dc), cfg.get("surveys", (0, 1)), cfg.get("rings", range(2, 7))); halo, ab = halo_fn(chi, cfg.get("line", True), cfg.get("rev", False)); F = forecast(halo, own, dc, cfg.get("mode", "mid"))
    la = np.array([read_a0(f, own, None, kinds) for f in F]); r = dict(la=la, ab=ab, halo=halo, dc=dc, chi=chi)
    c = [climb(f, own, mb, kinds) for f in F]; r["cl"] = np.array([q[0] for q in c]); r["cla"] = np.mean([q[1] for q in c], 0); r["gs"] = np.array([gas_slope(f, own, la.mean(), mb) for f in F])
    if full: r["sa"] = read_a0(VOBS, own, None, kinds); r["scl"], r["scla"] = climb(VOBS, own, mb, kinds); r["own"], r["mb"] = own, mb
    return r
_M = {}
def MOD(dc):
    k = round(dc, 4)
    if k not in _M: _M[k] = model(k)
    return _M[k]
def partA(cfg={}, sigvar=None):
    sig, var = sigvar or stack(); R = one(sig, var, cfg=cfg); kinds = cfg.get("kinds", KINDS); sv_ = cfg.get("surveys", (0, 1)); half = lambda v: (v.max() - v.min()) / 2
    J = []
    for s in sv_:
        for p in range(20): j = one(*stack((s, p)), cfg=cfg, full=False); J.append((j["la"].mean(), j["cl"].mean(), j["gs"].mean(), *j["ab"]))
    J = np.array(J); n = len(J); ej = np.sqrt((n - 1) / n * ((J - J.mean(0)) ** 2).sum(0)); E = {k: {} for k in ("L1", "L2", "L3")}
    for i, k in enumerate(E): E[k]["patches"] = ej[i]
    up, dn = one(sig, var, dc=.05, cfg=cfg, full=False), one(sig, var, dc=-.05, cfg=cfg, full=False); mu_, md = one(sig, var, dms=.1, cfg=cfg), one(sig, var, dms=-.1, cfg=cfg)
    for k, q in (("L1", "la"), ("L2", "cl"), ("L3", "gs")): E[k]["concentration"] = abs(up[q].mean() - dn[q].mean()) / 2; E[k]["squeeze"] = half(R[q])
    E["L1"]["stars"] = abs((mu_["la"].mean() - mu_["sa"]) - (md["la"].mean() - md["sa"])) / 2; E["L2"]["stars"] = abs((mu_["cl"].mean() - mu_["scl"]) - (md["cl"].mean() - md["scl"])) / 2; E["L3"]["stars"] = abs(mu_["gs"].mean() - md["gs"].mean()) / 2
    if len(kinds) == 2:
        a, b = [read_a0(VOBS, R["own"], None, (k,)) for k in kinds]; E["L1"]["radio_DESI"] = abs(a - b) / 2; a2, b2 = [climb(VOBS, R["own"], R["mb"], (k,))[0] for k in kinds]; E["L2"]["radio_DESI"] = abs(a2 - b2) / 2; R["kinds_a0"] = [10 ** a, 10 ** b]
    E["L3"]["GSH1"] = .019; e = {k: float(np.sqrt(sum(v * v for v in q.values()))) for k, q in E.items()}
    d, dc_, dg = R["la"].mean() - R["sa"], R["cl"].mean() - R["scl"], R["gs"].mean() + .062; q4 = l4(R["halo"], R["dc"], cfg.get("mode", "mid"))
    g = lambda x, s: "pass" if abs(x) <= 2 * s else "fail" if abs(x) >= 3 * s else "neither"
    W = dict(L1=("neither" if g(d, e["L1"]) == "pass" and e["L1"] > .20 else g(d, e["L1"])), L2=g(dc_, e["L2"]), L3=g(dg, e["L3"]), L4="fail" if q4["ratio2"] > 1.5 else "pass" if q4["ratio1"] <= 1 and q4["ratio2"] <= 1.25 else "neither")
    oth = [W[k] for k in ("L2", "L3", "L4")]
    word = "THE LAW COMES OUT BY ITSELF" if W["L1"] == "pass" and oth.count("pass") == 3 else "DOES NOT COME OUT" if W["L1"] == "fail" or oth.count("fail") >= 2 else "IN PART" if W["L1"] == "pass" and oth.count("pass") >= 1 else "CANNOT TELL"
    lb = [float(10 ** v) for v in R["la"]]
    return dict(word=word, lines=W, d=float(d), e=e, errs={k: {a: float(b) for a, b in q.items()} for k, q in E.items()}, a0_light=float(10 ** R["la"].mean()), a0_light_bare_squeezed=lb, a0_spin=float(10 ** R["sa"]), a0_spin_radio_DESI=R.get("kinds_a0"), climb_light=float(R["cl"].mean()), climb_spin=float(R["scl"]), dclimb=float(dc_),
        a0_classes_light=[float(10 ** v) for v in R["cla"]], a0_classes_spin=[float(10 ** v) for v in R["scla"]], gas_slope=float(R["gs"].mean()), e_gas_own=float(np.sqrt(max(e["L3"] ** 2 - .019 ** 2, 0))), L4=q4, line=[float(v) for v in R["ab"]], e_line=[float(v) for v in ej[3:5]], class_masses=[float(v) for v in fit_each(R["chi"])], chi2_line=float(sum(np.interp(R["ab"][0] + R["ab"][1] * (LM[i] - 10.4), GRID, R["chi"][i]) for i in range(6))), chi2_each=float(R["chi"].min(1).sum())), J

ROWS = {"KiDS alone": dict(surveys=(0,)), "DECADE alone": dict(surveys=(1,)), "rings 65 to 300": dict(rings=range(3, 7)), "rings 45 to 205": dict(rings=range(2, 6)), "bare halos alone": dict(mode="bare"), "squeezed alone": dict(mode="squeezed"), "radio discs alone": dict(kinds=(RAD_,)), "DESI discs alone": dict(kinds=(~RAD_,)), "stars on DESI's lighter scale": dict(light=True), "no straight line": dict(line=False), "concentration 0.1 up": dict(dc=.1), "concentration 0.1 down": dict(dc=-.1)}

# ---------- part B
CT = np.geomspace(.3, 300, 3000)
def c_from_two(ratio, x1):
    """concentration from M(<r1)/M(<R) = mu(c x1)/mu(c), x1 = r1/R. Vectorised bisection; clipped to 1 .. 100"""
    lo, hi = np.zeros(len(ratio)), np.full(len(ratio), 2.)
    for _ in range(45): m = (lo + hi) / 2; c = 10 ** m; f = mu(c * x1) / mu(c) < ratio; lo, hi = np.where(f, m, lo), np.where(f, hi, m)
    return 10 ** ((lo + hi) / 2)
def rhoc(z, h, om): return 277.536627 * h * h * (om * (1 + z) ** 3 + 1 - om)
UMT = None
def um_table():
    global UMT
    if UMT is None:
        g = pickle.load(open(os.path.join(X, "wfi7", "um.pkl"), "rb"))[0]; UMT = {k: np.asarray(g[k]) for k in ("obs_sm", "obs_sfr", "upid", "m", "v")}
    return UMT
def um_scale(ms, vol, by_number=True):
    """the star mass of the UniverseMachine galaxy of the same number per volume"""
    if not by_number: return np.log10(ms)
    u = np.sort(np.log10(um_table()["obs_sm"].astype(float)))[::-1]; r = np.empty(len(ms)); r[np.argsort(-ms, kind="stable")] = np.arange(len(ms)) + .5; q = r / vol * (250 / .678) ** 3
    return np.interp(q, np.arange(len(u)) + .5, u, right=-9.)
def simset(name, var=""):
    """centrals: x (star mass on the go-between's scale), dark M and R of the edge, c, total M, own stars"""
    bn = var != "stars as they come"
    if name == "UniverseMachine":
        g = um_table(); h, om, z = .678, .307, .1865; ms = g["obs_sm"].astype(float); k = (g["upid"] == -1) & (g["obs_sfr"] / ms > 1e-11); M = g["m"][k].astype(float) / h; oz = om * (1 + z) ** 3 / (om * (1 + z) ** 3 + 1 - om) - 1; R = rad(M, (18 * np.pi ** 2 + 82 * oz - 39 * oz * oz) * rhoc(z, h, om))
        f = (g["v"][k] / np.sqrt(G * M / R)) ** 2; ct = np.geomspace(2.1626, 100, 3000); c = np.interp(f, .216217 * ct / mu(ct), ct); share = CB / (1 + CB); x = np.log10(ms[k]); ms = ms[k]
    elif name == "Simba":
        import h5py
        F = h5py.File(os.path.join(X, "simba_m100n1024_s50_caesar", "m100n1024_140.hdf5"), "r"); g, H = F["galaxy_data"], F["halo_data/dicts"]; z, h, om = .19202867, .68, .3; ms = g["dicts/masses.stellar"][:]; xx = um_scale(ms, 147.0588 ** 3, bn); ph = g["parent_halo_index"][:]; M = H["virial_quantities.m200c"][:][ph]; k = g["central"][:] & (M > 0)
        if var != "all centrals": k &= g["sfr"][:] / ms > 1e-11
        share = (H["masses.dm"][:] / H["masses.total"][:])[ph][k]; M = M[k]; R = rad(M, 200 * rhoc(z, h, om)); r1 = 30. / (1 + z if var == "30 kpc comoving" else 1.); c = c_from_two(g["dicts/masses.dm_30kpc"][:][k] / (share * M), r1 / R); x, ms = xx[k], ms[k]
    else:
        box = 75. if "100" in name else 205.; snap = 84 if "z 0.19" in var else 99; a = np.load(os.path.join(X, "tng1", f"{name}-1_{snap}.npy")); a = a[a["Subhalo_Flag"]]; h = .6774; sf = 1 / 1.1973 if snap == 84 else 1.; ms = a["Subhalo_MassInRadType_stars"].astype(float) * 1e10 / h; xx = um_scale(ms, (box / h) ** 3, bn); rh = a["Subhalo_HalfmassRadType_stars"].astype(float) / h * sf
        k = (a["Subhalo_id"] == a["Group_FirstSub"]) & (a["Group_M_Crit200"] > 0) & (a["Subhalo_MassInRadType_dm"] > 0); a, x, ms, rh = a[k], xx[k], ms[k], rh[k]; M = a["Group_M_Crit200"].astype(float) * 1e10 / h; R = a["Group_R_Crit200"].astype(float) / h * sf; share = CB / (1 + CB); c = c_from_two(a["Subhalo_MassInRadType_dm"] * 1e10 / h / (share * M), 2 * rh / R)
        if var == "larger half":
            o = np.argsort(x); med = pd.Series(np.log10(rh[o])).rolling(101, center=True, min_periods=20).median().values; k = np.zeros(len(x), bool); k[o] = np.log10(rh[o]) > med; x, ms, M, R, c = x[k], ms[k], M[k], R[k], c[k]
    o = np.argsort(x, kind="stable"); sh = np.broadcast_to(share, x.shape)
    return dict(x=x[o], ms=ms[o], M=M[o], R=R[o], c=c[o], share=sh[o])
def light_mass(S):
    """mass inside 200 x 136 of the same NFW curve, less the galaxy's own stars (D8)"""
    rs = S["R"] / S["c"]; A = S["M"] / mu(S["c"]); lo, hi = np.log(rs * .05), np.log(rs * 2000)
    for _ in range(50): m = (lo + hi) / 2; r = np.exp(m); f = A * mu(r / rs) / (4 / 3 * np.pi * r ** 3) > 200 * RHO; lo, hi = np.where(f, m, lo), np.where(f, hi, m)
    r = np.exp((lo + hi) / 2); return A * mu(r / rs) - S["ms"]
LOW = lmd >= 9.26
def nearest(S, x, n=100):
    N = len(S["x"]); i = np.clip(np.searchsorted(S["x"], x) - n // 2, 0, N - n)
    for _ in range(n):                                                      # slide the window until it holds the n nearest
        r = (i + n < N) & (S["x"][np.minimum(i + n, N - 1)] - x < x - S["x"][i]); l = (i > 0) & (x - S["x"][np.maximum(i - 1, 0)] < S["x"][i + n - 1] - x) & ~r
        if not (r.any() or l.any()): break
        i = i + r.astype(int) - l.astype(int)
    return i[:, None] + np.arange(n)[None]
def dark(S, ix, fac=None):
    f = 1. if fac is None else fac[:, None]; M, R, c = S["M"][ix] * f, S["R"][ix] * f ** (1 / 3), S["c"][ix]; b = BR[LOW][:, None]; return G * S["share"][ix] * M * mu(c * b / R) / mu(c) / b
def full(v): o = np.zeros(len(lmd)); o[LOW] = v; return o
def universe(name, var="", light=None, J=None, seed=1):
    S = simset(name, var); x = lmd[LOW] + (0. if var == "stars as they come" else .04); ix = nearest(S, x); own = own_v2(); O = own[LOW]; V = dark(S, ix); md = np.median(V, 1)
    ls = read_a0(VOBS, own, LOW); rd = lambda m, ow=own: read_a0(full(.5 * np.log10(ow[LOW] + m)), ow, LOW); la = rd(md); d = la - ls; w = ("RIGHT" if abs(d) <= .15 else "NEAR" if abs(d) <= .48 else "FAR") + (" HIGH" if d > 0 else " LOW")
    dr = V[np.arange(len(x)), np.random.default_rng(seed).integers(0, 100, len(x))]; ld = full(.5 * np.log10(O + dr)); al = read_a0(ld, own, LOW); res = (ld - .5 * np.log10(law_g(own / BR, 10 ** al / SI) * BR))[LOW]; sp = float(np.diff(np.percentile(res, [16, 84]))[0] / 2)
    o = dict(a0=float(10 ** la), a0_spin=float(10 ** ls), d=float(d), word=w, spread=sp, B1="YES" if abs(d) <= .48 and sp <= .08 else "NO", n_sim=len(S["x"]), lowest=float(S["x"][0]), c_med=float(np.median(S["c"])), clipped=float(np.mean((S["c"] < 1.01) | (S["c"] > 99))))
    if light is not None:
        LMs = light_mass(S); lmm = np.log10(np.median(LMs[ix], 1)); go = lambda ab, ow=own: rd(np.median(dark(S, ix, 10 ** (ab[0] + ab[1] * (lmd[LOW] - 10.4) - lmm)), 1), ow)
        l2 = go(light); d2 = l2 - ls; j = np.array([go(q[3:5]) for q in J]); n = len(j); e = dict(patches=float(np.sqrt((n - 1) / n * ((j - j.mean()) ** 2).sum()))); a, b = [read_a0(VOBS, own, LOW, (k,)) for k in KINDS]; e["radio_DESI"] = abs(a - b) / 2; t = []
        for s in (.1, -.1): ow = own_v2(s); t.append(go(one(*stack(), dms=s, full=False)["ab"], ow) - read_a0(VOBS, ow, LOW))
        e["stars"] = abs(t[0] - t[1]) / 2; E = float(np.sqrt(sum(v * v for v in e.values()))); o.update(a0_after=float(10 ** l2), d_after=float(d2), e_after=E, errs_after={k: float(v) for k, v in e.items()}, mended=bool(abs(d2) <= 2 * E and abs(d2) < abs(d)), dlogM_by_mass={f"{m:.1f}": float(np.median((light[0] + light[1] * (lmd[LOW] - 10.4) - lmm)[np.abs(lmd[LOW] - m) < .1])) for m in (9.6, 10.1, 10.6, 11.0)})
    return o

# ---------- checks
def bmo_f(c, tau=2.6):
    r = np.geomspace(1e-4, c, 3000); t = tau * c; q = r ** 2 / (r * (1 + r) ** 2) * (t * t / (t * t + r * r)) ** 2; m = np.r_[0, np.cumsum((q[1:] + q[:-1]) / 2 * np.diff(r))]; return np.sqrt((m / r).max() / (m[-1] / r[-1]))
def checks():
    res = {}
    own = own_v2(); lv = .5 * np.log10(law_g(own / BR, 1.2e-10 / SI) * BR); a = read_a0(lv, own); res["a"] = dict(off=float(a - np.log10(1.2e-10)), ok=bool(abs(a - np.log10(1.2e-10)) < .01))
    # the lens formula against a direct integral
    M, c, R = 1e12, 8., np.array([30., 100., 280.]); rs = rad(M) / c; rh = M / (4 * np.pi * rs ** 3 * mu(c)); u = np.geomspace(1e-7, 4000, 60001); sg = lambda q: 2 * q * np.trapz(rh / (np.sqrt(1 + u * u) * q / rs * (1 + np.sqrt(1 + u * u) * q / rs) ** 2), u); g = np.geomspace(1e-3, 300, 800); s = np.array([sg(q) for q in g]); num = [2 / r ** 2 * np.trapz(np.r_[s[g < r], sg(r)] * np.r_[g[g < r], r], np.r_[g[g < r], r]) - sg(r) for r in R]; an = nfw_ds(np.array([M]), np.array([c]), R)[0]; res["lens"] = dict(ratio=[float(v) for v in an / np.array(num) * 1e6], ok=bool(np.all(abs(an / np.array(num) * 1e6 - 1) < .01)))
    print("noise constants KiDS, DECADE", KN, "| own masses of the lenses, log", np.round(np.log10(lens_own(mb0)), 3), "| random-point patches empty:", int((L["R2"] == 0).sum()), "| light patches empty:", int((L["S2"][:, :, 2:7] == 0).sum()))
    var = stack()[1]; rng = np.random.default_rng(7); lo = lens_own(mb0)
    for nm, ab in (("b", (11.75, 1.3)), ("b2", (11.95, 1.7))):
        tr = lambda m: ab[0] + ab[1] * (m - 10.4); t = np.mean([read_a0(f, own) for f in forecast(tr, own, 0., "mid")]); md = MOD(0.); sig0 = np.array([[np.interp(tr(m), GRID, md[:, r]) for r in range(10)] for m in LM]) + lo[:, None] * AREA1; o = []; o2 = []
        for _ in range(100):
            y = sig0[None] + rng.normal(size=var.shape) * np.sqrt(var); h, p = halo_fn(chi_curves(y, var, lo, md)); o.append(np.mean([read_a0(f, own) for f in forecast(h, own, 0., "mid")]) - t); o2.append(p)
        o2 = np.array(o2); res[nm] = dict(line=ab, mean=float(np.mean(o)), scatter=float(np.std(o)), median=float(np.median(o)), line_mean=o2.mean(0).tolist(), ok=bool(abs(np.mean(o)) < .03))
    g = um_table(); x = np.log10(g["obs_sm"].astype(float)); k = (g["upid"] == -1) & (np.log10(np.maximum(g["obs_sfr"], 1e-6)) - x > -11); eb = np.arange(9., 11.61, .2); med = lambda q: np.array([np.median(q[k & (x >= a) & (x < a + .2)]) for a in eb[:-1]]); m = lmd + .04; ok = (m > 9.5) & (m < 11.3); lM, lV = np.interp(m, eb[:-1] + .1, np.log10(med(g["m"]) / .7)), np.interp(m, eb[:-1] + .1, np.log10(med(g["v"]))); RV = rad(10 ** lM, 332 * .307 * 136); ct = np.geomspace(2.3, 60, 300)
    q = 10 ** lV / np.sqrt(G * 10 ** lM / RV)
    for nm, tab in (("c", np.array([bmo_f(c) for c in ct])), ("c_plain", np.sqrt(.216217 * ct / mu(ct)))):
        c = np.interp(q, tab, ct); s = .5 * np.log10(own + G * 10 ** lM * mu(c * BR / RV) / mu(c) / BR) - VOBS; r, o = np.median(s[ok & RAD_]), np.median(s[ok & ~RAD_]); res[nm] = dict(radio=float(r), DESI=float(o), ok=bool(abs(r - .059) < .015 and abs(o - .032) < .015))
    am, rm = rms_law(np.log10(sv / sr)); res["d"] = dict(a0=float(10 ** am), rms=float(rm), galaxies=len(NG), points=len(sr), ok=bool(1e-10 < 10 ** am < 1.6e-10))
    r, _ = partA(dict(rev=True)); res["sabotage"] = dict(word=r["word"], lines=r["lines"], ok=r["word"] != "THE LAW COMES OUT BY ITSELF")
    return res

if __name__ == "__main__":
    st = sys.argv[1]; P = os.path.join(HERE, "b_plg1.json"); out = json.load(open(P)) if os.path.exists(P) else {}
    if st == "checks":
        out["checks"] = checks()
        for k, v in out["checks"].items(): print("check", k, json.dumps(v))
    if st == "A":
        r, J = partA(); out["A"] = r; out["J"] = J.tolist(); out["kappa"] = {f: [float(.5 * r["a0_light"] / a), r["e"]["L1"]] for f, a in FOOT.items()}; print("PART A", json.dumps(r, indent=1)); print("kappa (value, error in dex)", out["kappa"]); out["rows"] = {}
        for k, c in ROWS.items():
            q, _ = partA(c); out["rows"][k] = q; print(f"row {k:32s} {q['word']:28s} {q['lines']} d {q['d']:+.3f} +- {q['e']['L1']:.3f} climb {q['dclimb']:+.3f} +- {q['e']['L2']:.3f} gas {q['gas_slope']:+.4f} +- {q['e_gas_own']:.4f} L4 {q['L4']['ratio1']:.3f} {q['L4']['ratio2']:.3f} line {q['line'][0]:.3f} {q['line'][1]:.3f}", flush=True)
        ch = [k for k, q in out["rows"].items() if q["word"] != r["word"]]; out["word_A"] = r["word"] + (", FRAGILE" if ch else ""); print("WORD OF PART A:", out["word_A"], "| changed by", ch)
    if st == "B":
        J = np.array(out["J"]); li = out["A"]["line"]; out["B"] = {}
        for n in ("UniverseMachine", "Simba", "TNG100", "TNG300"): q = universe(n, light=li, J=J); out["B"][n] = q; print(n, json.dumps(q), flush=True)
        m = sum(q["mended"] for q in out["B"].values()); out["B2"] = "ONE CAUSE" if m >= 3 else "NOT ONE CAUSE"; print("B2", out["B2"], m, "of 4"); out["B_rows"] = {}
        for n, v in [(n, "stars as they come") for n in out["B"]] + [("Simba", "all centrals"), ("Simba", "30 kpc comoving"), ("TNG100", "larger half"), ("TNG300", "larger half"), ("TNG100", "z 0.19")]: q = universe(n, v); out["B_rows"][n + ", " + v] = q; print(f"shown: {n}, {v}: a0 {q['a0']:.3e} d {q['d']:+.3f} {q['word']} spread {q['spread']:.3f} B1 {q['B1']}", flush=True)
    if st == "after":                                                         # side looks after the reading, no vote
        o = {}; li = out["A"]["line"]; ln = lambda m: li[0] + li[1] * (m - 10.4); own = own_v2(); F = forecast(ln, own, 0., "mid"); hi = lmd >= 9.6
        o["share of discs below 9.6"] = float(np.mean(~hi)); o["share 9.26 to 9.50 among part B's"] = float(np.mean(lmd[LOW] < 9.5))
        o["discs 9.6 up: a0 light, spin"] = [float(10 ** np.mean([read_a0(f, own, hi) for f in F])), float(10 ** read_a0(VOBS, own, hi))]
        G2 = forecast(lambda m: ln(m) + np.log10(CB / (1 + CB)), own, 0., "mid"); o["a0 light if only the dark share of the light's halo counts at the ring"] = float(10 ** np.mean([read_a0(f, own) for f in G2]))
        s, v = stack(); rng = np.random.default_rng(3); md = MOD(0.); lo = lens_own(mb0); sg = np.array([[np.interp(ln(m), GRID, md[:, r]) for r in range(10)] for m in LM]) + lo[:, None] * AREA1
        q = [np.mean([read_a0(f, own) for f in forecast(halo_fn(chi_curves(sg[None] + rng.normal(size=v.shape) * np.sqrt(v), v, lo, md))[0], own, 0., "mid")]) for _ in range(200)]; o["scatter of log a0 light over 200 made skies round the fitted line (patches gave the L1 figure)"] = float(np.std(q))
        LOW = lmd >= 9.5; li2 = li; o["TNG300, discs from 9.50 up"] = universe("TNG300", light=li2, J=np.array(out["J"]))
        out["after"] = o; print("AFTER (no vote)", json.dumps(o, indent=1))
    json.dump(out, open(P, "w"), indent=1)
