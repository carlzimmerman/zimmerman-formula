#!/usr/bin/env python3
"""SPL1 grade (FROZEN_CRITERIA.md + AMENDMENTS.md): outer SHAPE of published optical-cluster lensing stacks (KA AMICO KiDS-1000,
KB AMICO KiDS-DR3, DY DES Y1 redMaPPer) against form B (record's chain via OCS1's predictor, read only), LCDM (NFW + 2h at the
papers' masses) and Newton on baryons. Anchored residual r = L(1.4-3 Mpc) - L(0.5-1.4 Mpc); local slope over 1.4-3 Mpc.
    python3 -I spl1_grade.py [--mutate]
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import os, sys, json, math, time, numpy as np
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import spl1_formb as S
import ocs1_formb as F
from spl1_lin import ds_lin, cosmo
from colossus.halo import concentration, profile_nfw, mass_defs
from colossus.lss import bias as cbias
from astropy.cosmology import FlatLambdaCDM
_trap = getattr(np, "trapezoid", None) or np.trapz
T0 = time.time(); MUT = "--mutate" in sys.argv; LOG = []; HC = 0.70
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
EXT = json.load(open(os.path.join(HERE, "spl1_extracted.json")))
# ------------------------------------------------------------------ stacks (frozen inputs; masses in M_sun at h 0.7)
ST = []
def add(ds, key, z, M, mdef, mis, **kw): ST.append(dict(ds=ds, key=key, z=z, M=M, mdef=mdef, mis=mis, **kw))
KAmis = ("ray", 0.25, 0.2 / HC)
for key, z, m in [("z[0.10,0.30)|lam[20,40)", 0.24, 0.70), ("z[0.10,0.30)|lam[40,65)", 0.25, 1.96), ("z[0.10,0.30)|lam[65,210]", 0.25, 4.63),
                  ("z[0.30,0.45)|lam[25,40)", 0.38, 0.83), ("z[0.30,0.45)|lam[40,65)", 0.38, 1.82), ("z[0.30,0.45)|lam[65,210]", 0.38, 4.23),
                  ("z[0.45,0.80]|lam[30,45)", 0.64, 0.98), ("z[0.45,0.80]|lam[45,60)", 0.63, 1.76), ("z[0.45,0.80]|lam[60,210]", 0.61, 3.22)]:
    add("KA", key, z, m * 1e14 / HC, "200m", KAmis, obs="gt", graded=m >= 1.0)
KBrows = [("z[0.10,0.30)|A[0,1)", 0.190, 0.145), ("z[0.10,0.30)|A[1,1.55)", 0.207, 0.325), ("z[0.10,0.30)|A[1.55,2.05)", 0.212, 1.091),
          ("z[0.10,0.30)|A[2.05,2.75)", 0.226, 1.584), ("z[0.10,0.30)|A[2.75,6.5)", 0.211, 3.450), ("z[0.30,0.45)|A[0,1.15)", 0.378, 0.376),
          ("z[0.30,0.45)|A[1.15,1.65)", 0.382, 0.686), ("z[0.30,0.45)|A[1.65,2.3)", 0.385, 1.485), ("z[0.30,0.45)|A[2.3,3)", 0.392, 2.079),
          ("z[0.30,0.45)|A[3,6.5)", 0.377, 4.114), ("z[0.45,0.60)|A[0,1.3)", 0.496, 0.469), ("z[0.45,0.60)|A[1.3,1.8)", 0.516, 0.711),
          ("z[0.45,0.60)|A[1.8,2.3)", 0.515, 1.358), ("z[0.45,0.60)|A[2.3,6.5)", 0.510, 2.120)]
for key, z, m in KBrows:
    add("KB", key, z, m * 1e14 / HC, "200c", KAmis, obs="ds", graded=(m >= 1.0 and key != "z[0.45,0.60)|A[1.8,2.3)"), excluded_A1=key == "z[0.45,0.60)|A[1.8,2.3)")
DYm = {"[20,30)": (14.191, 14.162, 14.083), "[30,45)": (14.477, 14.446, 14.456), "[45,60)": (14.608, 14.643, 14.648), "[60,inf)": (14.913, 14.899, 14.879)}
DYb = {"[20,30)": ((0.34, 0.44), (0.05, 0.89), (0.13, 0.38)), "[30,45)": ((0.37, 0.50), (0.14, 0.44), (0.13, 0.44)),
       "[45,60)": ((0.27, 0.80), (0.05, 1.72), (0.09, 0.85)), "[60,inf)": ((0.23, 1.37), (0.21, 0.51), (0.03, 35.94))}
DYlam = {"[20,30)": 24, "[30,45)": 36, "[45,60)": 51, "[60,inf)": 75}
for iz, (zr, z) in enumerate([("[0.2,0.35)", 0.275), ("[0.35,0.5)", 0.425), ("[0.5,0.65)", 0.575)]):
    for lr in DYm:
        lg = DYm[lr][iz]; rl = (DYlam[lr] / 100) ** 0.2 / HC
        add("DY", f"z{zr}|lam{lr}", z, 10 ** lg, "200m", ("gam", 0.25, 0.17 * rl), obs="ds", graded=10 ** lg >= 1e14 / HC, boost=DYb[lr][iz])
for s in ST: s["matched"] = s["graded"] and s["M"] >= 3e14
# ------------------------------------------------------------------ data
def data(s, boost=True):
    e = EXT[s["ds"]][s["key"]]; R = np.array(e["R"]); d = np.array(e["y"]); er = np.array(e["err"])
    R = R / HC   # all three are physical; KA, KB in h^-1 Mpc; DY plotted in Mpc (h 0.7) -> undo below
    if s["ds"] == "DY": R = R * HC
    if s["ds"] == "KB": d, er = d * HC, er * HC   # h M_sun / pc^2 -> M_sun / pc^2
    if s["ds"] == "DY" and boost:
        B0, Rs = s["boost"]; x = R / Rs
        Fx = np.where(x > 1, np.arctan(np.sqrt(np.abs(x * x - 1))) / np.sqrt(np.abs(x * x - 1) + 1e-30), np.arctanh(np.sqrt(np.abs(1 - x * x))) / np.sqrt(np.abs(1 - x * x) + 1e-30))
        Bf = 1 + B0 * (1 - Fx) / (x * x - 1); d, er = d * Bf, er * Bf
    if MUT: R = R * (1 + s["z"])
    return R, d, er
# ------------------------------------------------------------------ geometry and lensing helpers
CAT = FlatLambdaCDM(H0=70, Om0=0.3); CPC = 2.99792458e8; GSI = 6.67430e-11; MSUN = 1.98847e30; PC = 3.0856775814913673e16
def sc_inv(zl):
    zs = np.linspace(zl + 0.1, 4.0, 400); n = zs ** 2 * np.exp(-(zs / 0.50) ** 1.5)
    Dl = CAT.angular_diameter_distance(zl).to("m").value; Ds = CAT.angular_diameter_distance(zs).to("m").value
    Dls = CAT.angular_diameter_distance_z1z2(zl, zs).to("m").value
    sci = 4 * np.pi * GSI / CPC ** 2 * Dl * Dls / Ds * MSUN / PC ** 2   # pc^2 / M_sun
    return float(_trap(n * sci, zs) / _trap(n, zs))
def rho_c_cat(z): return 2.775e11 * HC ** 2 * (0.3 * (1 + z) ** 3 + 0.7)
def r500_cat(M, z): return (3 * M / (4 * math.pi * 500 * rho_c_cat(z))) ** (1 / 3)
def conv(M, mdef, z, to):
    h = cosmo.h; Mh = M * h; c = concentration.concentration(Mh, mdef, z, model="diemer19")
    if mdef == to: return M, c
    M2, _, c2 = mass_defs.changeMassDefinition(Mh, c, z, mdef, to); return M2 / h, c2
RG = np.logspace(np.log10(2e-3), np.log10(12.0), 160)
def ds_from_sig(R, Sig):
    """Delta Sigma from Sigma on a log grid (cumulative trapezoid in R dR, inner cap Sigma(R0) R0^2 / 2)."""
    cum = np.r_[0.5 * Sig[0] * R[0] ** 2, 0.5 * Sig[0] * R[0] ** 2 + np.cumsum(0.5 * (Sig[1:] * R[1:] + Sig[:-1] * R[:-1]) * np.diff(R))]
    return 2 * cum / R ** 2 - Sig
_TH = np.linspace(0, np.pi, 65)
def miscentre(R, Sig, mis, scale=1.0):
    """returns (Sigma_mis, DeltaSigma_mis) for the offset population (all offset): ray = Rayleigh(sigma), gam = Gamma(k=2, theta)."""
    kind, f, s0 = mis; s0 = s0 * scale
    u = np.linspace(0.005, 8.0, 160) * s0
    pu = u / s0 ** 2 * np.exp(-u ** 2 / (2 * s0 ** 2)) if kind == "ray" else u / s0 ** 2 * np.exp(-u / s0)
    pu = pu / _trap(pu, u)
    lS = np.log(np.maximum(Sig, 1e-30)); lR = np.log(R)
    rr = np.sqrt(R[:, None, None] ** 2 + u[None, :, None] ** 2 + 2 * R[:, None, None] * u[None, :, None] * np.cos(_TH)[None, None, :])
    So = np.exp(np.interp(np.log(np.maximum(rr, R[0])), lR, lS)).mean(axis=2)   # (R, u)  (theta grid uniform; mean = (1/pi) integral)
    Sm = _trap(So * pu[None, :], u, axis=1)
    return Sm, ds_from_sig(R, Sm)
def mix(R, Sig, ds, mis, mode):
    if mode == "off" or mis is None: return Sig, ds
    f = mis[1] if mode == "base" else 0.35; sc = 1.0 if mode == "base" else 1.5
    Sm, Dm = miscentre(R, Sig, mis, sc)
    Dc = ds_from_sig(R, Sig)   # same integrator for both, then the centred analytic / record value replaces the centred part
    return (1 - f) * Sig + f * Sm, (1 - f) * ds + f * (ds + (Dm - Dc))
# ------------------------------------------------------------------ models on the grid RG (physical Mpc, M_sun / pc^2)
LINES = {"H": (-0.1213, 0.2192), "Hm": (-0.1613, 0.2192), "Hp": (-0.0813, 0.2192), "W": (-0.3209, 0.2629)}
def gas(M500wl, z, gv):
    if gv in ("H", "Hm", "Hp"): Mh = 0.8 * M500wl; a, b = LINES[gv]; return 10 ** (a + b * (math.log10(Mh) - 14.5)) * Mh / 6.2715, Mh
    if gv == "HWL": a, b = LINES["H"]; return 10 ** (a + b * (math.log10(M500wl) - 14.5)) * M500wl / 6.2715, M500wl
    if gv == "WWL": a, b = LINES["W"]; return 10 ** (a + b * (math.log10(M500wl) - 14.5)) * M500wl / 6.2715, M500wl
    if gv in ("F10", "F145"): Mh = 0.8 * M500wl; return (0.100 if gv == "F10" else 0.145) * Mh, Mh
    raise KeyError(gv)
_CACHE = {}
def formb_grid(M, mdef, z, fs, gv, which):
    k = ("B", M, mdef, z, fs, gv)
    if k not in _CACHE:
        M500, _ = conv(M, mdef, z, "500c"); mg, Mh = gas(M500, z, gv); q = F.qd(z, 0.672)
        Rf, o = S.profiles(mg * q ** 2.5, r500_cat(Mh, z) * q, z, fs)
        _CACHE[k] = {w: (np.exp(np.interp(np.log(RG), np.log(Rf), np.log(np.maximum(o[w][0], 1e-30)))),
                         np.exp(np.interp(np.log(RG), np.log(Rf), np.log(np.maximum(o[w][1], 1e-30))))) for w in ("B", "N")}
    return _CACHE[k][which]
def two_halo(M, mdef, z):
    k = ("2h", M, mdef, z)
    if k not in _CACHE:
        M200m, _ = conv(M, mdef, z, "200m"); b = cbias.haloBias(M200m * cosmo.h, z, "200m", model="tinker10")
        _CACHE[k] = (b, b * ds_lin(RG, z))
    return _CACHE[k]
def lcdm_grid(M, mdef, z):
    k = ("L", M, mdef, z)
    if k not in _CACHE:
        h = cosmo.h; c = concentration.concentration(M * h, mdef, z, model="diemer19")
        pr = profile_nfw.NFWProfile(M=M * h, c=c, z=z, mdef=mdef); Rk = RG * 1e3 * h
        _CACHE[k] = (pr.surfaceDensity(Rk) * h * 1e-6, pr.deltaSigma(Rk) * h * 1e-6)
    return _CACHE[k]
def model(s, kind, fs=0.034, gv="H", mism="base", scat=False, add2h=False, kap=True):
    """model prediction at the grid RG in the stack's observable units (Delta Sigma, or g_t up to the common factor for KA)."""
    if scat:
        xg, wg = np.polynomial.hermite_e.hermegauss(5); wg = wg / wg.sum(); out = 0
        for x, w in zip(xg, wg):
            s2 = dict(s); s2["M"] = s["M"] * math.exp(-0.08 + 0.4 * x); out = out + w * model(s2, kind, fs, gv, mism, False, add2h, kap)
        return out
    ck = ("mix", kind, s["M"], s["mdef"], s["z"], fs if kind != "L" else 0, gv if kind != "L" else "", mism, s["mis"])
    if ck not in _CACHE:
        if kind in ("B", "N"): Sig, ds = formb_grid(s["M"], s["mdef"], s["z"], fs, gv, kind)
        else: Sig, ds = lcdm_grid(s["M"], s["mdef"], s["z"])
        _CACHE[ck] = mix(RG, Sig, ds, s["mis"], mism)
    Sig, ds = _CACHE[ck]
    if kind == "L" or add2h:
        ds = ds + two_halo(s["M"], s["mdef"], s["z"])[1]
    if s["obs"] == "gt":
        si = SCI.setdefault(s["z"], sc_inv(s["z"]))
        return si * ds / (1 - si * Sig) if kap else si * ds
    return ds
SCI = {}
def at(R, y): return np.exp(np.interp(np.log(R), np.log(RG), np.log(np.maximum(y, 1e-30))))
# ------------------------------------------------------------------ statistics
BA, BO = (0.5, 1.4), (1.4, 3.0)
def stats(R, d, er, p, infl):
    o = dict()
    lr = np.log10(d / p); sg = er / (d * math.log(10)) * infl
    for nm, (lo, hi) in (("A", BA), ("O", BO)):
        m = (R >= lo) & (R < hi)
        if not m.any(): return None
        w = 1 / sg[m] ** 2; o[nm] = (float((w * lr[m]).sum() / w.sum()), float(1 / math.sqrt(w.sum())), int(m.sum()))
    r = o["O"][0] - o["A"][0]; sr = math.hypot(o["O"][1], o["A"][1])
    m = (R >= BO[0]) & (R < BO[1]); sl = sd = sp = None
    if m.sum() >= 2:
        x = np.log(R[m]); w = 1 / (sg[m] * math.log(10)) ** 2
        def fit(y):
            W = w.sum(); xb = (w * x).sum() / W; yb = (w * y).sum() / W; Sxx = (w * (x - xb) ** 2).sum()
            return float((w * (x - xb) * (y - yb)).sum() / Sxx), float(1 / math.sqrt(Sxx))
        sd, sl = fit(np.log(d[m])); sp, _ = fit(np.log(p[m]))
    return dict(r=r, sr=sr, Z=r / sr, LA=o["A"][0], LO=o["O"][0], nA=o["A"][2], nO=o["O"][2], s_data=sd, s_err=sl, s_model=sp)
INFL = {"KA": 1.3, "KB": 1.0, "DY": 1.3}
def combine(lst):
    lst = [x for x in lst if x is not None]
    if not lst: return None
    w = np.array([1 / x["sr"] ** 2 for x in lst]); r = float((w * np.array([x["r"] for x in lst])).sum() / w.sum()); sr = float(1 / math.sqrt(w.sum()))
    sl = [x for x in lst if x["s_data"] is not None]; ws = np.array([1 / x["s_err"] ** 2 for x in sl])
    sd = float((ws * np.array([x["s_data"] for x in sl])).sum() / ws.sum()) if sl else None
    sp = float((ws * np.array([x["s_model"] for x in sl])).sum() / ws.sum()) if sl else None
    se = float(1 / math.sqrt(ws.sum())) if sl else None
    LA = float((w * np.array([x["LA"] for x in lst])).sum() / w.sum())
    return dict(r=r, sr=sr, Z=r / sr, n=len(lst), s_data=sd, s_err=se, s_model=sp, LA=LA)
def run(ds, sel, kind, infl=None, boost=True, **kw):
    out = {}
    for s in ST:
        if s["ds"] != ds or not sel(s): continue
        R, d, er = data(s, boost); p = at(R, model(s, kind, **kw)); out[s["key"]] = stats(R, d, er, p, infl or INFL[ds])
    return out, combine(list(out.values()))
def word(cells):
    ws = []
    for c in cells:
        if c is None: return "NOT EVALUABLE"
        if abs(c["Z"]) <= 2: ws.append("PASSES")
        elif c["Z"] > 2 and c["r"] >= 0.08: ws.append("STILL FAILS")
        elif c["Z"] < -2 and c["r"] <= -0.08: ws.append("FAILS STEEP")
        else: ws.append("NO VERDICT (|Z| > 2, |r| < 0.08)")
    return ws[0] if all(w == ws[0] for w in ws) else "NO VERDICT (cells disagree)"
# ------------------------------------------------------------------ checks first
RES = dict(mutate=MUT, datasets={})
s0 = [s for s in ST if s["ds"] == "DY" and s["graded"]][0]
M500, _ = conv(s0["M"], s0["mdef"], s0["z"], "500c"); mg, Mh = gas(M500, s0["z"], "H"); q = F.qd(s0["z"], 0.672)
Rf, o = S.profiles(mg * q ** 2.5, r500_cat(Mh, s0["z"]) * q, s0["z"], 0.034); R2, ds2, _ = F.formb_profile(mg * q ** 2.5, r500_cat(Mh, s0["z"]) * q, s0["z"], 0.034)
ok = np.isfinite(ds2) & np.isfinite(o["B"][1]) & (ds2 > 0); kfb = float(np.max(np.abs(o["B"][1][ok] / ds2[ok] - 1)))
Sg, dsg = formb_grid(s0["M"], s0["mdef"], s0["z"], 0.034, "H", "B"); m = (RG > 0.3) & (RG < 5)
kmis = float(np.max(np.abs(ds_from_sig(RG, Sg)[m] / dsg[m] - 1)))
Ls, Ld = lcdm_grid(s0["M"], s0["mdef"], s0["z"]); kmisL = float(np.max(np.abs(ds_from_sig(RG, Ls)[m] / Ld[m] - 1)))
RES["checks"] = dict(K_FB=kfb, K_MIS_formB=kmis, K_MIS_NFW=kmisL)
P(f"SPL1 {'MUTATE (radii read as comoving: R x (1+z))' if MUT else 'grade'}; kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed")
P(f"K-FB: spl1_formb vs OCS1 formb_profile max |rel| {kfb:.1e} ({'PASS' if kfb < 1e-9 else 'FAIL'})")
P(f"K-MIS (reported): own Sigma->DeltaSigma integrator vs record / NFW at 0.3-5 Mpc: form B {kmis:.3%}, NFW {kmisL:.3%}")
GSEL = lambda s: s["graded"]; MSEL = lambda s: s["matched"]; ALL = lambda s: True
for ds in ("KA", "KB", "DY"):
    D = {}; P(f"\n===== {ds}")
    for fs in (0.034, 0.0615):
        D[f"B|{fs}"] = run(ds, GSEL, "B", fs=fs)
    D["L"] = run(ds, GSEL, "L"); D["N"] = run(ds, GSEL, "N")
    D["B_matched"] = [run(ds, MSEL, "B", fs=fs)[1] for fs in (0.034, 0.0615)]; D["L_matched"] = run(ds, MSEL, "L")[1]
    D["B_all"] = run(ds, ALL, "B")[0]; D["L_all"] = run(ds, ALL, "L")[0]
    w0 = word([D[f"B|{fs}"][1] for fs in (0.034, 0.0615)])
    # brackets
    BR = {}
    for nm, kw in [("gas HWL", dict(gv="HWL")), ("gas WWL", dict(gv="WWL")), ("gas H-0.04", dict(gv="Hm")), ("gas H+0.04", dict(gv="Hp")),
                   ("f_gas 0.100", dict(gv="F10")), ("f_gas 0.145", dict(gv="F145")), ("mass scatter 0.4", dict(scat=True)),
                   ("miscentring off", dict(mism="off")), ("miscentring doubled", dict(mism="dbl")), ("form B + 2h", dict(add2h=True)),
                   ("infl 1.0", dict(infl=1.0)), ("infl 1.5", dict(infl=1.5))] + ([("kappa off", dict(kap=False))] if ds == "KA" else []) + ([("no boost corr", dict(boost=False))] if ds == "DY" else []):
        cs = [run(ds, GSEL, "B", fs=fs, **kw)[1] for fs in (0.034, 0.0615)]; BR[nm] = dict(word=word(cs), r=[c["r"] for c in cs], Z=[c["Z"] for c in cs])
    frag = [k for k, v in BR.items() if v["word"] != w0]
    # twins: NULL, INJ (on form B f* 0.034)
    nul = []; inj = []; injx = []
    for s in ST:
        if s["ds"] != ds or not s["graded"]: continue
        R, d, er = data(s); p = at(R, model(s, "B")); fr = er / d
        nul.append(stats(R, p, fr * p, p, INFL[ds]))
        w = np.clip((np.log10(R) - math.log10(1.4)) / (math.log10(2.06) - math.log10(1.4)), 0, 1); di = p * 10 ** (0.16 * w)
        st = stats(R, di, fr * di, p, INFL[ds]); inj.append(st)
        sg = fr / math.log(10) * INFL[ds]; mO = (R >= BO[0]) & (R < BO[1]); injx.append(float((0.16 * w[mO] / sg[mO] ** 2).sum() / (1 / sg[mO] ** 2).sum()))
    cn = combine(nul); ci = combine(inj)
    kinj = max(abs(a["r"] - b) for a, b in zip(inj, injx))
    D["twins"] = dict(NULL_r=cn["r"], INJ=ci, INJ_maxdev=kinj)
    # K1b: the paper's own best-fit curve (KB, DY) through the same statistic, data as plotted (raw)
    k1b = None
    if ds in ("KB", "DY"):
        rc = []; rl = []
        for s in ST:
            if s["ds"] != ds or not s["graded"]: continue
            e = EXT[ds][s["key"]]
            if not e.get("curve_R"): continue
            cR = np.array(e["curve_R"]); cy = np.array(e["curve_y"]); R, d, er = data(s, boost=False)
            cRp = cR / HC if ds == "KB" else cR; cyp = cy * HC if ds == "KB" else cy
            if MUT: cRp = cRp * (1 + s["z"])
            pc = np.exp(np.interp(np.log(R), np.log(cRp), np.log(cyp))); rc.append(stats(R, d, er, pc, INFL[ds]))
        k1b = combine(rc)
    D["K1b_paper_curve"] = k1b
    L = D["L"][1]; k1 = abs(L["Z"]) <= 2 and (ds == "KA" or abs(L["LA"]) <= 0.15)
    if not k1: w0 = "NO VERDICT (K1 fails)"
    if ci["Z"] < 2: w0 = "NO VERDICT (no power)"
    D["K1"] = k1; D["word"] = w0 + (" [FRAGILE]" if frag and not w0.startswith("NO VERDICT") else ""); D["fragile_by"] = frag; D["brackets"] = BR
    RES["datasets"][ds] = D
    # ---------- print
    P(f"per-stack (graded marked *), form B f* 0.034 / LCDM / Newton-on-baryons: r = L(1.4-3) - L(0.5-1.4) dex +- sigma; local slope data vs model")
    for s in ST:
        if s["ds"] != ds: continue
        b = D["B_all"].get(s["key"]); l = D["L_all"].get(s["key"]); n = D["N"][0].get(s["key"])
        if b is None: P(f"  {s['key']}: band empty"); continue
        P(f"  {'*' if s['graded'] else ' '}{'m' if s['matched'] else ' '} {s['key']:28s} z {s['z']:.3f} M {s['M']:.2e} ({s['mdef']}): B r {b['r']:+.3f} +- {b['sr']:.3f} (Z {b['Z']:+.2f}) | "
          f"LCDM r {l['r']:+.3f} (Z {l['Z']:+.2f}, L_A {l['LA']:+.3f}) | N r {(n['r'] if n else float('nan')):+.3f} | slope data "
          + (f"{b['s_data']:+.2f} +- {b['s_err']:.2f}, B {b['s_model']:+.2f}, LCDM {l['s_model']:+.2f}" if b["s_data"] is not None else "n/a")
          + (" [A1 excluded]" if s.get("excluded_A1") else ""))
    for fs in (0.034, 0.0615):
        c = D[f"B|{fs}"][1]; P(f"COMBINED form B f* {fs} ({c['n']} stacks): r {c['r']:+.3f} +- {c['sr']:.3f}, Z {c['Z']:+.2f}; slope data {c['s_data']:+.2f} +- {c['s_err']:.2f} vs B {c['s_model']:+.2f}")
    for nm in ("L", "N"):
        c = D[nm][1]; P(f"COMBINED {'LCDM' if nm == 'L' else 'Newton on baryons'}: r {c['r']:+.3f} +- {c['sr']:.3f}, Z {c['Z']:+.2f}; L_A {c['LA']:+.3f}; slope model {c['s_model']:+.2f}")
    for fs, c in zip((0.034, 0.0615), D["B_matched"]):
        if c: P(f"MATCHED (M >= 3e14) form B f* {fs} ({c['n']}): r {c['r']:+.3f} +- {c['sr']:.3f}, Z {c['Z']:+.2f}; word-line {word([c])}")
    if D["L_matched"]: P(f"MATCHED LCDM: r {D['L_matched']['r']:+.3f} +- {D['L_matched']['sr']:.3f}, Z {D['L_matched']['Z']:+.2f}")
    for k, v in BR.items(): P(f"  bracket {k:22s}: r {v['r'][0]:+.3f} / {v['r'][1]:+.3f}, Z {v['Z'][0]:+.2f} / {v['Z'][1]:+.2f} -> {v['word']}")
    P(f"twins: NULL r {cn['r']:+.1e}; INJ (row-20 shape, 0.16 dex ramp) r {ci['r']:+.3f} +- {ci['sr']:.3f}, power Z {ci['Z']:+.2f}, max dev from analytic {kinj:.1e}")
    if k1b: P(f"K1b paper curve (data as plotted): r {k1b['r']:+.3f} +- {k1b['sr']:.3f} (Z {k1b['Z']:+.2f}) vs my LCDM r {L['r']:+.3f}: |d| {abs(k1b['r'] - L['r']):.3f}")
    P(f"K1 (LCDM at paper mass: |Z_r| <= 2{' and |L_A| <= 0.15' if ds != 'KA' else ''}): {'PASS' if k1 else 'FAIL'}")
    P(f"WORD {ds}: {D['word']}" + (f"  (flips under: {frag})" if frag else ""))
for ds in ("KA", "KB"):
    D = RES["datasets"][ds]; L = D["L"][1]
    seen = D["word"].startswith("STILL FAILS"); also = L["r"] > 0.05 and L["Z"] > 2
    D["kids_line"] = ("KiDS FLATTENING SEEN" + (" and not form B's alone" if also else "")) if seen else "NOT SEEN"
    P(f"KiDS line {ds}: {D['kids_line']} (LCDM r {L['r']:+.3f}, Z {L['Z']:+.2f})")
RES["runtime_s"] = time.time() - T0; P(f"\nruntime {RES['runtime_s']:.0f} s")
json.dump(RES, open(os.path.join(HERE, "spl1_results_MUTATE.json" if MUT else "spl1_results.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "spl1_MUTATE.out" if MUT else "spl1.out"), "w").write("\n".join(LOG) + "\n")
