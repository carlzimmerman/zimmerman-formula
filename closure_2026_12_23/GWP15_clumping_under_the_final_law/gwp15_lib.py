"""GWP15 library (FROZEN_CRITERIA.md sections 2 to 4): FRZ1's reference halo with its cold part changed as the final law of meetings changes it. CCF1's library and everything under it read only.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math; HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(HERE + "/../.."); sys.dont_write_bytecode = True; sys.path.insert(0, ROOT + "/closure_2026_12_21/CCF1_cooling_ceiling_forest")
import numpy as np, ccf1_lib as C
X, XL, FT = C.X, C.XL, C.FOOTS; BIG = os.environ.get("GWP15_BIG", ROOT + "/_external_data/gwp15"); END = "GWP15; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
XR = np.geomspace(.03, 5., 28); XG = np.geomspace(.03, 5., 60); ZR = (2.2, 3.0, 4.4); MS = (1e10, 1e11, 3e11, 1e12, 3e12, 1e13, 3e13, 1e14); A0 = {"canonical": 2888.307771, "alt": 3490.54384}; GN = 4.30091e-6; D00 = .08 / 1.08; EPS = .003
_J = {}
def runs():
    if not _J: _J.update(json.load(open(BIG + "/young.json")))
    return _J
def T_of(name, foot, M, z):
    """cold mass inside r, born calm over born free, at XG (r/r200c); K is a pull over a0 of that footing, the free run is the canonical one"""
    J = runs(); k = lambda s, f, b: "%s %s %.0e %g %d" % (s, f, M, z, b); a = J.get(k(name, foot, 1)); fr = "main" if name == "calm" else name
    if a is None: a, fr = J[k("main", foot, 1)], "main"
    b = J[k(fr, "canonical", 0)]; t = np.interp(np.log(XG), np.log(XR), np.array(a["K"]) * A0[foot] / (np.array(b["K"]) * A0["canonical"])); t[XG > 3] = 1; return t
_T = {}
def table(name, foot):
    if (name, foot) not in _T:
        skip = {3e11} if name in ("fast", "slow") else set(); mm = [M for M in MS if M not in skip]; _T[name, foot] = np.log10(mm), np.array([[T_of(name, foot, M, z) for M in mm] for z in ZR])
    return _T[name, foot]
def ratio(name, foot, M, z, x):
    lm, T = table(name, foot); w = float(np.interp(z, ZR, (0, 1, 2))); i = min(int(w), 1); u = float(np.interp(math.log10(M), lm, range(len(lm)))); j = min(int(u), len(lm) - 2); f, g = w - i, u - j
    t = (1 - f) * ((1 - g) * T[i, j] + g * T[i, j + 1]) + f * ((1 - g) * T[i + 1, j] + g * T[i + 1, j + 1]); return np.where(x > 3, 1., np.interp(np.log(np.maximum(x, 1e-9)), np.log(XG), t))
def cap(foot, z, r, cold, bar):
    """row 5: r physical kpc, masses in Msun: the smaller of the ordinary cold mass and what the push lets rest"""
    a0 = A0[foot]; Om = X.rec()["L"]["Om"]; D0 = D00 * math.sqrt(Om * (1 + z) ** 3 + 1 - Om); gb = GN * bar / (r * r * a0); lo, hi = np.zeros_like(r), np.full_like(r, 1e4)
    for _ in range(60): D = .5 * (lo + hi); E = gb + D; up = D > np.maximum(D0, E / (1 + E)) + EPS * E; hi = np.where(up, D, hi); lo = np.where(up, lo, D)
    return np.minimum(cold, .5 * (lo + hi) * a0 * r * r / GN)
CASES = ("NEW", "FAST", "SLOW", "CALM", "WIDE", "NOLOW", "CAP", "ONE", "PT"); SET = dict(NEW="main", FAST="fast", SLOW="slow", CALM="calm", WIDE="wide", NOLOW="main"); INFO = {}
def halo(nm, foot, z):
    Z = X.rec(); layout, Bar, CUR = Z["layout"], Z["Bar"], Z["CUR"]; h = Z["h"]
    def fn(hb):
        CUR[0] = 0.; r, MR, inf = layout(hb, foot, mode="Rb"); M = hb["M200c"] / h
        if nm == "R" or (nm == "NOLOW" and M < 1e12): return r, MR, inf
        bar = Bar(hb, foot, r); cold = MR - bar; x = r / hb["r200c"]
        if nm == "ONE": c = cold * 1.
        elif nm == "PT": c = np.where(x < 1, np.interp(1., x, cold), cold)
        elif nm == "CAP": c = cap(foot, z, r / h / (1 + z) * 1e3, cold / h, bar / h) * h if M <= 2e13 else cold
        else: c = cold * ratio(SET[nm], foot, M, z, x)
        c = np.maximum.accumulate(np.minimum(c, cold[-1])); c[-1] = cold[-1]; k = INFO.setdefault((nm, foot, z), [0., 0.]); k[0] = max(k[0], abs((bar + c)[-1] / MR[-1] - 1)); k[1] = min(k[1], float(np.diff(c).min())); return r, bar + c, inf
    return fn
def tables(z, names, foots=FT):
    """FWN1R's tables() as CCF1 has it, with this lane's cases"""
    XL.install(); Z = X.rec(); F, L, CUR = Z["F"], Z["L"], Z["CUR"]; Z["set_z"](z); D = F["S"]["D"]; KKs, PLs = L["KK"], L["PL"]; KT = X.KT; L["KK"] = KT.copy(); L["PL"] = L["P_lin"](np.maximum(KT, 1e-5)) * D * D; out = {}
    try:
        for ft in foots:
            t = dict(n=len(L["HB"]), lM=np.log10(L["MM"]), M=L["MM"].copy(), W=L["W_M"].copy(), RHO=L["RHO_M"], PL=L["PL"].copy(), U={}, I={}, P={}, p1={})
            for nm in names: CUR[0] = 0.; U, inf = L["U_set"](halo(nm, ft, z)); CUR[0] = 0.; t["U"][nm] = U; t["P"][nm], t["p1"][nm], t["I"][nm] = L["spectra_ta"](U)
            t["Mta"] = t["U"]["R"][:, 0].copy(); out[ft] = t
    finally: L["KK"] = KKs; L["PL"] = PLs
    return out
