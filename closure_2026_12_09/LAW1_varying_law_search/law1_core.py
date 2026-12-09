"""LAW1 core: rows, typed keys, the varying-law factor S_X and the G10c five words.
Spec: FROZEN_CRITERIA.md (committed alone, 071a53077b); DEPARTURES.md for anything after.
Graders re-used read-only: MASTER_SCREEN's G10cHarness + ms_common.G10C (the record's five words), HLD1's hld1_core
(hold-out), MUT1's h_shape (shapes).  Carl's decision 2026-12-09 "Yes, let the law vary" (this lane only).
Adopts nothing; changes no gate word.  kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  No network."""
import os, sys, math, json, io, contextlib
import numpy as np
from scipy.special import erf as _erf

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MS = os.path.join(REPO, "deepseek_push/AGENTS_2026_12_09_WAVE9/MASTER_SCREEN")
if MS not in sys.path: sys.path.insert(0, MS)
with contextlib.redirect_stdout(io.StringIO()):
    import ms_harness as H                               # noqa: E402
M = H.M                                                   # ms_common
G10C = M.G10C
FOOT = ("canonical", "alt")
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
assert abs(M.A0["canonical"] / A0["canonical"] - 1) < 1e-3 and abs(M.A0["alt"] / A0["alt"] - 1) < 1e-3
G = 6.6743e-11; C_LIGHT = 2.99792458e8; MSUN = 1.98892e30; PC = 3.0856775814913673e16; KPC = 1e3 * PC
T_HOST = float(M.T_HOST)
JG = json.load(open(os.path.join(REPO, "closure_2026_12_08/JGS1_joint_gate_search/jgs1_grade.json")))
GE_SP = {f: JG["ext_brackets"][f]["SP"] for f in FOOT}           # SPARC class g_ext bracket (m s^-2)
FEXT_HUD = (0.010, 0.015, 0.020)                                  # HUD g_ext / a0 (RHI_MEASURE, G10C_FIRST)

def nu_B(y):
    y = np.asarray(y, float); return 0.5 + np.sqrt(0.25 + 1.0 / y)

# ------------------------------------------------------------------ rows (the record's G10c table)
_HARN = {}
def harness():
    if "h" not in _HARN:
        with contextlib.redirect_stdout(io.StringIO()):
            _HARN["h"] = H.G10cHarness()
    return _HARN["h"]

def rows(foot, a0_mult=1.0):
    """dict of arrays for the 105 HUDs + 153 SPARC rows; alt D from the canonical table (criteria 2(b))."""
    Q = harness(); out = {}
    allr = Q.hud + Q.sp
    g = np.array([x["gself"] for x in allr]); R = np.array([x["R"] for x in allr])
    Dc = np.array([x["D"] for x in allr]); nuc = np.array([x["nu"] for x in allr])
    a0 = A0[foot] * a0_mult
    # DEPARTURES D1: the table's g_self (key field at R_out) is not the field its nu was read at; the footing's
    # nu is built from the table's own nu: y_can = nu_B^-1(nu), gN = y_can a0_can, nu_foot = nu_B(gN / a0_foot)
    ycan = 1.0 / ((nuc - 0.5) ** 2 - 0.25); gNm = ycan * A0["canonical"]
    nu = nu_B(gNm / a0)
    D = Dc + np.log10(nuc / nu)
    if foot == "canonical" and a0_mult == 1.0: D, nu = Dc, nuc
    out.update(g=g, R=R, D=D, nu=nu, a0=a0, n_hud=len(Q.hud), names=[x["name"] for x in allr])
    nm = out["names"]; nh = len(Q.hud)
    isH = np.zeros(len(allr), bool); isH[:nh] = True
    fa = {x["name"] for x in Q.faint}; ga = {x["name"] for x in Q.gasrich}
    out["hud"] = isH; out["sp"] = ~isH
    out["faint"] = np.array([(not isH[i]) and nm[i] in fa for i in range(len(nm))])
    out["gasrich"] = np.array([(not isH[i]) and nm[i] in ga for i in range(len(nm))])
    out["M"] = g * R ** 2 / G
    return out

# ------------------------------------------------------------------ typed keys (SI in, forced constants only)
def keyval(key, g, R, a0, c=C_LIGHT, t_host=T_HOST, ge=None):
    if key == "Ky": return g / a0
    if key == "KT": return (2 * g / R) * c ** 2 / a0 ** 2
    if key == "KT+": return (2 * g / R + t_host) * c ** 2 / a0 ** 2
    if key == "KP": return g * R / c ** 2
    if key == "Ke": return ge / a0
    raise ValueError(key)

def units_check():
    """criteria 2(a): rescale length, time (mass does not enter g, R directly) -> X unchanged."""
    g = np.array([2.4e-13, 3e-11]); R = np.array([7.8e20, 1.5e20]); a0 = A0["canonical"]; bad = 0.0
    for L, T in ((10.0, 1.0), (1.0, 10.0), (10.0, 10.0), (0.1, 3.0)):
        # quantities expressed in a unit of length L m and time T s
        gs, Rs, a0s, cs, th = g * T ** 2 / L, R / L, a0 * T ** 2 / L, C_LIGHT * T / L, T_HOST * T ** 2
        for k in ("Ky", "KT", "KT+", "KP"):
            x0 = keyval(k, g, R, a0); x1 = keyval(k, gs, Rs, a0s, cs, th)
            bad = max(bad, float(np.max(np.abs(x1 / x0 - 1))))
        x0 = keyval("Ke", g, R, a0, ge=0.015 * a0); x1 = keyval("Ke", gs, Rs, a0s, ge=0.015 * a0s)
        bad = max(bad, float(np.max(np.abs(x1 / x0 - 1))))
    return bad

# ------------------------------------------------------------------ the factor S_X (MUT1 shapes + notch)
def h_shape(shape, x, p):
    """MUT1's h(x): 0 at small x -> 1 at large x (copied verbatim in form from mut1_core.h_shape)."""
    x = np.asarray(x, float)
    with np.errstate(all="ignore"):
        lx = np.log(np.maximum(x, 1e-300))
        if shape == "step": return (x >= 1.0).astype(float)
        if shape == "erf": return 0.5 * (1.0 + _erf(lx / p["w"]))
        if shape == "pow": return 1.0 / (1.0 + np.exp(np.minimum(-p["m"] * lx, 700.0)))
        if shape == "cedge": return np.exp(-np.exp(np.minimum(-p["m"] * lx, 700.0)))
        if shape == "logramp": return np.clip(0.5 + lx / p["w"], 0.0, 1.0)
        if shape == "gk": return 1.0 - np.exp(-np.minimum(x * x, 1e300) / 2.0)
    raise ValueError(shape)

def S_factor(f, X):
    """one factor: f = dict(key, shape, sense, Xs, (w|m|A, w), Amax)."""
    X = np.asarray(X, float)
    if f["shape"] == "notch":
        with np.errstate(all="ignore"):
            s = 1.0 - f["A"] * np.exp(-(np.log(np.maximum(X, 1e-300) / f["Xs"]) / f["w"]) ** 2)
    else:
        x = X / f["Xs"] if f["sense"] == "rising" else f["Xs"] / np.maximum(X, 1e-300)
        s = h_shape(f["shape"], x, f)
    return f.get("Amax", 1.0) * s

def S_member(fs, Xd):
    """fs: list of factors; Xd: key -> X array."""
    S = None
    for f in fs:
        s = S_factor(f, Xd[f["key"]]); S = s if S is None else S * s
    return S

def n_fit(fs):
    n = 0
    for f in fs:
        n += 1 + {"step": 0, "gk": 0, "erf": 1, "pow": 1, "cedge": 1, "logramp": 1, "notch": 2}[f["shape"]]
        if f.get("Amax", 1.0) != 1.0: n += 1
    return n

def describe(fs):
    out = []
    for f in fs:
        if f["shape"] == "notch":
            out.append("notch[%s; A=%.3g, X_n=%.4g, w=%.3g]" % (f["key"], f["A"], f["Xs"], f["w"]))
        else:
            par = ", ".join("%s=%.3g" % (k, f[k]) for k in ("w", "m") if k in f)
            out.append("%s%s[%s %s X*=%.4g%s]" % ("%.3g x " % f["Amax"] if f.get("Amax", 1.0) != 1.0 else "",
                                                  f["shape"], f["key"], f["sense"], f["Xs"], (", " + par) if par else ""))
    return " x ".join(out) if out else "1"

# ------------------------------------------------------------------ the five words (ms_harness.G10cHarness.gate's logic)
def words(r, S):
    """D' = D + log10(nu / nu'), nu' = 1 + S (nu - 1).  Returns (words dict, numbers dict)."""
    nu = r["nu"]; nup = 1.0 + S * (nu - 1.0)
    with np.errstate(all="ignore"):
        disp = np.log10(nu / nup)
    Dp = r["D"] + disp
    med = lambda m: float(np.median(Dp[m]))
    o = dict(hud=med(r["hud"]), all=med(r["sp"]), faint=med(r["faint"]), gasrich=med(r["gasrich"]),
             rms=float(np.sqrt(np.mean(disp[r["sp"]] ** 2))))
    if not np.all(np.isfinite(disp)): o = {k: float("nan") for k in o}
    ci = G10C["ci"]
    w = dict(line105=o["hud"] >= G10C["line105"], all=ci["all"][0] <= o["all"] <= ci["all"][1],
             faint=ci["faint"][0] <= o["faint"] <= ci["faint"][1],
             gasrich=ci["gasrich"][0] <= o["gasrich"] <= ci["gasrich"][1], rms=o["rms"] <= G10C["w3"])
    return {k: bool(v) for k, v in w.items()}, o

def slack(o):
    """min normalised slack over the five words (>= 0 iff all pass); ranking only."""
    ci = G10C["ci"]
    s = [(o["hud"] - G10C["line105"]) / 0.1, (G10C["w3"] - o["rms"]) / G10C["w3"]]
    for k in ("all", "faint", "gasrich"):
        lo, hi = ci[k]; hw = 0.5 * (hi - lo); s.append((hw - abs(o[k] - 0.5 * (lo + hi))) / hw)
    return float(np.nanmin(s)) if np.all(np.isfinite(s)) else -1e9
