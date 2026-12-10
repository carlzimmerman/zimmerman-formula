"""NGX1 core: the single-law family nu(y), the external-field variant, and the seven rows R1-R7 graded with the
record's own graders (read-only).  Spec: FROZEN_CRITERIA.md (committed alone, local 265cf841da, origin c54be426d0).

Graders re-used read-only:
  deepseek_push/AGENTS_2026_12_10/LAW_REGRADE/lg_sparc.py   R1 G10a (PD1 P2 logic on QX8's SPARC; stat())
  doors_push_2026_10_22/D7b_cassini_Q2/d7b_cassini_q2.py    R2 G1 (Route-M Q2, exec'd definitions only, as D7c)
  deepseek_push/AGENTS_2026_12_10/LAW_REGRADE/lg_g2.py      R4 (CW1's PQ Solver, the law swapped only)
  closure_2026_12_09/LAW1_varying_law_search/law1_core.py   R7 (MASTER_SCREEN's G10c table and ms_common.G10C)
Rows: RAW10 raw10_table.csv (R5), HRC1 hrc1_table.csv + RAW_CUBE AGC 114905 (R6).
kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.  No network."""
import os, sys, io, csv, json, math, contextlib
import numpy as np
from scipy.optimize import brentq

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = os.environ.get("NGX1_MUTATE", "")                # "1": sign of the transfer term flipped (information, D5)
SGN = -1.0 if MUT == "1" else 1.0                       # "U": a0 units slip x10 in the galaxy rows (gating, D5)
USLIP = 10.0 if MUT == "U" else 1.0
FOOT = ("canonical", "alt")
A0F = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FGRID = np.exp(np.linspace(math.log(0.5), math.log(2.0), 31))
G = 6.6743e-11; MSUN = 1.98892e30; PC = 3.0856775814913673e16; KPC = 1e3 * PC
YLO, YHI = 1e-30, 1e30

# ------------------------------------------------------------------ the family: each member is a ln-nu function
def _ly(y):
    return np.log(np.clip(np.asarray(y, float), YLO, YHI))

def lnnu_fm(n):
    def f(y):
        lz = -n * _ly(y)
        a = np.where(lz > 0, lz / 2 + np.log((np.exp(-np.maximum(lz, 0) / 2) + np.sqrt(np.exp(-np.maximum(lz, 0)) + 4)) / 2),
                     np.log((1 + np.sqrt(1 + 4 * np.exp(np.minimum(lz, 0)))) / 2))
        return a / n
    return f

def lnnu_cap(n):
    def f(y):
        y = np.clip(np.asarray(y, float), YLO, YHI)
        return np.log1p(2.0 / (y * (np.sqrt(n * n + 4.0 / y) + n)))
    return f

def lnnu_delta(d):
    def f(y):
        t = np.exp(np.minimum(0.5 * d * _ly(y), 700.0))
        small = t <= 0.7
        v = np.where(small, np.log(-np.expm1(-np.where(small, t, 1.0))), np.log1p(-np.exp(-np.where(small, 1.0, t))))
        return -v / d
    return f

def lnnu_beta(b):
    def f(y):
        return np.logaddexp(0.0, -b * _ly(y)) / (2.0 * b)
    return f

KN = np.arange(-4.0, 2.0001, 0.5)                        # 13 knots in log10 y
def spline_s(sk):
    """s(log10 y): 1/2 below -4.5, the knots, 1 above +2.5 (linear joins)."""
    xs = np.concatenate([[-4.5], KN, [2.5]]); ss = np.concatenate([[0.5], np.asarray(sk, float), [1.0]])
    return xs, ss

_LG = np.linspace(-30.0, 30.0, 24001)                    # log10 y grid for the spline integral
def lnnu_spline(sk):
    xs, ss = spline_s(sk)
    s = np.interp(_LG, xs, ss, left=0.5, right=1.0)
    integrand = (1.0 - s) * math.log(10.0)               # d ln nu / d log10 y = -(1 - s) ln 10
    # ln nu(L) = integral_L^inf (1 - s) dl  (l = ln y)
    seg = 0.5 * (integrand[1:] + integrand[:-1]) * np.diff(_LG)
    lnv = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])
    def f(y):
        L = np.log10(np.clip(np.asarray(y, float), YLO, YHI))
        out = np.interp(L, _LG, lnv)
        lo = L < _LG[0]
        return np.where(lo, lnv[0] + 0.5 * math.log(10.0) * (_LG[0] - L), out)
    lnC = float(lnv[0] + 0.5 * math.log(10.0) * _LG[0])   # ln(nu sqrt y) at the bottom of the grid
    f.lnC = lnC
    return f

def S_FORMB():
    """form B's own s(l) at the knots: s = 1 + d ln nu_B / d ln y."""
    y = 10.0 ** KN; nu = 0.5 + np.sqrt(0.25 + 1 / y)
    dnu = -1.0 / (y * y * 2 * np.sqrt(0.25 + 1 / y))
    return np.clip(1.0 + y * dnu / nu, 0.05, 1.0)

def PARAMETRIC():
    out = []
    for n in (0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 8):
        out.append((f"nu_n n={n:g}", lnnu_fm(float(n))))
    for n in (0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 8):
        out.append((f"capacity n={n:g}", lnnu_cap(float(n))))
    for d in (0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6):
        out.append((f"delta={d:g}", lnnu_delta(float(d))))
    for b in (0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6):
        out.append((f"beta={b:g}", lnnu_beta(float(b))))
    return out

LN_B = lnnu_fm(1.0)
def nu_B(y):
    y = np.asarray(y, float); return 0.5 + np.sqrt(0.25 + 1.0 / y)

class Member:
    """nu(y) = exp(lnnu(y / f)) in the footing's a0 units: the member's a0 is f a0_footing."""
    def __init__(self, name, lnnu, f):
        self.name, self.lnnu, self.f = name, lnnu, float(f)
    def nu(self, y):                                     # y in the MEMBER's a0 units
        return np.exp(self.lnnu(y))
    def w(self, y):
        return np.expm1(self.lnnu(y))
    def ye_newton(self, e_act):                          # solve y nu(y) = e_act (both in the member's a0 units)
        return brentq(lambda ly: ly + float(self.lnnu(np.array([math.exp(ly)]))[0]) - math.log(e_act), -60, 60, xtol=1e-13)
    def nu_eff(self, e_act):
        """1-D QUMOND EFE: nu_eff(y) = [(y+e) nu(y+e) - e nu(e)] / y, e the Newtonian field (member units)."""
        if e_act is None or e_act <= 0:
            return self.nu
        e = math.exp(self.ye_newton(e_act)); ge = e * float(self.nu(np.array([e]))[0])
        return lambda y: ((np.asarray(y, float) + e) * self.nu(np.asarray(y, float) + e) - ge) / np.asarray(y, float)

# ------------------------------------------------------------------ external-field variants (EFH1, actual field)
EXT = {"E0": {"canonical": (0.0, 0.0), "alt": (0.0, 0.0)},
       "E-A": {"canonical": (0.0030, 0.0042), "alt": (0.0025, 0.0035)},
       "E-B": {"canonical": (0.056, 0.067), "alt": (0.051, 0.061)}}      # (HUD, SPARC) in footing-a0 units

def galaxy_nu(m, foot, var, cls):
    """nu as a function of y in FOOTING a0 units, for class 'hud' or 'sp' under variant var."""
    e_foot = EXT[var][foot][0 if cls == "hud" else 1]
    nf = m.nu_eff(e_foot / m.f) if e_foot > 0 else m.nu
    return lambda yfoot: nf(np.asarray(yfoot, float) / (m.f * USLIP))

# ------------------------------------------------------------------ R1: G10a
_LR = os.path.join(REPO, "deepseek_push/AGENTS_2026_12_10/LAW_REGRADE")
if _LR not in sys.path: sys.path.insert(0, _LR)
_argv = sys.argv; sys.argv = [_argv[0]]
with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
    import lg_sparc as SP
sys.argv = _argv
LINE_G10A = SP.LINE_G10A
TCORR = {"canonical": 0.05604648661757261 - 0.054087447879939264, "alt": 0.055825899993940685 - 0.05371798965550355}

def sparc_rows(nu_fn, a0):
    """per-galaxy (wr2, wr, ws, k) at the best Upsilon (lg_sparc.stat's own loop)."""
    out = []
    for q in SP.GALS:
        g = q["GB"]
        lgp = np.log10(np.maximum(nu_fn(g / a0) * g, 1e-300))
        OK, W = q["OK"], q["W"]
        r = np.where(OK, np.log10(q["GO"])[:, None] - lgp, 0.0)
        Wm = np.where(OK, W[:, None], 0.0)
        wr2 = (Wm * r * r).sum(0); wr = (Wm * r).sum(0); ws = Wm.sum(0)
        k = int(np.argmin(wr2 / np.maximum(ws, 1e-300)))
        out.append((wr2[k], wr[k], ws[k], k))
    return np.array(out)

def g10a(nu_fn, foot, idx=None):
    R = sparc_rows(nu_fn, A0F[foot])
    if idx is not None: R = R[idx]
    rms = math.sqrt(R[:, 0].sum() / R[:, 2].sum()) + TCORR[foot]
    return rms, float(R[:, 1].sum() / R[:, 2].sum())

# ------------------------------------------------------------------ R2: G1 (Cassini Q2), R3: planets
D7B = os.path.join(REPO, "doors_push_2026_10_22", "D7b_cassini_Q2", "d7b_cassini_q2.py")
_src = open(D7B).read().split("# ================================================================== run")[0]
_argv = sys.argv; sys.argv = [D7B]
NS7 = {"__file__": D7B, "__name__": "d7b_defs"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(_src, D7B, "exec"), NS7)
sys.argv = _argv
A0Q = NS7["A0"]; GE_KIN = NS7["GE_KIN"]; GM = NS7["GM"]
Q2_LO, Q2_HI, Q2_SIG = -2.0e-27, 5.2e-27, 1.8e-27

def q2(m, foot, elab="E1"):
    import warnings
    a0 = m.f * A0Q[foot]
    w = lambda y: m.w(np.asarray(y, float))
    gNe = NS7["gNe_from_total"](GE_KIN[elab], a0, w)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return float(NS7["Q2_from_q"](NS7["q_route_m"](w, gNe / a0), a0))

AU = 1.495978707e11
PLANETS = {"Earth": (1.000, 8.7e-15), "Mars": (1.5237, 1.4e-15), "Saturn": (9.5826, 7.0e-15)}
def planets(m, foot):
    out = {}
    for p, (r, b) in PLANETS.items():
        gN = GM / (r * AU) ** 2
        out[p] = (float(m.w(np.array([gN / (m.f * A0F[foot])]))[0] * gN), b)
    return out

# ------------------------------------------------------------------ R4: wide binaries (plateau transfer)
_argv = sys.argv; sys.argv = [_argv[0]]
with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
    import lg_g2 as G2
sys.argv = _argv
NSB = G2.build("Q")
GEXT_B = 1.9e-10
ANCHOR = {"canonical": 1.1614, "alt": 1.1917}
RAW2 = {"canonical": (1.0683, 0.0339, 0.0238), "alt": (1.0757, 0.0333, 0.0240)}   # gamma-hat, sigma_b, sigma_stat
F14 = {"canonical": 1.0190, "alt": 1.0379}
ARMA = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}

def gamma_inf(m, foot):
    nu_m = lambda y: m.nu(np.asarray(y, float))
    NSB["nu"] = nu_m
    eta = math.exp(m.ye_newton(GEXT_B / (m.f * A0F[foot])))
    sv = NSB["Solver"](eta, "PQ")
    return float(np.sqrt(sv.gamma_avg(np.array([100.0])))[0])

_GB = {}
def gamma_m(m, foot):
    if foot not in _GB:
        _GB[foot] = gamma_inf(Member("form B", LN_B, 1.0), foot)
    return 1.0 + (ANCHOR[foot] - 1.0) * (gamma_inf(m, foot) - 1.0) / (_GB[foot] - 1.0)

# ------------------------------------------------------------------ R5, R6: HUD rows
def _raw10():
    rows = [x for x in csv.DictReader(open(os.path.join(REPO, "closure_2026_12_09/RAW10_g10c_raw_hi/raw10_table.csv")))]
    out = {}
    for kind in ("hud", "sparc"):
        rr = [x for x in rows if x["kind"] == kind]
        gN = np.array([G * float(x["Mb"]) * MSUN / (float(x["R_kpc"]) * KPC) ** 2 for x in rr])
        out[kind] = dict(gN=gN, D={"canonical": np.array([float(x["Delta_can"]) for x in rr]),
                                   "alt": np.array([float(x["Delta_alt"]) for x in rr])},
                         names=[x["name"] for x in rr])
    return out
RAW10 = _raw10()

def _resolved():
    rr = [x for x in csv.DictReader(open(os.path.join(REPO, "closure_2026_12_07/HRC1_hud_resolved_curves/hrc1_table.csv")))
          if not x["galaxy"].startswith("#")]
    out = {}
    for foot in FOOT:
        D = np.array([float(x[f"Delta_{foot}"]) for x in rr]); DN = np.array([float(x[f"Delta_N_{foot}"]) for x in rr])
        nuv = 10.0 ** (DN - D); y = 1.0 / ((nuv - 0.5) ** 2 - 0.25); gN = y * A0F[foot]
        names = [x["galaxy"] for x in rr]
        i = names.index("AGC 114905")                    # RAW_CUBE's frozen central value replaces HRC1's row
        gN[i] = (21.4e3) ** 2 / (9.9 * KPC); D[i] = -0.837 if foot == "canonical" else -0.876
        out[foot] = dict(gN=gN, D=D, names=names)
    return out
RES = _resolved()

def hud_shift(m, foot, var, gN, D, cls="hud"):
    a0 = A0F[foot]; yB = gN / a0
    nm = galaxy_nu(m, foot, var, cls)(yB)
    return D + SGN * np.log10(nu_B(yB) / nm)

# ------------------------------------------------------------------ R7: G10c as graded
_L1 = os.path.join(REPO, "closure_2026_12_09/LAW1_varying_law_search")
if _L1 not in sys.path: sys.path.insert(0, _L1)
with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
    import law1_core as L1
G10C = L1.G10C
_TAB = {}
def table(foot):
    if foot not in _TAB:
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            r = L1.rows(foot)
        r = dict(r); r["yB"] = 1.0 / ((r["nu"] - 0.5) ** 2 - 0.25)
        _TAB[foot] = r
    return _TAB[foot]

def g10c(m, foot, var):
    r = table(foot); yB = r["yB"]
    nm = np.where(r["hud"], galaxy_nu(m, foot, var, "hud")(yB), galaxy_nu(m, foot, var, "sp")(yB))
    disp = SGN * np.log10(r["nu"] / nm)
    Dp = r["D"] + disp
    med = lambda k: float(np.median(Dp[r[k]]))
    o = dict(hud=med("hud"), all=med("sp"), faint=med("faint"), gasrich=med("gasrich"),
             rms=float(np.sqrt(np.mean(disp[r["sp"]] ** 2))))
    ci = G10C["ci"]
    w = dict(line105=o["hud"] >= G10C["line105"], all=ci["all"][0] <= o["all"] <= ci["all"][1],
             faint=ci["faint"][0] <= o["faint"] <= ci["faint"][1],
             gasrich=ci["gasrich"][0] <= o["gasrich"] <= ci["gasrich"][1], rms=o["rms"] <= G10C["w3"])
    return {k: bool(v) for k, v in w.items()}, o

# ------------------------------------------------------------------ sigmas for T (fixed, from form B)
_SIG = {}
def sigmas(foot):
    if foot in _SIG: return _SIG[foot]
    rng = np.random.default_rng(20261210)
    R = sparc_rows(nu_B, A0F[foot]); n = len(R)
    bs = [math.sqrt(R[i, 0].sum() / R[i, 2].sum()) for i in (rng.integers(0, n, n) for _ in range(300))]
    s = dict(R1=float(np.std(bs)))
    for key, D in (("R5", RAW10["hud"]["D"][foot]), ("R6", RES[foot]["D"])):
        s[key] = float(np.std([np.median(D[rng.integers(0, len(D), len(D))]) for _ in range(2000)]))
    r = table(foot); Dh = r["D"][r["hud"]]
    s["R7"] = float(np.std([np.median(Dh[rng.integers(0, len(Dh), len(Dh))]) for _ in range(2000)]))
    _SIG[foot] = s
    return s

# ------------------------------------------------------------------ grade one member
ROWS_P = ("R1", "R2", "R3", "R4", "R5", "R6", "R7")

SCREENED_GAMMA = 1.0 + 8.1e-6                          # D7 Set B: the record screened gamma_v (LAW_REGRADE G2)

def grade(m, foot, var="E0", hud_dx=0.0, ghat=None, plant=None, rows=ROWS_P, armA=False, screenB=False):
    """Every row's number, pass flag and excess e_c.  plant: dict of planted R5/R6 Delta arrays and gamma-hat."""
    s = sigmas(foot); o = {}
    if "R1" in rows:
        rms, mean = g10a(galaxy_nu(m, foot, var, "sp"), foot)
        o["R1"] = dict(v=rms, mean=mean, ok=rms <= LINE_G10A, e=max(0.0, (rms - LINE_G10A) / s["R1"]))
    if "R2" in rows:
        q = q2(m, foot)
        o["R2"] = dict(v=q, ok=Q2_LO <= q <= Q2_HI, e=max(0.0, (q - Q2_HI) / Q2_SIG, (Q2_LO - q) / Q2_SIG))
    if "R3" in rows:
        p = planets(m, foot)
        o["R3"] = dict(v={k: v[0] for k, v in p.items()}, ok=all(v[0] <= v[1] for v in p.values()),
                       e=max(0.0, max((v[0] - v[1]) / (v[1] / 2) for v in p.values())))
    if "R4" in rows:
        gm = SCREENED_GAMMA if screenB else gamma_m(m, foot)
        gh, sb, _ = RAW2[foot]
        if ghat is not None: gh = ghat
        if plant is not None: gh = plant["ghat"]
        if armA:
            lo, hi = ARMA[foot]; ok = lo <= gm <= hi; e = max(0.0, (lo - gm) / sb, (gm - hi) / sb)
        else:
            ok = abs(gm - gh) <= 2 * sb; e = max(0.0, (abs(gm - gh) - 2 * sb) / sb)
        o["R4"] = dict(v=gm, ok=ok, e=e)
    if "R5" in rows:
        D = RAW10["hud"]["D"][foot] if plant is None else plant["R5"]
        md = float(np.median(hud_shift(m, foot, var, RAW10["hud"]["gN"], D) + hud_dx))
        o["R5"] = dict(v=md, ok=md >= -0.10, e=max(0.0, (-0.10 - md) / s["R5"]))
    if "R6" in rows:
        D = RES[foot]["D"] if plant is None else plant["R6"]
        md = float(np.median(hud_shift(m, foot, var, RES[foot]["gN"], D) + hud_dx))
        o["R6"] = dict(v=md, ok=md >= -0.10, e=max(0.0, (-0.10 - md) / s["R6"]))
    if "R7" in rows:
        w, n7 = g10c(m, foot, var)
        h = n7["hud"] + hud_dx
        w["line105"] = h >= G10C["line105"]
        o["R7"] = dict(v=n7, words=w, ok=all(w.values()), e=max(0.0, (G10C["line105"] - h) / s["R7"]))
    T = max(o[k]["e"] for k in o)
    return dict(rows=o, all_ok=all(o[k]["ok"] for k in o), T=T)

# ------------------------------------------------------------------ the line-free differential (matched y)
def sparc_points(nu_fn, foot, refit=True, kfix=None):
    """SPARC G10a points: (galaxy index, y_B, residual vs nu_fn) at each galaxy's best Upsilon (or kfix)."""
    a0 = A0F[foot]; gi, ys, rs = [], [], []
    R = sparc_rows(nu_fn, a0) if kfix is None else None
    for i, q in enumerate(SP.GALS):
        k = int(R[i, 3]) if kfix is None else int(kfix[i])
        g = q["GB"][:, k]; OK = q["OK"][:, k]
        r = np.log10(np.maximum(q["GO"], 1e-300)) - np.log10(np.maximum(nu_fn(g / a0) * g, 1e-300))
        gi += [i] * int(OK.sum()); ys += list((g / a0)[OK]); rs += list(r[OK])
    return np.array(gi), np.array(ys), np.array(rs)

def wmedian(x, w):
    o = np.argsort(x); x, w = x[o], w[o]; c = np.cumsum(w); return float(x[np.searchsorted(c, 0.5 * c[-1])])

def differential(foot, nu_fn=nu_B, kfix=None, hud_D=None, rng_seed=20261210, nboot=500, hud_gN=None):
    """HUD median (RAW10) minus SPARC weighted median at matched y (5 bins in log10 y over the HUD range)."""
    a0 = A0F[foot]
    gN = RAW10["hud"]["gN"] if hud_gN is None else hud_gN
    yh = gN / a0
    Dh = (RAW10["hud"]["D"][foot] if hud_D is None else hud_D) + np.log10(nu_B(yh) / nu_fn(yh))
    gi, ys, rs = sparc_points(nu_fn, foot, kfix=kfix)
    lo, hi = np.log10(yh.min()), np.log10(yh.max())
    edges = np.linspace(lo, hi, 6)
    inr = (np.log10(ys) >= lo) & (np.log10(ys) <= hi)
    gi, ys, rs = gi[inr], ys[inr], rs[inr]
    hb = np.clip(np.digitize(np.log10(yh), edges) - 1, 0, 4); sb = np.clip(np.digitize(np.log10(ys), edges) - 1, 0, 4)
    hh = np.bincount(hb, minlength=5) / len(hb)
    def sp_med(gsel_w):
        cnt = np.bincount(sb, weights=gsel_w, minlength=5)
        w = gsel_w * np.where(cnt[sb] > 0, hh[sb] / np.maximum(cnt[sb], 1e-300), 0.0)
        return wmedian(rs, w)
    ng = len(SP.GALS)
    npts = np.bincount(gi, minlength=ng).astype(float)
    base_w = 1.0 / np.maximum(npts[gi], 1.0)
    d0 = float(np.median(Dh)) - sp_med(base_w)
    rng = np.random.default_rng(rng_seed); bs = []
    for _ in range(nboot):
        cg = np.bincount(rng.integers(0, ng, ng), minlength=ng).astype(float)
        h = Dh[rng.integers(0, len(Dh), len(Dh))]
        ww = base_w * cg[gi]
        if ww.sum() <= 0: continue
        bs.append(float(np.median(h)) - sp_med(ww))
    return dict(diff=d0, sigma=float(np.std(bs)), n_sparc_pts=int(len(rs)), n_sparc_gal=int(len(set(gi.tolist()))),
                hud_y=[float(np.percentile(yh, p)) for p in (5, 50, 95)], hud_med=float(np.median(Dh)),
                sparc_med=float(d0 * 0 + sp_med(base_w)))

def jdump(path, obj):
    def cv(x):
        if isinstance(x, dict): return {str(k): cv(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)): return [cv(v) for v in x]
        if isinstance(x, (np.floating,)): return float(x)
        if isinstance(x, (np.integer,)): return int(x)
        if isinstance(x, np.bool_): return bool(x)
        if isinstance(x, np.ndarray): return cv(x.tolist())
        return x
    json.dump(cv(obj), open(path, "w"), indent=1)
