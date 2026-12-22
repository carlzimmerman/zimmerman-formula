#!/usr/bin/env python3
"""NWT31 library: a law of short reach inside a cold lump, on SPARC, KiDS (KRR, raw D7), Li et al., X-COP and groups. Equations: CANDIDATES.md section 2.
Loaders of NWT27 / NWT28 / NWT29 are used read-only; nothing is written outside this folder. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, io, json, math, contextlib
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ.pop("MUTATE", None); sys.dont_write_bytecode = True
import numpy as np, warnings
from scipy.integrate import solve_ivp
from scipy.stats import chi2 as CH
warnings.filterwarnings("ignore", message=".*encountered in matmul")
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.join(HERE, ".."); REPO = os.path.abspath(os.path.join(UP, "..", "..")); CACHE = os.path.join(HERE, "cache", *(["mut"] if os.environ.get("NWT31_MUTATE") else [])); os.makedirs(CACHE, exist_ok=True)
FEET = ("canonical", "alt"); FC = 0.8444444444444444; sys.path.insert(0, os.path.join(UP, "NWT27_either_or"))
with contextlib.redirect_stdout(io.StringIO()): import nwt27_hot as H27
G, MSUN, KPC = H27.G, H27.MSUN, H27.KPC; GALS, UPS = H27.GALS, H27.UPS; A0 = {f: H27.A0[f] * (4.0 if os.environ.get("NWT31_MUTATE") else 1.0) for f in FEET}
QU = {f: A0[f] * KPC ** 2 / (G * MSUN) for f in FEET}                          # a0 r^2 / G in Msun, r in kpc
GK = G * MSUN / KPC ** 2                                                      # m/s^2 per Msun/kpc^2
RC0 = 3 * (67.4e3 / (1e3 * KPC)) ** 2 / (8 * math.pi * G) * KPC ** 3 / MSUN   # rho_crit0, h 0.674, Msun/kpc^3
def rhoc(z): return 3 * (70e3 / (1e3 * KPC)) ** 2 * (0.315 * (1 + z) ** 3 + 0.685) / (8 * math.pi * G) * KPC ** 3 / MSUN
mn = lambda y: np.log1p(y) - y / (1 + y)
_J = json.load(open(os.path.join(UP, "NWT28_halo_budget", "nwt28_budget.json"))); _B = json.load(open(os.path.join(UP, "NWT28R_blind_review", "blind_budget.json")))
BUD = {"a": (np.array(_J["lgMb"]), np.array(_J["lgM200"]["a"]) - np.array(_J["lgMb"])), "own": (np.array(_B["grid"]), np.array(_B["lg_ratio"]))}
def M200(Mb, bud): return Mb * 10 ** np.interp(np.log10(Mb), *BUD[bud])
def nfw(r, M2, z, cf, ext=False):                                             # share of M_200 inside r (kpc); ext: carried on to 4 R200
    c = cf * 5.71 * (M2 / (2e12 / 0.7)) ** -0.084 * (1 + z) ** -0.47; R2 = (3 * M2 / (800 * math.pi * rhoc(z))) ** (1 / 3); return mn(np.minimum(r, R2 * (4 if ext else 1)) * c / R2) / mn(c), R2 / c
def lump(r, Mbr, M2, z, S, a0rM=None):
    """cold mass inside r for the setting S; Mbr = baryons inside r; core only in arm N"""
    sh, rs = nfw(r, M2, z, S["cf"], S.get("ext")); return dress(S["s"] * FC * M2 * sh, r, Mbr, rs, S, a0rM)
def dress(M, r, Mbr, rs, S, a0rM):
    """contraction (Cautun et al. 2020) and, in arm N, the core, on a cold mass profile M"""
    if S.get("con", True): M = M * (0.45 + 0.38 * (np.maximum(Mbr, 0) / np.maximum(M * (1 - FC) / FC, 1e-30) + 1.16) ** 0.53)
    if S["arm"] == "N" and S["ruler"] != "none":
        v = S["val"]
        if S["ruler"] == "w": M = np.minimum(M, 4 * math.pi / 3 * v * RC0 * r ** 3)
        else: M = M * np.tanh(r / {"kpc": v, "rs": v * rs, "rM": v * a0rM}[S["ruler"]])
    return M
# ---- decay table: T(x, k) = solved extra pull over the full one, x = r / r_M, k = (r_M / L)^2
W = lambda y: np.sqrt(0.25 + 1 / y) - 0.5
LX = np.linspace(-3, 4, 561); DK_ = 0.1; LK = np.arange(-9, 5.01, DK_)
def solve(k):
    u0, u1 = math.log(1e-4), math.log(1e5)
    def rhs(t, y): x = math.exp(t); g = y[0] / x ** 2; return [x ** 3 * k * y[1], x * W(g) * g if g > 1e-20 else 0.0]
    e1 = lambda t, y: y[0] - 1e-7; e1.terminal = True; e2 = lambda t, y: y[1]; e2.terminal = True
    sh = lambda h0: solve_ivp(rhs, (u0, u1), [1.0, h0], events=[e1, e2], rtol=1e-9, atol=[1e-11, 1e-12], dense_output=True, method="LSODA")
    lo, hi = -60.0, 0.0
    for _ in range(60):
        q = 0.5 * (lo + hi); s = sh(q)
        if len(s.t_events[1]) or (s.status == 0 and s.y[1, -1] > -1e-9): hi = q
        else: lo = q
    s = sh(lo); x = 10 ** LX; o = np.zeros(len(x)); ok = np.log(x) < s.t[-1]; mu = np.clip(s.sol(np.log(x[ok]))[0], 0, 1); y = np.maximum(mu / x[ok] ** 2, 1e-30); y0 = 1 / x[ok] ** 2; o[ok] = np.where(mu > 0, W(y) * y / (W(y0) * y0), 0); return np.minimum(o, 1)
_f = os.path.join(CACHE, "decay.npy")
if os.path.exists(_f): TAB = np.load(_f)
else: TAB = np.array([solve(10 ** v) for v in LK]).T; np.save(_f, TAB)
def T(x, k):
    a = np.clip((np.log10(np.maximum(x, 1e-9)) - LX[0]) / (LX[1] - LX[0]), 0, len(LX) - 1.0001); b = np.clip((np.log10(np.maximum(k, 1e-12)) - LK[0]) / DK_, 0, len(LK) - 1.0001); i = a.astype(int); j = b.astype(int); a = a - i; b = b - j
    return (TAB[i, j] * (1 - a) + TAB[i + 1, j] * a) * (1 - b) + (TAB[i, j + 1] * (1 - a) + TAB[i + 1, j + 1] * a) * b
E = lambda M, r, qu: np.sqrt(0.25 * M ** 2 + M * qu * r ** 2) - 0.5 * M
def reach(S, rM, r, Mt):                                                      # reach in kpc for a single system on a grid r (kpc) with Newtonian weight Mt
    v = S["val"]
    if S["ruler"] == "kpc": return v
    if S["ruler"] == "rM": return v * rM
    q = Mt / (4 * math.pi / 3 * r ** 3) / RC0 / v if S["ruler"] == "w" else GK * Mt / r ** 2 / (S["a0"] * v); j = np.where(q >= 1)[0]
    if not len(j): return 0.0
    j = j[-1]; return float(r[j]) if j == len(r) - 1 else float(np.exp(np.interp(0, [-math.log(q[j]), -math.log(q[j + 1])], np.log(r[j:j + 2]))))
def total(r, Mbf, Mb, M2, z, S, f):
    """total mass inside r (array, kpc); Mbf(r) = baryons inside r, Mb = the system's baryons (for r_M)"""
    qu = QU[f]; rM = math.sqrt(Mb / qu); Mbr = Mbf(r); C = lump(r, Mbr, M2, z, S, rM)
    if S["arm"] == "N": return Mbr + C
    if S["arm"] == "L": return Mbr + E(Mbr, r, qu) + C
    if S["arm"] == "M": return Mbr + np.maximum(E(Mbr, r, qu) * (T(r / rM, (rM / S["val"]) ** 2 + 0 * r) if S["ruler"] == "kpc" else 1.0), C)   # ruler kpc: step 3 only, the law's own range L
    if S["ruler"] in ("w", "g"): g_ = np.geomspace(1e-2, 3e3, 400) if np.ndim(r) == 0 or len(r) < 50 else r; m_ = Mbf(g_); R = reach(dict(S, a0=A0[f]), rM, g_, m_ + lump(g_, m_, M2, z, S))
    else: R = reach(S, rM, r, None)
    if S["arm"] == "F": q = np.minimum(r, R) if R > 0 else 0 * r; return Mbr + (E(Mbf(np.maximum(q, 1e-9)), q, qu) if R > 0 else 0) + C
    return Mbr + (E(Mbr, r, qu) * T(r / rM, (rM / R) ** 2 + 0 * r) if R > 0 else 0) + C
# ---- SPARC, all points in one table
_n = [len(q["R"]) for q in GALS]; I0 = np.r_[0, np.cumsum(_n)[:-1]]; GI = np.repeat(np.arange(len(GALS)), _n); sR = np.concatenate([q["R"] for q in GALS])[:, None]; sGB = np.maximum(np.concatenate([q["GB"] for q in GALS]), 0); sGO = np.concatenate([q["GO"] for q in GALS])
sOK = np.concatenate([q["OK"] for q in GALS]); sW = np.where(sOK, np.concatenate([q["W"] for q in GALS])[:, None], 0.0); gMb = np.array([H27.Mb_nodes(q) for q in GALS]); sMb = gMb[GI]; sMr = sGB * sR ** 2 / GK; LGO = np.log10(np.maximum(sGO, 1e-300))[:, None]; WS = np.maximum(np.add.reduceat(sW, I0), 1e-300); IDX = np.arange(len(sR))[:, None]; LAST = (I0 + np.array(_n) - 1)[:, None]
def sparc_M(S, f, legacy=False):
    qu = QU[f]; M2 = M200(sMb, S["bud"]); rM = np.sqrt(sMb / qu); C = lump(sR, sMr, M2, 0.0, S, rM); arm = S["arm"]
    if arm == "N": return sMr + C
    ex = E(sMr, sR, qu)
    if arm == "L": return sMr + ex + C
    if arm == "M": return sMr + np.maximum(ex * (T(sR / rM, (rM / S["val"]) ** 2) if S["ruler"] == "kpc" else 1.0), C)
    v = S["val"]
    if S["ruler"] in ("kpc", "rM"): q = (v if S["ruler"] == "kpc" else v * rM) / sR; q = np.broadcast_to(q, sMr.shape); p = 1.0
    else: Mt = np.maximum(sMr + C, 1e-300); q = Mt / (4 * math.pi / 3 * sR ** 3) / RC0 / v if S["ruler"] == "w" else GK * Mt / sR ** 2 / (A0[f] * v)
    ins = q >= 1; i = np.maximum.reduceat(np.where(ins, IDX, -1), I0); none = i < 0; i0 = np.where(none, I0[:, None], i); i1 = np.minimum(i0 + 1, LAST); col = np.arange(q.shape[1])[None]
    r0, r1, q0, q1 = sR[i0, 0], sR[i1, 0], np.maximum(q[i0, col], 1e-300), np.maximum(q[i1, col], 1e-300)
    t = np.where((i1 > i0) & ~none, np.log(q0) / np.maximum(np.log(q0 / q1), 1e-12), 0.0); t = np.clip(t, 0, 1)
    if S["ruler"] in ("kpc", "rM"): R = q0 * r0; low = np.minimum(q0, 1.0)     # nothing inside: isothermal below the first point, as NWT28R
    else: R = np.where(i1 > i0, np.exp(np.log(r0) + t * np.log(r1 / r0)), 1e9); low = np.sqrt(np.minimum(q0, 1)) if S["ruler"] == "w" else 0.0 * q0; R = np.where(none, r0 * low, R)
    if arm == "D": return sMr + np.where(R[GI] > 0, ex * T(sR / rM, (rM / np.maximum(R[GI], 1e-9)) ** 2), 0) + C
    le = np.log(np.maximum(ex, 1e-300)); eR = np.exp(le[i0, col] + (0 if legacy else 1) * t * (le[i1, col] - le[i0, col])); eR = np.where(none, ex[i0, col] * low, eR)
    return sMr + np.where(ins, ex, eR[GI]) + C
def g10a(S, f, sel=None, legacy=False):
    r = np.where(sOK, LGO - np.log10(np.maximum(GK * sparc_M(S, f, legacy) / sR ** 2, 1e-300)), 0.0); a = np.add.reduceat(sW * r * r, I0); k = np.argmin(a / WS, 1); g = np.arange(len(k)); sel = slice(None) if sel is None else sel; return math.sqrt(a[g, k][sel].sum() / WS[g, k][sel].sum())
# ---- KiDS and Li et al. through NWT29's matrices
Z = np.load(os.path.join(UP, "NWT29_joint_lenses", "cache", "response.npz")); KD = np.load(os.path.join(UP, "NWT29_joint_lenses", "cache", "kids.npz")); LI = dict(np.load(os.path.join(UP, "NWT29_joint_lenses", "cache", "li.npz"))); RG = Z["RG"] * 1e3; LGA = Z["lga"]; IX = Z["IX"]; BIN = IX // 15; h48 = float(KD["hart"]); INN = [np.isin(IX, KD["INNER"][b]) for b in range(4)]
def _resp(q):
    na = len(LGA); R = np.zeros((na, 60, len(RG))); ia = lambda v: int(np.argmin(abs(LGA - round(float(v), 4))))
    for k, lg in enumerate(Z["lgl"]): R[ia(lg)] += np.concatenate([w * Z["L15"] for w in Z["WL"][k]])
    for k, lg in enumerate(Z["lgn"]): R[ia(lg)] += Z["NBA"][q, k].reshape(60, -1)
    for b in range(4): R[ia(Z["HM"][b]), 15 * b:15 * b + 15] += Z["HOST"][b]
    return R[:, IX]
RSP = {f: _resp(i) for i, f in enumerate(FEET)}; PTA = {f: Z["PTA"][i].reshape(60)[IX] for i, f in enumerate(FEET)}; _ii = np.ix_(IX, IX); PK = np.linalg.inv(KD["CK"][_ii]); PR = np.linalg.inv(KD["CR"][_ii]) * h48; PI = np.zeros((4, 48, 48)); DK, DR = KD["dK"][IX], KD["dR"][IX]
for b in range(4): _r = np.where(INN[b])[0]; PI[b][np.ix_(_r, _r)] = np.linalg.inv(KD["CR"][np.ix_(IX[_r], IX[_r])])
_L = LI["ALL"]; PL = np.linalg.inv(LI["C1"][np.ix_(_L, _L)]) * (64 - len(_L) - 2) / 63; LM1 = np.arange(LI["u1"][0], LI["u1"][-1] + 0.05, 0.05); LM2 = np.log10(3 * 10 ** LI["u2"])
_j = np.clip(((LI["u1"] - LM1[0]) / 0.05 + 1e-9).astype(int), 0, len(LM1) - 2); _t = (LI["u1"] - LM1[_j]) / 0.05; LW1 = np.bincount(_j, LI["W1_A"] * (1 - _t), len(LM1)) + np.bincount(_j + 1, LI["W1_A"] * _t, len(LM1))      # lens masses on 0.05 dex nodes, enclosed mass linear between
THW = np.einsum("a,aij->aij", 0.013 * LI["W2_A"], LI["TH"]).astype(np.float32)
def steps(lgs, S, f): return np.array([np.diff(total(RG, lambda r, M=10 ** lg: M + 0 * r, 10 ** lg, M200(10 ** lg, S["bud"]), 0.3, S, f), prepend=0.0) for lg in lgs])
def kids_vec(S, f): return PTA[f] + np.einsum("aij,aj->i", RSP[f], steps(LGA, S, f), optimize=True)
def kids(S, f, m=None):
    m = kids_vec(S, f) if m is None else m; r = DK - m; Lv = np.array([(m @ P @ DR) / (m @ P @ m) for P in PI]); t = DR - Lv[BIN] * m; return float(r @ PK @ r), float(t @ PR @ t)
def li(S, f):
    m = LI["TL"] @ (LW1 @ steps(LM1, S, f)) + np.einsum("aij,aj->i", THW, steps(LM2, S, f)); r = (LI["D1"] - m)[_L]; c = float(r @ PL @ r); return c, float(CH.sf(c, len(_L)))
# ---- X-COP and groups
def hot_M200(Mg5, z):                                                         # reading H, NWT27's haloH
    M5 = 10 ** np.polyval(H27.FGAS, math.log10(Mg5)); rc = rhoc(z); R5 = (3 * M5 / (2000 * math.pi * rc)) ** (1 / 3); M2 = 1.4 * M5
    for _ in range(200): c = 5.71 * (M2 / (2e12 / 0.7)) ** -0.084 * (1 + z) ** -0.47; R2 = (3 * M2 / (800 * math.pi * rc)) ** (1 / 3); M2 = M5 * mn(c) / mn(R5 * c / R2)
    return M2
_c = {}
def hM(key, fn):
    if key not in _c: _c[key] = fn()
    return _c[key]
XP = {n: [p for p in H27.XC if p["name"] == n] for n in H27.XS}
def _L200(Mb5, R5, sl, st, z): return 6.41 * H27.halo(Mb5, R5, sl, st, z, "L")[2]
def xcop(S, f, hot="H"):
    o = []
    for n, ps in XP.items():
        q = H27.XS[n]; M2 = hM(("x", n, hot), lambda: hot_M200(q["g5"], q["z"]) if hot == "H" else _L200(q["Mb5"], q["R5"], q["slope"], q["st5"], q["z"])); g_ = hM(("xg", n), lambda: np.geomspace(1, 3e3, 300)); m_ = hM(("xm", n), lambda: np.array([q["f"](x) for x in g_])); r = np.array([p["r_kpc"] for p in ps]); mb = np.array([p["M_b"] for p in ps]); fb = lambda x: np.exp(np.interp(np.log(np.maximum(x, 1e-9)), np.log(g_), np.log(m_))); k = mb / fb(r)
        o += list(np.log10(np.array([p["M_obs"] for p in ps]) / np.array([float(total(np.array([a]), lambda x, c=c: c * fb(x), q["Mb5"], M2, q["z"], S, f)[0]) for a, c in zip(r, k)])))
    return float(np.mean(o))
def groups_E(S, f, s=0.75, low=0.0, hot="H"):
    O = {}
    for q in H27.GRP:
        st = H27.kvm(q["M5"]); Mb5 = q["g5"] + st * max(1.0, s); sl = math.log(q["g5"] / q["g25"]) / math.log(q["R5"] / q["R25"]); fb = lambda x: q["g25"] * (x / q["R25"]) ** sl + s * st
        M2 = hM(("g", q["name"], hot, s), lambda: hot_M200(q["g5"], q["z"]) if hot == "H" else _L200(Mb5, q["R5"], sl, st * max(1.0, s), q["z"])); O[q["name"]] = math.log10(q["M25"] * (1 - low) / float(total(np.array([q["R25"]]), fb, Mb5, M2, q["z"], S, f)[0]))
    return O
def groups(S, f, hot="H"): B, w = H27.gline(lambda **k: groups_E(S, f, hot=hot, **k)); return B["s 0.75"], B["s 1"], w
def grow_(S, f, hot="H"):                                                      # medians at stars 0.75 and 1 and FLP1's follow test on both (FOLLOW excludes BREAK)
    o = [H27.med(list(groups_E(S, f, s=s, hot=hot).values())) for s in (0.75, 1.0)]; e = [math.hypot(x[1], 0.05) for x in o]; return o[0][0], o[1][0], all(abs(x[0]) <= max(0.10, 2 * y) for x, y in zip(o, e))
def groups_fast(S, f, hot="H"): return float(np.median(list(groups_E(S, f, hot=hot).values())))
