#!/usr/bin/env python3
"""KRR1 (FROZEN_CRITERIA.md, sha256 in FROZEN_SHA256.txt; AMENDMENTS.md). Re-read the large-radius KiDS lensing (B21 Fig-3 raw
ESD, isolated, 4 mass bins) for form B's rule-5 truncated halo (T0, CLA2 supply S1, z 0.3, k 2 / 3), form A (reference) and an
LCDM comparator, with the record's corrections (a1) measured neighbours (SLS1 ex230), (a2) statistical two-halo (+ NDT1 T1 for
form B; model-dependent), (b) hosted contamination (SLS3/SLS4 c_F), (c) stellar-mass systematics (EMR1).
Read-only inputs: B21 files, lr_lenses.npz, SLS1 sls1_nb.npz, RRG1 rrg1_budget.json, SRH1 srh1_lens.py prefix (T1, as NDT1),
QX5 qx5.py prefix (KA1/KA2 points), QX15 qx15.json.
  nice -n 19 python3 -I -B krr1.py            -> krr1.json / krr1.out
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Adopts nothing.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, io, contextlib, time, warnings
warnings.filterwarnings("ignore")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2 as CHI2
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar"); B21 = os.path.join(DATA, "brouwer2021_rar")
# ---------------- constants (SI; masses in Msun, lengths in Mpc for projection)
G = 6.6743e-11; MS = 1.98847e30; PC = 3.0857e16; KPC = 1e3 * PC; MPC = 1e6 * PC
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FOOTS = ("canonical", "alt")
H0 = 70.0; OM = 0.315
def rhoc(z): Hz = H0 * 1e3 / MPC * math.sqrt(OM * (1 + z) ** 3 + 1 - OM); return 3 * Hz ** 2 / (8 * math.pi * G) * MPC ** 3 / MS   # Msun/Mpc^3
def Xlaw(x): x = np.asarray(x, float); return (np.sqrt(1 + 4 * x * x) - 1) / 2
def rM_Mpc(Mb, a0): return math.sqrt(G * Mb * MS / a0) / MPC
# ---------------- data: B21 Fig-3
D_, R_, E_ = [], [], []
for i in (1, 2, 3, 4):
    a = np.loadtxt(os.path.join(B21, f"Fig-3_Lensing-rotation-curves_Massbin-{i}.txt"))
    R_.append(a[:, 0]); D_.append(a[:, 1] / a[:, 4]); E_.append(a[:, 3] / a[:, 4])
RD = np.array(R_); DD = np.array(D_); ED = np.array(E_)
cv = np.loadtxt(os.path.join(B21, "Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt"))
COV = (cv[:, 4] / cv[:, 6]).reshape(4, 4, 15, 15).transpose(0, 2, 1, 3).reshape(60, 60)
assert np.allclose(np.sqrt(np.diag(COV)).reshape(4, 15), ED, rtol=0.02), "covariance ordering"
assert np.allclose(RD, RD[0][None, :], rtol=1e-3)
RR = RD[0]; GR_IDX = np.where(RR >= 0.08)[0]
GROUPS = {"G100": (0.08, 0.13), "G200": (0.15, 0.25), "G300": (0.28, 0.45), "G1M": (0.50, 1.10), "G3M": (1.30, 2.70)}
def flat(i_list): return np.array([b * 15 + i for b in range(4) for i in i_list])
GIDX = {g: flat([i for i in range(15) if lo <= RR[i] <= hi]) for g, (lo, hi) in GROUPS.items()}
ALLIDX = flat(list(GR_IDX))
P(f"KRR1. B21 Fig-3 radii {RR[0]:.3f}-{RR[-1]:.3f} Mpc; graded points {len(ALLIDX)}; groups " + ", ".join(f"{g} {len(v)}" for g, v in GIDX.items()))
dvec = DD.reshape(60)
def grade(model, data=None):
    d = dvec if data is None else data; out = {}; ok = True
    for g, ix in GIDX.items():
        C = COV[np.ix_(ix, ix)]; m = model[ix]; Ci = np.linalg.inv(C); w = m @ Ci @ m; A = float(m @ Ci @ d[ix] / w); s = float(1 / math.sqrt(w))
        p = abs(A - 1) <= 2 * s; ok &= p
        out[g] = dict(A=A, sigma=s, logA=float(math.log10(A)) if A > 0 else None, pass_=bool(p), nsig=float((A - 1) / s))
    ix = ALLIDX; C = COV[np.ix_(ix, ix)]; r = d[ix] - model[ix]; c2 = float(r @ np.linalg.solve(C, r)); pv = float(CHI2.sf(c2, len(ix)))
    out["chi2"] = c2; out["n"] = len(ix); out["p"] = pv; out["chi2_pass"] = bool(pv >= 0.01); out["pass_"] = bool(ok and pv >= 0.01)
    return out
# ---------------- projection machinery
RG = np.geomspace(1e-6, 100.0, 3000); RMID = np.sqrt(RG[1:] * RG[:-1])
RO = np.geomspace(1e-3, 8.0, 400)                                  # output grid for ESD
KER = np.where(RMID[None, :] > RO[:, None], 1 - np.sqrt(np.clip(1 - (RO[:, None] / RMID[None, :]) ** 2, 0, 1)), 0.0)
RS = np.geomspace(1e-6, 100.0, 900); UU = np.linspace(0.0, 1.0, 1601)
def cyl_from_M3(M3fun, grid=None):
    """M3fun(r_Mpc array) -> enclosed 3D mass (Msun), M3(0+) = point mass. Sigma(R) = 2 int rho(R cosh u) R cosh u du (no kink),
    M2(R) = M_pt + int 2 pi R' Sigma dR'. Returns M2 on grid (default RO)."""
    grid = RO if grid is None else grid
    M = M3fun(RG); rho = np.diff(M) / (4 * math.pi * RMID ** 2 * np.diff(RG)); lr = np.log(RMID)
    Sig = np.empty(len(RS))
    for i, R in enumerate(RS):
        U = math.acosh(max(RG[-1] / R, 1.0)); u = UU * U; r = R * np.cosh(u)
        Sig[i] = 2 * np.trapz(np.interp(np.log(r), lr, rho, left=rho[0], right=0.0) * r, u)
    lrs = np.log(RS); cum = np.concatenate([[0.0], np.cumsum(0.5 * (Sig[1:] * RS[1:] ** 2 + Sig[:-1] * RS[:-1] ** 2) * np.diff(lrs))]) * 2 * math.pi
    M2 = M[0] + math.pi * RS[0] ** 2 * Sig[0] + cum
    return np.interp(np.log(grid), lrs, M2)
def esd_from_M2(M2, Rgrid=RO):
    dl = np.gradient(M2, np.log(Rgrid)); return (M2 / (math.pi * Rgrid ** 2) - dl / (2 * math.pi * Rgrid ** 2)) / 1e12   # Msun/pc^2
def esd_at(M3fun, R=RR):
    e = esd_from_M2(cyl_from_M3(M3fun)); return np.interp(np.log(R), np.log(RO), e)
# ---------------- record inputs
RRG = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
LMS = [8.0, 9.0, 9.4, 10.0, 10.45, 10.7, 10.9, 11.2, 11.5]
S1 = {"canonical": {(9.4, 0.0, 2): 0.844, (9.4, 0.0, 3): 0.873, (9.4, 0.3, 2): 0.856, (9.4, 0.3, 3): 0.894,
                    (10.45, 0.0, 2): 0.967, (10.45, 0.0, 3): 0.988, (10.45, 0.3, 2): 0.982, (10.45, 0.3, 3): 1.021},
      "alt": {(9.4, 0.0, 2): 0.766, (9.4, 0.0, 3): 0.792, (9.4, 0.3, 2): 0.777, (9.4, 0.3, 3): 0.811,
              (10.45, 0.0, 2): 0.877, (10.45, 0.0, 3): 0.895, (10.45, 0.3, 2): 0.890, (10.45, 0.3, 3): 0.924}}
S2 = {"canonical": {(9.4, 0.0, 2): 0.726, (9.4, 0.0, 3): 0.750, (9.4, 0.3, 2): 0.795, (9.4, 0.3, 3): 0.814,
                    (10.45, 0.0, 2): 1.163, (10.45, 0.0, 3): 1.179, (10.45, 0.3, 2): 1.181, (10.45, 0.3, 3): 1.174},
      "alt": {(9.4, 0.0, 2): 0.659, (9.4, 0.0, 3): 0.681, (9.4, 0.3, 2): 0.721, (9.4, 0.3, 3): 0.738,
              (10.45, 0.0, 2): 1.054, (10.45, 0.0, 3): 1.068, (10.45, 0.3, 2): 1.070, (10.45, 0.3, 3): 1.062}}
def Dsup(tab, f, lM, z, k, mult=1.0):
    a, b = tab[f][(9.4, z, k)], tab[f][(10.45, z, k)]; t = min(max((lM - 9.4) / (10.45 - 9.4), 0.0), 1.0)
    return mult * 10 ** ((1 - t) * math.log10(a) + t * math.log10(b))
def rowv(f, z, k, key, lM):
    lMc = min(max(lM, LMS[0]), LMS[-1]); v = [RRG[f"{f}|z{z}|k{k}|{float(m)}"][key] for m in LMS]
    return 10 ** float(np.interp(lMc, LMS, np.log10(v)))
def S_of(f, lM, z, k, sup="S1", mult=1.0):
    xk = rowv(f, z, k, "x_k", lM)
    if sup == "inf": return math.inf
    if sup == "S3": return mult * rowv(f, z, k, "s_k", lM) * float(Xlaw(xk))
    return Dsup(S1 if sup == "S1" else S2, f, lM, z, k, mult) * float(Xlaw(xk))
# SRH1 prefix (T1 reference dust, as NDT1)
SRC = os.path.join(REPO, "closure_2026_11_10", "SRH1_settled_radius_history", "srh1_lens.py"); code = open(SRC).read()
S_ = {"__file__": SRC, "__name__": "srh1_lens_lib"}; _a = sys.argv; sys.argv = [SRC]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(code[:code.index("# ---------------- runs, checkpointed\n")], SRC, "exec"), S_)
sys.argv = _a; halo_srh, m_nfw = S_["halo"], S_["m_nfw"]
for f in FOOTS: assert abs(S_["A0"][f] / A0[f] - 1) < 1e-4
P(f"SRH1 prefix loaded [{time.time() - T0:.0f} s]")
def T1_extra(f, lM, z, k, S):
    lMc = min(max(lM, LMS[0]), LMS[-1]); Xs, xsc, xta, xf, rM = halo_srh(f, lMc, z); mt = float(m_nfw(xta / xsc))
    CR = lambda x: Xs * np.asarray(m_nfw(np.minimum(np.asarray(x, float), xta) / xsc)) / mt
    xk = rowv(f, z, k, "x_k", lM); xs = math.sqrt(S * S + S); base = float(CR(max(xk, xs)))
    return lambda x: np.where(x > xs, np.maximum(0.0, CR(x) - base), 0.0)
# ---------------- halo models: 3D enclosed mass functions (Msun, r in Mpc)
def M3_formB(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    lM = math.log10(Mb); a0 = A0[f]; rM = rM_Mpc(Mb, a0); S = S_of(f, lM, z, k, sup, mult)
    ext = T1_extra(f, lM, z, k, S) if (t1 and math.isfinite(S)) else None
    def M3(r):
        x = np.asarray(r) / rM; X = Xlaw(x); m = 1 + (np.minimum(X, S) if math.isfinite(S) else X)
        if ext is not None: m = m + ext(x)
        return Mb * m
    return M3
def M3_formA(f, Mb):
    rM = rM_Mpc(Mb, A0[f]); return lambda r: Mb * (1 + Xlaw(np.asarray(r) / rM))
# LCDM: Moster 2013 + Duffy 2008 (200c)
MO = dict(M10=11.590, M11=1.195, N10=0.0351, N11=-0.0247, b10=1.376, b11=-0.826, g10=0.608, g11=0.329)
def mstar_of_mh(lMh, z):
    a = z / (1 + z); M1 = 10 ** (MO["M10"] + MO["M11"] * a); N = MO["N10"] + MO["N11"] * a; b = MO["b10"] + MO["b11"] * a; g = MO["g10"] + MO["g11"] * a
    M = 10 ** lMh; return 2 * N * M / ((M / M1) ** (-b) + (M / M1) ** g)
_MH = {}
def mh_of_mstar(Mst, z):
    key = (round(math.log10(Mst), 4), round(z, 3))
    if key not in _MH:
        fz = lambda l: math.log10(mstar_of_mh(l, z)) - key[0]
        _MH[key] = 16.5 if fz(16.5) < 0 else (8.0 if fz(8.0) > 0 else brentq(fz, 8.0, 16.5, xtol=1e-8))   # clamped at the SHMR's ends
    return _MH[key]
def nfw_pars(Mh, z):
    h = H0 / 100; c = 5.71 * (Mh / (2e12 / h)) ** (-0.084) * (1 + z) ** (-0.47); R200 = (3 * Mh / (4 * math.pi * 200 * rhoc(z))) ** (1 / 3)
    return c, R200
def M3_lcdm(Mst, z):
    Mh = 10 ** mh_of_mstar(Mst, z); c, R200 = nfw_pars(Mh, z); rs = R200 / c; mn = lambda y: np.log1p(y) - y / (1 + y)
    def M3(r):
        r = np.asarray(r); return Mst + Mh * mn(np.minimum(r, R200) / rs) / mn(c)
    return M3
def mstar_of_mgal(Mg):   # invert the record's gas formula mgal_of(lm) = 10^lm (1 + 10^(-0.69 lm + 6.63))
    lg = math.log10(Mg); fz = lambda l: l + math.log10(1 + 10 ** (-0.69 * l + 6.63)) - lg
    if fz(7.0) > 0: return 10 ** 7.0                      # below the pool's floor (log M* > 7 -> log Mgal > 8.8); such ex230 bins hold no pairs
    return 10 ** brentq(fz, 7.0, 13.0, xtol=1e-9)
# ---------------- lens mass distributions (lr_lenses)
LN = np.load(os.path.join(DATA, "lr_lenses.npz")); lmS = LN["logM"]; lmG = np.log10(LN["Mgal"]); typ = LN["typ"]; zl = LN["z"]
EDG = [8.5, 10.3, 10.6, 10.8, 11.0]; HB_ = np.arange(8.0, 12.01, 0.05)
BINS = []
for i in range(4):
    m = (lmS >= EDG[i]) & (lmS < EDG[i + 1]); zmed = float(np.median(zl[m]))
    h = {}
    for t in (0, 1):
        mm = m & (typ == t); cnt, _ = np.histogram(lmG[mm], HB_); cS, _ = np.histogram(lmS[mm], HB_); h[t] = (cnt / m.sum(), cS / m.sum())
    BINS.append(dict(N=int(m.sum()), z=zmed, h=h, fe=float((typ[m] == 1).mean()), lmG_med=float(np.median(lmG[m])),
                     wgM=np.bincount(np.clip(np.floor((lmG[m] - 9.6) / 0.1).astype(int), 0, 14), minlength=15) / m.sum()))
HC = 0.5 * (HB_[1:] + HB_[:-1])
P("bins: " + "; ".join(f"{i + 1}: N {b['N']} z {b['z']:.3f} f_e {b['fe']:.2f} med log Mgal {b['lmG_med']:.3f}" for i, b in enumerate(BINS)))
# ---------------- SLS1 neighbour counts (per lens, per B21 bin)
NB = np.load(os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search", "sls1_nb.npz"))
RHO = NB["RHO"] / 1e3; SE = np.concatenate([[0.0], RHO]); SC = np.sqrt(np.maximum(SE[:-1], RHO[0] / 4) * SE[1:]); SC[0] = RHO[0] / 2
ME = NB["ME"]; MJ = 10 ** (ME[:-1] + 0.05); ex = NB["ex230"].astype(np.float64); Ng = NB["Ng"]; NGr = len(Ng)
gidx = np.arange(NGr); gE = gidx % 2; gZ = (gidx // 2) % 8; gM = (gidx // 16) % 15
NCNT = []
for b in BINS:
    n = np.zeros((len(RHO), len(MJ)))
    for j in range(15):
        sel = gM == j; nl = Ng[sel].sum()
        if nl > 0 and b["wgM"][j] > 0: n += b["wgM"][j] * ex[sel].sum(0) / nl
    NCNT.append(n)
P("neighbour excess per lens (Msun of M_b, all s): " + ", ".join(f"{(n * MJ[None, :]).sum():.3e}" for n in NCNT))
# neighbour projection tensor: F[R, s, rho_mid] = fraction of ring rho (about a neighbour at s) inside the lens disk R
RN = np.geomspace(0.01, 6.0, 160); PG = np.geomspace(1e-5, 100.0, 220); PM = np.sqrt(PG[1:] * PG[:-1])
def frac(R, s, rho):
    cosv = (rho ** 2 + s ** 2 - R ** 2) / (2 * rho * s); return np.arccos(np.clip(cosv, -1, 1)) / math.pi
FT = frac(RN[:, None, None], SC[None, :, None], PM[None, None, :])          # (R, s, rho)
FP = (SC[None, :] < RN[:, None]).astype(float)                              # point part
def cyl_on(M3fun, grid): return cyl_from_M3(M3fun, grid)
def nb_esd(n, M3list):
    """n: (s, m) per-lens excess counts; M3list: per neighbour-mass M3 functions. Returns ESD at RR."""
    M2tot = np.zeros(len(RN))
    for j, M3 in enumerate(M3list):
        if not np.any(n[:, j]): continue
        c = cyl_on(M3, PG); pt = c[0]; dc = np.diff(c)
        Min = pt * FP + np.einsum("rsp,p->rs", FT, dc)                       # (R, s)
        M2tot += Min @ n[:, j]
    e = esd_from_M2(M2tot, RN); return np.interp(np.log(RR), np.log(RN), e)
def offset_esd(M3, s):
    c = cyl_on(M3, PG); pt = c[0]; dc = np.diff(c); Ft = frac(RN[:, None], s, PM[None, :])
    Min = pt * (RN > s) + Ft @ dc; e = esd_from_M2(Min, RN); return np.interp(np.log(RR), np.log(RN), e)
# ---------------- two-halo (a2): EH no-wiggle P(k), Tinker 2010 bias
Q15 = json.load(open(os.path.join(REPO, "closure_2026_11_06", "QX15_cmb_primary_likelihood", "qx15.json")))
def eh_setup(f):
    th = Q15["footings"][f]["main"]["theta"]; h = float(Q15["footings"][f]["main"]["h"]); ob, od = th["omega_b"], th["omega_d"]; om = ob + od
    Om = om / h ** 2; As = math.exp(th["lnAs1e10"]) * 1e-10; ns = th["n_s"]; Tcmb = 2.7255; th27 = Tcmb / 2.7
    s = 44.5 * math.log(9.83 / om) / math.sqrt(1 + 10 * ob ** 0.75); fb = ob / om
    aG = 1 - 0.328 * math.log(431 * om) * fb + 0.38 * math.log(22.3 * om) * fb ** 2
    k = np.geomspace(1e-5, 300.0, 6000)                                         # 1/Mpc
    q0 = k * th27 ** 2 / om                                                     # k in 1/Mpc: q = k Theta^2 / (Om h^2)
    Gam = om * (aG + (1 - aG) / (1 + (0.43 * k * s) ** 4)); q = k * th27 ** 2 / Gam
    L0 = np.log(2 * math.e + 1.8 * q); C0 = 14.2 + 731 / (1 + 62.5 * q); T = L0 / (L0 + C0 * q * q)
    # growth D(a), normalised D = a in matter domination
    def E(a): return np.sqrt(Om / np.asarray(a, float) ** 3 + 1 - Om)
    aa = np.linspace(1e-4, 1, 20001)
    def Dg(a):
        x = aa[aa <= a]; return float(2.5 * Om * E(a) * np.trapz(1 / (x * E(x)) ** 3, x))
    H0s = 100 * h / 2.99792458e5                                                # 1/Mpc
    D2 = 4 / 25 * As * (k / 0.05) ** (ns - 1) * (k / H0s) ** 4 * T ** 2 / Om ** 2
    Pk0 = 2 * math.pi ** 2 * D2 / k ** 3                                        # at D = 1 (multiply by D(z)^2)
    return dict(k=k, Pk0=Pk0, Dg=Dg, Om=Om, h=h)
EH = {f: eh_setup(f) for f in FOOTS}
def sigR(f, R, z):
    e = EH[f]; k = e["k"]; x = k * R; W = 3 * (np.sin(x) - x * np.cos(x)) / x ** 3; D = e["Dg"](1 / (1 + z))
    return math.sqrt(np.trapz(k ** 3 * e["Pk0"] * D ** 2 * W ** 2 / (2 * math.pi ** 2), np.log(k)))
SIG8 = {f: sigR(f, 8 / EH[f]["h"], 0.0) for f in FOOTS}
P("sigma_8 from A_s (EH no-wiggle): " + ", ".join(f"{f} {v:.4f}" for f, v in SIG8.items()))
def xi_tab(f, z):
    e = EH[f]; k = e["k"]; D = e["Dg"](1 / (1 + z)); r = np.geomspace(0.01, 300.0, 500)
    Pk = e["Pk0"] * D ** 2 * np.exp(-(k / 50.0) ** 2)
    xi = np.array([np.trapz(k ** 3 * Pk * np.sinc(k * rr / math.pi) / (2 * math.pi ** 2), np.log(k)) for rr in r]); return r, xi
XI = {}
def tinker_b(f, Mh, z):
    rho_m = OM * rhoc(0.0)                                                      # comoving Msun/Mpc^3 (H0 70 units for mass)
    R = (3 * Mh / (4 * math.pi * rho_m)) ** (1 / 3); nu = 1.686 / sigR(f, R, z); y = math.log10(200.0); dc = 1.686
    A = 1 + 0.24 * y * math.exp(-(4 / y) ** 4); a = 0.44 * y - 0.88; B = 0.183; b = 1.5; C = 0.019 + 0.107 * y + 0.19 * math.exp(-(4 / y) ** 4); c = 2.4
    return 1 - A * nu ** a / (nu ** a + dc ** a) + B * nu ** b + C * nu ** c
def esd_2h(f, z, bias, r_ex):
    key = (f, round(z, 3))
    if key not in XI: XI[key] = xi_tab(f, z)
    r_c, xi = XI[key]; rho_m = OM * rhoc(0.0) * (1 + z) ** 3                    # physical
    los = np.geomspace(1e-4, 100.0, 1500); Rg = RN
    rr = np.sqrt(Rg[:, None] ** 2 + los[None, :] ** 2)
    xx = np.interp(np.log(rr * (1 + z)), np.log(r_c), xi, left=xi[0], right=0.0) * (rr > r_ex)
    Sig = 2 * np.trapz(xx, los, axis=1) * bias * rho_m                          # Msun/Mpc^2
    lr = np.log(Rg); cum = np.concatenate([[0.0], np.cumsum(0.5 * (Sig[1:] * Rg[1:] ** 2 + Sig[:-1] * Rg[:-1] ** 2) * np.diff(lr))]) * 2 * math.pi
    cum += math.pi * Rg[0] ** 2 * Sig[0]
    e = (cum / (math.pi * Rg ** 2) - Sig) / 1e12; return np.interp(np.log(RR), np.log(Rg), e)
# ---------------- stacked models with corrections
FIMF = {"none": 0.0, "central": 0.15, "top": 0.24}
def lens_stack(fun, b, dall, dimf):
    """fun(log Mgal, log M*) -> ESD at RR. Stack over the bin's (Mgal, M*) histograms by type."""
    tot = np.zeros(len(RR))
    for t in (0, 1):
        wg, ws = b["h"][t]; sh = dall + (dimf if t == 1 else 0.0)
        for j in np.where(wg > 0)[0]:
            # M* paired with Mgal through the record's gas formula
            lg = HC[j] + sh; tot += wg[j] * fun(lg)
    return tot
_cache = {}
def cached(key, fn):
    if key not in _cache: _cache[key] = fn()
    return _cache[key]
def lens_fun(model, f, z_b, k, sup="S1", mult=1.0, t1=False):
    def fun(lg):
        Mg = 10 ** lg
        if model == "B": key = ("B", f, k, sup, mult, t1, round(lg, 4)); return cached(key, lambda: esd_at(M3_formB(f, Mg, 0.3, k, sup, mult, t1)))
        if model == "A": key = ("A", f, round(lg, 4)); return cached(key, lambda: esd_at(M3_formA(f, Mg)))
        key = ("L", round(z_b, 3), round(lg, 4)); return cached(key, lambda: esd_at(M3_lcdm(mstar_of_mgal(Mg), z_b)))
    return fun
def nb_M3list(model, f, k, z_b, dnb, sup="S1", mult=1.0):
    out = []
    for m in MJ:
        Mg = m * 10 ** dnb
        if model == "B": out.append(M3_formB(f, Mg, 0.3, k, sup, mult))
        elif model == "A": out.append(M3_formA(f, Mg))
        else: out.append(M3_lcdm(mstar_of_mgal(Mg), z_b))
    return out
def host_M3(model, f, k, z_b, Mg, sup="S1", mult=1.0):
    if model == "B": return M3_formB(f, Mg, 0.3, k, sup, mult)
    if model == "A": return M3_formA(f, Mg)
    return M3_lcdm(mstar_of_mgal(Mg), z_b)
def components(model, f, k, cmode, sup="S1", mult=1.0):
    """per bin: base stack, a1 neighbour term, a2 two-halo (+T1 for B), host term (per unit c_F). cmode: none / central / top."""
    dall = 0.0 if cmode == "none" else 0.095; dimf = FIMF[cmode] if cmode != "none" else 0.0
    key = ("comp", model, f, k, cmode, sup, mult)
    if key in _cache: return _cache[key]
    res = []
    for b in BINS:
        base = lens_stack(lens_fun(model, f, b["z"], k, sup, mult), b, dall, dimf)
        dnb = dall + 0.5 * dimf
        a1 = nb_esd(NCNT[BINS.index(b)], nb_M3list(model, f, k, b["z"], dnb, sup, mult))
        if model == "B":
            t1 = lens_stack(lens_fun("B", f, b["z"], k, sup, mult, t1=True), b, dall, dimf) - base
        else: t1 = np.zeros(len(RR))
        lgm = b["lmG_med"] + dall + b["fe"] * dimf; Mg = 10 ** lgm
        Mst = mstar_of_mgal(Mg); lMh = mh_of_mstar(Mst, b["z"]); Mh = 10 ** lMh; bias = tinker_b(f, Mh, b["z"])
        if model == "L": rex = nfw_pars(Mh, b["z"])[1]
        elif model == "B": rex = rowv(f, 0.3, k, "x_ta", lgm) * rM_Mpc(Mg, A0[f])
        else: rex = None
        a2 = esd_2h(f, b["z"], bias, rex) if rex is not None else np.zeros(len(RR))
        Rh = min(3.0, math.sqrt(G * Mg * MS / 1e-15) / MPC); host = offset_esd(host_M3(model, f, k, b["z"], 3 * Mg, sup, mult), 0.68 * Rh)
        res.append(dict(base=base, a1=a1, a2=a2, t1=t1, host=host, bias=bias, rex=rex, Mh=Mh))
    _cache[key] = res; return res
def assemble(comp, a="a1", cF=0.013, nb_scale=1.0):
    out = []
    for c in comp:
        m = c["base"].copy()
        if a == "a1": m += nb_scale * c["a1"]
        elif a == "a2": m += c["a2"] + c["t1"]
        elif a == "a2only": m += c["a2"]
        m += cF * c["host"]; out.append(m)
    return np.concatenate(out)
# ---------------- known answers
KA = {}
src = open(os.path.join(REPO, "closure_2026_11_06", "QX5_cluster_terms", "qx5.py")).read(); cut = src.index("XC, SP, EL, LE, GR = ")
NS = {"__file__": os.path.join(REPO, "closure_2026_11_06", "QX5_cluster_terms", "qx5.py"), "__name__": "qx5_lib"}; _a = sys.argv; sys.argv = [NS["__file__"]]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:cut], "qx5_lib", "exec"), NS)
sys.argv = _a; LE = NS["lensing"](); G5 = NS["G"]; MS5 = NS["MS"]
def ka_stat(f, Sfun):
    sh = []
    for p in LE:
        Mb = p["Mb"]; R = math.sqrt(G5 * Mb / p["gbar"]); x = R / math.sqrt(G5 * Mb / A0[f]); S = Sfun(math.log10(Mb / MS5))
        sh.append(math.log10((1 + min(float(Xlaw(x)), S)) / (1 + float(Xlaw(x)))))
    return float(np.max(np.abs(sh))), len(sh)
ka1 = {f: ka_stat(f, lambda lM: 10.82)[0] for f in FOOTS}
KA["KA1"] = dict(vals=ka1, ref={"canonical": 1.34, "alt": 1.39}, pass_=all(abs(ka1[f] - r) <= 0.01 for f, r in (("canonical", 1.34), ("alt", 1.39))))
ka2 = {f: {f"z{z}|k{k}": ka_stat(f, lambda lM, z=z, k=k: S_of(f, lM, z, k))[0] for z in (0.0, 0.3) for k in (2, 3)} for f in FOOTS}
r2 = {"canonical": (1.40, 1.49), "alt": (1.44, 1.53)}
KA["KA2"] = dict(vals=ka2, ref=r2, n=len(LE), pass_=all(abs(min(ka2[f]["z0.3|k2"], ka2[f]["z0.3|k3"]) - r2[f][0]) <= 0.01 and abs(max(ka2[f]["z0.3|k2"], ka2[f]["z0.3|k3"]) - r2[f][1]) <= 0.01 for f in FOOTS))
P(f"KA1 PD1 P2 (S 10.82, {len(LE)} pts): {ka1['canonical']:.3f} / {ka1['alt']:.3f} vs 1.34 / 1.39 -> {'PASS' if KA['KA1']['pass_'] else 'FAIL'}")
P("KA2 NDT1 T0 S1: " + "; ".join(f"{f} " + ", ".join(f"{kk} {v:.3f}" for kk, v in ka2[f].items()) for f in FOOTS) + f" -> {'PASS' if KA['KA2']['pass_'] else 'FAIL'}")
ka3 = max(float(np.max(np.abs(esd_at(M3_formB(f, 10 ** 10.7, 0.3, 2, "inf")) / esd_at(M3_formA(f, 10 ** 10.7)) - 1))) for f in FOOTS)
KA["KA3"] = dict(max_rel=ka3, pass_=bool(ka3 < 1e-6)); P(f"KA3 S = inf vs form A: max rel {ka3:.1e} -> {'PASS' if KA['KA3']['pass_'] else 'FAIL'}")
sel = (RR >= 0.5)
pm = esd_at(lambda r: np.full_like(np.asarray(r, float), 1e12)); pm_ref = 1e12 / (math.pi * (RR * 1e6) ** 2)
Mb = 10 ** 10.9; v4 = G * Mb * MS * A0["canonical"]; sis_ref = math.sqrt(v4) / (4 * G * RR * MPC) / (MS / PC ** 2)
law = esd_at(M3_formA("canonical", Mb)); pt_ = esd_at(lambda r: np.full_like(np.asarray(r, float), Mb))
ka4 = dict(point=float(np.max(np.abs(pm[sel] / pm_ref[sel] - 1))), sis=float(np.max(np.abs((law[sel] - pt_[sel]) / sis_ref[sel] - 1))))
ka4["sis_with_half_offset"] = float(np.max(np.abs((law[sel] - pt_[sel]) / (sis_ref[sel] - Mb / (2 * math.pi * (RR[sel] * 1e6) ** 2)) - 1)))   # AMENDMENTS A1 (pre-number)
KA["KA4"] = dict(ka4, frozen_pass=bool(ka4["point"] < 0.01 and ka4["sis"] < 0.01), pass_=bool(ka4["point"] < 0.01 and ka4["sis_with_half_offset"] < 0.01)); P(f"KA4 point mass {ka4['point']:.2e}, deep-law SIS {ka4['sis']:.2e} (frozen reference: {'PASS' if KA['KA4']['frozen_pass'] else 'FAIL'}); with the far-field -M_b/2 term (A1) {ka4['sis_with_half_offset']:.2e} -> {'PASS' if KA['KA4']['pass_'] else 'FAIL'}")
nn = np.zeros((len(SC), len(MJ))); js = int(np.argmin(abs(SC - 0.5))); nn[js, 0] = 1.0
e5 = nb_esd(nn, [lambda r: np.full_like(np.asarray(r, float), 1e12)] + [None] * (len(MJ) - 1)); ref5 = 1e12 / (math.pi * (RR * 1e6) ** 2)
far = RR >= 0.7; near = RR <= 0.35
ka5 = dict(s=float(SC[js]), far=float(np.max(np.abs(e5[far] / ref5[far] - 1))), near=float(np.max(np.abs(e5[near]) / ref5[near])))
KA["KA5"] = dict(ka5, pass_=bool(ka5["far"] < 0.01 and ka5["near"] < 0.01)); P(f"KA5 point neighbour at s {ka5['s']:.3f}: far {ka5['far']:.2e}, near {ka5['near']:.2e} -> {'PASS' if KA['KA5']['pass_'] else 'FAIL'}")
# KA6 reported: NFW vs Wright & Brainerd (untruncated)
def wb(R, rs, dc_rhoc):
    x = R / rs; out = []
    for xi in x:
        if xi < 1: g = 8 * math.atanh(math.sqrt((1 - xi) / (1 + xi))) / (xi ** 2 * math.sqrt(1 - xi ** 2)) + 4 / xi ** 2 * math.log(xi / 2) - 2 / (xi ** 2 - 1) + 4 * math.atanh(math.sqrt((1 - xi) / (1 + xi))) / ((xi ** 2 - 1) * math.sqrt(1 - xi ** 2))
        else: g = 8 * math.atan(math.sqrt((xi - 1) / (1 + xi))) / (xi ** 2 * math.sqrt(xi ** 2 - 1)) + 4 / xi ** 2 * math.log(xi / 2) - 2 / (xi ** 2 - 1) + 4 * math.atan(math.sqrt((xi - 1) / (1 + xi))) / ((xi ** 2 - 1) ** 1.5)
        out.append(rs * dc_rhoc * g)
    return np.array(out) / 1e12
Mh = 1e12; c, R200 = nfw_pars(Mh, 0.3); rs = R200 / c; mn = lambda y: np.log1p(y) - y / (1 + y); dch = 200 / 3 * c ** 3 / mn(c) * rhoc(0.3)
nfw_full = esd_at(lambda r: Mh * mn(np.asarray(r) / rs) / mn(c)); wbv = wb(RR, rs, dch)
KA["KA6"] = dict(sigma8=SIG8, nfw_wb_max_rel=float(np.max(np.abs(nfw_full[RR <= 2.0] / wbv[RR <= 2.0] - 1))))
P(f"KA6 (reported) NFW vs Wright-Brainerd (R <= 2 Mpc, untruncated to 100 Mpc) max rel {KA['KA6']['nfw_wb_max_rel']:.3f}")
KA_OK = all(KA[k]["pass_"] for k in ("KA1", "KA2", "KA3", "KA4", "KA5"))
P(f"KA1-KA5 all pass: {KA_OK}  [{time.time() - T0:.0f} s]")
if len(sys.argv) > 1 and sys.argv[1] == "KAONLY":
    json.dump(KA, open(os.path.join(HERE, "krr1_ka.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "krr1_ka.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(0)
# ---------------- graded runs
RES = dict(lane="KRR1", criteria_sha256=open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0], KA=KA, runs={}, words={}, data=dict(R=RR.tolist(), esd=DD.tolist(), err=ED.tolist()))
def show(tag, model_vec, g):
    P(f"  {tag}: " + " ".join(f"{gg} {g[gg]['logA']:+.3f}({g[gg]['nsig']:+.1f}s){'' if g[gg]['pass_'] else '*'}" for gg in GROUPS) + f" | chi2 {g['chi2']:.1f}/{g['n']} p {g['p']:.2g} -> {'PASS' if g['pass_'] else 'FAIL'}")
def corner_set(model, f, k, sup="S1", mult=1.0):
    cc = {cm: components(model, f, k, cm, sup, mult) for cm in ("none", "central", "top")}
    out = {}
    out["UNCORRECTED"] = assemble(cc["none"], a=None, cF=0.0)
    out["a1 only"] = assemble(cc["none"], a="a1", cF=0.0)
    out["b only"] = assemble(cc["none"], a=None, cF=0.013)
    out["c only"] = assemble(cc["central"], a=None, cF=0.0)
    out["CENTRAL"] = assemble(cc["central"], a="a1", cF=0.013)
    out["CENTRAL minus a1"] = assemble(cc["central"], a=None, cF=0.013)
    out["CENTRAL minus b"] = assemble(cc["central"], a="a1", cF=0.0)
    out["CENTRAL minus c"] = assemble(cc["none"], a="a1", cF=0.013)
    if model == "A":
        out["CENTRAL NFS1 (-0.20 x linear)"] = assemble(cc["central"], a="a1", cF=0.013, nb_scale=-0.20)
    # favourable: per correction the end that raises the G3M model
    g3 = GIDX["G3M"]; best = None
    for cm in ("none", "top"):
        for a in (("a1", "a2") if model != "A" else ("a1",)):
            for cF in (0.005, 0.024):
                for sc in ((1.0,) if model != "A" else (1.0, -0.20)):
                    v = assemble(cc[cm], a=a, cF=cF, nb_scale=sc)
                    if best is None or v[g3].sum() > best[0]: best = (float(v[g3].sum()), v, dict(c=cm, a=a, cF=cF, nb_scale=sc))
    out["FAVOURABLE"] = best[1]; out["_fav_choice"] = best[2]
    if model == "B": out["a2 only (no T1), central c"] = assemble(cc["central"], a="a2only", cF=0.013); out["a2 + T1, central c"] = assemble(cc["central"], a="a2", cF=0.013)
    if model == "L": out["a2 (two-halo), central c"] = assemble(cc["central"], a="a2only", cF=0.013)
    return out, cc
def run(model, f, k, sup="S1", mult=1.0, label=None):
    tag = label or f"{model}|{f}|k{k}|{sup}|x{mult}"; P(f"[{tag}]"); outs, cc = corner_set(model, f, k, sup, mult); r = {}
    for name, v in outs.items():
        if name.startswith("_"): continue
        g = grade(v); r[name] = dict(grade=g, model=v.tolist()); show(name, v, g)
    r["fav_choice"] = outs["_fav_choice"]; P(f"  favourable choice {outs['_fav_choice']}")
    r["bias"] = [c["bias"] for c in cc["central"]]; r["r_ex_Mpc"] = [c["rex"] for c in cc["central"]]
    RES["runs"][tag] = r; return r
for f in FOOTS:
    for k in (2, 3): run("B", f, k)
    run("A", f, 2, label=f"A|{f}")
    P(f"  [{time.time() - T0:.0f} s]")
run("L", "canonical", 2, label="L|canonical")
run("L", "alt", 2, label="L|alt")
for f in FOOTS:
    for sup in ("S2", "S3"): run("B", f, 2, sup)
# per-bin, per-radius ratios (data / model) at CENTRAL and UNCORRECTED for the report
def ratios(v): return (DD / v.reshape(4, 15))
RES["per_bin"] = {}
for tag in [t for t in RES["runs"] if t.startswith("B|") and t.endswith("S1|x1.0")] + ["A|canonical", "A|alt", "L|canonical"]:
    RES["per_bin"][tag] = {nm: ratios(np.array(RES["runs"][tag][nm]["model"])).tolist() for nm in ("UNCORRECTED", "CENTRAL", "FAVOURABLE")}
P("data / model, form B canonical k2 (rows = mass bins; cols R 0.089 0.164 0.304 1.037 1.915 2.604):")
for nm in ("UNCORRECTED", "CENTRAL", "FAVOURABLE"):
    q = np.array(RES["per_bin"]["B|canonical|k2|S1|x1.0"][nm]); cols = [3, 5, 7, 11, 13, 14]
    P(f"  {nm}: " + " | ".join(" ".join(f"{q[b, c]:.2f}" for c in cols) for b in range(4)))
# ---------------- MUTATE
MU = {}
for f in FOOTS:
    base = RES["runs"][f"B|{f}|k2|S1|x1.0"]
    c0 = base["CENTRAL"]["grade"]; cm1 = base["CENTRAL minus a1"]["grade"]
    MU[f"MU1|{f}"] = dict(dG3M=cm1["G3M"]["logA"] - c0["G3M"]["logA"], bites=bool(abs(cm1["G3M"]["logA"] - c0["G3M"]["logA"]) >= 0.02))
    h = run("B", f, 2, "S1", 0.5)
    MU[f"MU2|{f}"] = dict(dG300=h["CENTRAL"]["grade"]["G300"]["logA"] - c0["G300"]["logA"], dG3M=h["CENTRAL"]["grade"]["G3M"]["logA"] - c0["G3M"]["logA"])
    MU[f"MU2|{f}"]["bites"] = bool(MU[f"MU2|{f}"]["dG300"] >= 0.05 and MU[f"MU2|{f}"]["dG3M"] >= 0.05)
    mB = np.array(base["CENTRAL"]["model"]); gp = grade(mB, data=mB)
    mA = np.array(RES["runs"][f"A|{f}"]["CENTRAL"]["model"]); gA = grade(mB, data=mA)
    MU[f"MU4|{f}"] = dict(plant_self_pass=gp["pass_"], max_dev=max(abs(gp[g]["A"] - 1) for g in GROUPS), plantA_on_B_fails=not gA["pass_"],
                          plantA_logA={g: gA[g]["logA"] for g in GROUPS})
    MU[f"MU4|{f}"]["bites"] = bool(gp["pass_"] and MU[f"MU4|{f}"]["max_dev"] < 1e-6 and MU[f"MU4|{f}"]["plantA_on_B_fails"])
    P(f"MU1 {f}: G3M moves {MU[f'MU1|{f}']['dG3M']:+.3f} dex -> {'BITES' if MU[f'MU1|{f}']['bites'] else 'DOES NOT BITE'}; MU2 supply x0.5: G300 {MU[f'MU2|{f}']['dG300']:+.3f}, "
      f"G3M {MU[f'MU2|{f}']['dG3M']:+.3f} -> {'BITES' if MU[f'MU2|{f}']['bites'] else 'DOES NOT BITE'}; MU4 self-plant pass {gp['pass_']} (dev {MU[f'MU4|{f}']['max_dev']:.1e}), "
      f"form-A plant fails B {MU[f'MU4|{f}']['plantA_on_B_fails']} -> {'BITES' if MU[f'MU4|{f}']['bites'] else 'DOES NOT BITE'}")
RES["MUTATE"] = MU
# ---------------- words
def word_B(f):
    if not KA_OK: return "NO VERDICT"
    cen = [RES["runs"][f"B|{f}|k{k}|S1|x1.0"]["CENTRAL"]["grade"]["pass_"] for k in (2, 3)]
    fav = [RES["runs"][f"B|{f}|k{k}|S1|x1.0"]["FAVOURABLE"]["grade"]["pass_"] for k in (2, 3)]
    if all(cen): return "TRUNCATION PASSES KiDS AFTER CORRECTIONS"
    if any(cen) or any(fav): return "NOT SEPARATED"
    return "STILL FAILS"
def word_gen(tag):
    r = RES["runs"][tag]
    if r["CENTRAL"]["grade"]["pass_"]: return "PASSES"
    if r["FAVOURABLE"]["grade"]["pass_"]: return "NOT SEPARATED"
    return "FAILS"
for f in FOOTS:
    w = word_B(f); worst = {}
    for k in (2, 3):
        for cn in ("UNCORRECTED", "CENTRAL", "FAVOURABLE"):
            g = RES["runs"][f"B|{f}|k{k}|S1|x1.0"][cn]["grade"]; worst[f"k{k}|{cn}"] = min((g[gg]["nsig"], gg, g[gg]["logA"]) for gg in GROUPS if True)
    carry = {}
    if w == "TRUNCATION PASSES KiDS AFTER CORRECTIONS":
        for rm in ("a1", "b", "c"): carry[rm] = [not RES["runs"][f"B|{f}|k{k}|S1|x1.0"][f"CENTRAL minus {rm}"]["grade"]["pass_"] for k in (2, 3)]
    RES["words"][f"formB|{f}"] = dict(word=w, carriers=carry)
    RES["words"][f"formA|{f}"] = word_gen(f"A|{f}"); RES["words"][f"LCDM|{f}"] = word_gen(f"L|{f}")
    P(f"WORD {f}: form B {w}; form A (reference) {RES['words'][f'formA|{f}']}; LCDM {RES['words'][f'LCDM|{f}']}")
RES["seconds"] = round(time.time() - T0, 1); RES["log"] = LOG
P(f"done [{RES['seconds']} s]")
json.dump(RES, open(os.path.join(HERE, "krr1.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
open(os.path.join(HERE, "krr1.out"), "w").write("\n".join(LOG) + "\n")
