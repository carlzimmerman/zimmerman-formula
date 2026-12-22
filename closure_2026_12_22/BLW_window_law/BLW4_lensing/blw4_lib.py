#!/usr/bin/env python3
"""BLW4 library: the window law's extra slope, its lone enclosed mass, the pull formula for a round mean slope, and the lensing matrices (read only from NWT29's and NWT31R's caches).
Units: Msun, physical Mpc; pulls as enclosed mass r^2 a / G. MUTATE=1: deep constant of H 3/4 -> 1/2. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import math, sys, json, warnings, numpy as np
warnings.filterwarnings("ignore", message=".*encountered in matmul"); sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); NW = os.path.join(REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory"); CA = os.path.join(HERE, "cache")
MUT = os.environ.get("MUTATE") == "1"
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FEET = tuple(A0); GSI, MS, MPC = 6.6743e-11, 1.98847e30, 3.0856775814913673e22
QU = {f: a * MPC ** 2 / (GSI * MS) for f, a in A0.items()}                                       # a0 r^2/G in Msun, r in Mpc
OB, OM, H0 = .0493, .315, 67.4; RB0 = OB * 3 * (H0 * 1e3 / MPC) ** 2 / (8 * math.pi * GSI) * MPC ** 3 / MS          # mean baryons today, Msun/Mpc^3
rb = lambda z: RB0 * (1 + z) ** 3
Dc = lambda z: (OM * (1 + z) ** 3 + 1 - OM) / (OB * (1 + z) ** 3)
DS = (2., 3., 5.55, 10., 20., 50., 100., 200., 300., "Dc"); XD = os.environ.get("BLWD", ""); XT = "_X" if XD else ""; DS = tuple(float(x) for x in XD.split(",")) if XD else DS; MEM = ("P",) + DS
dval = lambda D, z: 0. if D == "P" else Dc(z) if D == "Dc" else float(D)
name = lambda D: "P" if D == "P" else f"T({D if isinstance(D, str) else format(D, 'g')})"
def h1(u):
    """H - 1; series at large u, where the closed form cancels"""
    u = np.maximum(np.asarray(u, float), 1e-30); s = np.sqrt(u); q = np.sqrt(u + 16); a = -.5 + q / (2 * s) - 4 / (s * q) - 16 / (s * q ** 3)
    if np.any(u > 1e4): b = big(1 / np.maximum(u, 1e4)); a = np.where(u > 1e4, b, a)
    return a * (2 / 3 if MUT else 1.)
def big(e):
    """H - 1 in powers of e = 1/u: with t = 16 e, H = 1/2 + (1+t)^(1/2)/2 - (t/4)(1+t)^(-1/2) - (t^2/16)(1+t)^(-3/2), to t^4"""
    t = 16 * e; B = lambda p: [1., p, p * (p - 1) / 2, p * (p - 1) * (p - 2) / 6, p * (p - 1) * (p - 2) * (p - 3) / 24]; A, C, D = B(.5), B(-.5), B(-1.5)
    c = [.5 * A[i] - (C[i - 1] / 4 if i > 0 else 0) - (D[i - 2] / 16 if i > 1 else 0) - (.5 if i == 0 else 0) for i in range(5)]; return sum(c[i] * t ** i for i in range(1, 5))
def E(M, R, f, D=0., z=0., h=h1):
    """extra slope of the window energy over G: M/(pi R^5) (H - 1), only where the ball is denser than D means"""
    M = np.maximum(M, 0.); e = M / (math.pi * R ** 5) * h(M / (QU[f] * R * R) + 1e-30); return e if D == 0 else np.where(M > D * 4 * math.pi / 3 * R ** 3 * rb(z), e, 0.)
law = lambda M, r, f: .5 * M + np.sqrt(.25 * M * M + M * QU[f] * r * r)
_R = np.geomspace(1e-7, 1e6, 60001); _L = np.log(_R)
def lone(M, r, f, D="P", z=.3, sea=False, h=h1):
    """enclosed lensing mass of a lone point: M + r^2 Int_{r/2} (R^2 - r^2/4) R^-5 M (H - 1) dR; sea: with the even sea of all cosmic baryons in every ball"""
    d = dval(D, z); S = 4 * math.pi / 3 * _R ** 3 * rb(z) if sea else 0.
    e = math.pi * _R ** 5 * (E(M + S, _R, f, d, z, h) - (E(S, _R, f, d, z, h) if sea else 0.)); g3, g5 = e * _R ** -2, e * _R ** -4          # per d ln R
    def tail(g): c = .5 * (g[1:] + g[:-1]) * np.diff(_L); return np.r_[np.cumsum(c[::-1])[::-1], 0.]
    T3, T5 = tail(g3), tail(g5); r = np.asarray(r, float); x = np.log(np.maximum(r / 2, _R[0]))
    return M + r * r * (np.interp(x, _L, T3) - r * r / 4 * np.interp(x, _L, T5))
def far(M, r, f, Rmax=15.):
    """part of a lone point's P pull that comes from balls larger than Rmax"""
    e = math.pi * _R ** 5 * E(M, _R, f); g3, g5 = e * _R ** -2, e * _R ** -4; k = _R >= Rmax; r = np.asarray(r, float); return r * r * (np.trapz(g3[k], _L[k]) - r * r / 4 * np.trapz(g5[k], _L[k]))
# ---- pull formula for a round mean slope w(c, R) (over G), c = distance of the ball's centre: M(r) = -2 pi r^2 Int R^2 dR Int mu w dmu, c^2 = r^2 + R^2 + 2 r R mu
RB = np.geomspace(.015, 15., 57); LRB = np.log(RB); CG = np.r_[0., np.geomspace(.01, 22., 46)]; XC = np.arcsinh(CG / .02); RP = np.geomspace(.01, 10., 45)
_t, _w = np.polynomial.legendre.leggauss(48)
def _look(W, c, k, fk):
    x = np.arcsinh(np.minimum(c, CG[-1]) / .02); i = np.clip(np.searchsorted(XC, x, side="right") - 1, 0, len(XC) - 2); u = np.clip((x - XC[i]) / (XC[i + 1] - XC[i]), 0, 1)
    a = (1 - u) * W[i, k] + u * W[i + 1, k]; b = (1 - u) * W[i, k + 1] + u * W[i + 1, k + 1]; return np.where(c > CG[-1], 0., (1 - fk) * a + fk * b)
def pull(Win, Wall, r=RP, nR=400, Rmax=15.):
    """Win(c, R) counts only for balls that hold the centre (c < R); Wall for all balls. Both on CG x RB, stored as R^4 w (smooth)."""
    l = np.linspace(LRB[0], math.log(Rmax), nR); R = np.exp(l); wl = np.full(nR, l[1] - l[0]); wl[[0, -1]] /= 2; k = np.clip(((l - LRB[0]) / (LRB[1] - LRB[0])).astype(int), 0, len(RB) - 2); fk = (l - LRB[k]) / (LRB[1] - LRB[0]); o = np.zeros(len(r))
    for i, r0 in enumerate(np.atleast_1d(r)):
        s = 0.
        if Win is not None:                                                             # mu from -1 to -r/2R
            hi = -np.minimum(r0 / (2 * R), 1.); mu = (hi[:, None] - 1) / 2 + _t[None] * (hi[:, None] + 1) / 2; c = np.sqrt(np.maximum(r0 ** 2 + R[:, None] ** 2 + 2 * r0 * R[:, None] * mu, 0))
            s = s + ((_look(Win, c, k[:, None], fk[:, None]) * mu * _w).sum(1) * (hi + 1) / 2)
        if Wall is not None:
            mu = (_t[None] + 1) / 2 * np.ones((nR, 1)); cp, cm = (np.sqrt(np.maximum(r0 ** 2 + R[:, None] ** 2 + q * 2 * r0 * R[:, None] * mu, 0)) for q in (1, -1))
            s = s + ((_look(Wall, cp, k[:, None], fk[:, None]) - _look(Wall, cm, k[:, None], fk[:, None])) * mu * _w).sum(1) / 2
        o[i] = -2 * math.pi * r0 ** 2 * (wl * s / R).sum()                              # R^2 dR w = R^3 w dlnR = (R^4 w)/R dlnR
    return o
def toRG(M, RG, end="flat"):
    """correction on RP -> steps on the matrix grid; beyond 10 Mpc held flat, or grown with r"""
    m = np.interp(np.log(RG), np.log(RP), M, left=0.); m = np.where(RG < RP[0], M[0] * (RG / RP[0]) ** 2, m)
    if end == "grow": m = np.where(RG > RP[-1], M[-1] * RG / RP[-1], m)
    return np.diff(m, prepend=0.)
# ---- the lensing matrices
class Lens:
    def __init__(s):
        Z = np.load(os.path.join(NW, "NWT29_joint_lenses", "cache", "response.npz")); s.Z = {k: Z[k] for k in Z.files}; s.RG = s.Z["RG"]; s.RR = s.Z["RR"]; s.IX = s.Z["IX"]; s.P = np.linalg.inv(s.Z["COV"][np.ix_(s.IX, s.IX)]); s.d = s.Z["d"]
        K = np.load(os.path.join(NW, "NWT29_joint_lenses", "cache", "kids.npz")); ii = np.ix_(s.IX, s.IX); s.dR = K["dR"]; s.PR = np.linalg.inv(K["CR"][ii]) * float(K["hart"]); s.inner = [K["INNER"][b] for b in range(4)]; s.CR = K["CR"]
        N = np.load(os.path.join(NW, "NWT31R_blind_review", "cache", "nb_full.npz")); s.NBF = N["NBF"].astype(float); s.lgN = N["lgn"]
        s.st = lambda F, M: np.diff(F(M, s.RG), prepend=0.); s.WL = s.Z["WL"]; s.lgl = s.Z["lgl"]; s.HM = s.Z["HM"]
        DL = os.path.join(REPO, "real_research", "data", "lensing_rar", "lr_lenses.npz"); s.lists = {"stored": DL, "NWT32R": os.path.join(NW, "NWT32R_blind_review", "cache", "lens_pub+0.00.npz")}; s.mix = {k: s.lensmix(p) for k, p in s.lists.items()}
    def lensmix(s, path):
        """the harness's own lens histogram, from a lens file: {mass: weight per bin}, host masses, mean type"""
        L = np.load(path); lm, lg, ty = L["logM"], np.log10(L["Mgal"]), L["typ"]; e = np.arange(8., 12.01, .05); hc = .5 * (e[1:] + e[:-1]); W = {}; HM = []; pullm = []
        for b, (a, c) in enumerate(zip((8.5, 10.3, 10.6, 10.8), (10.3, 10.6, 10.8, 11.))):
            m = (lm >= a) & (lm < c)
            for t in (0, 1):
                h = np.histogram(lg[m & (ty == t)], e)[0] / m.sum()
                for j in np.where(h > 0)[0]: W.setdefault(round(hc[j] + .095 + .15 * t, 4), np.zeros(4))[b] += h[j]
            HM.append(math.log10(3) + np.median(lg[m]) + .095 + .15 * (ty[m] == 1).mean()); pullm.append(np.log10(np.mean(10 ** (lg[m] + .095 + .15 * ty[m]))))
        k = np.array(sorted(W)); return k, np.array([W[x] for x in k]), np.array(HM), pullm
    def krr(s, f, fun, conv="stored", nb="stored", dlg=0., funn=None):
        """60-number model. fun(M, r) lone enclosed mass. nb: stored (inside r_ta bare baryons), full (every neighbour its own pull), none"""
        q = FEET.index(f); Z = s.Z; lg, W, HM, _ = s.mix[conv]; o = np.zeros((4, 15)); funn = funn or fun
        for k, l in enumerate(lg): o += W[k][:, None] * (Z["L15"] @ s.st(fun, 10 ** (l + dlg)))[None]
        for b in range(4): o[b] += Z["HOST"][b] @ s.st(fun, 10 ** (HM[b] + dlg))
        if nb == "stored":
            o += Z["PTA"][q] * 10 ** dlg
            for k, l in enumerate(Z["lgn"]): o += Z["NBA"][q, k] @ s.st(funn, 10 ** (l + dlg))
        if nb == "full":
            for k, l in enumerate(s.lgN):
                if s.NBF[:, k].any(): o += s.NBF[:, k] @ s.st(funn, 10 ** (l + dlg))
        return o.reshape(60)
    def chi(s, m): r = (s.d - m)[s.IX]; return float(r @ s.P @ r)
    def raw(s, m):
        L = []; t = np.zeros(60)
        for b in range(4): i = s.inner[b]; P = np.linalg.inv(s.CR[np.ix_(i, i)]); L.append(float(m[i] @ P @ s.dR[i] / (m[i] @ P @ m[i]))); t[15 * b:15 * b + 15] = s.dR[15 * b:15 * b + 15] - L[b] * m[15 * b:15 * b + 15]
        t = t[s.IX]; return float(t @ s.PR @ t), L
class Li:
    def __init__(s):
        L = np.load(os.path.join(NW, "NWT29_joint_lenses", "cache", "li.npz")); s.L = {k: L[k] for k in L.files}; s.RG = s.L["RG"]; s.ii = s.L["ALL"]; s.d = s.L["D1"]; s.C = s.L["C1"]; s.P = np.linalg.inv(s.C[np.ix_(s.ii, s.ii)]) * (64 - len(s.ii) - 2) / 63; s.R = s.L["Rl"]
    def model(s, fun, dlg=0.):
        L = s.L; st = lambda M: np.diff(fun(M, s.RG), prepend=0.); o = np.zeros(len(s.d))
        for w, u in zip(L["W1_A"], L["u1"]): o += w * (L["TL"] @ st(10 ** (u + dlg))) if w > 0 else 0.
        for w, u, T in zip(L["W2_A"], L["u2"], L["TH"]): o += .013 * w * (T @ st(3 * 10 ** (u + dlg))) if w > 0 else 0.
        return o
    def chi(s, m): r = (s.d - m)[s.ii]; return float(r @ s.P @ r)
    def level(s, m): g = s.L["G1M"]; C = np.linalg.inv(s.C[np.ix_(g, g)]); w = m[g] @ C @ m[g]; return float(m[g] @ C @ s.d[g] / w), float(w ** -.5)
class Say:
    def __init__(s, fn): s.fn = fn; s.o = []; s.ok = True
    def __call__(s, t=""): print(t, flush=True); s.o.append(t)
    def check(s, n, c, t): s.ok &= bool(c); s(f"{'PASS' if c else 'FAIL'}  {n}: {t}")
    def save(s): open(os.path.join(HERE, s.fn), "w").write("\n".join(s.o) + "\n")
