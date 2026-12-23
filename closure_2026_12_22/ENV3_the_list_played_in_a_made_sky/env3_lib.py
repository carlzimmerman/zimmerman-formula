"""ENV3 main program, shared parts: names, ranges, distances (read only from ENV2's and NWT32's libraries), halo profiles with a soft edge, the table of a halo seen off-centre, the pair sum.
Lengths in the box are comoving Mpc with H0 70 (250/0.70 Mpc a side), halo masses Msun with h 0.70. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, time, ctypes, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); W = os.environ.get("ENV3_SCRATCH", os.path.join(HERE, "cache")); W2 = os.environ.setdefault("ENV2_SCRATCH", W)
sys.dont_write_bytecode = True; sys.path.insert(0, os.path.join(REPO, "closure_2026_12_22", "ENV2_are_the_gate_lenses_alone")); import env2_lib as E2
from env2_lib import np, NW, EXT, LR, OM, H0, CK, CHI, EZ, DA, DLUM, EDGE, RC, NR, LB, NBIN, RANGES, RIX, cb, D2R, unit, shift, Q32
class Out(E2.Out):
    def save(s, res=None):
        s(f"[{time.time() - s.t:.0f} s]"); open(os.path.join(HERE, s.n + ".out"), "w").write("\n".join(s.L) + "\n")
        if res is not None: json.dump(res, open(os.path.join(HERE, s.n + ".json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
KN = list(RANGES); h = .70; BOX = 250 / h; AEXP = .842842; ZB = 1 / AEXP - 1; OMB = .307; RHO0 = 2.7754e11 * h * h                    # critical density of today, Msun/Mpc^3
E2B = OMB * (1 + ZB) ** 3 + 1 - OMB; _x = OMB * (1 + ZB) ** 3 / E2B - 1; DVIR = 18 * np.pi ** 2 + 82 * _x - 39 * _x ** 2; VIR0 = DVIR * E2B / (1 + ZB) ** 3; RC3 = RHO0 * E2B / (1 + ZB) ** 3; RM3 = RHO0 * OMB       # comoving densities at the box's time: critical, matter
mu = lambda x: np.log1p(x) - x / (1 + x)
_B = np.load(os.path.join(NW, "NWT31R_blind_review", "cache", "bias.npz")); KAP = 1 + (1 - float(_B["fb"])) / float(_B["low"])
def _m2(Mv, cf):
    """M200 critical and its concentration for a halo of virial mass Mv"""
    M = .85 * Mv
    for _ in range(40):
        c = cf * 5.71 * (M / (2e12 / .7)) ** -.084 * (1 + ZB) ** -.47; x = np.geomspace(.9, 3, 500); R2 = (3 * M / (800 * np.pi * RC3)) ** (1 / 3); m = M * mu(c * x) / mu(c); d = m / (4 * np.pi / 3 * (x * R2) ** 3) / RC3; M *= Mv / np.interp(-DVIR, -d, m)
    return M, c
def halo(Mv, cf=1.):
    """soft edge as NWT31R (Diemer and Kravtsov 2014): NFW times (1 + (r/rt)^4)^-2, rt = (1.9 - 0.18 nu) R200m. -> rs, rho_s, rt, M200c, in comoving Mpc and Msun"""
    M, c = _m2(Mv, cf); R2 = (3 * M / (800 * np.pi * RC3)) ** (1 / 3); rs = R2 / c; x = np.geomspace(.9, 4, 500); R200m = R2 * np.interp(-200, -(M * mu(c * x) / mu(c) / (4 * np.pi / 3 * (x * R2) ** 3) / RM3), x)
    nu = np.interp(np.log10(M), [11, 11.5, 12, 12.5, 13, 13.5, 14, 14.5], [.68, .76, .86, 1., 1.2, 1.48, 1.85, 2.35]); return rs, M / (4 * np.pi * rs ** 3 * mu(c)), (1.9 - .18 * nu) * R200m, M
rho = lambda r, p: p[1] / ((r / p[0]) * (1 + r / p[0]) ** 2) * (1 + (r / p[2]) ** 4) ** -2
def m3(r, p):
    """mass inside a sphere r, comoving Mpc"""
    g = np.geomspace(1e-5, 40, 6000); f = 4 * np.pi * g ** 3 * rho(g, p); m = np.r_[0, np.cumsum(.5 * (f[1:] + f[:-1]) * np.diff(np.log(g)))] + f[0] / 2; return np.interp(r, g, m)
SG = np.geomspace(1e-5, 40, 900)
def sigma(p):
    """surface density on SG, by integrating along the sight line"""
    t = np.linspace(0, 1, 401)[None]; l = np.sinh(t * np.arcsinh(60 / SG[:, None])) * SG[:, None]; f = rho(np.hypot(SG[:, None], l), p); return np.sum((f[:, 1:] + f[:, :-1]) * np.diff(l, axis=1), 1)
# table: ring-mean excess surface density round a point at distance d from the halo's centre. ln R in steps of a sixteenth of a ring
RS = 16; ST = np.log(100) / 15 / RS; LR0 = np.log(.02); NLR = 340; LD0 = np.log(.002); SD = .01; NLD = 941; MG = np.arange(9.0, 15.61, .05)          # log Mvir, Msun
def table(cf=1., point=False):
    f_ = os.path.join(W, f"tab_{'point' if point else cf}.npy"); fr = f_.replace("tab_", "reach_")
    if os.path.exists(f_) and os.path.exists(fr): return np.load(f_), np.load(fr)
    n, k0 = 1, 120; q = np.exp(LR0 + ST * np.arange(-k0 * n, (NLR + RS) * n + 1) / n); TD = np.exp(LD0 + SD * np.arange(NLD)); lq = np.log(q); s = np.geomspace(1e-5, 40, 3201); sm = np.sqrt(s[1:] * s[:-1]); dM = np.zeros((len(sm) + 1, len(MG))); reach = np.zeros(len(MG))
    for i, lm in enumerate(MG):                                                        # mass of thin rings round the halo's own centre, per Msun
        if point: dM[0, i] = 1.; reach[i] = .02; continue
        p = halo(10 ** lm, cf); f = 2 * np.pi * s ** 2 * np.exp(np.interp(np.log(s), np.log(SG), np.log(np.maximum(sigma(p), 1e-30)))); dM[1:, i] = .5 * (f[1:] + f[:-1]) * np.diff(np.log(s)) / 10 ** lm; dM[0, i] = f[0] / 2 / 10 ** lm; reach[i] = 3 * p[2]
    sm = np.r_[s[0] / 2, sm]; a = q ** 2 / 2; k = k0 * n + n * np.arange(NLR); hi, lo = k + RS // 2 * n, k - RS // 2 * n; A = (a[hi] - a[lo])[:, None, None]; T = np.zeros((len(MG), NLR, NLD), "f4")
    for j in range(0, NLD, 100):
        d = TD[j:j + 100, None]; M = np.zeros((len(q), len(d), len(MG)))               # mass within q of a point at distance d: the part of each thin ring that lies inside, so that no mass is lost however small the halo
        for i, R in enumerate(q): M[i] = (np.arccos(np.clip((sm[None] ** 2 + d ** 2 - R * R) / (2 * sm[None] * d), -1, 1)) / np.pi) @ dM
        c = np.concatenate([np.zeros((1,) + M.shape[1:]), np.cumsum(.5 * (M[1:] + M[:-1]) / np.pi * np.diff(lq)[:, None, None], 0)]); T[:, :, j:j + 100] = (((c[hi] - c[lo]) - (M[hi] - M[lo]) / (2 * np.pi)) / A / 1e12).transpose(2, 0, 1)          # Msun/pc^2 (comoving) for one Msun
    np.save(f_, T); np.save(fr, reach); return T, reach
def lib():
    so = os.path.join(W, "env3_pairs.so"); src = os.path.join(HERE, "env3_pairs.c")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src): t = f"{so}.{os.getpid()}"; subprocess.run(["cc", "-O3", "-ffast-math", "-mcpu=native", "-shared", "-fPIC", "-o", t, src, "-lm"], check=True); os.replace(t, so)
    return ctypes.CDLL(so)
_p = lambda v: v.ctypes.data_as(ctypes.c_void_p)
def pairs(X, r1, own, HX, Mv, wt, T, reach, win=0.):
    """per lens and ring, comoving Msun/pc^2: sum over all halos but `own`. X lens places (n, 3; the last along the sight line), r1: comoving radius of the first ring's centre; HX halo places, Mv their masses, wt weights; win: half depth of the window, 0 for the whole box"""
    n = len(X); T = np.ascontiguousarray(T, "f4"); L = lib(); lr = np.maximum((np.log(np.asarray(r1, float)) - LR0) / ST, 0); assert lr.max() + RS * (NR - 1) < NLR - 1, (lr.min(), lr.max()); order = np.argsort((X[:, 0] // 4) * 1000 + X[:, 1] // 4, kind="stable")
    Xo, zo, lo, oo = np.ascontiguousarray(X[order, :2], "f8"), np.ascontiguousarray(X[order, 2], "f8"), np.ascontiguousarray(lr[order], "f8"), np.ascontiguousarray(own[order], "i8"); res = np.zeros((n, NR))
    mi = np.clip(np.round((np.log10(Mv) - MG[0]) / .05).astype(int), 0, len(MG) - 1)
    for a, b in ((0, 11.), (11., 12.), (12., 13.), (13., 14.), (14., 17.)):
        s = np.flatnonzero((MG[mi] >= a) & (MG[mi] < b) & (wt > 0))
        if not len(s): continue
        re_ = float(reach[mi[s]].max()); nc = max(1, int(BOX / max((6 + re_) / 4, 1.))); hc = BOX / nc; c = np.minimum((HX[s, 0] / hc).astype(int), nc - 1) * nc + np.minimum((HX[s, 1] / hc).astype(int), nc - 1); o = np.argsort(c, kind="stable"); s = s[o]; cell = np.searchsorted(c[o], np.arange(nc * nc + 1)).astype("i8")
        A = [np.ascontiguousarray(v, t) for v, t in ((HX[s, 0], "f8"), (HX[s, 1], "f8"), (HX[s, 2], "f8"), (Mv[s] * wt[s], "f8"), (mi[s], "i4"), (s, "i8"))]
        L.run(ctypes.c_long(n), _p(Xo), _p(zo), _p(lo), _p(oo), *map(_p, A), ctypes.c_double(BOX), ctypes.c_long(nc), _p(cell), ctypes.c_double(re_), ctypes.c_double(win), _p(T), ctypes.c_double(LR0), ctypes.c_double(ST), ctypes.c_double(LD0), ctypes.c_double(SD), ctypes.c_long(NLR), ctypes.c_long(NLD), _p(res))
    out = np.zeros((n, NR)); out[order] = res; return out
def load(n): z = np.load(os.path.join(W, n + ".npz")); return {k: z[k] for k in z.files}
