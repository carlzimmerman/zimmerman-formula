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
# table: ring-mean excess surface density round a point at distance d from the halo's centre. ln R in steps of an eighth of a ring
ST = np.log(100) / 15 / 8; LR0 = np.log(.02); NLR = 170; LD0 = np.log(.002); SD = .04; NLD = 236; MG = np.arange(9.0, 15.61, .05)          # log Mvir, Msun
def table(cf=1., point=False):
    f = os.path.join(W, f"tab_{'point' if point else cf}.npy"); fr = f.replace("tab_", "reach_")
    if os.path.exists(f) and os.path.exists(fr): return np.load(f), np.load(fr)
    n, k0 = 2, 60; q = np.exp(LR0 + ST * np.arange(-k0 * n, (NLR + 5) * n + 1) / n); TD = np.exp(LD0 + SD * np.arange(NLD)); T = np.zeros((len(MG), NLR, NLD), "f4"); reach = np.zeros(len(MG)); lq = np.log(q)         # radii, start well inside
    u = (np.arange(120) + .5) / 120; ph = np.pi * u ** 3; w = 3 * u ** 2 / 120              # angle from the direction of the halo, fine near it
    ld = .5 * np.log(np.clip((q[:, None, None] - TD[None, :, None]) ** 2 + 4 * q[:, None, None] * TD[None, :, None] * np.sin(ph / 2) ** 2, SG[0] ** 2, SG[-1] ** 2)); x = (ld - np.log(SG[0])) / np.log(SG[1] / SG[0]); i0 = np.minimum(x.astype("i4"), len(SG) - 2); fx = (x - i0).astype("f4"); del ld, x
    for i, lm in enumerate(MG):
        p = (1e-4, 10 ** lm / (4 * np.pi * 1e-12 * mu(20)), 2e-3, 10 ** lm) if point else halo(10 ** lm, cf)
        s = np.log(np.maximum(sigma(p), 1e-30)).astype("f4"); S = np.exp(s[i0] * (1 - fx) + s[i0 + 1] * fx) @ w          # azimuthal mean of the surface density at q, for every d
        if point: f_ = None; M = 10 ** lm * (q[:, None] > TD[None]); S = np.zeros_like(S)       # all mass at one place: mass step, ring part added below
        else: f_ = 2 * np.pi * q[:, None] ** 2 * S; M = np.cumsum(np.r_[np.pi * q[0] ** 2 * S[:1], .5 * (f_[1:] + f_[:-1]) * np.diff(lq)[:, None]], 0)
        y = (M / (np.pi * q[:, None] ** 2) - S) * q[:, None] ** 2; c = np.r_[np.zeros((1, NLD)), np.cumsum(.5 * (y[1:] + y[:-1]) * np.diff(lq)[:, None], 0)]; a = q ** 2 / 2; k = k0 * n + n * np.arange(NLR); hi, lo = k + 4 * n, k - 4 * n; A = (a[hi] - a[lo])[:, None]
        t = (c[hi] - c[lo]) / A
        if point: t = t - (M[hi] - M[lo]) / (2 * np.pi * A)
        T[i] = t / 1e12 / 10 ** lm; reach[i] = .02 if point else 3 * p[2]          # Msun/pc^2 (comoving) for one Msun
    np.save(f, T); np.save(fr, reach); return T, reach
def lib():
    so = os.path.join(W, "env3_pairs.so"); src = os.path.join(HERE, "env3_pairs.c")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src): t = f"{so}.{os.getpid()}"; subprocess.run(["cc", "-O3", "-ffast-math", "-mcpu=native", "-shared", "-fPIC", "-o", t, src, "-lm"], check=True); os.replace(t, so)
    return ctypes.CDLL(so)
_p = lambda v: v.ctypes.data_as(ctypes.c_void_p)
def pairs(X, r1, own, HX, Mv, wt, T, reach, win=0.):
    """per lens and ring, comoving Msun/pc^2: sum over all halos but `own`. X lens places (n, 3; the last along the sight line), r1: comoving radius of the first ring's centre; HX halo places, Mv their masses, wt weights; win: half depth of the window, 0 for the whole box"""
    n = len(X); T = np.ascontiguousarray(T, "f4"); L = lib(); lr = np.maximum((np.log(np.asarray(r1, float)) - LR0) / ST, 0); assert lr.max() + 8 * (NR - 1) < NLR - 1, (lr.min(), lr.max()); order = np.argsort((X[:, 0] // 4) * 1000 + X[:, 1] // 4, kind="stable")
    Xo, zo, lo, oo = np.ascontiguousarray(X[order, :2], "f8"), np.ascontiguousarray(X[order, 2], "f8"), np.ascontiguousarray(lr[order], "f8"), np.ascontiguousarray(own[order], "i8"); res = np.zeros((n, NR))
    mi = np.clip(np.round((np.log10(Mv) - MG[0]) / .05).astype(int), 0, len(MG) - 1); rmax = float(np.exp(LR0 + ST * (lr.max() + 8 * (NR - 1) + 4)))
    for a, b in ((0, 11.), (11., 12.), (12., 13.), (13., 14.), (14., 17.)):
        s = np.flatnonzero((MG[mi] >= a) & (MG[mi] < b) & (wt > 0))
        if not len(s): continue
        rr = rmax + float(reach[mi[s]].max()); nc = max(1, int(BOX / max(rr / 3, 1.))); hc = BOX / nc; c = np.minimum((HX[s, 0] / hc).astype(int), nc - 1) * nc + np.minimum((HX[s, 1] / hc).astype(int), nc - 1); o = np.argsort(c, kind="stable"); s = s[o]; cell = np.searchsorted(c[o], np.arange(nc * nc + 1)).astype("i8")
        A = [np.ascontiguousarray(v, t) for v, t in ((HX[s, 0], "f8"), (HX[s, 1], "f8"), (HX[s, 2], "f8"), (Mv[s] * wt[s], "f8"), (mi[s], "i4"), (s, "i8"))]
        L.run(ctypes.c_long(n), _p(Xo), _p(zo), _p(lo), _p(oo), *map(_p, A), ctypes.c_double(BOX), ctypes.c_long(nc), _p(cell), ctypes.c_double(rr), ctypes.c_double(win), _p(T), ctypes.c_double(LD0), ctypes.c_double(SD), ctypes.c_long(NLR), ctypes.c_long(NLD), _p(res))
    out = np.zeros((n, NR)); out[order] = res; return out
def load(n): z = np.load(os.path.join(W, n + ".npz")); return {k: z[k] for k in z.files}
