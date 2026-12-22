"""BLW1 library: mass models, direct Newton, nodes, and the C kernel (compiled into a temporary folder)."""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import ctypes as ct, hashlib, math, subprocess, sys, tempfile
import numpy as np
from scipy.special import ellipk, ellipe
from scipy.optimize import nnls, lsq_linear
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path[:0] = [HERE, os.path.join(REPO, "closure_2026_11_06/QX8_sparc_exact_field"), os.path.join(REPO, "closure_2026_12_07/SPD1_sparc_primary_distances")]
import windows as W
G = 4.30091e-6; CONV = 1e6 / 3.0857e19; FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; LSTAR = .024; SH = {s: i for i, s in enumerate(W.SHAPES)}
CACHE = os.path.join(tempfile.gettempdir(), "blw1_cache"); os.makedirs(CACHE, exist_ok=True); os.environ["BLW1_CACHE"] = CACHE
def _lib():
    src = os.path.join(HERE, "blw1.c"); so = os.path.join(CACHE, "blw1_" + hashlib.sha256(open(src, "rb").read()).hexdigest()[:12] + ".so")
    if not os.path.exists(so): t = so + f".{os.getpid()}"; subprocess.check_call(["cc", "-O3", "-ffast-math", "-shared", "-fPIC", "-o", t, src, "-lm"]); os.replace(t, so)
    L = ct.CDLL(so); D = ct.POINTER(ct.c_double); d, i, p = ct.c_double, ct.c_int, ct.c_void_p
    L.comp_new.restype = p; L.comp_new.argtypes = [i, i, d, i, D, D, D, d, d, i, d, d, d, d, D, D, i]; L.comp_free.argtypes = [p]; L.comp_mass.restype = d; L.comp_mass.argtypes = [p, i, d, d, d]
    L.pull.argtypes = [i, ct.POINTER(p), i, d, d, i, D, D, D, D, i, D, D, i, D, i, D, d, d, i, d, d, D, d, D]; return L
LIB = _lib(); arr = lambda a: np.ascontiguousarray(a, float); ptr = lambda a: a.ctypes.data_as(ct.POINTER(ct.c_double))
def gl(n, a=0., b=1.): x, w = np.polynomial.legendre.leggauss(n); return a + (b - a) * (x + 1) / 2, w * (b - a) / 2
def panels(e, n): e = np.asarray(e, float); x, w = gl(n); return (e[:-1, None] + np.diff(e)[:, None] * x).ravel(), (np.diff(e)[:, None] * w).ravel()
GXI, GWI = gl(48)
class Comp:
    """kind 0 disc (vt 0 exp, 1 sech^2, 2 two thin layers) or 1 sphere; dens(r) = surface or volume density"""
    def __init__(s, kind, vt, h, dens, rmin, rmax, nr=2000):
        s.kind, s.vt, s.h, s.dens, s.rmin, s.rmax = kind, vt, h, dens, rmin, rmax; e = np.exp(np.linspace(math.log(rmin), math.log(rmax), nr + 1)); x, w = gl(4); r = e[:-1, None] + np.diff(e)[:, None] * x
        f = dens(r) * (2 * np.pi * r if kind == 0 else 4 * np.pi * r * r) * np.diff(e)[:, None] * w; s.m = f.sum(1); s.m[0] += (np.pi * rmin ** 2 if kind == 0 else 4 * np.pi / 3 * rmin ** 3) * float(dens(np.array([rmin]))[0]); s.r = arr(np.sqrt(e[1:] * e[:-1])); s.m = arr(s.m); s.sig = arr(dens(s.r)); s.M = s.m.sum(); s.edges = e
    def table(s, shape, R0, Rlo, Rhi, refine=1.): return LIB.comp_new(s.kind, s.vt, s.h, len(s.r), ptr(s.r), ptr(s.m), ptr(s.sig), s.rmin, s.rmax, SH[shape], R0, Rlo, Rhi, refine, ptr(GXI), ptr(GWI), len(GXI))
# ---- direct Newton
def vert(h, vt, z): z = np.abs(z) / h; return np.exp(-z) / (2 * h) if vt == 0 else 1 / np.cosh(np.minimum(z, 300)) ** 2 / (2 * h)
HE = np.array([0, .003, .01, .03, .1, .3, 1, 2, 4, 8, 16.])
def ring_gR(R, r, h):           # inward pull at (R, 0) of a unit-mass ring at radius r, height h
    a = (R + r) ** 2 + h * h; b = (R - r) ** 2 + h * h; m = 4 * R * r / a; return G / (np.pi * R * np.sqrt(a)) * (ellipk(m) + (R * R - r * r - h * h) / b * ellipe(m))
def newton_annulus(R, dens, a, b, h, vt, extra=()):
    """inward in-plane pull at radius R of the annulus a < r < b with surface density dens(r)"""
    e = {a, b}; q = np.concatenate([R + s * h * HE for s in (1, -1)] + [R * np.array([.02, .05, .1, .2, .35, .5, .65, .8, .9, 1.1, 1.25, 1.5, 2, 3, 5, 8, 15, 30]), np.asarray(extra, float)]); e = np.array(sorted(e | set(q[(q > a) & (q < b)])))
    e = e[np.concatenate([[True], np.diff(e) > 1e-9 * b])]; r, w = panels(e, 5); z, wz = panels(h * HE, 5); return float(np.einsum("i,ij,j->", w * dens(r) * 2 * np.pi * r, ring_gR(R, r[:, None], z[None, :]), 2 * wz * vert(h, vt, z)))
# ---- nodes: R, s, cos(alpha), weight
def nodes_ball(r0, zmin, q=1.):
    n = lambda k: max(2, int(round(k * q))); C, WC = panels([-1, -.6, -.25, -.08, 0, .08, .25, .5, .75, .9, 1], n(4)); up = np.array([.02, .06, .15, .35, .8, 1.6, 3., 5., 7.5]); R, c, w = [], [], []
    for ca, wc in zip(C, WC):
        l = math.log(r0 / (2 * max(abs(ca), .02))); lo = math.log(.02 * zmin); hi = max(l + 7.5, math.log(r0) + 7.5); e = [l + s * u for u in up for s in (1, -1)] + [l, lo, hi, math.log(LSTAR)] + [math.log(r0) + x for x in (-3, -2, -1.3, -.7, -.3, 0, .3, .7, 1.3, 2, 3, 4.5)] + [math.log(zmin) + x for x in (-2, -1, 0, 1)]
        e = np.array(sorted({x for x in e if lo <= x <= hi})); e = e[np.concatenate([[True], np.diff(e) > .004])]; x, wx = panels(e, n(3)); R.append(np.exp(x)); c.append(np.full(len(x), ca)); w.append(wx * wc)
    R, c, w = map(np.concatenate, (R, c, w)); return R, np.ones_like(R), c, w
def nodes_smooth(shape, r0, zmin, q=1.):
    n = lambda k: max(2, int(round(k * q))); C, WC = panels([-1, -.5, 0, .5, .8, .95, 1], n(3)); lo = math.log(.05 * zmin); e = np.array(sorted({lo, math.log(LSTAR), math.log(r0) + 8.} | set(np.arange(math.log(r0) + 3., lo, -.6)) | {math.log(r0) + 5.})); e = e[(e >= lo)]; x, wx = panels(e, n(3)); R = np.exp(x)
    if shape == "gauss": s, ws = panels([0, .7, 1.4, 2.1, 3, 4, 6], n(3)); ws = ws * s ** 3 * np.exp(-s * s / 2)
    else: t, ws = panels(np.array([0, .15, .35, .55, .75, .9, .97, 1]) * math.pi / 2, n(3)); s = np.tan(t); ws = ws * 4 * np.sin(t) ** 3 * np.cos(t)
    A = np.meshgrid(R, s, C, indexing="ij"); B = wx[:, None, None] * ws[None, :, None] * WC[None, None, :]; return A[0].ravel(), A[1].ravel(), A[2].ravel(), B.ravel()
HT = {}
def Htab(shape, mut=False):
    if (shape, mut) not in HT: lu, H = W.table(shape); HT[shape, mut] = (lu, arr((H - 1) * (2 / 3 if mut else 1)))
    return HT[shape, mut]
class Field:
    """window field of a set of components; mix[m][k] = weights"""
    def __init__(s, comps, shape, R0, zmin, Rhi, refine=1., mut=False, foots=FOOT):
        s.sh, s.C, s.mut, s.zmin, s.q = shape, comps, mut, zmin, refine; s.t = [c.table(shape, R0, .04 * zmin, Rhi, refine) for c in comps]; s.a0 = arr([math.log(a / CONV) for a in foots.values()]); s.nf = len(s.a0)
    def pull(s, X, Z, mix, q=None, npsi=None, zmin=None):
        q = q or s.q; r = math.hypot(X, Z); zmin = zmin or s.zmin; nd = nodes_ball(r, zmin, q) if s.sh == "ball" else nodes_smooth(s.sh, r, zmin, q); nd = [arr(a) for a in nd]; n = npsi or int(round((9 if s.sh == "ball" else 6) * q))
        if Z == 0: ps, wp = gl(n, 0, math.pi / 2); wp = 4 * wp
        else: ps, wp = gl(2 * n, 0, math.pi); wp = 2 * wp
        lu, H = Htab(s.sh, s.mut); mix = arr(mix); o = np.zeros((len(mix), 1 + 2 * s.nf, 3)); T = (ct.c_void_p * len(s.t))(*s.t); ps, wp = arr(ps), arr(wp)
        LIB.pull(len(s.t), T, SH[s.sh], X, Z, len(nd[0]), *[ptr(a) for a in nd], n if Z == 0 else 2 * n, ptr(ps), ptr(wp), len(mix), ptr(mix), s.nf, ptr(s.a0), G, W.CW[s.sh], len(H), lu[0], lu[1] - lu[0], ptr(H), LSTAR, ptr(o)); return o
    def close(s):
        for t in s.t: LIB.comp_free(t)
        s.t = []
def nu(y): return .5 + np.sqrt(.25 + 1 / np.maximum(y, 1e-300))
