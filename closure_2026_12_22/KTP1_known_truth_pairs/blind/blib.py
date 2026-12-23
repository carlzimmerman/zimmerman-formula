"""KTP1 blind second program, Python side: loads MGP1's simulated galaxies, calls mover.c, turns a world into P. Not a copy of any ktp1_* file (none was opened). Set WGH1_TREE, MGP1_SCRATCH, OMP_NUM_THREADS=1."""
import os, sys, ctypes as ct, numpy as np; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); OUT = os.path.join(REPO, "_external_data", "ktp1_blind"); sys.path.insert(0, os.environ["WGH1_TREE"])
import mgp1_lib as M1
CV = M1.GYR; h_, OM, OL, A1 = .678, .307, .693, .842842; L = 250 / h_ * 1e3                  # CV: kpc/Gyr per km/s; L comoving kpc
class Par(ct.Structure): _fields_ = [(k, ct.c_double) for k in "L reach G eps mu a0 held sign Om OL H0 grow r1 r2 skin merge".split()]
lib = ct.CDLL(os.environ.get("KTP1B_LIB", os.path.join(OUT, "mover.dylib"))); lib.scale_factor.restype = ct.c_double; lib.scale_factor.argtypes = [ct.POINTER(Par), ct.c_double]
def par(mu=None, foot="canonical", reach=5000., held=0., sign=1., grow=0., merge=0, r1=500., r2=900., skin=400., box=L, om=OM, ol=OL, H0=100 * h_ / 1e3):
    return Par(box, reach, M1.G * CV ** 2, 5., -1. if mu is None else mu, M1.A0[foot] * CV ** 2, held, sign, om, ol, H0 * CV, grow, r1, r2, skin, merge)
def tnow(p): return 2 / (3 * np.sqrt(p.OL) * p.H0) * np.arcsinh(np.sqrt(p.OL / p.Om) * A1 ** 1.5)     # Gyr after the start, at a = 0.842842
def move(x, u, g, p, t0, T, H=.02, ni=5, scheme=1, ton=-1.):
    """x comoving kpc, u = a^2 dx/dt in kpc/Gyr; returns the moved copies, the list of galaxies taken out, counts"""
    x, u = np.ascontiguousarray(x, float).copy(), np.ascontiguousarray(u, float).copy(); n = len(x); dead = np.zeros(n, np.int32); info = np.zeros(4); D = lambda a: np.ascontiguousarray(a, float).ctypes.data_as(ct.POINTER(ct.c_double)); keep = [np.ascontiguousarray(g[k], float) for k in ("M", "Rv", "b", "m6")]
    lib.move(ct.c_int(n), D(x), D(u), *[D(k) for k in keep], ct.byref(p), ct.c_double(t0), ct.c_double(T), ct.c_int(int(round(abs(T) / H))), ct.c_int(ni), ct.c_int(scheme), ct.c_double(ton), dead.ctypes.data_as(ct.POINTER(ct.c_int)), D(info)); return x, u, dead, info
def start(foot="canonical"):
    """the simulated galaxies at a = 0.842842, sorted by place for speed. order: back to the file's order"""
    z = np.load(os.environ["MGP1_SCRATCH"] + "/simbase.npz"); P = (z["P"].astype(float) % 250.); c = (P / 5.5).astype(int); o = np.lexsort((c[:, 2], c[:, 1], c[:, 0])); b = 1.3 * 10 ** z["lm"].astype(float)
    return dict(x=P[o] / h_ * 1e3, u=z["V"].astype(float)[o] * CV * A1, M=z["M"].astype(float)[o], Rv=z["Rv"].astype(float)[o], b=b[o], m6=M1.m6(b, foot)[o], order=o)
def store(name, g, x, u, a, dead):
    n = len(x); X, V = np.empty((n, 3)), np.empty((n, 3)); d = np.empty(n, bool); o = g["order"]; X[o] = x * h_ / 1e3; V[o] = u / a / CV; d[o] = dead > 0; np.savez(f"{OUT}/world_{name}.npz", P=X, V=V, dead=d, a=a)
