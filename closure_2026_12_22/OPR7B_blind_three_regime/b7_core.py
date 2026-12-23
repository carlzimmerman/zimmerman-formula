"""OPR7B: python side of b7.c. The library is built into the scratch folder named by OPR7B_SCRATCH."""
import ctypes as C, os, subprocess, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); SC = os.environ["OPR7B_SCRATCH"]
so, src = SC + "/b7.so", HERE + "/b7.c"
if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src): subprocess.check_call(["clang", "-O3", "-ffast-math", "-fno-finite-math-only", "-shared", "-fPIC", "-o", so, src, "-lm"], stderr=subprocess.DEVNULL)
L = C.CDLL(so); d, i, pd = C.c_double, C.c_int, C.POINTER(C.c_double)
for n, a, r in (("u1of", [d, d], d), ("lawu", [d], d), ("u1exact", [d, d], d), ("SRof", [d, d, d], d), ("SRt", [d, d, d], d), ("build", [d], None), ("edge", [d, d], d), ("edge0", [d, d], d), ("inner", [d, d, d, d, pd], d), ("profile", [d, d, d, d, pd, i], i), ("curve", [i, pd, pd, d, pd, pd], i), ("Hu_c", [d, d, d], d), ("W_c", [d, d, d], d), ("held_c", [d, d, d], d), ("pull_c", [d, d, d], d), ("setstep", [d], None)): f = getattr(L, n); f.argtypes, f.restype = a, r
pt = lambda a: a.ctypes.data_as(pd)
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); MS, G, MPC = 1.98892e30, 6.6743e-11, 3.0856776e22; KPC = MPC / 1e3; KM = G * MS / KPC ** 2; law = lambda n: 0.5 * n + np.sqrt(0.25 * n * n + n)
def mof(M, a0, mu): return KM * M / a0 * (mu / 1e3) ** 2
def edge(M, a0, mu, th):
    """largest halo in kpc, pull there over a0, charge over baryons"""
    R = L.edge(mof(M, a0, mu), th); 
    if R <= 0: return 0.0, np.inf, 0.0
    u = law(mof(M, a0, mu) / R ** 2); return R / mu * 1e3, float(u), float(1 / u)
def curve(x, n, th):
    U = np.empty(len(x)); inf = np.empty(3); ok = L.curve(len(x), pt(x), pt(n), th, pt(U), pt(inf)); return ok, U, inf
