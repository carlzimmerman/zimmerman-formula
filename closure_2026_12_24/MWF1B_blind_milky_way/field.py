"""MWF1B: own field solver. div[mu grad phi] = 4 pi G rho, finite volumes on R = a sinh u, z = b sinh v, full Newton steps."""
import os, sys, math, json, types
sys.dont_write_bytecode = True
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k, "1")
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.interpolate import RectBivariateSpline
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_07/MWH1_halo_free_mw_census/run"))
import mwh1_shapes as S
# only the density definitions of psr1_field.py (lines 58 to 85) are executed, not its solver
_src = open(os.path.join(ROOT, "closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_field.py")).read()
_a = _src.index("PC2, PC3 ="); _b = _src.index("# ----", _src.index("def rho_gas"))
P = types.ModuleType("dens"); P.np = np; P.math = math; exec(_src[_a:_b], P.__dict__)
G = 4.30091e-6; ACC = 1e6 / 3.0856775814913673e19
A0 = {"canonical": 9.3603e-11 / ACC, "alt": 1.1312e-10 / ACC}
R0 = 8.122; EPS = 0.003
RV = np.array([R0, 20.0, 50.0])
_l = [x.split("\t") for x in open(os.path.join(ROOT, "real_research/data/mw_kz11_bovyrix2013_table3.tsv")) if not x.startswith("#")]
T = {k.strip(): np.array([float(r[i]) for r in _l[1:]]) for i, k in enumerate(_l[0])}
RK = R0 - T["R0mR"]; KOBS = T["Kz11_o2piG"]; KERR = T["dKz11_o2piG"]; ZK = 1.1
KU = 2 * math.pi * G * 1e6

def g_law(gN, a0, eps):
    """g^2/(a0+g) - eps g = gN"""
    A = 1 - eps; B = gN + eps * a0
    return (B + np.sqrt(B * B + 4 * A * gN * a0)) / (2 * A)

class Grid:
    def __init__(s, n=160, m=150, a=2.0, b=0.3, top=500.0):
        s.n, s.m, s.a, s.b = n, m, a, b
        s.du = np.arcsinh(top / a) / n; s.dv = np.arcsinh(top / b) / m
        def one(n, a, d):
            f = a * np.sinh(np.arange(n + 1) * d); c = a * np.sinh((np.arange(n + 1) + .5) * d)
            fp = a * np.cosh(np.arange(1, n + 1) * d); cp = a * np.cosh((np.arange(n) + .5) * d)
            DF = sp.diags([-1 / d / fp, 1 / d / fp], [0, 1], shape=(n, n + 1)).tocsr()
            DC = sp.diags([-.5 / d / cp[1:], .5 / d / cp], [-1, 1], shape=(n, n + 1)).tolil(); DC[0, 0] = -.5 / d / cp[0]
            E = sp.eye(n, n + 1).tocsr()
            Av = sp.diags([np.full(n, .5), np.full(n - 1, .5)], [0, 1]).tolil(); Av[n - 1, n - 1] = 1
            Dv = sp.diags([np.ones(n), -np.ones(n - 1)], [0, -1]).tocsr()
            return f, c, DF, DC.tocsr(), E, Av.tocsr() @ E, Dv
        s.Rf, s.Rc, FR, CR, ER, AR, VR = one(n, a, s.du); s.zf, s.zc, FZ, CZ, EZ, AZ, VZ = one(m, b, s.dv)
        s.nR, s.tR = sp.kron(FR, EZ).tocsr(), sp.kron(AR, CZ).tocsr()
        s.nZ, s.tZ = sp.kron(ER, FZ).tocsr(), sp.kron(CR, AZ).tocsr()
        aR = np.outer(2 * math.pi * s.Rf[1:], np.diff(s.zf)).ravel(); aZ = np.outer(math.pi * np.diff(s.Rf ** 2), np.ones(m)).ravel()
        s.DR = sp.kron(VR, sp.eye(m)).tocsr() @ sp.diags(aR); s.DZ = sp.kron(sp.eye(n), VZ).tocsr() @ sp.diags(aZ)
        I, J = np.meshgrid(np.arange(n + 1), np.arange(m + 1), indexing="ij")
        s.inn = ((I < n) & (J < m)).ravel(); s.r = np.hypot(s.Rc[:, None], s.zc[None, :])
    def mass(s, rho, q=4):
        x, w = np.polynomial.legendre.leggauss(q); out = np.zeros((s.n, s.m))
        hR = np.diff(s.Rf) / 2; mR = (s.Rf[1:] + s.Rf[:-1]) / 2; hz = np.diff(s.zf) / 2; mz = (s.zf[1:] + s.zf[:-1]) / 2
        for xi, wi in zip(x, w):
            for xj, wj in zip(x, w):
                R = (mR + hR * xi)[:, None]; z = (mz + hz * xj)[None, :]
                out += wi * wj * rho(*np.broadcast_arrays(R, z)) * 2 * math.pi * R * hR[:, None] * hz[None, :]
        return np.nan_to_num(out)
    def solve(s, mc, a0=None, eps=EPS, phi=None, tol=1e-9, verbose=False):
        """a0 None: Newton's gravity."""
        src = 4 * math.pi * G * mc.ravel(); M = 2 * mc.sum()
        rr = np.geomspace(1e-3, 1500, 6000); gg = G * M / rr ** 2
        if a0: gg = g_law(gg, a0, eps)
        ph = np.concatenate([[0], np.cumsum(.5 * (gg[1:] * rr[1:] + gg[:-1] * rr[:-1]) * np.diff(np.log(rr)))]); ph -= ph[-1]
        bc = np.interp(np.log(s.r), np.log(rr), ph).ravel()
        if phi is None: phi = np.interp(np.log(np.sqrt(s.r ** 2 + 9)), np.log(rr), ph).ravel()
        else: phi = phi.ravel().copy()
        phi[~s.inn] = bc[~s.inn]
        def flux(phi, jac):
            o = []
            for gn, gt in ((s.nR @ phi, s.tR @ phi), (s.nZ @ phi, s.tZ @ phi)):
                g = np.sqrt(gn ** 2 + gt ** 2) + 1e-30
                if a0 is None: mu, mp = np.ones_like(g), np.zeros_like(g)
                else:
                    mu = g / (a0 + g) - eps; mp = a0 / (a0 + g) ** 2; low = mu < 1e-4; mu[low] = 1e-4; mp[low] = 0
                o.append((mu, mp, gn, gt, g))
            res = s.DR @ (o[0][0] * o[0][2]) + s.DZ @ (o[1][0] * o[1][2]) - src
            return res, o
        res, o = flux(phi, 1); s.hist = []
        for it in range(60):
            J = 0
            for D, n, t, (mu, mp, gn, gt, g) in ((s.DR, s.nR, s.tR, o[0]), (s.DZ, s.nZ, s.tZ, o[1])):
                J = J + D @ (sp.diags(mu + mp * gn ** 2 / g) @ n + sp.diags(mp * gn * gt / g) @ t)
            d = np.zeros_like(phi); d[s.inn] = splu(J.tocsr()[:, s.inn].tocsc()).solve(-res)
            n0 = np.linalg.norm(res); st = 1.0
            while True:
                r2, o2 = flux(phi + st * d, 1)
                if np.linalg.norm(r2) < (1 - 1e-4 * st) * n0 or st < .02: break
                st *= .5
            phi = phi + st * d; res, o = r2, o2
            e = np.abs(st * d).max() / np.abs(phi).max(); s.hist.append((st, e))
            if verbose: print(it, st, e)
            if e < tol: break
        s.ok = e < tol
        return phi.reshape(s.n + 1, s.m + 1)
    def read(s, phi, RKq=RK, zq=ZK, RVq=RV):
        """speeds in the plane squared, pull at height zq"""
        f = np.block([[phi[::-1, ::-1], phi[::-1]], [phi[:, ::-1], phi]])
        u = (np.arange(-s.n - 1, s.n + 1) + .5) * s.du; v = (np.arange(-s.m - 1, s.m + 1) + .5) * s.dv
        B = RectBivariateSpline(u, v, f, s=0)
        gR = B.ev(np.arcsinh(RVq / s.a), 0 * RVq, dx=1) / np.sqrt(s.a ** 2 + RVq ** 2)
        gz = B.ev(np.arcsinh(RKq / s.a), 0 * RKq + np.arcsinh(zq / s.b), dy=1) / math.sqrt(s.b ** 2 + zq ** 2)
        return RVq * gR, gz

def rho_model(Rd, Sig, Mb, fg):
    st = S.make_comp("E", Sig, Mb, Rd)
    return lambda R, z: st(R, z) + fg * P.rho_gas(R, z)
