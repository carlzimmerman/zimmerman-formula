#!/usr/bin/env python3
"""MBF8 (blind): hosted bodies on circular orbits, body-centred non-rotating frame.

Equations (V3_FULL_PICTURE lines 53-56, mu_K = 0): hold equation div[(1-mu)grad Xi] = 4 pi G rho_tau,
Poisson, D v/Dt = -grad phi + grad Xi.  The code solves Xi from the charge (hold), then V = phi - Xi from
lap V = 4 pi G rho_b - div[mu grad Xi]; the charge feels -grad V + g_ext n(t) in the frame of the falling body.
Units: G = 1, a0 = 1, length r_M = sqrt(G M_b / a0), time t_M = sqrt(r_M / a0), mass M_b (Pal 4: M_b too).

Usage: python3 mbf8.py RUNSPEC.json      (see runs.py for the run list)
Env MBF8_MUTATE=1: drop +grad Xi from the charge's force (mutation twin); outputs get _MUTATE.
"""
import ctypes, json, math, os, sys, time
import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
LIB = ctypes.CDLL(os.path.join(HERE, "mbf8core.so"))
DP = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
UP = np.ctypeslib.ndpointer(dtype=np.uint8, flags="C_CONTIGUOUS")
ci, cl, cd = ctypes.c_int, ctypes.c_long, ctypes.c_double
VP = ctypes.c_void_p

LIB.cell_grad.argtypes = [ci, ci, ci] + [DP] * 6 + [DP] + [VP] * 5 + [DP] * 3
LIB.flux_div.argtypes = [ci, ci, ci] + [DP] * 6 + [DP] + [DP] * 5 + [DP] * 3 + [VP] * 4 + [ci, DP] + [VP] * 3
LIB.op7.argtypes = [ci, ci, ci, DP, DP, DP, DP, DP]
LIB.rbgs.argtypes = [ci, ci, ci, DP, DP, DP, DP, DP, ci, ci]
IP = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
LIB.prolong_add2.argtypes = [ci, ci, ci, DP, DP] + [IP, IP, DP] * 3
LIB.lgs.argtypes = [ci, ci, ci, DP, DP, DP, DP, DP, ci, ci]
LIB.restrict_sum.argtypes = [ci, ci, ci, DP, DP]
LIB.prolong_add.argtypes = [ci, ci, ci, DP, DP]
LIB.coarsen_T.argtypes = [ci, ci, ci] + [DP] * 3 + [DP] * 6 + [DP] * 3
LIB.cic_deposit.argtypes = [cl, DP, DP, DP, DP, ci, ci, ci, DP, DP, DP, DP]
LIB.cic_interp.argtypes = [cl, DP, DP, DP, ci, ci, ci, DP, DP, DP, DP, DP, DP, DP, DP, DP]
LIB.hj_step.argtypes = [ci, ci, ci, DP, DP, DP, DP, DP, cd, cd, cd, cd, VP, DP]
LIB.ss_advance.argtypes = [ci, ci, ci, DP, DP, DP, DP, DP, DP, DP, DP, DP, VP, ci, cd, cd, cd, cd, cd, ci, cd, cd, cd,
                           ctypes.POINTER(cd), ctypes.POINTER(cd)]
LIB.ss_advance.restype = ci
LIB.stream_C.argtypes = [ci, cd, cd, ci, cd, cd]
LIB.stream_C.restype = cd
LIB.cont_step.argtypes = [ci, ci, ci, DP, DP, DP, DP, DP, DP, DP, DP, cd, cd, cd, cd, VP, DP,
                          ctypes.POINTER(cd), ctypes.POINTER(cd)]


def vp(a):
    return None if a is None else a.ctypes.data_as(ctypes.c_void_p)


# ----------------------------------------------------------------------------- physical inputs
G_SI = 6.674e-11
MSUN = 1.98847e30
AU = 1.495978707e11
PC = 3.0856775814913673e16
KPC = 1e3 * PC
YR = 3.15576e7
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}


def system_inputs(system, footing):
    a0 = A0[footing]
    if system == "WB":
        M = 1.5 * MSUN
        gext = 1.778e-10
        R = 8.2 * KPC
        radii_phys = np.array([5.0, 10.0, 20.0]) * 1e3 * AU
        compared = 1
        w_rel_h3 = 229.8e3
        body = "point"
    elif system == "PAL4":
        M = 1.53e4 * MSUN
        xe = {"canonical": 0.092, "alt": 0.084}[footing]
        gext = xe * a0
        R = 104.1 * KPC
        rh = 15.9 * PC
        radii_phys = np.array([rh, 2 * rh])
        compared = 0
        w_rel_h3 = 152.0e3
        body = "plummer"
    else:
        raise ValueError(system)
    rM = math.sqrt(G_SI * M / a0)
    tM = math.sqrt(rM / a0)
    Om = math.sqrt(gext / R)
    w = Om * R
    d = dict(system=system, footing=footing, a0=a0, M_kg=M, gext=gext, xe=gext / a0, R_GC_m=R, rM_m=rM, tM_s=tM,
             Omega_SI=Om, P_s=2 * math.pi / Om, w_SI=w, radii_m=radii_phys.tolist(), radii=(radii_phys / rM).tolist(),
             compared=compared, w_rel_h3_SI=w_rel_h3, body=body,
             Omega=Om * tM, w=w / (a0 * tM), w_rel_h3=w_rel_h3 / (a0 * tM), R_GC=R / rM)
    if system == "PAL4":
        d["plummer_a"] = (15.9 * PC) / rM
    d["rhoG_SI"] = rho_G_SI(R, a0)
    d["rhoG"] = d["rhoG_SI"] / (a0 / (G_SI * rM))
    d["t_est"] = math.sqrt(2 * d["radii"][compared] / d["xe"])
    return d


def rho_G_SI(R, a0):
    """QUMOND-form phantom density of the MWPotential2014 bulge (as a point mass) + Miyamoto-Nagai disc
    (6.8e10 Msun, a = 3.0 kpc, b = 0.28 kpc), in the plane at radius R. Simple mu: nu(y) = (1 + sqrt(1 + 4/y))/2."""
    Md, a, b, Mb = 6.8e10 * MSUN, 3.0 * KPC, 0.28 * KPC, 0.5e10 * MSUN

    def gN(Rr, z):
        zeta = math.sqrt(z * z + b * b)
        D = math.sqrt(Rr * Rr + (a + zeta) ** 2)
        gR = -G_SI * Md * Rr / D ** 3
        gz = -G_SI * Md * z * (a + zeta) / (zeta * D ** 3)
        r = math.sqrt(Rr * Rr + z * z)
        gR += -G_SI * Mb * Rr / r ** 3
        gz += -G_SI * Mb * z / r ** 3
        return gR, gz

    def nu(y):
        return 0.5 * (1 + math.sqrt(1 + 4 / y))

    def F(Rr, z, with_nu=True):
        gR, gz = gN(Rr, z)
        s = nu(math.hypot(gR, gz) / a0) if with_nu else 1.0
        return s * gR, s * gz

    h = 1e-3 * KPC

    def div(with_nu):
        FRp, _ = F(R + h, 0.0, with_nu)
        FRm, _ = F(R - h, 0.0, with_nu)
        _, Fzp = F(R, h, with_nu)
        _, Fzm = F(R, -h, with_nu)
        dRF = ((R + h) * FRp - (R - h) * FRm) / (2 * h) / R
        return dRF + (Fzp - Fzm) / (2 * h)

    rho_b = -div(False) / (4 * math.pi * G_SI)
    rho_dyn = -div(True) / (4 * math.pi * G_SI)
    return rho_dyn - rho_b


# ----------------------------------------------------------------------------- grid
def half_faces(n_half, h0, n_u, L):
    n_s = n_half - n_u
    x0 = n_u * h0
    target = (L - x0) / h0

    def f(q):
        return q * (q ** n_s - 1) / (q - 1) - target
    lo, hi = 1.0 + 1e-9, 4.0
    for _ in range(200):
        m = 0.5 * (lo + hi)
        if f(m) > 0:
            hi = m
        else:
            lo = m
    q = 0.5 * (lo + hi)
    w = [h0] * n_u + [h0 * q ** k for k in range(1, n_s + 1)]
    e = np.concatenate([[0.0], np.cumsum(w)])
    e[-1] = L
    return e, q


class Axis:
    def __init__(self, faces):
        self.e = np.ascontiguousarray(faces, dtype=float)
        self.n = len(faces) - 1
        self.c = 0.5 * (self.e[1:] + self.e[:-1])
        self.w = np.diff(self.e)
        d = np.empty(self.n + 1)
        d[0] = 0.5 * self.w[0]
        d[-1] = 0.5 * self.w[-1]
        d[1:-1] = np.diff(self.c)
        self.d = d

    def coarse(self):
        return Axis(self.e[::2])


class Grid:
    def __init__(self, n_half, h0, n_u, L):
        e, q = half_faces(n_half, h0, n_u, L)
        full = np.concatenate([-e[::-1], e[1:]])
        self.q = q
        self.X, self.Y, self.Z = Axis(full), Axis(full), Axis(e)
        self.shape = (self.X.n, self.Y.n, self.Z.n)
        self.n = self.X.n * self.Y.n * self.Z.n
        self.vol = (self.X.w[:, None, None] * self.Y.w[None, :, None] * self.Z.w[None, None, :]).ravel()
        xc, yc, zc = np.meshgrid(self.X.c, self.Y.c, self.Z.c, indexing="ij")
        self.xc, self.yc, self.zc = xc.ravel(), yc.ravel(), zc.ravel()
        self.rc = np.sqrt(self.xc ** 2 + self.yc ** 2 + self.zc ** 2)
        # boundary face centres
        nx, ny, nz = self.shape
        L = self.X.e[-1]
        Yb, Zb = np.meshgrid(self.Y.c, self.Z.c, indexing="ij")
        Xb2, Zb2 = np.meshgrid(self.X.c, self.Z.c, indexing="ij")
        Xb3, Yb3 = np.meshgrid(self.X.c, self.Y.c, indexing="ij")
        self.bpts = {
            "xm": (np.full(Yb.size, -L), Yb.ravel(), Zb.ravel()),
            "xp": (np.full(Yb.size, L), Yb.ravel(), Zb.ravel()),
            "ym": (Xb2.ravel(), np.full(Xb2.size, -L), Zb2.ravel()),
            "yp": (Xb2.ravel(), np.full(Xb2.size, L), Zb2.ravel()),
            "zp": (Xb3.ravel(), Yb3.ravel(), np.full(Xb3.size, self.Z.e[-1])),
        }
        self.L = L

    def args(self):
        return (self.X.n, self.Y.n, self.Z.n, self.X.c, self.Y.c, self.Z.c, self.X.w, self.Y.w, self.Z.w)


# ----------------------------------------------------------------------------- operators
def cell_grad(g, u, bc):
    gx, gy, gz = np.empty(g.n), np.empty(g.n), np.empty(g.n)
    if bc is None:
        LIB.cell_grad(*g.args(), u, None, None, None, None, None, gx, gy, gz)
    else:
        LIB.cell_grad(*g.args(), u, vp(bc["xm"]), vp(bc["xp"]), vp(bc["ym"]), vp(bc["yp"]), vp(bc["zp"]), gx, gy, gz)
    return gx, gy, gz


class FluxOp:
    """Integrated div of k(|grad u|) grad u, its Jacobian, and preconditioner conductances."""

    def __init__(self, g, kind):
        self.g, self.kind = g, kind
        nx, ny, nz = g.shape
        self.tx = np.empty((nx + 1) * ny * nz)
        self.ty = np.empty(nx * (ny + 1) * nz)
        self.tz = np.empty(nx * ny * (nz + 1))

    def residual(self, u, bc, want_T=False):
        g = self.g
        gx, gy, gz = cell_grad(g, u, bc)
        out = np.empty(g.n)
        LIB.flux_div(*g.args(), u, bc["xm"], bc["xp"], bc["ym"], bc["yp"], bc["zp"], gx, gy, gz,
                     None, None, None, None, self.kind, out,
                     vp(self.tx) if want_T else None, vp(self.ty) if want_T else None, vp(self.tz) if want_T else None)
        self._u, self._bc, self._gu = u, bc, (gx, gy, gz)
        return out

    def jv(self, v):
        g = self.g
        gvx, gvy, gvz = cell_grad(g, v, None)
        out = np.empty(g.n)
        bc = self._bc
        gx, gy, gz = self._gu
        LIB.flux_div(*g.args(), self._u, bc["xm"], bc["xp"], bc["ym"], bc["yp"], bc["zp"], gx, gy, gz,
                     vp(v), vp(gvx), vp(gvy), vp(gvz), self.kind, out, None, None, None)
        return out


class MG:
    def __init__(self, g):
        self.levels = []
        ax = (g.X, g.Y, g.Z)
        while True:
            nx, ny, nz = ax[0].n, ax[1].n, ax[2].n
            self.levels.append({"ax": ax, "shape": (nx, ny, nz)})
            if nx % 2 or ny % 2 or nz % 2 or nz <= 2 or nx * ny * nz <= 64:
                break
            axc = tuple(a.coarse() for a in ax)
            self.levels[-1]["pw"] = [self.pweights(af, ac, mirror=(d == 2)) for d, (af, ac) in enumerate(zip(ax, axc))]
            ax = axc

    @staticmethod
    def pweights(af, ac, mirror):
        n = af.n
        P = np.arange(n) // 2
        Q = np.empty(n, dtype=np.int32)
        W = np.empty(n)
        for i in range(n):
            I = i // 2
            xf = af.c[i]
            if xf >= ac.c[I]:
                if I + 1 < ac.n:
                    Q[i] = I + 1; W[i] = (ac.c[I + 1] - xf) / (ac.c[I + 1] - ac.c[I])
                else:
                    Q[i] = -1; W[i] = (ac.e[-1] - xf) / (ac.e[-1] - ac.c[I])
            else:
                if I - 1 >= 0:
                    Q[i] = I - 1; W[i] = (xf - ac.c[I - 1]) / (ac.c[I] - ac.c[I - 1])
                elif mirror:
                    Q[i] = -1; W[i] = 1.0
                else:
                    Q[i] = -1; W[i] = (xf - ac.e[0]) / (ac.c[I] - ac.e[0])
        return (np.ascontiguousarray(P, dtype=np.int32), Q, np.ascontiguousarray(W))

    def set_T(self, tx, ty, tz):
        lv = self.levels
        lv[0]["T"] = (tx, ty, tz)
        for l in range(1, len(lv)):
            nx, ny, nz = lv[l]["shape"]
            txc = np.empty((nx + 1) * ny * nz)
            tyc = np.empty(nx * (ny + 1) * nz)
            tzc = np.empty(nx * ny * (nz + 1))
            f = lv[l - 1]
            LIB.coarsen_T(nx, ny, nz, *f["T"], f["ax"][0].d, f["ax"][1].d, f["ax"][2].d,
                          lv[l]["ax"][0].d, lv[l]["ax"][1].d, lv[l]["ax"][2].d, txc, tyc, tzc)
            lv[l]["T"] = (txc, tyc, tzc)
        # dense coarsest
        nx, ny, nz = lv[-1]["shape"]
        n = nx * ny * nz
        A = np.empty((n, n))
        e = np.zeros(n)
        out = np.empty(n)
        for i in range(n):
            e[:] = 0
            e[i] = 1
            LIB.op7(nx, ny, nz, *lv[-1]["T"], e, out)
            A[:, i] = out
        self.Ainv = np.linalg.inv(A)

    def apply_A(self, l, u):
        nx, ny, nz = self.levels[l]["shape"]
        out = np.empty(nx * ny * nz)
        LIB.op7(nx, ny, nz, *self.levels[l]["T"], u, out)
        return out

    smoother = "rb"

    def smooth(self, l, f, u, post):
        nx, ny, nz = self.levels[l]["shape"]
        T = self.levels[l]["T"]
        if self.smoother == "line":
            dirs = (2, 1, 0) if post else (0, 1, 2)
            for d in dirs:
                LIB.lgs(nx, ny, nz, *T, f, u, d, 1 if post else 0)
        else:
            LIB.rbgs(nx, ny, nz, *T, f, u, 2, 1 if post else 0)

    def vcycle(self, f, l=0, nu=1):
        lv = self.levels
        if l == len(lv) - 1:
            return self.Ainv @ f
        nx, ny, nz = lv[l]["shape"]
        u = np.zeros(nx * ny * nz)
        f = np.ascontiguousarray(f)
        for _ in range(nu):
            self.smooth(l, f, u, False)
        r = f - self.apply_A(l, u)
        cx, cy, cz = lv[l + 1]["shape"]
        rc = np.empty(cx * cy * cz)
        LIB.restrict_sum(cx, cy, cz, np.ascontiguousarray(r), rc)
        ec = self.vcycle(rc, l + 1, nu)
        pw = lv[l]["pw"]
        LIB.prolong_add2(cx, cy, cz, np.ascontiguousarray(ec), u, *pw[0], *pw[1], *pw[2])
        for _ in range(nu):
            self.smooth(l, f, u, True)
        return u


def gmres(Aop, b, M, x0, tol, maxit=200, m=40):
    x = x0.copy()
    r = b - Aop(x)
    beta = np.linalg.norm(r)
    it = 0
    while beta > tol and it < maxit:
        V = np.zeros((m + 1, len(b)))
        Z = np.zeros((m, len(b)))
        H = np.zeros((m + 1, m))
        cs, sn = np.zeros(m), np.zeros(m)
        s = np.zeros(m + 1)
        s[0] = beta
        V[0] = r / beta
        j_done = 0
        for j in range(m):
            Z[j] = M(V[j])
            w = Aop(Z[j])
            for i in range(j + 1):
                H[i, j] = np.dot(w, V[i])
                w -= H[i, j] * V[i]
            H[j + 1, j] = np.linalg.norm(w)
            if H[j + 1, j] > 0:
                V[j + 1] = w / H[j + 1, j]
            for i in range(j):
                t = cs[i] * H[i, j] + sn[i] * H[i + 1, j]
                H[i + 1, j] = -sn[i] * H[i, j] + cs[i] * H[i + 1, j]
                H[i, j] = t
            den = math.hypot(H[j, j], H[j + 1, j])
            cs[j], sn[j] = H[j, j] / den, H[j + 1, j] / den
            H[j, j] = den
            H[j + 1, j] = 0
            s[j + 1] = -sn[j] * s[j]
            s[j] = cs[j] * s[j]
            it += 1
            j_done = j + 1
            if abs(s[j + 1]) <= tol or it >= maxit:
                break
        y = np.linalg.solve(np.triu(H[:j_done, :j_done]), s[:j_done])
        x += Z[:j_done].T @ y
        r = b - Aop(x)
        beta = np.linalg.norm(r)
    return x, it, beta


# ----------------------------------------------------------------------------- the solver
class Run:
    def __init__(self, spec):
        self.spec = spec
        self.mutate = os.environ.get("MBF8_MUTATE", "0") == "1"
        S = system_inputs(spec["system"], spec["footing"])
        self.S = S
        gs = spec["grid"]
        self.g = Grid(gs["n_half"], gs["h0"], gs["n_u"], gs["L"])
        g = self.g
        self.xe = S["xe"]
        self.mg = MG(g)
        self.hold = FluxOp(g, 1)
        self.aqual = FluxOp(g, 2)
        self.lap = FluxOp(g, 0)
        # Laplacian conductances (fixed)
        zero_bc = {k: np.zeros(len(v[0])) for k, v in g.bpts.items()}
        self.zero_bc = zero_bc
        self.lap.residual(np.zeros(g.n), zero_bc, want_T=True)
        self.Tlap = (self.lap.tx.copy(), self.lap.ty.copy(), self.lap.tz.copy())
        self.mg_lap = MG(g)
        self.mg_lap.set_T(*self.Tlap)
        # baryons
        self.rho_b = self.baryons()
        self.Sb = 4 * math.pi * self.rho_b * g.vol
        # core
        self.rc_core = spec.get("core", 0.0) if S["body"] == "point" else 0.0
        self.core = (g.rc < self.rc_core).astype(np.uint8) if self.rc_core > 0 else None
        # radii for diagnostics
        gr = np.array(S["radii"])
        rmin = max(1.05 * self.rc_core, 0.3 * gr.min())
        self.r_list = np.unique(np.concatenate([np.geomspace(rmin, min(6 * gr.max(), 0.45 * g.L), 40), gr]))
        self.W = self.sphere_weights(self.r_list)
        self.ig = [int(np.argmin(abs(self.r_list - r))) for r in gr]
        self.log = []

    # ---- bodies
    def baryons(self):
        g, S = self.g, self.S
        ns = 4
        off = (np.arange(ns) + 0.5) / ns - 0.5
        rho = np.zeros(g.n)
        if S["body"] == "plummer":
            a = S["plummer_a"]
            for ox in off:
                for oy in off:
                    for oz in off:
                        x = g.xc + ox * np.repeat(g.X.w, g.Y.n * g.Z.n)
                        y = g.yc + oy * np.tile(np.repeat(g.Y.w, g.Z.n), g.X.n)
                        z = g.zc + oz * np.tile(g.Z.w, g.X.n * g.Y.n)
                        r2 = x * x + y * y + z * z
                        rho += 3.0 / (4 * math.pi * a ** 3) * (1 + r2 / a ** 2) ** -2.5
            rho /= ns ** 3
            # renormalise to the Plummer mass inside radius L (the half space holds half)
            Mbox = 2 * np.sum(rho * g.vol)
            rho *= self.plummer_box_mass(a) / Mbox
        else:
            rk = self.spec.get("core", 0.25)
            for ox in off:
                for oy in off:
                    for oz in off:
                        x = g.xc + ox * np.repeat(g.X.w, g.Y.n * g.Z.n)
                        y = g.yc + oy * np.tile(np.repeat(g.Y.w, g.Z.n), g.X.n)
                        z = g.zc + oz * np.tile(g.Z.w, g.X.n * g.Y.n)
                        r2 = (x * x + y * y + z * z) / rk ** 2
                        rho += np.where(r2 < 1, (1 - r2) ** 2, 0.0)
            rho /= ns ** 3
            rho *= 1.0 / (2 * np.sum(rho * g.vol))
        return rho

    def plummer_box_mass(self, a):
        # mass of a unit Plummer sphere inside the cube [-L, L]^3 (numerical, 1-D quadrature of the enclosed
        # sphere mass is enough at L >> a: use the sphere of radius L plus the corners' tiny share)
        L = self.g.L
        return L ** 3 / (L ** 2 + a ** 2) ** 1.5

    def Mb_enc(self, r):
        S = self.S
        if S["body"] == "plummer":
            a = S["plummer_a"]
            return r ** 3 / (r * r + a * a) ** 1.5
        return np.ones_like(np.asarray(r, dtype=float))

    def Q_iso(self, r):
        gN = self.Mb_enc(r) / r ** 2
        gg = 0.5 * (gN + np.sqrt(gN * gN + 4 * gN))
        return r ** 2 * (gg - gN)

    def sphere_weights(self, radii):
        g = self.g
        hx = np.repeat(g.X.w, g.Y.n * g.Z.n) / 2
        hy = np.tile(np.repeat(g.Y.w, g.Z.n), g.X.n) / 2
        hz = np.tile(g.Z.w, g.X.n * g.Y.n) / 2
        dxm = np.maximum(np.abs(g.xc) - hx, 0)
        dym = np.maximum(np.abs(g.yc) - hy, 0)
        dzm = np.maximum(np.abs(g.zc) - hz, 0)
        rmin = np.sqrt(dxm ** 2 + dym ** 2 + dzm ** 2)
        rmax = np.sqrt((np.abs(g.xc) + hx) ** 2 + (np.abs(g.yc) + hy) ** 2 + (np.abs(g.zc) + hz) ** 2)
        ns = 6
        off = (np.arange(ns) + 0.5) / ns * 2 - 1
        rows, cols, vals = [], [], []
        for ir, r in enumerate(radii):
            full = np.where(rmax <= r)[0]
            cut = np.where((rmin < r) & (rmax > r))[0]
            frac = np.zeros(len(cut))
            for ox in off:
                for oy in off:
                    for oz in off:
                        x = g.xc[cut] + ox * hx[cut]
                        y = g.yc[cut] + oy * hy[cut]
                        z = g.zc[cut] + oz * hz[cut]
                        frac += (x * x + y * y + z * z < r * r)
            frac /= ns ** 3
            rows += [ir] * (len(full) + len(cut))
            cols += list(full) + list(cut)
            vals += [1.0] * len(full) + list(frac)
        return sp.csr_matrix((vals, (rows, cols)), shape=(len(radii), g.n))

    def Q_enc(self, rho):
        return 2 * (self.W @ (rho * self.g.vol))

    # ---- boundary data
    def bc_field(self, nhat, with_uniform=True):
        """Xi (or S-EFE phi) on the box faces: g n.x + linearised far field of the body in the external field."""
        xe = self.xe
        mue = xe / (1 + xe)
        Le = 1 / (1 + xe)
        out = {}
        for k, (x, y, z) in self.g.bpts.items():
            par = nhat[0] * x + nhat[1] * y + nhat[2] * z
            perp2 = x * x + y * y + z * z - par * par
            v = -1.0 / (mue * np.sqrt((1 + Le) * perp2 + par * par))
            if with_uniform:
                v = v + xe * par
            out[k] = np.ascontiguousarray(v)
        return out

    # ---- elliptic solves
    def newton(self, op, u0, bc, S, tol, label, maxnewton=40, gm_rtol=1e-3, verbose=False):
        u = u0.copy()
        R = op.residual(u, bc, want_T=True) - S
        rn = np.linalg.norm(R)
        nit = 0
        tot_gm = 0
        while rn > tol and nit < maxnewton:
            self.mg.set_T(op.tx, op.ty, op.tz)
            Aop = lambda v: -op.jv(v)
            d, its, _ = gmres(Aop, R, self.mg.vcycle, np.zeros_like(u), max(tol * 0.3, gm_rtol * rn), maxit=150)
            tot_gm += its
            lam = 1.0
            for _ in range(12):
                un = u + lam * d
                Rn = op.residual(un, bc, want_T=True) - S
                rnn = np.linalg.norm(Rn)
                if rnn < rn * (1 - 1e-4 * lam) or rnn <= tol:
                    break
                lam *= 0.5
            u, R, rn = un, Rn, rnn
            nit += 1
            if verbose:
                print(f"   {label} newton {nit} |R| {rn:.3e} lam {lam} gmres {its}", flush=True)
        op.residual(u, bc, want_T=False)
        return u, rn, nit, tot_gm

    def solve_V(self, Xi, bcXi, V0, tol):
        b = self.aqual.residual(Xi, bcXi) - self.Sb
        Aop = lambda v: self.mg_lap.apply_A(0, v)
        V, its, rn = gmres(Aop, b, self.mg_lap.vcycle, V0, tol, maxit=100)
        return V, its

    # ---- set-up of S-EFE
    def fresh_guess(self, nhat):
        g = self.g
        xe = self.xe
        mue = xe / (1 + xe)
        Le = 1 / (1 + xe)
        par = nhat[0] * g.xc + nhat[1] * g.yc + nhat[2] * g.zc
        perp2 = g.rc ** 2 - par ** 2
        soft = max(self.rc_core, 0.3) ** 2
        return xe * par - 1.0 / (mue * np.sqrt((1 + Le) * perp2 + par * par + soft))

    def setup_efe(self, nhat0):
        g = self.g
        bc = self.bc_field(nhat0)
        xe = self.xe
        mue = xe / (1 + xe)
        Le = 1 / (1 + xe)
        par = nhat0[0] * g.xc + nhat0[1] * g.yc + nhat0[2] * g.zc
        perp2 = g.rc ** 2 - par ** 2
        soft = max(self.rc_core, 0.3) ** 2
        phi0 = xe * par - 1.0 / (mue * np.sqrt((1 + Le) * perp2 + par * par + soft))
        self.tol_src = 1e-9 * np.linalg.norm(self.Sb)
        t0 = time.time()
        phi, rn, nit, gm = self.newton(self.aqual, phi0, bc, self.Sb, self.tol_src, "S-EFE", maxnewton=60,
                                       gm_rtol=1e-2, verbose=True)
        print(f"S-EFE: |R| {rn:.3e} (tol {self.tol_src:.3e}) newton {nit} gmres {gm} in {time.time()-t0:.1f}s", flush=True)
        Shold = self.hold.residual(phi, bc)
        rho_tau = Shold / (4 * math.pi * g.vol)
        return phi, bc, rho_tau

    # ---- diagnostics
    def omega_p_max(self, rho, Xi, bc, mobile):
        gx, gy, gz = cell_grad(self.g, Xi, bc)
        x = np.sqrt(gx * gx + gy * gy + gz * gz)
        w2 = 4 * math.pi * np.abs(rho) * ((1 + x) ** 2 - 1)
        if mobile is not None:
            w2 = w2[mobile]
        return math.sqrt(max(w2.max(), 1e-30))


def nhat_of(t, Om, mode):
    if mode == "circular":
        return np.array([math.cos(Om * t), math.sin(Om * t), 0.0])
    return np.array([1.0, 0.0, 0.0])


def u_of(t, xe, Om, mode, push):
    """uniform drift u(t) = int_0^t g n dt'"""
    if not push:
        return np.zeros(3)
    if mode == "circular" and Om != 0:
        return np.array([xe * math.sin(Om * t) / Om, xe * (1 - math.cos(Om * t)) / Om, 0.0])
    return np.array([xe * t, 0.0, 0.0])


def main(specfile):
    spec = json.load(open(specfile))
    tag = spec["tag"] + ("_MUTATE" if os.environ.get("MBF8_MUTATE", "0") == "1" else "")
    outdir = os.path.join(HERE, "out")
    os.makedirs(outdir, exist_ok=True)
    run = Run(spec)
    S, g = run.S, run.g
    reading = spec["reading"]          # MS or SS
    mode = spec["mode"]                # circular, plunge, static, pushoff
    push = mode in ("circular", "plunge", "boost")
    Om = 0.0
    if mode in ("circular", "pushoff"):
        Om = S["Omega"] * spec.get("omega_sign", 1)
    if mode == "boost":
        Om = spec["Omega_b"] * spec.get("omega_sign", 1)
        mode_n = "circular"
    else:
        mode_n = "circular" if mode in ("circular", "pushoff") else "fixed"
    stream = spec.get("stream", "off")   # off, along (plunge, +n at w_rel), perp (circular, -w t(t)), ms_linear
    xe = run.xe
    print(json.dumps({k: v for k, v in S.items()}, indent=1), flush=True)
    print(f"grid {g.shape} q={g.q:.4f} L={g.L} h0={spec['grid']['h0']} core={run.rc_core} mutate={run.mutate}", flush=True)

    nhat0 = nhat_of(0.0, Om, mode_n)
    phi0, bc0, rho0 = run.setup_efe(nhat0)
    Q_efe = run.Q_enc(rho0)
    Qiso = run.Q_iso(run.r_list)
    mobile = None if run.core is None else (run.core == 0)
    rho_core = np.zeros(g.n) if run.core is None else np.where(run.core == 1, rho0, 0.0)
    Q_core = run.Q_enc(rho_core)
    floor_share = Q_core / Q_efe
    extra_over_newton = (Q_efe / run.Mb_enc(run.r_list))
    print("graded r:", S["radii"], " Q_EFE:", Q_efe[run.ig], " Q_iso:", Qiso[run.ig],
          " static extra/Newton:", extra_over_newton[run.ig], " Q_core share:", (Q_core / Q_efe)[run.ig], flush=True)

    rhoG = S["rhoG"] if stream in ("along", "perp", "ms_linear") else 0.0
    # held state check: V from phi0
    Xi = phi0.copy()
    tolV = 1e-9 * np.linalg.norm(run.Sb)
    V, _ = run.solve_V(Xi, bc0, np.zeros(g.n), tolV)
    gvx, gvy, gvz = cell_grad(g, V, None)
    print(f"held check: max|grad V| = {np.max(np.sqrt(gvx**2+gvy**2+gvz**2)):.3e} (push {xe if push else 0})", flush=True)

    tol_rel = spec.get("tol_rel", 1e-7)
    tol_hold = tol_rel * np.linalg.norm(4 * math.pi * rho0 * g.vol)
    tolV = tol_rel * np.linalg.norm(run.Sb)
    MG.smoother = spec.get("smoother", "rb")
    t_est = S["t_est"]
    T_end = spec["T_end_test"] * t_est
    dt_max = t_est / spec.get("steps_per_test", 40)
    C_om = spec.get("C_omega", 0.8)
    ns = len(S["radii"])

    # ------------------------------------------------------------------ state
    t = 0.0
    absorbed = 0.0
    outflow = 0.0
    if reading == "MS":
        sel = np.arange(g.n) if mobile is None else np.where(mobile)[0]
        px, py, pz = g.xc[sel].copy(), g.yc[sel].copy(), g.zc[sel].copy()
        q = (rho0 * g.vol)[sel].copy()
        vx, vy, vz = np.zeros(len(sel)), np.zeros(len(sel)), np.zeros(len(sel))
        pid = np.arange(len(sel))
        p0x, p0y, p0z = px.copy(), py.copy(), pz.copy()
    else:
        rho = rho0.copy() + rhoG
        s_t = np.zeros(g.n)
        if run.core is not None:
            s_t[run.core == 1] = 0.0
        nx, ny, nz = g.shape
        pcx = np.concatenate([[g.X.c[0] - g.X.w[0]], g.X.c, [g.X.c[-1] + g.X.w[-1]]])
        pcy = np.concatenate([[g.Y.c[0] - g.Y.w[0]], g.Y.c, [g.Y.c[-1] + g.Y.w[-1]]])
        pcz = np.concatenate([[-g.Z.c[0]], g.Z.c, [g.Z.c[-1] + g.Z.w[-1]]])
        PX, PY, PZ = np.meshgrid(pcx, pcy, pcz, indexing="ij")
    core_u8 = None if run.core is None else np.ascontiguousarray(run.core)

    def deposit_MS():
        grid = np.zeros(g.n)
        LIB.cic_deposit(len(px), px, py, pz, q, *g.shape, g.X.c, g.Y.c, g.Z.c, grid)
        return grid / g.vol + rho_core

    def stream_linear(V):
        # steady linear response of the host stream moving along -y at speed w: (w d_y)^2 drho = rhoG lap V
        LV = -run.mg_lap.apply_A(0, V) / g.vol
        LV = LV.reshape(g.shape)
        w = S["w"]
        yc = g.Y.c
        dy = g.Y.w
        # integrate from y = +L downward: drho(y) = rhoG/w^2 int_y^L (y'-y) LV(y') dy'
        A1 = np.cumsum((LV * dy[None, :, None])[:, ::-1, :], axis=1)[:, ::-1, :]
        A2 = np.cumsum((LV * (yc * dy)[None, :, None])[:, ::-1, :], axis=1)[:, ::-1, :]
        drho = rhoG / w ** 2 * (A2 - yc[None, :, None] * A1)
        return drho.ravel()

    def padded(s_in, rho_in, tm):
        s3 = s_in.reshape(g.shape)
        sp_ = np.empty((nx + 2, ny + 2, nz + 2))
        sp_[1:-1, 1:-1, 1:-1] = s3
        sp_[0, 1:-1, 1:-1] = s3[0]; sp_[-1, 1:-1, 1:-1] = s3[-1]
        sp_[:, 0, :] = sp_[:, 1, :]; sp_[:, -1, :] = sp_[:, -2, :]
        sp_[:, :, 0] = sp_[:, :, 1]; sp_[:, :, -1] = sp_[:, :, -2]
        rp_ = np.full((nx + 2, ny + 2, nz + 2), rhoG)
        rp_[1:-1, 1:-1, 1:-1] = rho_in.reshape(g.shape)
        rp_[:, :, 0] = rp_[:, :, 1]
        if stream in ("along", "perp"):
            # same as fill_ghosts in mbf8core.c: linear extrapolation at outflow and side faces, stream clock at inflow
            dmode_ = (2 if mode_n == "circular" else 1) if push else 0
            for ax, pc in ((0, pcx), (1, pcy), (2, pcz)):
                sl = [slice(None)] * 3
                for gi, i1, i2 in ((-1, -2, -3),) + (((0, 1, 2),) if ax != 2 else ()):
                    a = [slice(None)] * 3; b = [slice(None)] * 3; c = [slice(None)] * 3
                    a[ax], b[ax], c[ax] = gi, i1, i2
                    sp_[tuple(a)] = sp_[tuple(b)] + (sp_[tuple(b)] - sp_[tuple(c)]) * (pc[gi] - pc[i1]) / (pc[i1] - pc[i2])
            sp_[:, :, 0] = sp_[:, :, 1]
            ws = S["w_rel_h3"] if stream == "along" else S["w"]
            Ct = LIB.stream_C(dmode_, xe, Om if Om != 0 else 1.0, 1 if stream == "along" else 2, ws, tm)
            if stream == "along":
                sp_[0, :, :] = ws * (PX[0] + g.L) + Ct
            else:
                sp_[:, -1, :] = -ws * (PY[:, -1, :] - g.L) + Ct
        return sp_, rp_

    def cfl_number(sp_, um):
        c = 0.0
        vx_ = um[0] + np.diff(sp_[:, 1:-1, 1:-1], axis=0) / np.diff(pcx)[:, None, None]
        vy_ = um[1] + np.diff(sp_[1:-1, :, 1:-1], axis=1) / np.diff(pcy)[None, :, None]
        vz_ = um[2] + np.diff(sp_[1:-1, 1:-1, :], axis=2) / np.diff(pcz)[None, None, :]
        ax_ = np.maximum(np.abs(vx_[:-1]), np.abs(vx_[1:])) / g.X.w[:, None, None]
        ay_ = np.maximum(np.abs(vy_[:, :-1]), np.abs(vy_[:, 1:])) / g.Y.w[None, :, None]
        az_ = np.maximum(np.abs(vz_[:, :, :-1]), np.abs(vz_[:, :, 1:])) / g.Z.w[None, None, :]
        return float((ax_ + ay_ + az_).max())

    drho_s = np.zeros(g.n)

    hist = {"t": [], "Xi": [], "V": []}

    fails = {"n": 0, "t": []}

    def fields(rho_field, Xi_prev, V_prev, tt):
        Xi_keep, V_keep = Xi_prev, V_prev
        # linear extrapolation in time of the previous two solutions as the initial guess (not after a failed step:
        # the last good pair is then old, and extrapolating it far gives a bad start)
        if len(hist["t"]) == 2 and hist["t"][1] > hist["t"][0] and not fails.get("last"):
            fac = (tt - hist["t"][1]) / (hist["t"][1] - hist["t"][0])
            Xi_prev = hist["Xi"][1] + fac * (hist["Xi"][1] - hist["Xi"][0])
            V_prev = hist["V"][1] + fac * (hist["V"][1] - hist["V"][0])
        n_ = nhat_of(tt, Om, mode_n)
        bc = run.bc_field(n_)
        Xi_, rn, nit, gm = run.newton(run.hold, Xi_prev, bc, 4 * math.pi * rho_field * g.vol, tol_hold, "hold",
                                      gm_rtol=1e-4, maxnewton=8)
        if rn > 50 * tol_hold and fails.get("last"):
            # second try from a fresh start (the body's linearised far field), so a run can leave a failed stretch
            Xi_, rn, nit2, gm2 = run.newton(run.hold, run.fresh_guess(n_), bc, 4 * math.pi * rho_field * g.vol, tol_hold,
                                            "hold", gm_rtol=1e-4, maxnewton=12)
            nit += nit2; gm += gm2
        fails["last"] = rn > 50 * tol_hold
        if rn > 50 * tol_hold:
            # the hold equation has no solution for this charge (its flux is bounded by a0); keep the last fields
            fails["n"] += 1
            fails["t"].append(tt)
            return Xi_keep, V_keep, bc, (rn, nit, gm, -1)
        V_, its = run.solve_V(Xi_, bc, V_prev, tolV)
        hist["t"] = (hist["t"] + [tt])[-2:]
        hist["Xi"] = (hist["Xi"] + [Xi_])[-2:]
        hist["V"] = (hist["V"] + [V_])[-2:]
        return Xi_, V_, bc, (rn, nit, gm, its)

    def accel(V, Xi, bc):
        ax, ay, az = cell_grad(g, V, None)
        ax, ay, az = -ax, -ay, -az
        if run.mutate:
            gx, gy, gz = cell_grad(g, Xi, bc)
            ax, ay, az = ax - gx, ay - gy, az - gz
        return np.ascontiguousarray(ax), np.ascontiguousarray(ay), np.ascontiguousarray(az)

    def push_vec(tt):
        if not push:
            return np.zeros(3)
        return xe * nhat_of(tt, Om, mode_n)

    rec = {"t": [], "f_efe": [], "f_iso": [], "absorbed": [], "outflow": [], "dt": [], "stream_share": []}
    bc = bc0
    if reading == "MS":
        rho = deposit_MS()
        Xi, V, bc, info = fields(rho, Xi, V, 0.0)
        A = accel(V, Xi, bc)
    step = 0
    stall_n, stalled = 0, False
    a_self = None
    wall0 = time.time()
    last_print = 0
    f_hist = []
    while t < T_end - 1e-12:
        om = run.omega_p_max(rho, Xi, bc, mobile)
        dt = min(C_om / om, dt_max, T_end - t)
        if reading == "MS":
            # displacement limit: half a local cell
            vmag = np.sqrt(vx * vx + vy * vy + vz * vz) + 1e-30
            ix = np.clip(np.searchsorted(g.X.e, px) - 1, 0, g.X.n - 1)
            iy = np.clip(np.searchsorted(g.Y.e, py) - 1, 0, g.Y.n - 1)
            iz = np.clip(np.searchsorted(g.Z.e, pz) - 1, 0, g.Z.n - 1)
            wmin = np.minimum(np.minimum(g.X.w[ix], g.Y.w[iy]), g.Z.w[iz])
            if spec.get("dt_rule", "disp") == "disp":     # half a local cell per step (rule of the first runs)
                dt = min(dt, 0.5 * np.min(wmin / vmag) + 1e-30 if len(px) else dt)
            elif len(px) and a_self is not None:          # 0.3 sqrt(cell / |a_self|): self-force accuracy
                am = np.sqrt(a_self[0] ** 2 + a_self[1] ** 2 + a_self[2] ** 2) + 1e-30
                dt = min(dt, 0.3 * float(np.min(np.sqrt(wmin / am))))
            dt = max(dt, 1e-6 * t_est, spec.get("dt_floor_test", 0.0) * t_est)
            # kick
            ox_, oy_, oz_ = np.empty(len(px)), np.empty(len(px)), np.empty(len(px))
            LIB.cic_interp(len(px), px, py, pz, *g.shape, g.X.c, g.Y.c, g.Z.c, *A, ox_, oy_, oz_)
            pv = push_vec(t)
            vx += 0.5 * dt * (ox_ + pv[0]); vy += 0.5 * dt * (oy_ + pv[1]); vz += 0.5 * dt * (oz_ + pv[2])
            px += dt * vx; py += dt * vy; pz += dt * vz
            neg = pz < 0
            pz[neg] = -pz[neg]; vz[neg] = -vz[neg]
            t += dt
            # remove: out of box, entering the core
            out = (np.abs(px) >= g.L) | (np.abs(py) >= g.L) | (pz >= g.Z.e[-1])
            if run.core is None:
                inc = np.zeros(len(px), bool)
            else:   # absorbed on entering a core cell (the same staircase surface as the single clock)
                ixc = np.clip(np.searchsorted(g.X.e, px) - 1, 0, g.X.n - 1)
                iyc = np.clip(np.searchsorted(g.Y.e, py) - 1, 0, g.Y.n - 1)
                izc = np.clip(np.searchsorted(g.Z.e, pz) - 1, 0, g.Z.n - 1)
                inc = run.core[(ixc * g.Y.n + iyc) * g.Z.n + izc] == 1
            outflow += 2 * q[out].sum(); absorbed += 2 * q[inc & ~out].sum()
            keep = ~(out | inc)
            px, py, pz, vx, vy, vz, q, pid = px[keep], py[keep], pz[keep], vx[keep], vy[keep], vz[keep], q[keep], pid[keep]
            px, py, pz = np.ascontiguousarray(px), np.ascontiguousarray(py), np.ascontiguousarray(pz)
            rho = deposit_MS()
            if stream == "ms_linear":
                drho_s = stream_linear(V)        # lagged one step (its share is tiny; printed)
            rho_field = rho + drho_s
            Xi, V, bc, info = fields(rho_field, Xi, V, t)
            A = accel(V, Xi, bc)
            ox_, oy_, oz_ = np.empty(len(px)), np.empty(len(px)), np.empty(len(px))
            LIB.cic_interp(len(px), px, py, pz, *g.shape, g.X.c, g.Y.c, g.Z.c, *A, ox_, oy_, oz_)
            pv = push_vec(t)
            vx += 0.5 * dt * (ox_ + pv[0]); vy += 0.5 * dt * (oy_ + pv[1]); vz += 0.5 * dt * (oz_ + pv[2])
            a_self = (ox_, oy_, oz_)
            rho_diag = rho + drho_s
        else:
            # single clock: one field step = CFL sub-steps in C (Godunov HJ + upwind continuity), fields frozen.
            # The clock is evolved everywhere (core included); the core holds its charge and absorbs what flows in.
            dt_field = dt
            dmode = (2 if mode_n == "circular" else 1) if push else 0
            sflag = {"off": 0, "along": 1, "perp": 2}[stream]
            ws = S["w_rel_h3"] if stream == "along" else (S["w"] if stream == "perp" else 0.0)
            ab = cd(0.0); of = cd(0.0)
            nsub = LIB.ss_advance(nx, ny, nz, pcx, pcy, pcz, g.X.w, g.Y.w, g.Z.w, s_t, rho, V, vp(core_u8),
                                  dmode, xe, Om if Om != 0 else 1.0, t, dt_field, 0.4, sflag, ws, g.L, rhoG,
                                  ctypes.byref(ab), ctypes.byref(of))
            absorbed += 2 * ab.value; outflow += 2 * of.value
            t += dt_field
            rho_field = rho - rhoG
            Xi, V, bc, info = fields(rho_field, Xi, V, t)
            rho_diag = rho_field
        step += 1
        Q = run.Q_enc(rho_diag)
        f_efe = Q / Q_efe
        f_iso = Q / Qiso
        rec["t"].append(t); rec["f_efe"].append(f_efe[run.ig].tolist()); rec["f_iso"].append(f_iso[run.ig].tolist())
        rec["absorbed"].append(absorbed); rec["outflow"].append(outflow); rec["dt"].append(dt)
        if stream == "ms_linear":
            rec["stream_share"].append((run.Q_enc(drho_s) / Q_efe)[run.ig].tolist())
        f_hist.append((t, f_efe.copy()))
        if time.time() - last_print > 20 or t >= T_end - 1e-12:
            last_print = time.time()
            print(f"step {step} t/t_est {t/t_est:.3f} dt {dt:.2e} om {om:.2f} f_EFE {np.round(f_efe[run.ig],4)} "
                  f"f_iso {np.round(f_iso[run.ig],4)} abs {absorbed:.3e} out {outflow:.3e} hold(R {info[0]:.1e} n {info[1]} gm {info[2]}) "
                  f"V its {info[3]} wall {time.time()-wall0:.0f}s", flush=True)
        # with a held core, f_EFE cannot fall below the core's share; on request ("stop_at_floor") a run stops when
        # the mobile charge is gone: f_EFE within 0.02 of the core's share at every graded radius, settled over t_est
        if spec.get("stop_at_floor") and run.core is not None and t > 2 * t_est and \
                np.all(f_efe[run.ig] - floor_share[run.ig] <= 0.02):
            tw = [h_ for h_ in f_hist if h_[0] >= t - t_est]
            if np.max(np.abs(tw[0][1][run.ig] - f_efe[run.ig])) <= 0.02:
                print("mobile charge gone (core floor) and settled", flush=True)
                break
        # stop when gone and settled
        if t > 2 * t_est and np.all(f_efe[run.ig] < 0.05):
            tw = [h_ for h_ in f_hist if h_[0] >= t - t_est]
            if np.max(np.abs(tw[0][1][run.ig] - f_efe[run.ig])) <= 0.02:
                print("charge gone and settled", flush=True)
                break
        if spec.get("max_wall", 1e9) < time.time() - wall0:
            print("wall budget reached", flush=True)
            break
        # a stalled run (the step has collapsed: the charge has piled into a clump) stops and writes what it has
        stall_n = stall_n + 1 if dt < 1e-4 * t_est else 0
        if stall_n >= 20:
            print("stalled: step below 1e-4 t_est for 20 steps", flush=True)
            stalled = True
            break

    if os.environ.get("MBF8_DIAG") == "1":
        uu = u_of(t, xe, Om, mode_n, push)
        if reading == "MS":
            r0 = np.sqrt(p0x[pid] ** 2 + p0y[pid] ** 2 + p0z[pid] ** 2)
            dxp = px - p0x[pid]
            for lo, hi in [(0.25, 0.3), (0.3, 0.4), (0.4, 0.6), (0.6, 1.0), (1.0, 2.0), (2.0, 4.0)]:
                m = (r0 >= lo) & (r0 < hi)
                if m.any():
                    print(f"DIAG MS r0 [{lo},{hi}) n {m.sum()} <dx> {np.average(dxp[m]):.4f} <vx> {np.average(vx[m]):.4f} "
                          f"drift {xe*t*t/2 if push else 0:.4f} u {uu[0]:.4f}")
        else:
            gx_, gy_, gz_ = cell_grad(g, s_t, None)
            for lo, hi in [(0.25, 0.3), (0.3, 0.4), (0.4, 0.6), (0.6, 1.0), (1.0, 2.0), (2.0, 4.0)]:
                m = (g.rc >= lo) & (g.rc < hi)
                print(f"DIAG SS r [{lo},{hi}) <vx> {np.average(uu[0] + gx_[m]):.4f} u {uu[0]:.4f}")
    # ------------------------------------------------------------------ final observables
    t_arr = np.array(rec["t"])
    F = np.array(rec["f_efe"])
    tf = []
    for i in range(ns):
        idx = np.where(F[:, i] < 0.5)[0]
        tf.append(float(t_arr[idx[0]]) if len(idx) else None)
    fin = f_hist[-1][1]
    below = fin < 0.5
    r_s = None
    for j in range(len(run.r_list)):
        if np.all(below[j:]):
            r_s = float(run.r_list[j])
            break
    res = dict(tag=tag, spec=spec, inputs=S, grid_shape=g.shape, grid_q=g.q, mutate=run.mutate,
               t_end=float(t), t_end_over_test=float(t / t_est), steps=step,
               f_efe_final=fin[run.ig].tolist(), f_iso_final=(f_hist[-1][1] * Q_efe / Qiso)[run.ig].tolist(),
               t_f=tf, t_f_over_test=[(x / t_est if x is not None else None) for x in tf],
               r_s=r_s, r_s_over_core=(r_s / run.rc_core if (r_s is not None and run.rc_core > 0) else None),
               r_list=run.r_list.tolist(), f_profile_final=fin.tolist(),
               Q_efe=Q_efe.tolist(), Q_iso=Qiso.tolist(), Q_core_share=(Q_core / Q_efe).tolist(),
               static_extra_over_newton=extra_over_newton[run.ig].tolist(),
               absorbed=absorbed, outflow=outflow, record=rec, wall_s=time.time() - wall0,
               stalled=stalled, hold_unsolvable_steps=fails["n"], hold_unsolvable_t=[fails["t"][0], fails["t"][-1]] if fails["t"] else None)
    # downsample the record
    nrec = len(rec["t"])
    if nrec > 400:
        keep = np.unique(np.linspace(0, nrec - 1, 400).astype(int))
        for k in rec:
            if rec[k]:
                rec[k] = [rec[k][i] for i in keep]
    with open(os.path.join(outdir, tag + ".json"), "w") as fh:
        json.dump(res, fh)
    print("DONE", tag, "f_EFE", np.round(fin[run.ig], 4), "t_f", tf, "r_s", r_s, flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
