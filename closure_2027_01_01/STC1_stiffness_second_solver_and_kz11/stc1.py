#!/usr/bin/env python3
"""STC1: a second, independent program for STF1B's stiffness length (FROZEN_CRITERIA.md, 9e2e21f1e5).

    lap Phi = 4 pi G (rho_b + rho_c),   rho_c - div(l^2 grad rho_c) = div[(1 - mu) grad Phi]/(4 pi G),
    mu(x) = x/(1 + x) - 0.003 min(1, (x/0.08)^2),   l = 1.0 kpc sqrt(M_b / 6.646e10 Msun).

Written from the equations. Cylindrical (R, z) cell-centred finite volumes, z >= 0 with mirror symmetry, geometric
stretching, rectangular box (Dirichlet Phi from the spherical rest solution of the total mass; rho_c zero flux), and
Newton-Krylov on Phi alone (rho_c eliminated by an LU-factored Helmholtz solve; GMRES with finite-difference
Jacobian products, preconditioned by the LU of div(mu grad .) with mu frozen).

    python3 -I -B stc1.py checks                 known answers C1 to C4, C6
    STC1_FEET=canonical python3 -I -B stc1.py main    the four A3 layouts of a footing (l = 0 and candidate M), C7
    STC1_FEET=canonical python3 -I -B stc1.py c5      grid and box check
    STC1_SAB=SB2 STC1_FEET=... python3 -I -B stc1.py main   sabotages SB1 (is the l = 0 column), SB2, SB3; SB4/SB5: checks

Units kpc, km/s, Msun. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, importlib.util, warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)
sys.dont_write_bytecode = True
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu, gmres, LinearOperator
from scipy.interpolate import RectBivariateSpline

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SAB = os.environ.get("STC1_SAB", "")
MODE = sys.argv[1] if len(sys.argv) > 1 else "checks"
FEET = tuple(f for f in os.environ.get("STC1_FEET", "canonical,alt").split(",") if f)
LOG = []; T0 = time.time()

# ------------------------------------------------------------------ constants, written anew
G = 4.30091e-6                                   # kpc (km/s)^2 / Msun
KPC_M = 3.0856775814913673e19
ACC = 1e6 / KPC_M                                # (km/s)^2/kpc -> m/s^2
A0 = {f: v / ACC * (2.0 if SAB == "SB4" else 1.0) for f, v in (("canonical", 9.3603e-11), ("alt", 1.1312e-10))}
R0 = 8.122
PC2 = 1e6
TWOPIG = (2.0 if SAB == "SB5" else 2 * math.pi) * G     # (km/s)^2/kpc per Msun/kpc^2
LMW, MMW = 1.0, 6.646e10
PLINE = (289.8, 313.8); KLINE = (38.4, 48.8); VCW = (222.0, 240.0); SIGW = (40.3, 53.9)


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def mu(x):
    return x / (1 + x) - 0.003 * np.minimum(1.0, (x / 0.08) ** 2)


def law_g(gN, a0):
    """g with g mu(g/a0) = gN (x mu(x) increasing), bisection in log."""
    y = np.asarray(gN, float) / a0
    lo = np.full(y.shape, -40.0); hi = np.full(y.shape, 40.0)
    for _ in range(140):
        m = 0.5 * (lo + hi); x = np.exp(m); f = x * mu(x) - y
        lo = np.where(f < 0, m, lo); hi = np.where(f >= 0, m, hi)
    return a0 * np.exp(0.5 * (lo + hi))


# ------------------------------------------------------------------ grid
def stretched(d0, grow, dcap, xflat, xmax, f=1.0):
    d0 = d0 / f; dcap = dcap / f; g = grow ** (1.0 / f)
    e = [0.0]; d = d0
    while e[-1] < xflat:
        e.append(e[-1] + d); d = min(d * g, dcap)
    g2 = (1 + (grow - 1) * 1.25) ** (1.0 / f)
    while e[-1] < xmax:
        d *= g2; e.append(e[-1] + d)
    e = np.array(e); e[-1] = xmax if e[-1] - xmax < 0.5 * (e[-1] - e[-2]) else e[-1]
    if e[-1] != xmax:                              # squeeze the far part so the last edge is xmax
        k = np.searchsorted(e, xflat); e[k:] = xflat + (e[k:] - xflat) * (xmax - xflat) / (e[-1] - xflat)
    return e


class Grid:
    def __init__(self, f=1.0, box=400.0):
        self.Re = stretched(0.02, 1.04, 0.1, 20.0, box, f)
        self.ze = stretched(0.005, 1.05, 0.05, 2.5, box, f)
        self.box = box
        self.Rc = 0.5 * (self.Re[1:] + self.Re[:-1]); self.zc = 0.5 * (self.ze[1:] + self.ze[:-1])
        self.N, self.M = len(self.Rc), len(self.zc)
        self.dR = np.diff(self.Re); self.dz = np.diff(self.ze)
        self.ring = 0.5 * (self.Re[1:] ** 2 - self.Re[:-1] ** 2)             # per radian
        self.V = self.ring[:, None] * self.dz[None, :]
        self.AR = self.Re[:, None] * self.dz[None, :]                       # (N+1, M)
        self.Az = np.repeat(self.ring[:, None], self.M + 1, axis=1)          # (N, M+1)
        self.dRc = np.diff(self.Rc); self.dzc = np.diff(self.zc)
        self.dRo = self.Re[-1] - self.Rc[-1]; self.dzo = self.ze[-1] - self.zc[-1]
        self.rR = np.hypot(self.Re[-1], self.zc); self.rz = np.hypot(self.Rc, self.ze[-1])   # Dirichlet face points
        n = self.N * self.M; self.n = n
        self.idx = np.arange(n).reshape(self.N, self.M)

    def desc(self):
        return f"{self.N} x {self.M} cells (R to {self.Re[-1]:.0f}, z to {self.ze[-1]:.0f} kpc; first steps {self.dR[0]*1e3:.1f} / {self.dz[0]*1e3:.1f} pc; dR at R0 {self.dR[np.searchsorted(self.Re, R0)-1]:.3f})"

    def cell_mass(self, rho):
        """per radian, half domain: int rho R dR dz; Gauss-Legendre 3x3, 8x8 in the inner 1 x 0.5 kpc."""
        M = np.zeros((self.N, self.M))
        inner = (self.Rc[:, None] < 1.0) & (self.zc[None, :] < 0.5)
        for nq, mask in ((3, ~inner), (8, inner)):
            x, w = np.polynomial.legendre.leggauss(nq)
            acc = np.zeros((self.N, self.M))
            for a in range(nq):
                Rq = self.Rc + 0.5 * self.dR * x[a]
                for b in range(nq):
                    zq = self.zc + 0.5 * self.dz * x[b]
                    RR, ZZ = np.meshgrid(Rq, zq, indexing="ij")
                    acc += w[a] * w[b] * rho(RR, ZZ) * RR
            acc *= 0.25 * self.dR[:, None] * self.dz[None, :]
            M[mask] = acc[mask]
        return M

    def matrix(self, kR, kz, dirichlet=True):
        """sparse div(k grad .) on cells (flux form). kR (N+1, M), kz (N, M+1). Outer faces Dirichlet (value part left
        out) or zero flux; axis and plane zero flux."""
        cR = kR[1:-1] * self.AR[1:-1] / self.dRc[:, None]                  # (N-1, M)
        cz = kz[:, 1:-1] * self.Az[:, 1:-1] / self.dzc[None, :]            # (N, M-1)
        diag = np.zeros((self.N, self.M))
        diag[:-1] -= cR; diag[1:] -= cR; diag[:, :-1] -= cz; diag[:, 1:] -= cz
        if dirichlet:
            diag[-1] -= kR[-1] * self.AR[-1] / self.dRo
            diag[:, -1] -= kz[:, -1] * self.Az[:, -1] / self.dzo
        I = self.idx
        rows = np.concatenate([I.ravel(), I[:-1].ravel(), I[1:].ravel(), I[:, :-1].ravel(), I[:, 1:].ravel()])
        cols = np.concatenate([I.ravel(), I[1:].ravel(), I[:-1].ravel(), I[:, 1:].ravel(), I[:, :-1].ravel()])
        vals = np.concatenate([diag.ravel(), cR.ravel(), cR.ravel(), cz.ravel(), cz.ravel()])
        return sparse.csc_matrix((vals, (rows, cols)), shape=(self.n, self.n))


class Problem:
    """one body on one grid: rho_b, footing (a0 or None = Newton), l, Dirichlet Phi on the box."""

    def __init__(self, gr, rho, a0, l, Mtot=None, bc_mass=None):
        self.gr = gr; self.a0 = a0; self.l = l
        self.Mb = gr.cell_mass(rho); self.Mtot = 4 * math.pi * self.Mb.sum() if Mtot is None else Mtot
        Mbc = self.Mtot if bc_mass is None else bc_mass
        self.PbR = self.phi_bc(gr.rR, Mbc); self.Pbz = self.phi_bc(gr.rz, Mbc)
        self.rhs = 4 * math.pi * G * self.Mb
        self.H = None
        if a0 is not None and l > 0:
            L0 = gr.matrix(np.ones((gr.N + 1, gr.M)), np.ones((gr.N, gr.M + 1)), dirichlet=False)
            sgn = -1.0 if SAB == "SB3" else 1.0
            self.H = splu((sparse.diags(gr.V.ravel()) - sgn * l * l * L0).tocsc())

    def phi_bc(self, r, M):
        if self.a0 is None:
            return -G * M / r
        rr = np.geomspace(0.5 * r.min(), 2 * r.max(), 4001); g = law_g(G * M / rr ** 2, self.a0)
        Pc = np.concatenate([[0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(rr))])
        return np.interp(r, rr, Pc)

    def grads(self, P):
        gr = self.gr
        gRf = np.zeros((gr.N + 1, gr.M)); gzf = np.zeros((gr.N, gr.M + 1))
        gRf[1:-1] = np.diff(P, axis=0) / gr.dRc[:, None]; gRf[-1] = (self.PbR - P[-1]) / gr.dRo
        gzf[:, 1:-1] = np.diff(P, axis=1) / gr.dzc[None, :]; gzf[:, -1] = (self.Pbz - P[:, -1]) / gr.dzo
        return gRf, gzf

    def mags(self, gRf, gzf):
        cR = 0.5 * (gRf[:-1] + gRf[1:]); cz = 0.5 * (gzf[:, :-1] + gzf[:, 1:])
        mR = np.zeros_like(gRf); mz = np.zeros_like(gzf)
        mR[1:-1] = np.hypot(gRf[1:-1], 0.5 * (cz[:-1] + cz[1:])); mR[-1] = np.hypot(gRf[-1], cz[-1]); mR[0] = np.abs(cz[0])
        mz[:, 1:-1] = np.hypot(gzf[:, 1:-1], 0.5 * (cR[:, :-1] + cR[:, 1:])); mz[:, -1] = np.hypot(gzf[:, -1], cR[:, -1]); mz[:, 0] = np.abs(cR[:, 0])
        return mR, mz

    def fdiv(self, gRf, gzf, kR=1.0, kz=1.0):
        gr = self.gr
        FR = kR * gRf * gr.AR; Fz = kz * gzf * gr.Az
        return np.diff(FR, axis=0) + np.diff(Fz, axis=1)

    def mass_c(self, P):
        """cold mass per cell (per radian) for the field P: V H^-1 m_ph (candidate M) or m_ph (l = 0)."""
        gRf, gzf = self.grads(P); mR, mz = self.mags(gRf, gzf)
        mph = self.fdiv(gRf, gzf, 1 - mu(mR / self.a0), 1 - mu(mz / self.a0)) / (4 * math.pi * G)
        if self.H is None:
            return mph
        return self.gr.V * self.H.solve(mph.ravel()).reshape(mph.shape)

    def F(self, P):
        gRf, gzf = self.grads(P); lap = self.fdiv(gRf, gzf)
        if self.a0 is None:
            return lap - self.rhs
        return lap - self.rhs - 4 * math.pi * G * self.mass_c(P)

    def precond(self, P):
        gr = self.gr
        if self.a0 is None:
            kR, kz = np.ones((gr.N + 1, gr.M)), np.ones((gr.N, gr.M + 1))
        else:
            mR, mz = self.mags(*self.grads(P)); kR, kz = mu(mR / self.a0), mu(mz / self.a0)
        return splu(gr.matrix(kR, kz))

    def newton_start(self):
        gr = self.gr; L = splu(gr.matrix(np.ones((gr.N + 1, gr.M)), np.ones((gr.N, gr.M + 1))))
        # Dirichlet value part: flux through outer faces = AR (Pb - P)/d  ->  move Pb part to the right side
        b = self.rhs.copy(); b[-1] -= gr.AR[-1] * self.PbR / gr.dRo; b[:, -1] -= gr.Az[:, -1] * self.Pbz / gr.dzo
        return L.solve(b.ravel()).reshape(gr.N, gr.M)

    def solve(self, P=None, maxit=40, verbose=False):
        gr = self.gr
        if SAB == "SB3":
            maxit = min(maxit, 10)                       # D2: the wrong-sign sabotage gets 10 Newton steps (operational)
        P = self.newton_start() if P is None else P.copy()
        if self.a0 is None:
            return dict(P=P, it=0, conv=True)
        prev = None; conv = False
        for it in range(1, maxit + 1):
            Fp = self.F(P); lu = self.precond(P)
            Mop = LinearOperator((gr.n, gr.n), matvec=lambda v: lu.solve(v))
            pn = float(np.max(np.abs(lu.solve(Fp.ravel()))))
            scale = float(np.ptp(P))

            def jv(v, P=P, Fp=Fp):
                vm = float(np.max(np.abs(v)))
                if vm == 0:
                    return np.zeros_like(v)
                h = 1e-7 * scale / vm
                return ((self.F(P + h * v.reshape(P.shape)) - Fp) / h).ravel()

            J = LinearOperator((gr.n, gr.n), matvec=jv)
            d, info = gmres(J, -Fp.ravel(), rtol=1e-3, atol=0.0, restart=40, maxiter=3, M=Mop)
            d = d.reshape(P.shape)
            t = 1.0                                           # backtracking on the preconditioned residual
            while t > 1e-3:
                Pn = P + t * d; pnn = float(np.max(np.abs(lu.solve(self.F(Pn).ravel()))))
                if pnn < pn or pnn < 1e-10 * scale:
                    break
                t *= 0.5
            P = Pn
            obs = quick(self, P)
            step = t * float(np.max(np.abs(d))) / scale
            dob = None if prev is None else max(abs(obs[k] / prev[k] - 1) for k in obs)
            if verbose:
                say(f"      newton {it}: step {step:.2e} t {t:g} gmres {info} res {pnn/scale:.2e} obs {obs} dobs {dob}")
            prev = obs
            if step < 1e-9 and dob is not None and dob < 1e-6:
                conv = True; break
        return dict(P=P, it=it, conv=conv)


# ------------------------------------------------------------------ read-outs
def spline_patch(pb, P, Rlo, Rhi, zhi=3.0):
    gr = pb.gr
    i0 = max(np.searchsorted(gr.Rc, Rlo) - 2, 0); i1 = min(np.searchsorted(gr.Rc, Rhi) + 2, gr.N)
    j1 = np.searchsorted(gr.zc, zhi) + 2
    z = np.concatenate([-gr.zc[:j1][::-1], gr.zc[:j1]]); Pz = np.concatenate([P[i0:i1, :j1][:, ::-1], P[i0:i1, :j1]], axis=1)
    return RectBivariateSpline(gr.Rc[i0:i1], z, Pz, kx=3, ky=3, s=0)


def quick(pb, P):
    S = spline_patch(pb, P, R0 - 0.6, R0 + 0.6)
    return dict(p=float(S(R0, 0.4)[0, 0] - S(R0, 0.0)[0, 0]), k=float(S(R0, 0.35, dy=1)[0, 0]),
                v=math.sqrt(R0 * max(float(S(R0, 0.0, dx=1)[0, 0]), 0.0)), k11=float(S(R0, 1.1, dy=1)[0, 0]))


def readout(pb, P, rho=None):
    S = spline_patch(pb, P, R0 - 0.6, R0 + 0.6)
    o = dict(Phi400=float(S(R0, 0.4)[0, 0] - S(R0, 0.0)[0, 0]), Phi500=float(S(R0, 0.5)[0, 0] - S(R0, 0.0)[0, 0]))
    for Z in (0.35, 0.5, 0.8, 1.0, 1.1):
        dz = float(S(R0, Z, dy=1)[0, 0]); o[f"KZ{Z}"] = dz / TWOPIG / PC2
        zz = np.linspace(-Z, Z, 401)
        rad = np.array([float(S(R0, q, dx=2)[0, 0] + S(R0, q, dx=1)[0, 0] / R0) for q in zz])
        o[f"ST{Z}"] = (2 * dz + float(np.trapz(rad, zz))) / (2 * TWOPIG) / PC2
    o["vc"] = {}
    for R in (R0, 12.0, 16.0):
        Sv = spline_patch(pb, P, R - 0.6, R + 0.6, zhi=1.0)
        o["vc"][f"{R:g}"] = math.sqrt(R * max(float(Sv(R, 0.0, dx=1)[0, 0]), 0.0))
    if rho is not None and pb.a0 is not None:               # direct column of rho_b + rho_c within 1.1 kpc
        mc = pb.mass_c(P) / pb.gr.V; gr = pb.gr
        i = np.searchsorted(gr.Rc, R0) - 1; w = (R0 - gr.Rc[i]) / (gr.Rc[i + 1] - gr.Rc[i])
        rc = (1 - w) * mc[i] + w * mc[i + 1]
        zq = np.linspace(0, 1.1, 2201)
        colc = 2 * float(np.trapz(np.interp(zq, gr.zc, rc), zq)); colb = 2 * float(np.trapz(rho(np.full_like(zq, R0), zq), zq))
        o["col1.1"] = (colb + colc) / PC2; o["colb1.1"] = colb / PC2; o["colc1.1"] = colc / PC2
    return o


# ------------------------------------------------------------------ layouts (RSV1's, read-only)
def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m
    s.loader.exec_module(m); return m


_R2 = {}


def layout(Rd1, s, b):
    if "m" not in _R2:
        for v in ("RSV1A_SAB", "RSV1B_SAB", "ODF1_SABOTAGE"):
            os.environ.pop(v, None)
        _R2["m"] = load("rsv1b_ro", os.path.join(ROOT, "closure_2027_01_01", "RSV1_rest_solution_variants_near_sun", "rsv1_addendum2.py"))
    return _R2["m"].layout(Rd1, 2.0, True, s, b)


def sigma11(rho):
    z = np.linspace(-1.1, 1.1, 4401); return float(np.trapz(rho(np.full_like(z, R0), z), z)) / PC2


# STF1B A3's printed numbers (program 1): (Rd1, s, b): l, AQUAL (p, k, vc), M (p, k, vc0, vc12, vc16)
A3 = {"canonical": {(2.5, 1.0, 2.0): (1.065, (381.9, 55.4, 229.8), (306.8, 45.2, 227.2, 216.5, 207.7)),
                    (2.15, 1.15, 1.0): (1.050, (369.7, 53.7, 230.9), (298.8, 44.1, 228.1, 215.2, 205.6)),
                    (2.15, 1.15, 1.5): (1.082, (368.8, 53.7, 236.6), (300.5, 44.4, 233.8, 219.7, 209.5)),
                    (2.15, 1.15, 2.0): (1.112, (368.3, 53.7, 242.1), (302.4, 44.7, 239.3, 224.0, 213.3))},
      "alt": {(2.5, 1.0, 1.5): (1.033, (401.9, 58.2, 229.2), (311.0, 45.9, 226.1, 218.0, 210.5)),
              (2.5, 1.0, 2.0): (1.065, (399.8, 58.0, 235.1), (312.5, 46.1, 232.0, 222.6, 214.5)),
              (2.15, 1.15, 1.0): (1.050, (387.0, 56.2, 236.2), (304.5, 45.0, 233.0, 221.3, 212.4)),
              (2.15, 1.15, 1.5): (1.082, (385.6, 56.1, 241.9), (306.2, 45.3, 238.7, 225.8, 216.3))}}

# MPD4's measurements at 1.0 and 1.1 kpc: id, team, kind, Z, value, sigma_up, sigma_down
MEAS = [("KG", "T1", "KZ", 1.1, 71.0, 6.0, 6.0), ("HF11", "T2", "SR", 1.1, 74.0, 6.0, 6.0),
        ("ZH", "T3", "KZ", 1.0, 67.0, 6.0, 6.0), ("BR", "T3", "SR", 1.1, 68.0, 4.0, 4.0),
        ("BI10", "T4", "KZ", 1.0, 68.5, 1.0, 1.0), ("XI", "T5", "KZ", 1.0, 78.7, 3.9, 4.7),
        ("GU", "T5", "KZ", 1.0, 74.7, 1.4, 1.4), ("HO", "T6", "SR", 1.1, 72.0, 6.0, 9.0)]
TEAMS = ("T1", "T2", "T3", "T4", "T5", "T6")
INFO = [("Li & Widrow 2021 Phi(0.5)", "Phi500", 376.1, 4.6, 4.6), ("Li & Widrow 2022 KZ(0.5)", "KZ0.5", 48.8, 0.4, 0.4),
        ("Bienayme 2024 KZ(0.5) (5 % nominal)", "KZ0.5", 45.4, 2.27, 2.27), ("Holmberg & Flynn 2004 SR(0.8)", "SR0.8", 65.0, 6.0, 6.0),
        ("Bienayme 2014 KZ(0.35)", "KZ0.35", 44.2, 2.3, 2.9)]


def nf(m, v, su, sd):
    return (m - v) / (su if m >= v else sd)


def score11(o):
    res = {}
    for mid, t, kind, Z, v, su, sd in MEAS:
        if kind == "KZ":
            n = nf(o[f"KZ{Z}"], v, su, sd); used = "KZ"
        else:
            a, b = nf(o[f"KZ{Z}"], v, su, sd), nf(o[f"ST{Z}"], v, su, sd)
            n, used = (a, "KZ") if abs(a) <= abs(b) else (b, "ST")
        res[mid] = dict(team=t, n=n, used=used)
    agree = [t for t in TEAMS if any(abs(d["n"]) <= 2 for d in res.values() if d["team"] == t)]
    tens = [t for t in TEAMS if all(abs(d["n"]) > 3 for d in res.values() if d["team"] == t)]
    return dict(n=res, agree=agree, tension=tens, holds=len(agree) >= 4)


def info(o):
    out = []
    for lab, key, v, su, sd in INFO:
        if key.startswith("SR"):
            Z = float(key[2:]); a, b = nf(o[f"KZ{Z}"], v, su, sd), nf(o[f"ST{Z}"], v, su, sd); n = a if abs(a) <= abs(b) else b
            m = o[f"KZ{Z}"] if abs(a) <= abs(b) else o[f"ST{Z}"]
        else:
            m = o[key]; n = nf(m, v, su, sd)
        out.append((lab, m, v, n))
    return out


def lval(Mtot):
    return LMW * math.sqrt(Mtot / MMW)


# ------------------------------------------------------------------ known answers
def checks():
    ok = {}
    gr = Grid(); say("grid", gr.desc())
    # C6 units
    u = TWOPIG * PC2                     # 2 pi G x 1 Msun/pc^2 = 2 pi G x 1e6 Msun/kpc^2 (D1: the first version had a stray / 1e12 * 1e6)
    ok["C6"] = abs(u / 27.02 - 1) <= 1e-3
    say(f"C6 2 pi G x 1 Msun/pc^2 = {u:.3f} (km/s)^2/kpc vs 27.02: {'PASS' if ok['C6'] else 'FAIL'}")
    # C2 Newton exponential disc vs Hankel (ODF1's analytic formula, read-only)
    od = load("odf1_solver_ro", os.path.join(ROOT, "closure_2026_12_31", "ODF1_off_disc_field", "odf1_solver.py"))
    S0, Rd, h = 8.9e8, 2.5, 0.3
    rho = lambda R, z: S0 / (2 * h) * np.exp(-np.abs(z) / h - R / Rd)
    pb = Problem(gr, rho, None, 0.0); P = pb.solve()["P"]; S = spline_patch(pb, P, R0 - 0.6, R0 + 0.6)
    c2 = True
    for Z in (0.35, 1.1):
        kn = float(S(R0, Z, dy=1)[0, 0]); ka = float(np.atleast_1d(od.kz_expdisc_hankel(S0, Rd, h, R0, Z))[0])
        g = abs(kn / ka - 1) <= 5e-3; c2 &= g
        say(f"C2 Newton disc K_z({Z}) {kn:.3f} vs Hankel {ka:.3f} ({kn / ka - 1:+.4f}): {'PASS' if g else 'FAIL'}")
    ok["C2"] = c2
    # C3 Helmholtz smoother on a point-like Plummer
    Mp, bp, l = 1e10, 0.02, 1.0
    rhoP = lambda R, z: 3 * Mp / (4 * math.pi * bp ** 3) * (1 + (R * R + z * z) / bp ** 2) ** -2.5
    m = gr.cell_mass(rhoP)
    L0 = gr.matrix(np.ones((gr.N + 1, gr.M)), np.ones((gr.N, gr.M + 1)), dirichlet=False)
    sg = -1.0 if SAB == "SB3" else 1.0
    rs = splu((sparse.diags(gr.V.ravel()) - sg * l * l * L0).tocsc()).solve(m.ravel()).reshape(m.shape)
    ms = rs * gr.V
    rc = np.hypot(gr.Rc[:, None], gr.zc[None, :]); c3 = abs(ms.sum() / m.sum() - 1) <= 1e-6
    say(f"C3 total kept: {ms.sum() / m.sum() - 1:+.2e}")
    for r in (1.0, 2.0, 5.0):
        enc = 4 * math.pi * ms[rc < r].sum(); ref = Mp * (1 - (1 + r / l) * math.exp(-r / l))
        g = abs(enc / ref - 1) <= 0.02; c3 &= g
        say(f"C3 smoothed mass inside r = {r}: {enc:.4e} vs {ref:.4e} ({enc / ref - 1:+.4f}): {'PASS' if g else 'FAIL'}")
    ok["C3"] = bool(c3)
    # C4 far field
    Mp, bp = 6e10, 3.0
    rhoP = lambda R, z: 3 * Mp / (4 * math.pi * bp ** 3) * (1 + (R * R + z * z) / bp ** 2) ** -2.5
    for foot in FEET:
        a0 = A0[foot]; pb = Problem(gr, rhoP, a0, 0.0); o = pb.solve()
        c4 = o["conv"]
        for r in (30.0, 60.0, 100.0):
            Sv = spline_patch(pb, o["P"], r - 3, r + 3, zhi=1.0); v = math.sqrt(r * float(Sv(r, 0.0, dx=1)[0, 0]))
            gN = G * Mp * r / (r * r + bp * bp) ** 1.5; vr = math.sqrt(r * float(law_g(np.array([gN]), A0["canonical" if foot == "canonical" else "alt"] / (2.0 if SAB == "SB4" else 1.0))[0]))
            g = abs(v / vr - 1) <= 5e-3; c4 &= g
            say(f"C4 {foot} Plummer 6e10 v_c({r:g}) {v:.2f} vs law {vr:.2f} ({v / vr - 1:+.4f}): {'PASS' if g else 'FAIL'}")
        ok[f"C4_{foot}"] = bool(c4)
    # C1 l = 0 on RSV1's (2.15, 1.0, 2.0)
    rho = layout(2.15, 1.0, 2.0)
    for foot in FEET:
        pb = Problem(gr, rho, A0[foot], 0.0); o = pb.solve(); q = readout(pb, o["P"])
        ref = {"canonical": (343.5, 232.8), "alt": (359.4, 238.1)}[foot]
        g = o["conv"] and abs(q["Phi400"] / ref[0] - 1) <= 0.01 and abs(q["vc"][f"{R0:g}"] / ref[1] - 1) <= 5e-3
        ok[f"C1_{foot}"] = bool(g)
        say(f"C1 {foot} l = 0 (2.15, 1.0, 2.0): Phi400 {q['Phi400']:.2f} vs {ref[0]} ({q['Phi400'] / ref[0] - 1:+.4f}), v_c(R0) {q['vc'][f'{R0:g}']:.2f} vs {ref[1]} ({q['vc'][f'{R0:g}'] / ref[1] - 1:+.4f}), {o['it']} Newton steps: {'PASS' if g else 'FAIL'}")
    tag = SAB or "none"
    json.dump(ok, open(os.path.join(HERE, f"stc1_checks_{tag}.json"), "w"), indent=1)
    open(os.path.join(HERE, f"stc1_checks_{tag}.out"), "w").write("\n".join(LOG) + "\n")


def agree_row(q0, q, ref):
    l, aq, mm = ref
    d = dict(aq_p=q0["Phi400"] / aq[0] - 1, aq_k=q0["KZ0.35"] / aq[1] - 1, aq_v=q0["vc"][f"{R0:g}"] / aq[2] - 1,
             p=q["Phi400"] / mm[0] - 1, k=q["KZ0.35"] / mm[1] - 1, v0=q["vc"][f"{R0:g}"] / mm[2] - 1,
             v12=q["vc"]["12"] / mm[3] - 1, v16=q["vc"]["16"] / mm[4] - 1)
    ok = all(abs(d[k]) <= 0.02 for k in ("aq_p", "aq_k", "p", "k")) and all(abs(d[k]) <= 0.01 for k in ("aq_v", "v0", "v12", "v16"))
    tight = abs(q["Phi400"] - mm[0]) <= 2.0 and abs(q["KZ0.35"] - mm[1]) <= 0.9
    return d, bool(ok), bool(tight)


def main():
    tag = SAB or "none"
    for foot in FEET:
        say(f"STC1 program 2, {foot} (a0 = {A0[foot]:.2f} (km/s)^2/kpc), sabotage {tag}")
        gr = Grid(); say("grid", gr.desc())
        rows = []
        for key, ref in A3[foot].items():
            t = time.time(); rho = layout(*key); sig = sigma11(rho)
            pb0 = Problem(gr, rho, A0[foot], 0.0); o0 = pb0.solve(); q0 = readout(pb0, o0["P"])
            l = lval(pb0.Mtot) * (3.0 if SAB == "SB2" else 1.0) * (0.0 if SAB == "SB1" else 1.0)
            pb = Problem(gr, rho, A0[foot], l, Mtot=pb0.Mtot); o = pb.solve() if l > 0 else o0
            q = readout(pb, o["P"], rho) if l > 0 else readout(pb0, o0["P"])
            # C7: one more Newton step
            c7 = None
            if l > 0 and o["conv"]:
                o2 = pb.solve(P=o["P"], maxit=1); q2 = quick(pb, o2["P"]); q1 = quick(pb, o["P"])
                c7 = max(abs(q2[k] / q1[k] - 1) for k in q1) <= 1e-5 and abs(q["ST1.1"] / q["col1.1"] - 1) <= 0.01
            d, ok, tight = agree_row(q0, q, ref)
            inwin = dict(vc=VCW[0] <= q["vc"][f"{R0:g}"] <= VCW[1], sig=SIGW[0] <= sig <= SIGW[1], P=PLINE[0] <= q["Phi400"] <= PLINE[1], K=KLINE[0] <= q["KZ0.35"] <= KLINE[1])
            sc = score11(q)
            r = dict(layout=key, l=l, l_stf1b=ref[0], Mtot=pb0.Mtot, sigma11=sig, conv0=o0["conv"], conv=o["conv"], it0=o0["it"], it=o["it"],
                     aqual=q0, M=q, agree=d, AGREE=ok and o["conv"] and o0["conv"], tight=tight, C7=c7, windows=inwin, all_windows=all(inwin.values()) and o["conv"],
                     kz11=sc, info=info(q))
            rows.append(r)
            say(f"  layout Rd1 {key[0]} s {key[1]} b {key[2]}: M_b {pb0.Mtot:.4e}, l {l:.4f} (STF1B {ref[0]}), Sigma1.1 {sig:.1f}; Newton steps {o0['it']} / {o['it']} conv {o0['conv']} / {o['conv']}  [{time.time() - t:.0f} s]")
            say(f"     AQUAL  Phi400 {q0['Phi400']:6.1f} (STF1B {ref[1][0]}, {d['aq_p']:+.4f})  KZ0.35 {q0['KZ0.35']:5.2f} ({ref[1][1]}, {d['aq_k']:+.4f})  v_c {q0['vc'][f'{R0:g}']:6.2f} ({ref[1][2]}, {d['aq_v']:+.4f})")
            say(f"     M      Phi400 {q['Phi400']:6.1f} (STF1B {ref[2][0]}, {d['p']:+.4f})  KZ0.35 {q['KZ0.35']:5.2f} ({ref[2][1]}, {d['k']:+.4f})  v_c {q['vc'][f'{R0:g}']:6.2f} / {q['vc']['12']:6.2f} / {q['vc']['16']:6.2f} ({d['v0']:+.4f} {d['v12']:+.4f} {d['v16']:+.4f})")
            say(f"     AGREE {r['AGREE']} (tight {tight}); windows {inwin} -> {'ALL' if r['all_windows'] else 'not all'}; C7 {c7}")
            say(f"     KZ 0.5 {q['KZ0.5']:.1f} 0.8 {q['KZ0.8']:.1f} 1.0 {q['KZ1.0']:.1f} 1.1 {q['KZ1.1']:.1f}; ST 0.8 {q['ST0.8']:.1f} 1.0 {q['ST1.0']:.1f} 1.1 {q['ST1.1']:.1f}"
                + (f" (direct column 1.1: {q['col1.1']:.1f} = stars+gas {q['colb1.1']:.1f} + cold {q['colc1.1']:.1f})" if "col1.1" in q else "") + f"; Phi(0.5) {q['Phi500']:.1f}")
            say(f"     1.1 kpc: " + " ".join(f"{k} {v['n']:+.1f}{'*' if v['used'] == 'ST' else ''}" for k, v in sc["n"].items())
                + f" | agree {len(sc['agree'])} of 6 {sc['agree']}; in tension {sc['tension']}; LINE {'HOLDS' if sc['holds'] else 'FAILS'}")
            say("     info: " + "; ".join(f"{lab}: {m:.1f} vs {v} (n {n:+.1f})" for lab, m, v, n in r["info"]))
        json.dump(rows, open(os.path.join(HERE, f"stc1_main_{foot}_{tag}.json"), "w"), indent=1,
                  default=lambda x: float(x) if isinstance(x, (np.floating, np.integer)) else (bool(x) if isinstance(x, np.bool_) else str(x)))
    open(os.path.join(HERE, f"stc1_main_{'_'.join(FEET)}_{tag}.out"), "w").write("\n".join(LOG) + "\n")


def c5():
    key = (2.15, 1.15, 1.0); rho = layout(*key)
    for foot in FEET:
        res = {}
        for lab, gr in (("base", Grid()), ("fine x1.5", Grid(f=1.5)), ("box 800", Grid(box=800.0))):
            t = time.time(); say(f"C5 {foot} {lab}: {gr.desc()}")
            pb0 = Problem(gr, rho, A0[foot], 0.0); l = lval(pb0.Mtot)
            pb = Problem(gr, rho, A0[foot], l, Mtot=pb0.Mtot); o = pb.solve(); q = readout(pb, o["P"])
            res[lab] = q
            say(f"   Phi400 {q['Phi400']:.2f} KZ0.35 {q['KZ0.35']:.3f} KZ1.1 {q['KZ1.1']:.3f} v_c {q['vc'][f'{R0:g}']:.3f} l {l:.4f} conv {o['conv']} ({o['it']})  [{time.time() - t:.0f} s]")
        ok = True
        for lab in ("fine x1.5", "box 800"):
            d = [abs(res[lab][k] / res["base"][k] - 1) for k in ("Phi400", "KZ0.35", "KZ1.1")] + [abs(res[lab]["vc"][f"{R0:g}"] / res["base"]["vc"][f"{R0:g}"] - 1)]
            g = max(d) <= 5e-3; ok &= g
            say(f"C5 {foot} {lab}: largest change {max(d):.4%}: {'PASS' if g else 'FAIL'}")
        json.dump(dict(ok=bool(ok), res=res), open(os.path.join(HERE, f"stc1_c5_{foot}.json"), "w"), indent=1)
    open(os.path.join(HERE, f"stc1_c5_{'_'.join(FEET)}.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    {"checks": checks, "main": main, "c5": c5}[MODE]()
    say(f"run time {time.time() - T0:.0f} s")
