#!/usr/bin/env python3
"""ODF1 solver: the axisymmetric field equation of the action on record at rest (FROZEN_CRITERIA.md section 1)

    div[ mu(|grad Phi|/a0) grad Phi ] = 4 pi G rho_b,   mu(x) = x/(1+x) - eps min(1, (x/0.08)^2),  eps = 0.003

Finite volumes on a spherical grid (ln r, latitude), mirror symmetry about the plane, Phi = 0 on the outer sphere,
Picard iteration on mu with relaxation and sparse LU. Written in this lane; the record's solver (PSR1, an (R, z) grid)
is used only as the second program (K5).

    python3 -I -B odf1_solver.py checks [SABOTAGE]     known answers K1 to K3, K6; SABOTAGE in S1 S2 S3 S4
Units: kpc, km/s, Msun; accelerations in (km/s)^2/kpc unless said. Information only; adopts nothing; no gate word moves;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, math, importlib.util
sys.dont_write_bytecode = True
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
from scipy.interpolate import RegularGridInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
G = 4.30091e-6
KPC_M = 3.0856775814913673e19
ACC = 1e6 / KPC_M                                   # (km/s)^2/kpc -> m/s^2
A0_SI = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
A0 = {k: v / ACC for k, v in A0_SI.items()}
FOOT = ("canonical", "alt")
R0 = 8.122
EPS = 0.003
SAB = os.environ.get("ODF1_SABOTAGE", "")           # S1 .. S4, for the sabotage runs only


def mu_record(x, eps=EPS):
    if SAB == "S1":
        return np.ones_like(x)
    if SAB == "S2":
        return x / np.sqrt(1 + x * x)
    return x / (1 + x) - eps * np.minimum(1.0, (x / 0.08) ** 2)


def a0_of(foot):
    return A0[foot] * (2.0 if SAB == "S3" else 1.0)


def invert_law(y, mu=mu_record, eps=EPS):
    """x with x mu(x) = y (x mu is increasing), vectorised bisection in log x."""
    y = np.asarray(y, float)
    lo, hi = np.full(y.shape, -30.0), np.full(y.shape, 30.0)
    for _ in range(120):
        m = 0.5 * (lo + hi); x = np.exp(m)
        f = x * mu(x, eps) - y
        lo = np.where(f < 0, m, lo); hi = np.where(f >= 0, m, hi)
    return np.exp(0.5 * (lo + hi))


GL_X = np.array([-math.sqrt(0.6), 0.0, math.sqrt(0.6)]); GL_W = np.array([5 / 9, 8 / 9, 5 / 9])


class SphGrid:
    """cells in ln r (r_min .. r_max) and latitude lam = pi/2 - theta from the plane (0) to the pole (pi/2)."""

    def __init__(self, f=1, r_min=1e-3, r_max=4000.0, dlnr=0.03, dlam0=0.002, glam=1.04):
        self.f = f
        n_r = int(round(math.log(r_max / r_min) / (dlnr / f)))
        self.re = r_min * np.exp(np.linspace(0, math.log(r_max / r_min), n_r + 1))
        d = [dlam0 / f]
        while sum(d) < math.pi / 2:
            d.append(d[-1] * (1 + (glam - 1) / f))
        d = np.array(d); d *= (math.pi / 2) / d.sum()
        self.le = np.concatenate([[0.0], np.cumsum(d)])                   # latitude edges, 0 = plane
        self.rc = np.sqrt(self.re[:-1] * self.re[1:]); self.lc = 0.5 * (self.le[:-1] + self.le[1:])
        self.nr, self.nl = len(self.rc), len(self.lc)
        sl = np.sin(self.le)                                              # = cos theta at the edges
        self.dcos = np.diff(sl)                                           # cos(theta_upper) - cos(theta_lower) > 0
        self.V = (np.diff(self.re ** 3) / 3)[:, None] * self.dcos[None, :]          # per 2 pi
        self.Ar = (self.re[1:-1] ** 2)[:, None] * self.dcos[None, :]               # inner radial faces
        self.Aro = self.re[-1] ** 2 * self.dcos                                    # outer face
        self.Al = (np.diff(self.re ** 2) / 2)[:, None] * np.cos(self.le[1:-1])[None, :]   # inner latitude faces (sin theta = cos lam)
        self.drc = np.diff(self.rc); self.dro = self.re[-1] - self.rc[-1]
        self.dlc = np.diff(self.lc)
        idx = np.arange(self.nr * self.nl).reshape(self.nr, self.nl)
        self.rows = np.concatenate([idx.ravel(), idx[:-1].ravel(), idx[1:].ravel(), idx[:, :-1].ravel(), idx[:, 1:].ravel()])
        self.cols = np.concatenate([idx.ravel(), idx[1:].ravel(), idx[:-1].ravel(), idx[:, 1:].ravel(), idx[:, :-1].ravel()])

    def desc(self):
        return (f"f = {self.f}: {self.nr} x {self.nl} cells, r {self.re[0]:g} to {self.re[-1]:g} kpc, dln r {np.log(self.re[1]/self.re[0]):.4f}, "
                f"first latitude step {self.le[1]:.5f} rad ({self.le[1]*R0*1000:.1f} pc at R0)")

    def cell_mass(self, rho):
        """int rho r^2 cos(lam) dr dlam per cell (per 2 pi), 3 x 3 Gauss-Legendre in (r, lam)."""
        M = np.zeros((self.nr, self.nl)); dr = np.diff(self.re); dl = np.diff(self.le)
        for a in range(3):
            rq = 0.5 * (self.re[:-1] + self.re[1:]) + 0.5 * dr * GL_X[a]
            for b in range(3):
                lq = self.lc + 0.5 * dl * GL_X[b]
                RR, LL = np.meshgrid(rq, lq, indexing="ij")
                M += GL_W[a] * GL_W[b] * rho(RR * np.cos(LL), RR * np.sin(LL)) * RR ** 2 * np.cos(LL)
        return M * 0.25 * dr[:, None] * dl[None, :]

    def surface_mass(self, Sigma):
        """a surface layer Sigma(R) on the plane: half of it in the cells next to the plane (half domain), per 2 pi."""
        M = np.zeros((self.nr, self.nl)); dr = np.diff(self.re)
        for a in range(3):
            rq = 0.5 * (self.re[:-1] + self.re[1:]) + 0.5 * dr * GL_X[a]
            M[:, 0] += GL_W[a] * 0.5 * Sigma(rq) * rq
        M[:, 0] *= 0.5 * dr
        return M

    # ---------------- gradients (of Phi; g = -grad Phi)
    def face_grads(self, P):
        fr = np.zeros((self.nr + 1, self.nl)); fl = np.zeros((self.nr, self.nl + 1))
        fr[1:-1] = (P[1:] - P[:-1]) / self.drc[:, None]
        fr[-1] = (0.0 - P[-1]) / self.dro
        fl[:, 1:-1] = (P[:, 1:] - P[:, :-1]) / (self.rc[:, None] * self.dlc[None, :])   # (1/r) dPhi/dlam
        return fr, fl

    def cell_grads(self, P):
        fr, fl = self.face_grads(P)
        return 0.5 * (fr[:-1] + fr[1:]), 0.5 * (fl[:, :-1] + fl[:, 1:])

    def face_mag(self, P):
        fr, fl = self.face_grads(P); cr, cl = 0.5 * (fr[:-1] + fr[1:]), 0.5 * (fl[:, :-1] + fl[:, 1:])
        mr = np.hypot(fr[1:-1], 0.5 * (cl[:-1] + cl[1:]))
        mro = np.hypot(fr[-1], cl[-1])
        ml = np.hypot(fl[:, 1:-1], 0.5 * (cr[:, :-1] + cr[:, 1:]))
        return mr, mro, ml

    def matrix(self, kr, kro, kl):
        cr = self.Ar / self.drc[:, None] * kr
        cl = self.Al / (self.rc[:, None] * self.dlc[None, :]) * kl
        co = self.Aro / self.dro * kro
        diag = np.zeros((self.nr, self.nl))
        diag[:-1] -= cr; diag[1:] -= cr; diag[:, :-1] -= cl; diag[:, 1:] -= cl; diag[-1] -= co
        vals = np.concatenate([diag.ravel(), cr.ravel(), cr.ravel(), cl.ravel(), cl.ravel()])
        n = self.nr * self.nl
        return sparse.csc_matrix((vals, (self.rows, self.cols)), shape=(n, n))

    def flux_div(self, P, kr, kro, kl):
        """sum over faces of k dPhi/dn A per cell, = 4 pi G (enclosed mass per 2 pi) for the solution."""
        fr, fl = self.face_grads(P)
        Fr = np.zeros((self.nr + 1, self.nl)); Fl = np.zeros((self.nr, self.nl + 1))
        Fr[1:-1] = kr * fr[1:-1] * self.Ar; Fr[-1] = kro * fr[-1] * self.Aro
        Fl[:, 1:-1] = kl * fl[:, 1:-1] * self.Al
        return (Fr[1:] - Fr[:-1]) + (Fl[:, 1:] - Fl[:, :-1])


def solve(gr, M, a0=None, mu=mu_record, tol=1e-7, maxit=400, omega=0.7, verbose=False):
    """M: cell masses per 2 pi (half domain). Newton if a0 is None. Returns dict(P, it, change, k)."""
    rhs = 4 * math.pi * G * M
    ones = (np.ones_like(gr.Ar), np.ones(gr.nl), np.ones_like(gr.Al))

    def lin(k):
        return splu(gr.matrix(*k)).solve(rhs.ravel()).reshape(gr.nr, gr.nl)

    PN = lin(ones)
    if a0 is None:
        return dict(P=PN, it=1, change=0.0, k=ones)
    mr, mro, ml = gr.face_mag(PN)                               # start: mu of the algebraic law applied to Newton
    k = tuple(mu(invert_law(m / a0, mu) , EPS) for m in (mr, mro, ml))
    P = lin(k)
    sel = gr.rc < 40.0
    gprev = np.hypot(*gr.cell_grads(P))
    change, it = 1.0, 1
    while it < maxit:
        mr, mro, ml = gr.face_mag(P)
        k = (mu(mr / a0), mu(mro / a0), mu(ml / a0))
        P = (1 - omega) * P + omega * lin(k)
        gnow = np.hypot(*gr.cell_grads(P))
        change = float(np.max(np.abs(gnow - gprev)[sel] / np.maximum(gnow[sel], 1e-300))); gprev = gnow; it += 1
        if verbose and it % 10 == 0:
            print("   it", it, "change", change, flush=True)
        if change < tol:
            break
    mr, mro, ml = gr.face_mag(P); k = (mu(mr / a0), mu(mro / a0), mu(ml / a0))
    return dict(P=P, it=it, change=change, k=k)


class Field:
    """g_R, g_z (= -grad Phi) at any (R, z), from the cell-centred gradients, mirrored across the plane."""

    def __init__(self, gr, P):
        cr, cl = gr.cell_grads(P)                                 # dPhi/dr, (1/r) dPhi/dlam
        L = gr.lc[None, :]
        gR = -(cr * np.cos(L) - cl * np.sin(L))
        gz = -(cr * np.sin(L) + cl * np.cos(L))
        lam = np.concatenate([-gr.lc[::-1], gr.lc])
        self.iR = RegularGridInterpolator((np.log(gr.rc), lam), np.concatenate([gR[:, ::-1], gR], 1), bounds_error=True)
        self.iz = RegularGridInterpolator((np.log(gr.rc), lam), np.concatenate([-gz[:, ::-1], gz], 1), bounds_error=True)

    def __call__(self, R, z):
        R, z = np.broadcast_arrays(np.asarray(R, float), np.asarray(z, float))
        p = np.stack([0.5 * np.log(R * R + z * z), np.arctan2(z, R)], -1)
        return self.iR(p), self.iz(p)

    def g3(self, X):
        """3-vector g at a Galactocentric point X (x to the Sun, y to l = 90, z to b = 90)."""
        R = math.hypot(X[0], X[1]); gR, gz = self(R, X[2]); gR, gz = gR.item(), gz.item()
        return np.array([gR * X[0] / R, gR * X[1] / R, gz])


def los_unit(l_deg, b_deg):
    l, b = math.radians(l_deg), math.radians(b_deg)
    n = np.array([-math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b)])
    return -n if SAB == "S4" else n


def a_los(F, l_deg, b_deg, d, zsun=0.0):
    """FROZEN: a_los = [g(X) - g(Sun)] . n, X = Sun + d n, Sun at (R0, 0, zsun)."""
    l, b = math.radians(l_deg), math.radians(b_deg)
    n_true = np.array([-math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b)])
    S = np.array([R0, 0.0, zsun]); X = S + d * n_true
    return float((F.g3(X) - F.g3(S)) @ los_unit(l_deg, b_deg))


# ---------------------------------------------------------------- baryons (the record's copies, read-only)
def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m
    s.loader.exec_module(m); return m


_PF = {}


def psr1():
    if "m" not in _PF:
        _PF["m"] = load("psr1_field_ro", os.path.join(ROOT, "closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_field.py"))
    return _PF["m"]


def baryon_rows():
    """[(label, tag, rho)]: McMillan 2017 first (primary), then PSR1's four halo-free census rows (bracket)."""
    pf = psr1(); _, sel = pf.select_census()
    rows = [("mcmillan2017", "mcm", lambda R, z: pf.rho_stars_mcm(R, z) + pf.rho_gas(R, z))]
    for lab, tag in sel:
        if tag == "mcm":
            continue
        rho, _ = pf.census_density(tag); rows.append((lab, tag, rho))
    return rows


# ---------------------------------------------------------------- known answers
def plummer(M, b):
    return lambda R, z: 3 * M / (4 * math.pi * b ** 3) * (1 + (R * R + z * z) / b ** 2) ** -2.5


def plummer_gN(M, b, r):
    return G * M * r / (r * r + b * b) ** 1.5


def kz_expdisc_hankel(S0, Rd, h, R, z, kmax=400.0, n=400001):
    """Newton K_z (toward the plane, > 0) of rho = S0 exp(-R/Rd) exp(-|z|/h)/(2h) at z > 0, written for this lane."""
    from scipy.special import j0
    k = np.linspace(1e-7, kmax, n); be = 1.0 / h
    S = S0 * Rd ** 2 / (1 + (k * Rd) ** 2) ** 1.5
    dk = np.where(np.abs(be - k) < 1e-9, 1e-9, be - k)
    A = 0.5 * be * np.exp(-k * z) / (be + k)
    B = 0.5 * be * (np.exp(-k * z) - np.exp(-be * z)) / dk
    C = 0.5 * be * np.exp(-be * z) / (be + k)
    dW = -k * (A + B) + k * C
    gz = 2 * math.pi * G * np.trapz(j0(k * R) * S * dW, k)
    return -gz


def checks():
    out = []
    ok_all = True

    def chk(ok, msg):
        nonlocal ok_all
        ok_all &= bool(ok); out.append(("PASS " if ok else "FAIL ") + msg); print(out[-1], flush=True)

    gr = SphGrid(1)
    print("grid:", gr.desc(), "| sabotage:", SAB or "none", flush=True)
    # K1 round bodies
    for foot in FOOT:
        a0 = a0_of(foot)
        for M, b, tests in ((1e10, 0.3, [1, 2, 5, 10, 20, 50]), (1e12, 0.3, [1, 50])):
            s = solve(gr, gr.cell_mass(plummer(M, b)), a0)
            F = Field(gr, s["P"])
            errs = []
            for r in tests:
                gR, gz = F(r * math.cos(0.3), r * math.sin(0.3)); g = math.hypot(gR.item(), gz.item())
                gN = plummer_gN(M, b, r); gl = A0[foot] * invert_law(gN / A0[foot], lambda x, e=EPS: x / (1 + x) - e * np.minimum(1.0, (x / 0.08) ** 2))
                errs.append(abs(g / float(gl) - 1))
            tag = "Newtonian and deep sides" if M > 1e11 else "r 1 to 50 kpc"
            chk(max(errs) <= 0.01, f"K1 {foot}: Plummer {M:.0e} Msun, {tag}: max |g/g_law - 1| = {max(errs):.2e} (line 1e-2); it {s['it']}")
    # K2 Kuzmin
    Mk, ak = 5e10, 3.0
    Sig = lambda R: Mk * ak / (2 * math.pi * (R * R + ak * ak) ** 1.5)
    for foot in FOOT:
        a0 = a0_of(foot)
        s = solve(gr, gr.surface_mass(Sig), a0); F = Field(gr, s["P"])
        Rg, zg = np.meshgrid(np.linspace(2, 20, 19), np.array([0.3, 0.5, 1, 2, 3, 5]), indexing="ij")
        gR, gz = F(Rg, zg)
        d = np.sqrt(Rg ** 2 + (zg + ak) ** 2); gNm = G * Mk / d ** 2
        gm = A0[foot] * invert_law(gNm / A0[foot], lambda x, e=EPS: x / (1 + x) - e * np.minimum(1.0, (x / 0.08) ** 2))
        eR, ez = -gm * Rg / d, -gm * (zg + ak) / d
        em = np.max(np.abs(np.hypot(gR, gz) / gm - 1)); ea = np.max(np.abs(np.arctan2(gz, gR) - np.arctan2(ez, eR)))
        chk(em <= 0.02 and ea <= 0.02, f"K2 {foot}: thin Kuzmin disc, exact curl-free answer: max |g| error {em:.2e}, max angle error {ea:.2e} rad (line 2e-2)")
    # K3 Newton of an exponential disc
    S0, Rd, h = 896e6, 2.5, 0.3
    s = solve(gr, gr.cell_mass(lambda R, z: S0 / (2 * h) * np.exp(-R / Rd - np.abs(z) / h))); F = Field(gr, s["P"])
    e3 = []
    for z in (0.2, 0.5, 1.0, 1.5):
        ref = kz_expdisc_hankel(S0, Rd, h, R0, z); mine = -F(R0, z)[1].item(); e3.append(abs(mine / ref - 1))
        print(f"   K3 z {z}: K_z mine {mine:.2f}, Hankel {ref:.2f} (km/s)^2/kpc", flush=True)
    chk(max(e3) <= 0.01, f"K3 Newton: exponential disc K_z at R0 against Hankel: max error {max(e3):.2e} (line 1e-2)")
    # K6 line of sight on the 1e10 Plummer sphere (canonical)
    a0 = a0_of("canonical"); s = solve(gr, gr.cell_mass(plummer(1e10, 0.3)), a0); F = Field(gr, s["P"])
    small = abs(a_los(F, 40, 20, 1e-4)); big = abs(a_los(F, 40, 20, 1.0))
    # analytic: field of the round body from the law
    def g_an(X):
        r = np.linalg.norm(X); gN = plummer_gN(1e10, 0.3, r)
        g = A0["canonical"] * float(invert_law(gN / A0["canonical"], lambda x, e=EPS: x / (1 + x) - e * np.minimum(1.0, (x / 0.08) ** 2)))
        return -g * X / r
    class Exact:                                              # the analytic round field, to test the projection itself
        g3 = staticmethod(g_an)
    worst = worst_grid = 0.0
    for l, b, d in ((0, 10, 1), (90, 30, 2), (180, -60, 0.5), (300, 10, 3)):
        lr, br = math.radians(l), math.radians(b); n = np.array([-math.cos(br) * math.cos(lr), math.cos(br) * math.sin(lr), math.sin(br)])
        S = np.array([R0, 0, 0]); an = float((g_an(S + d * n) - g_an(S)) @ n)
        worst = max(worst, abs(a_los(Exact, l, b, d) - an) / max(abs(an), 1e-30))
        worst_grid = max(worst_grid, abs(a_los(F, l, b, d) - an) / max(abs(an), 1e-30))
    chk(small <= 1e-3 * big, f"K6 line of sight vanishes at d -> 0: |a(1e-4 kpc)| / |a(1 kpc)| = {small / big:.2e}")
    chk(worst <= 1e-6, f"K6 frozen projection on the analytic round field: max relative miss {worst:.2e} (line 1e-6)")
    print(f"   K6 information: the same through the solved grid field, max relative miss {worst_grid:.2e}", flush=True)
    print("ALL K1-K3, K6:", "PASS" if ok_all else "FAIL", flush=True)
    return ok_all


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "checks":
    ok = checks()
    sys.exit(0 if ok else 1)
