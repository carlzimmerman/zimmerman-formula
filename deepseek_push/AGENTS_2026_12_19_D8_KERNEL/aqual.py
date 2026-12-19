"""
aqual.py -- axisymmetric solver for the record's kernel, K-AQUAL.

THE RECORD'S KERNEL (quoted; see D8_memo.md sect. 1):
  form B rule 4:  g^2/(a0 + g) = g_N   <=>   g = [g_N + sqrt(g_N^2 + 4 g_N a0)]/2
  field form:     div[ mu(|grad Phi|/a0) grad Phi ] = 4 pi G rho_b,
                  mu(x) = x/(1+x)                     ("simple" interpolant)
  equivalent nu:  nu(y) = (1 + sqrt(1 + 4/y))/2,  y = g_N/a0        [K-AQUAL]

Units: length kpc, mass Msun, velocity km/s, acceleration (km/s)^2/kpc.

Numerics
--------
Axisymmetric source rho(R,z) on a LINEAR (R,z) grid.  Poisson is solved by a
Hankel transform in R (Phi = int phit(k,z) J0(kR) k dk) plus a tridiagonal
solve in z whose Dirichlet data are taken from the exact 1-D Green's function
    phit(k,z) = -(2 pi G/k) int rho_tilde(k,z') exp(-k|z-z'|) dz' ,
so the z box gives no truncation error (the R box does; the source is tapered
to zero well inside it).

AQUAL (nonlinear) is solved in real space by damped residual minimisation:
    d = -lap^{-1}[ div(mu grad Phi) - 4 pi G rho ]     (exact inverse Laplacian)
with the step chosen by backtracking on ||residual||_2.  All derivatives in
the residual use the same finite differences, so the iteration is consistent.
QUMOND (the other standard realisation of the same nu(y)) needs one linear
solve and is carried as a kernel-form cross-check.
"""

import warnings
import numpy as np
from scipy.linalg import solve_banded
from scipy.special import j0, j1

warnings.filterwarnings("ignore", category=RuntimeWarning)

# ---------------------------------------------------------------- constants
M_SUN   = 1.98847e30          # kg
KPC_M   = 3.0856775814913673e19
G_SI    = 6.67430e-11         # m^3 kg^-1 s^-2
G       = G_SI * M_SUN / (KPC_M * 1e6)   # = 4.300917e-6  kpc (km/s)^2 / Msun
A0_CANON_M = 9.360324825027975e-11   # m/s^2
A0_ALT_M   = 1.1312035414413022e-10  # m/s^2
ACC_UNIT   = 1e6 / KPC_M             # (km/s)^2/kpc -> m/s^2
A0_CANON   = A0_CANON_M / ACC_UNIT   # = 2888.4 (km/s)^2/kpc
A0_ALT     = A0_ALT_M / ACC_UNIT


# ---------------------------------------------------------------- grid
class Grid:
    """R linear (kpc), z linear (kpc), k linear (1/kpc)."""

    def __init__(self, NR=800, Rmax=40.0, NZ=801, Zmax=8.0,
                 Nk=None, kmax=30.0, dz_fine=None, z_fine_frac=3.0):
        self.R = np.linspace(0.0, Rmax, NR)
        self.dR = self.R[1] - self.R[0]
        if dz_fine is None:
            self.z = np.linspace(-Zmax, Zmax, NZ)
        else:
            # graded: uniform dz_fine up to z_fine_frac*h, then geometric growth
            zf = z_fine_frac * dz_fine * 4
            core = np.arange(0.0, min(zf, Zmax) + 0.5 * dz_fine, dz_fine)
            z_half = [core]
            zc, step = core[-1], dz_fine
            while zc < Zmax:
                step *= 1.12
                zc = min(zc + step, Zmax)
                z_half.append(np.array([zc]))
            z_half = np.concatenate(z_half)
            self.z = np.concatenate([-z_half[::-1], z_half[1:]])
        self.dz = float(np.min(np.diff(self.z)))
        dk = 0.8 / Rmax                      # resolve J0 oscillations to Rmax
        kmin = 0.04 / Rmax                   # keep the monopole
        if Nk is None:
            Nk = int(np.ceil((kmax - kmin) / dk)) + 1
        self.k = np.linspace(kmin, kmax, Nk)
        self.dk = self.k[1] - self.k[0]
        self.RR, self.zz = np.meshgrid(self.R, self.z, indexing="ij")
        self._J0kR = j0(np.outer(self.k, self.R))
        self._J1kR = j1(np.outer(self.k, self.R))
        self.wR = self.dR * self.R           # f~(k) = int f J0(kR) R dR
        self.wk = self.dk * self.k           # Phi   = int F J0(kR) k dk
        self.dV = 2 * np.pi * self.RR * self.dR * self.dz

    # -- transforms
    def fwd(self, f):
        return self._J0kR @ (f * self.wR[:, None])

    def inv_J0(self, F):
        return self._J0kR.T @ (F * self.wk[:, None])

    def inv_J1(self, F):
        """g_R = -dPhi/dR = int F k^2 J1(kR) dk."""
        return self._J1kR.T @ (F * (self.wk * self.k)[:, None])

    # -- real-space derivatives (consistent stencil everywhere)
    def grad_R(self, Phi):
        return -np.gradient(Phi, self.dR, axis=0)      # g_R = -dPhi/dR

    def grad_z(self, Phi):
        return -np.gradient(Phi, self.z, axis=1)


# ---------------------------------------------------------------- Poisson
def poisson_phit(grid, rho):
    """lap Phi = 4 pi G rho ; returns phit(k,z)."""
    rt = grid.fwd(rho)
    NZ, dz, z = grid.z.size, grid.dz, grid.z
    phit = np.empty_like(rt)
    wz = np.gradient(z)                               # trapezoid weights (graded ok)
    for b, zb in ((0, z[0]), (NZ - 1, z[-1])):        # exact Dirichlet data
        kern = np.exp(-grid.k[:, None] * np.abs(zb - z)[None, :]) * wz
        phit[:, b] = -(2 * np.pi * G / grid.k) * (rt * kern).sum(axis=1)

    # non-uniform second difference: 2/(h_j+h_{j+1}) [ (P_{j+1}-P_j)/h_{j+1}
    #                                                   -(P_j-P_{j-1})/h_j ]
    h = np.diff(z)                                    # h[j] = z[j+1]-z[j]
    hm = h[:-1]                                       # h_j  (j = 1..NZ-2)
    hp = h[1:]                                        # h_{j+1}
    sub = 2.0 / ((hm + hp) * hm)
    sup = 2.0 / ((hm + hp) * hp)
    dg = -2.0 / (hm + hp) * (1.0 / hm + 1.0 / hp)
    ab = np.zeros((3, NZ))
    ab[1, 1:-1] = dg
    ab[2, :-2] = sub
    ab[0, 2:] = sup
    ab[1, 0] = 1.0
    ab[0, 1] = 0.0
    ab[0, 2] = sup[0]
    ab[1, -1] = 1.0
    ab[2, -2] = 0.0
    for a in range(grid.k.size):
        ab[1, 1:-1] = dg - grid.k[a]**2
        rhs = 4 * np.pi * G * rt[a]
        rhs[0] = phit[a, 0]
        rhs[-1] = phit[a, -1]
        phit[a] = solve_banded((1, 1), ab, rhs)
    return phit


def poisson_real(grid, rho):
    return grid.inv_J0(poisson_phit(grid, rho))


# ---------------------------------------------------------------- models
def disk_rho(grid, M=1e10, Rd=2.5, h=0.25, profile="sech2", taper=0.85):
    R, z = grid.RR, grid.zz
    Sig = (M / (2 * np.pi * Rd**2)) * np.exp(-R / Rd)
    if profile == "sech2":
        p = 1.0 / (4 * h * np.cosh(z / (2 * h))**2)
    elif profile == "gauss":
        p = np.exp(-0.5 * (z / h)**2) / (np.sqrt(2 * np.pi) * h)
    elif profile == "exp":
        p = np.exp(-np.abs(z) / h) / (2 * h)
    else:
        raise ValueError(profile)
    return Sig * p * np.exp(-(R / (taper * grid.R.max()))**8)


def sph_rho(grid, M=1e10, a=3.0, taper=0.85):
    r = np.sqrt(grid.RR**2 + grid.zz**2)
    rho = (3 * M / (4 * np.pi * a**3)) * (1 + (r / a)**2)**(-2.5)
    return rho * np.exp(-(r / (taper * grid.R.max()))**8)


def mu_simple(x):
    return x / (1.0 + x)


def nu_simple(y):
    return 0.5 * (1.0 + np.sqrt(1.0 + 4.0 / np.maximum(y, 1e-30)))


# ---------------------------------------------------------------- operators
def div_mu_grad(mu, Phi, grid):
    """div[ mu grad Phi ] by consistent finite differences (axisymmetric)."""
    gR = grid.grad_R(Phi)
    gz = grid.grad_z(Phi)
    aR = mu * (-gR)                 # mu * dPhi/dR
    az = mu * (-gz)
    RaR = grid.RR * aR
    num = np.gradient(RaR, grid.dR, axis=0)
    out = np.empty_like(num)
    out[1:] = num[1:] / grid.RR[1:]                       # (1/R) d/dR (R aR)
    out[0] = 2.0 * np.gradient(aR, grid.dR, axis=0)[0]    # regular on the axis
    out += np.gradient(az, grid.dz, axis=1)
    return out


def aqual_residual(grid, rho, Phi, a0):
    gR = grid.grad_R(Phi)
    gz = grid.grad_z(Phi)
    mu = mu_simple(np.sqrt(gR**2 + gz**2) / a0)
    return div_mu_grad(mu, Phi, grid) - 4 * np.pi * G * rho


# ---------------------------------------------------------------- AQUAL
def _smooth2(f, n):
    """cheap 2-D box smoothing (n passes), edge-replicated."""
    for _ in range(n):
        f = 0.25 * (np.roll(f, 1, 0) + np.roll(f, -1, 0) +
                    np.roll(f, 1, 1) + np.roll(f, -1, 1)) + 0.5 * f
        f[0] = f[1]
        f[-1] = f[-2]
    return f


def aqual_solve(grid, rho, a0=A0_CANON, niter=400, tol=1e-7, verbose=False,
                Phi0=None, max_backtrack=26, muscale=True):
    """Damped residual minimisation for div[mu grad Phi] = 4 pi G rho.

    The Newton step for the linearised operator is ~ lap^{-1}res / mu, so the
    preconditioner is lap^{-1}(res / mu_smooth) -- without the 1/mu factor the
    step is ~300x too small in the deep-MOND region and the iteration crawls."""
    Phi = poisson_real(grid, rho) if Phi0 is None else Phi0.copy()
    res = aqual_residual(grid, rho, Phi, a0)
    gR, gz = grid.grad_R(Phi), grid.grad_z(Phi)
    mu = mu_simple(np.sqrt(gR**2 + gz**2) / a0)
    nr = float(np.linalg.norm(res))
    src = float(np.linalg.norm(4 * np.pi * G * rho)) + 1e-300
    hist = [nr / src]
    for it in range(niter):
        if muscale:
            mu_s = np.maximum(_smooth2(mu.copy(), 4), 0.02)
            step_src = res / (4 * np.pi * G * mu_s)
        else:
            step_src = res / (4 * np.pi * G)
        d = -poisson_real(grid, step_src)
        t = 1.0
        ok = False
        for _ in range(max_backtrack):
            res_n = aqual_residual(grid, rho, Phi + t * d, a0)
            nrn = float(np.linalg.norm(res_n))
            if nrn < (1 - 1e-6) * nr:
                ok = True
                break
            t *= 0.5
        if not ok:
            if verbose:
                print(f"   stagnated at it {it}, ||res||/||src|| = {nr/src:.3e}")
            break
        Phi, res, nr = Phi + t * d, res_n, nrn
        gR, gz = grid.grad_R(Phi), grid.grad_z(Phi)
        mu = mu_simple(np.sqrt(gR**2 + gz**2) / a0)
        hist.append(nr / src)
        if verbose and (it % 5 == 0):
            print(f"   it {it:3d}  t {t:.3g}  ||res||/||src|| {nr/src:.3e}")
        if nr / src < tol and it > 4:
            break
    return Phi, hist


def qumond_solve(grid, rho, a0=A0_CANON):
    """lap Phi = div[ nu(|grad Phi_N|/a0) grad Phi_N ]  (exact, one linear solve)."""
    PhiN = poisson_real(grid, rho)
    gRN, gzN = grid.grad_R(PhiN), grid.grad_z(PhiN)
    nu = nu_simple(np.sqrt(gRN**2 + gzN**2) / a0)
    rho_ph = div_mu_grad(nu - 1.0, PhiN, grid) / (4 * np.pi * G)
    return poisson_real(grid, rho + rho_ph), PhiN


# ---------------------------------------------------------------- estimator
def a0_eff_from_curve(g_obs, g_bar, a0=A0_CANON, form="B"):
    """form "B"      :  g^2/(a0+g) = g_N            -> a0_eff/a0 = y x (x-1)
       form "a0line" :  g_obs^2-g_bar^2 = a0_eff g_bar -> a0_eff/a0 = y (x^2-1)
    """
    y = g_bar / a0
    x = g_obs / g_bar
    if form == "B":
        return y * x * (x - 1.0)
    if form == "a0line":
        return y * (x**2 - 1.0)
    raise ValueError(form)
