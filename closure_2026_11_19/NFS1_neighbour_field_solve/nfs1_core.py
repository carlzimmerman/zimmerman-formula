"""NFS1 core: periodic FFT solver for the adopted action's static limit (EQUATIONS_IN_ORDER row 2.5, mu_K = 0):
    div[ mu(|grad psi|/a0) grad psi ] = 4 pi G (rho_b - mean),   mu(x) = x/(1+x)
plus the lens-centred flux mass, the isotropic-LOS projection, the exact law, and bracket (b).
Units: Mpc, Msun, s.  kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import os, math
import numpy as np
import scipy.fft as sfft
from scipy.stats import ncx2, chi2

WORKERS = 4
G_SI = 6.674e-11; MSUN = 1.989e30; MPC = 3.0857e22
G = G_SI * MSUN / MPC ** 3                      # Mpc^3 / (Msun s^2)
A0_SI = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
def a0_mpc(foot): return A0_SI[foot] / MPC      # Mpc / s^2


def law_g(gN, a0):
    """law S root, odd extension: g = sign * (|gN| + sqrt(gN^2 + 4 |gN| a0)) / 2"""
    ag = np.abs(gN)
    return np.sign(gN) * (ag + np.sqrt(ag * ag + 4 * ag * a0)) / 2


class Box:
    def __init__(self, L, N, a0, mu_kind="law"):
        self.L, self.N, self.h, self.a0, self.mu_kind = L, N, L / N, a0, mu_kind
        h = self.h
        kx = 2 * np.pi * sfft.fftfreq(N, h); kz = 2 * np.pi * sfft.rfftfreq(N, h)
        nx = np.rint(sfft.fftfreq(N, 1.0 / N)).astype(np.int64); nz = np.arange(N // 2 + 1)
        self.kx = kx[:, None, None]; self.ky = kx[None, :, None]; self.kz = kz[None, None, :]
        self.k2 = self.kx ** 2 + self.ky ** 2 + self.kz ** 2
        # derivative wavevectors with Nyquist zeroed
        kxd = kx.copy(); kxd[N // 2] = 0.0; kzd = kz.copy(); kzd[-1] = 0.0
        self.dx_ = kxd[:, None, None]; self.dy_ = kxd[None, :, None]; self.dz_ = kzd[None, None, :]
        self.dk2 = self.dx_ ** 2 + self.dy_ ** 2 + self.dz_ ** 2
        self.inv_dk2 = np.where(self.dk2 > 0, 1.0 / np.where(self.dk2 > 0, self.dk2, 1.0), 0.0)
        n2 = (nx[:, None, None] ** 2 + nx[None, :, None] ** 2 + nz[None, None, :] ** 2)
        self.n2 = n2.astype(np.int64)
        w = np.full(N // 2 + 1, 2.0); w[0] = 1.0; w[-1] = 1.0           # rfft half-space weights
        self.hw = np.broadcast_to(w[None, None, :], self.n2.shape)
        self.n2max = int(self.n2.max())
        self.sigma = max(1.5 * h, 0.015)

    # ---------------------------------------------------------------- sources
    def rho_k(self, pos, mass):
        """continuous FT of sum of Gaussian clouds, mean removed (k = 0 set to zero)."""
        out = np.zeros(self.k2.shape, complex)
        for (x, y, z), m in zip(pos, mass):
            ph = np.exp(-1j * (self.kx * x)) * np.exp(-1j * (self.ky * y)) * np.exp(-1j * (self.kz * z))
            out += m * ph
        out *= np.exp(-0.5 * self.k2 * self.sigma ** 2)
        out[0, 0, 0] = 0.0
        return out

    def to_real(self, Fk):
        return sfft.irfftn(Fk / self.h ** 3, s=(self.N,) * 3, workers=WORKERS)

    def to_k(self, f):
        return sfft.rfftn(f, workers=WORKERS) * self.h ** 3

    # ---------------------------------------------------------------- mu / nu
    def mu(self, x):
        if self.mu_kind == "law": return x / (1 + x)
        if self.mu_kind == "wrong": return 2 * x / (1 + 2 * x)
        if self.mu_kind == "newton": return np.ones_like(x)
        raise ValueError

    def nu_apply(self, W):
        """given W (3, ...) with mu(|g|/a0)|g| = |W|, return g = |g|/|W| * W."""
        aw = np.sqrt((W * W).sum(0)) + 1e-300
        a0 = self.a0
        if self.mu_kind == "law": ag = (aw + np.sqrt(aw * aw + 4 * aw * a0)) / 2
        elif self.mu_kind == "wrong": ag = (aw + np.sqrt(aw * aw + 2 * aw * a0)) / 2   # x/(1/2+x) form: a0 -> a0/2
        elif self.mu_kind == "newton": ag = aw
        return W * (ag / aw)[None]

    def mu_apply(self, g):
        ag = np.sqrt((g * g).sum(0)) + 1e-300
        return g * self.mu(ag / self.a0)[None]

    # ---------------------------------------------------------------- projections
    def PL_k(self, F):
        """longitudinal part of a real vector field F (3, N, N, N); returns (real field, k-space components, div_k)."""
        Fk = [self.to_k(F[i]) for i in range(3)]
        dot = self.dx_ * Fk[0] + self.dy_ * Fk[1] + self.dz_ * Fk[2]
        s = dot * self.inv_dk2
        Lk = [self.dx_ * s, self.dy_ * s, self.dz_ * s]
        Lr = np.stack([self.to_real(c) for c in Lk])
        return Lr, 1j * dot                                               # div F in k (continuous FT)

    # ---------------------------------------------------------------- solve
    def core_mask(self, pos, fac=3.0):
        """True outside fac*sigma of every body centre (periodic distance)."""
        N, h, L = self.N, self.h, self.L
        x = np.arange(N) * h
        keep = np.ones((N, N, N), bool)
        for (px, py, pz) in pos:
            dx = (x - px + L / 2) % L - L / 2; dy = (x - py + L / 2) % L - L / 2; dz = (x - pz + L / 2) % L - L / 2
            keep &= (dx[:, None, None] ** 2 + dy[None, :, None] ** 2 + dz[None, None, :] ** 2) > (fac * self.sigma) ** 2
        return keep

    def solve(self, pos, mass, tol=1e-4, maxit=400, beta=0.3, log=None):
        rk = self.rho_k(pos, mass)
        keep = self.core_mask(pos)
        coef = 4 * np.pi * G * rk * self.inv_dk2
        gN = np.stack([self.to_real(1j * d * coef) for d in (self.dx_, self.dy_, self.dz_)])
        del coef
        rms_gN = math.sqrt(float((gN * gN).sum(0)[keep].mean()))
        if self.mu_kind == "newton":
            g, divk = self.PL_k(gN); return dict(rho_eff_k=-divk / (4 * np.pi * G), it=0, res=0.0, rho_b_k=rk)
        g, _ = self.PL_k(self.nu_apply(gN))
        res = np.inf; it = 0
        for it in range(1, maxit + 1):
            F = self.mu_apply(g)
            FL, _ = self.PL_k(F)
            res = math.sqrt(float(((FL - gN) ** 2).sum(0)[keep].mean())) / rms_gN
            if res < tol: break
            W = gN + (F - FL); del F, FL
            gnew, _ = self.PL_k(self.nu_apply(W)); del W
            g = (1 - beta) * g + beta * gnew; del gnew
            if log and it % 10 == 0: log(f"      it {it} res {res:.2e}")
        _, divk = self.PL_k(g)
        return dict(rho_eff_k=-divk / (4 * np.pi * G), it=it, res=res, rho_b_k=rk)

    # ---------------------------------------------------------------- flux about the origin
    def shell_sums(self, Fk, phase_pos=None, phase_w=None):
        """S(n2) = sum over modes with |n|^2 = n2 of Re[F(k) * sum_j w_j e^{-i k.x_j}] (half-space weighted)."""
        A = Fk
        if phase_pos is not None:
            ph = np.zeros(self.k2.shape, complex)
            for (x, y, z), w in zip(phase_pos, phase_w):
                ph += w * (np.exp(-1j * (self.kx * x)) * np.exp(-1j * (self.ky * y)) * np.exp(-1j * (self.kz * z)))
            A = Fk * ph
        return np.bincount(self.n2.ravel(), weights=(self.hw * A.real).ravel(), minlength=self.n2max + 1)

    def flux_mass(self, S, r):
        """M(<r) about the origin from shell sums S."""
        n2 = np.nonzero(S)[0]; k = (2 * np.pi / self.L) * np.sqrt(n2.astype(float)); Sv = S[n2]
        V = self.L ** 3; out = np.empty(len(r))
        for i, rr in enumerate(r):
            x = k * rr
            with np.errstate(invalid="ignore", divide="ignore"):
                W = np.where(x > 1e-6, 4 * np.pi * (np.sin(x) - x * np.cos(x)) / np.where(x > 1e-6, k, 1.0) ** 3,
                             4 * np.pi * rr ** 3 / 3)
            out[i] = float((Sv * W).sum()) / V
        return out


# -------------------------------------------------------------------- projection (isotropic LOS) of a spherical M(<r)
def _F(r, R):
    return r - np.sqrt(np.maximum(r * r - R * R, 0)) + R * np.arccos(np.clip(R / r, -1, 1))


def mcyl(r, M, R, slope_tail):
    """cylinder mass inside R for spherical enclosed profile M on log grid r (r[0] <= R), tail beyond r[-1] with
    constant dM/dr = slope_tail."""
    lr = np.log(r); dMdlr = np.gradient(M, lr)
    out = np.empty(len(R))
    for i, Rr in enumerate(R):
        tmax = math.acosh(r[-1] / Rr)
        t = np.linspace(0, tmax, 2001); rr = Rr * np.cosh(t)
        dMdr = np.interp(np.log(rr), lr, dMdlr) / rr
        integ = dMdr * (1 - np.sqrt(np.maximum(0, 1 - (Rr / rr) ** 2))) * Rr * np.sinh(t)
        out[i] = np.interp(np.log(Rr), lr, M) + np.trapz(integ, t) + slope_tail * (Rr * np.pi / 2 - _F(r[-1], Rr))
    return out


def delta_sigma(r, M, R, frac_lo=0.7):
    """DeltaSigma(R) (Msun/Mpc^2) from spherical M(<r); tail slope = mean dM/dr over [frac_lo, 1] r_out."""
    m = r >= frac_lo * r[-1]
    slope = float(np.polyfit(r[m], M[m], 1)[0])
    Rf = np.exp(np.linspace(np.log(R[0]) - 0.05, np.log(R[-1]) + 0.05, 4 * len(R) + 41))
    Mc = mcyl(r, M, Rf, slope)
    Sig = np.gradient(Mc, Rf) / (2 * np.pi * Rf)
    ds = Mc / (np.pi * Rf ** 2) - Sig
    return np.interp(np.log(R), np.log(Rf), ds)


# -------------------------------------------------------------------- exact law and bracket (b)
def gauss_frac_inside(r, d, sigma):
    """fraction of a 3D Gaussian cloud (sigma) centred at distance d inside the sphere of radius r about the origin."""
    r = np.asarray(r, float)
    if d < 1e-9: return chi2.cdf((r / sigma) ** 2, 3)
    return ncx2.cdf((r / sigma) ** 2, 3, (d / sigma) ** 2)


def law_Mdyn(r, Mb, a0):
    gN = G * Mb / r ** 2
    return law_g(gN, a0) * r ** 2 / G


def bracket_b_M(r, lens_M, dists, masses, a0, sigma):
    """summed-field bracket: law on the lens-centred spherically averaged total baryon mass. returns (M_tot, M_lone)."""
    Ml = lens_M * gauss_frac_inside(r, 0.0, sigma)
    Mb = Ml.copy()
    for d, m in zip(dists, masses):
        Mb = Mb + m * gauss_frac_inside(r, d, sigma)
    return law_Mdyn(r, Mb, a0), law_Mdyn(r, Ml, a0)
