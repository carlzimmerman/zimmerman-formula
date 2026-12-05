"""FMC3 solver library: static, weak-field, spherical law-clock of form C (version 0), point baryons.

    Phi' = g_r,   F' = -s_K mu_K^2 r^2 Phi - G dM_bg/dr,   F = r^2 mu(|g_r|/a0) g_r,   mu(x) = x/(1+x)

(the equation of fmc3_derive.py S1). Units kpc, km/s, Msun. POST HOC, information only. Adopts nothing.
kappa = 1/2 and 5.41 FITTED. Footings never pooled.
"""
import json, math, os
import numpy as np
from scipy.integrate import quad, ode
from scipy.optimize import minimize_scalar, brentq

G = 4.30091e-6                      # kpc (km/s)^2 / Msun
KPC = 3.0856775814913673e19         # m
A0_SI = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
RADII = [100.0, 300.0, 1000.0, 3000.0, 10000.0, 30000.0]   # kpc
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))


def a0_kpc(footing):
    return A0_SI[footing] * KPC / 1e6       # (km/s)^2 / kpc


def ginv(y, a0):
    """g from y = mu(|g|/a0) g, the law's exact inversion (sign kept)."""
    ay = np.abs(y)
    return np.sign(y) * 0.5 * (ay + np.sqrt(ay * ay + 4.0 * a0 * ay))


def g_law(r, M, a0):
    return ginv(G * M / r ** 2, a0)


class Traj:
    """Step-wise DOP853 output with cubic Hermite interpolation (derivatives from the right-hand side)."""
    def __init__(self, case, U, Y):
        self.U, self.Y = U, Y
        self.D = np.array([case.rhs(u, y) for u, y in zip(U, Y)])
        self.t_events = [self._roots(1), self._roots(0)]       # [g_r = 0 (F = 0), Phi = 0]
        self.y_events = [list(self.sol(np.array(self.t_events[0])).T) if self.t_events[0] else []]
        self.y = Y.T

    def sol(self, u):
        u = np.atleast_1d(np.asarray(u, dtype=float))
        i = np.clip(np.searchsorted(self.U, u) - 1, 0, len(self.U) - 2)
        h = self.U[i + 1] - self.U[i]
        t = (u - self.U[i]) / h
        h00 = 2 * t ** 3 - 3 * t ** 2 + 1; h10 = t ** 3 - 2 * t ** 2 + t
        h01 = -2 * t ** 3 + 3 * t ** 2; h11 = t ** 3 - t ** 2
        out = (h00[None, :] * self.Y[i].T + h10[None, :] * h[None, :] * self.D[i].T
               + h01[None, :] * self.Y[i + 1].T + h11[None, :] * h[None, :] * self.D[i + 1].T)
        return out

    def _roots(self, k):
        """Sign changes of component k between steps; root by linear interpolation then one Hermite secant step."""
        v = self.Y[:, k]
        j = np.nonzero(v[:-1] * v[1:] < 0)[0]
        if j.size == 0:
            return []
        u = self.U[j] - v[j] * (self.U[j + 1] - self.U[j]) / (v[j + 1] - v[j])
        f = self.sol(u)[k]
        d = self.sol(u + 1e-7)[k]
        slope = (d - f) / 1e-7
        u2 = np.where(slope != 0, u - f / np.where(slope != 0, slope, 1.0), u)
        u2 = np.clip(u2, self.U[j], self.U[j + 1])
        return list(u2)


class Case:
    def __init__(self, M, footing, muK_per_Mpc, sK=+1, Rcell=None, bgsub=True, a0_scale=1.0, rtol=1e-10,
                 wfac=(30.0, 60.0)):
        self.M, self.footing, self.muK_Mpc, self.sK = M, footing, muK_per_Mpc, sK
        self.a0_true = a0_kpc(footing)
        self.a0 = self.a0_true * a0_scale
        self.mu = muK_per_Mpc / 1000.0 if muK_per_Mpc > 0 else 0.0     # per kpc
        self.rM = math.sqrt(G * M / self.a0_true)                      # reference radius: the footing's own a0
        self.vL2 = math.sqrt(G * M * self.a0_true)
        self.r0 = 0.01 * self.rM
        self.Rcell, self.bgsub, self.rtol, self.wfac = Rcell, bgsub, rtol, wfac
        if Rcell is not None:
            self.rend = Rcell
        else:
            self.rend = max(wfac[1] / self.mu if self.mu > 0 else 0.0, 3.0e4 * 1.0001)
        # the law's potential at r0 relative to r_M (mu_K = 0), by quadrature in ln r
        self.philaw_r0 = -quad(lambda u: math.exp(u) * float(g_law(math.exp(u), M, self.a0)),
                               math.log(self.r0), math.log(self.rM), epsabs=0, epsrel=1e-13, limit=200)[0]

    # ------------------------------------------------------------------ ODE in u = ln r (DOP853, Fortran)
    def rhs(self, u, y):
        r = math.exp(u)
        yy = y[1] / (r * r)
        ay = abs(yy)
        g = math.copysign(0.5 * (ay + math.sqrt(ay * ay + 4.0 * self.a0 * ay)), yy) if ay > 0 else 0.0
        dF = -self.sK * self.mu ** 2 * r * r * y[0]
        if self.Rcell is not None and self.bgsub:
            dF -= G * 3.0 * self.M * r * r / self.Rcell ** 3
        return [r * g, r * dF]

    def y0(self, c):
        """c: offset in units of v_L^2 added to the law's potential at r0 (so C = Phi(r_M) ~ c v_L^2)."""
        phi0 = self.philaw_r0 + c * self.vL2
        corr = 1.0 + self.sK * self.mu ** 2 * self.r0 ** 2 / 2.0      # K-term inside r0 (point-mass core)
        return [phi0, G * self.M * corr]

    def solve(self, c, rend=None, dense=True):
        rend = self.rend if rend is None else rend
        U, Y = [], []
        def so(u, y):
            U.append(u); Y.append((y[0], y[1]))
        o = ode(self.rhs).set_integrator("dop853", rtol=[self.rtol, self.rtol],
                                         atol=[1e-16 * self.vL2, 1e-16 * G * self.M], nsteps=10 ** 9,
                                         max_step=0.01)
        o.set_solout(so)
        o.set_initial_value(self.y0(c), math.log(self.r0))
        o.integrate(math.log(rend))
        if not o.successful():
            raise RuntimeError("dop853 failed")
        return Traj(self, np.array(U), np.array(Y))
    # ------------------------------------------------------------------ isolated selection
    def I_of_g(self, g):
        """I(y) = Int_0^y g dy' written in g (D1): a0^2 [t^2/2 - t - ln t - 1/t + 3/2], t = 1 + |g|/a0."""
        x = np.abs(g) / self.a0
        t = 1.0 + x
        exact = t * t / 2 - t - np.log(t) - 1.0 / t + 1.5
        xs = np.minimum(x, 0.05)
        ser = np.zeros_like(x)
        for n in range(14):
            ser = ser + (-1) ** n * (n + 2) * xs ** (n + 3) / (n + 3)
        return self.a0 ** 2 * np.where(x < 0.05, ser, exact)

    def hamiltonian(self, sol, r):
        Y = sol.sol(np.log(r))
        g = ginv(Y[1] / r ** 2, self.a0)
        return r ** 2 * self.I_of_g(g) + self.mu ** 2 * r ** 2 * Y[0] ** 2 / 2.0

    def far_amplitude(self, c, wfac=None, frozen=False):
        wfac = self.wfac if wfac is None else wfac
        w1, w2 = wfac[0] / self.mu, wfac[1] / self.mu
        sol = self.solve(c, rend=w2, dense=True)
        if not frozen:                                           # D1: mean of H over the window
            rr = np.linspace(w1, w2, 8000)                       # D2: Hann-tapered mean, uniform in r
            wt = np.sin(np.pi * (rr - w1) / (w2 - w1)) ** 2
            return float(np.sum(wt * self.hamiltonian(sol, rr)) / np.sum(wt))
        vals = [float(abs(sol.sol(math.log(w1))[0, 0])), float(abs(sol.sol(math.log(w2))[0, 0]))]
        for ue, ye in zip(sol.t_events[0], sol.y_events[0]):
            if math.log(w1) <= ue <= math.log(w2):
                vals.append(float(abs(ye[0])))
        return max(vals)

    def select_isolated(self, lo=-60.0, hi=20.0, n=81, wfac=None, frozen=False):
        tries = 0
        while True:
            cs = np.linspace(lo, hi, n)
            E = np.array([self.far_amplitude(c, wfac, frozen) for c in cs])
            i = int(np.argmin(E))
            if 0 < i < n - 1 or tries >= 3:
                break
            span = hi - lo
            lo, hi = (lo - span, hi) if i == 0 else (lo, hi + span)
            tries += 1
        interior = 0 < i < n - 1
        res = minimize_scalar(lambda c: self.far_amplitude(c, wfac, frozen), bracket=None,
                              bounds=(cs[max(i - 1, 0)], cs[min(i + 1, n - 1)]), method="bounded",
                              options={"xatol": 1e-9 * max(1.0, abs(cs[i])), "maxiter": 200})
        cstar, Estar = float(res.x), float(res.fun)
        # parabolic polish (exact for the Helmholtz case, where E is quadratic in c)
        step = (cs[1] - cs[0])
        for d in (1e-3 * step, 1e-5 * step):
            e = [self.far_amplitude(cstar + k * d, wfac, frozen) for k in (-1, 0, 1)]
            den = e[0] - 2 * e[1] + e[2]
            if den > 0:
                cn = cstar + 0.5 * d * (e[0] - e[2]) / den
                en = self.far_amplitude(cn, wfac, frozen)
                if en <= Estar:
                    cstar, Estar = cn, en
        # band: the contiguous run of grid points with E <= 2 E* around the minimum
        ok = E <= 2.0 * Estar
        j0 = j1 = i
        while j0 - 1 >= 0 and ok[j0 - 1]:
            j0 -= 1
        while j1 + 1 < n and ok[j1 + 1]:
            j1 += 1
        band = (float(cs[j0]), float(cs[j1]))
        return dict(cstar=cstar, Estar=Estar, interior=bool(interior), band=band, grid=[float(x) for x in cs],
                    E=[float(x) for x in E])

    # ------------------------------------------------------------------ cell selection
    def cell_flux(self, c):
        sol = self.solve(c, rend=self.Rcell, dense=False)
        return sol.y[1, -1]

    def select_cell(self, lo=-60.0, hi=20.0, n=81):
        cs = np.linspace(lo, hi, n)
        Fv = np.array([self.cell_flux(c) for c in cs])
        roots = []
        for k in range(n - 1):
            if Fv[k] == 0.0:
                roots.append(float(cs[k]))
            elif Fv[k] * Fv[k + 1] < 0:
                roots.append(brentq(self.cell_flux, cs[k], cs[k + 1], xtol=1e-12, rtol=1e-13))
        if not roots:
            return dict(placed=False, nroots=0)
        best, bestI = None, None
        for c in roots:
            sol = self.solve(c, rend=self.Rcell)
            rr = np.geomspace(self.r0, self.Rcell, 4000)
            ph = sol.sol(np.log(rr))[0]
            I = np.trapz(np.abs(ph) * rr ** 2, rr)
            if bestI is None or I < bestI:
                best, bestI = c, I
        return dict(placed=True, nroots=len(roots), cstar=float(best), roots=roots)

    # ------------------------------------------------------------------ profile quantities
    def profile(self, sol, r):
        u = np.log(r)
        Y = sol.sol(u)
        Phi, F = Y[0], Y[1]
        g = ginv(F / r ** 2, self.a0)
        one_minus_mu = 1.0 / (1.0 + np.abs(g) / self.a0)
        Mtot = r ** 2 * g / G                                # perturbation mass inside r (lensing = dynamics)
        if self.Rcell is not None and self.bgsub:
            Mbp = self.M * (1.0 - (r / self.Rcell) ** 3)
        else:
            Mbp = self.M * np.ones_like(r)
        Qclock = Mtot - Mbp                                  # enclosed law-clock charge
        QP = r ** 2 * one_minus_mu * g / G                   # its polarization part (flux of P)
        QK = Qclock - QP                                     # its K part
        # dM/dr analytically: g' from y' with dy/dg = (g^2 + 2 a0 |g|)/(a0 + |g|)^2
        dF = -self.sK * self.mu ** 2 * r ** 2 * Phi
        if self.Rcell is not None and self.bgsub:
            dF = dF - G * 3.0 * self.M * r ** 2 / self.Rcell ** 3
        y = F / r ** 2
        dy = dF / r ** 2 - 2.0 * F / r ** 3
        ag = np.abs(g)
        dydg = (ag ** 2 + 2.0 * self.a0 * ag) / (self.a0 + ag) ** 2
        with np.errstate(divide="ignore", invalid="ignore"):
            dg = np.where(dydg > 0, dy / dydg, 0.0)
        dM = (2.0 * r * g + r ** 2 * dg) / G
        dMbp = (-3.0 * self.M * r ** 2 / self.Rcell ** 3) if (self.Rcell is not None and self.bgsub) else 0.0 * r
        dQclock = dM - dMbp
        dQK = -self.sK * self.mu ** 2 * r ** 2 * Phi / G
        dQP = dQclock - dQK
        return dict(r=r, Phi=Phi, F=F, g=g, Mtot=Mtot, Qclock=Qclock, QP=QP, QK=QK, dM=dM, dQclock=dQclock,
                    dQP=dQP, dQK=dQK)


def first_where(r, mask):
    idx = np.nonzero(mask)[0]
    return float(r[idx[0]]) if idx.size else None


def analyse(case, sol, rmax=None, gamma_check=True):
    rmax = case.rend if rmax is None else rmax
    nd = max(2, int(3000 * math.log10(rmax / case.r0)))
    r = np.geomspace(case.r0, rmax, nd)
    pr = case.profile(sol, r)
    gl = g_law(r, case.M, case.a0)
    ratio = pr["g"] / gl
    out = {}
    out["ratio_at"] = {f"{R:g}": (float(case.profile(sol, np.array([R]))["g"][0] / g_law(R, case.M, case.a0))
                                  if R <= rmax * (1 + 1e-12) else None) for R in RADII}
    out["first_exit_kpc"] = first_where(r, (ratio < 0.9) | (ratio > 1.1))
    zeros = [float(math.exp(u)) for u in sol.t_events[0] if math.exp(u) <= rmax]
    out["first_g_zero_kpc"] = zeros[0] if zeros else None
    out["n_g_zeros"] = len(zeros)
    pz = [float(math.exp(u)) for u in sol.t_events[1] if math.exp(u) <= rmax]
    out["first_Phi_zero_kpc"] = pz[0] if pz else None
    out["first_rhoK_neg_kpc"] = first_where(r, case.sK * pr["Phi"] > 0)        # rho_K = -s_K mu^2 Phi / K
    tol0 = 1e-9 * 2.0 * r * np.abs(pr["g"]) / G
    out["first_rhoP_neg_kpc"] = first_where(r, pr["dQP"] < -tol0)
    out["first_rhoQ_neg_kpc"] = first_where(r, pr["dQclock"] < -tol0)
    out["R_comp_kpc"] = first_where(r[r > case.rM], pr["Qclock"][r > case.rM] <= 0)
    sel = lambda R: case.profile(sol, np.array([R]))
    out["charge_at"] = {}
    for R in RADII:
        if R <= rmax * (1 + 1e-12):
            p = sel(R)
            out["charge_at"][f"{R:g}"] = dict(Qclock_Mb=float(p["Qclock"][0] / case.M), QP_Mb=float(p["QP"][0] / case.M),
                                              QK_Mb=float(p["QK"][0] / case.M))
    m = (r >= 100.0) & (r <= 3000.0)
    out["maxdev_100k_3M"] = float(np.max(np.abs(ratio[m] - 1.0))) if m.any() else None
    rep = [R for R in RADII[:4] if R <= rmax]
    out["maxdev_reported_le3M"] = float(max(abs(out["ratio_at"][f"{R:g}"] - 1.0) for R in rep)) if rep else None
    m3 = r <= 3000.0
    out["reversal_le3M"] = bool(np.any(pr["g"][m3] <= 0))
    tol = 1e-9 * 2.0 * r * np.abs(pr["g"]) / G          # cancellation floor of dM/dr in the Newtonian core
    out["rhoQ_neg_le3M"] = bool(np.any(pr["dQclock"][m3] < -tol[m3]))
    out["rhoK_neg_le3M"] = bool(np.any(case.sK * pr["Phi"][m3] > 0))
    out["exit_le1M"] = bool(out["first_exit_kpc"] is not None and out["first_exit_kpc"] <= 1000.0)
    out["exit_le3M"] = bool(out["first_exit_kpc"] is not None and out["first_exit_kpc"] <= 3000.0)
    if gamma_check:
        # largest |gamma_L F'(Pi)|: gamma_L = K L*^2/2, F' = b f'(Pi/b), b = rho_DE; f'(q) <= max(q, ...) bound
        # Pi = div P (mass density) = dQP/dr / (4 pi r^2) in Msun/kpc^3 -> SI below
        Msun = 1.98892e30
        Pi = np.abs(pr["dQP"]) / (4 * np.pi * r ** 2) * Msun / KPC ** 3      # kg/m^3
        c = 2.99792458e8; Gsi = 6.6743e-11
        rho_DE = (A0_SI[case.footing] / (0.5 * c)) ** 2 / Gsi        # a0 = (1/2) c sqrt(G rho_DE), kg/m^3
        Kc = 4 * np.pi * Gsi / c ** 2
        Lstar = 25 * 3.0856775814913673e16
        q = Pi / rho_DE
        fprime = np.where(q >= 1.0, q, 6 * (122363904 / 44610575) * q ** 5 * (q <= 0.5) + q * (q > 0.5))
        out["max_gammaL_Fprime"] = float(np.max(Kc * Lstar ** 2 / 2 * rho_DE * fprime))
    return out, pr


def cell_shares(case, pr):
    r, dq = pr["r"], pr["dQclock"]
    neg = np.minimum(dq, 0.0)
    tot = np.trapz(neg, r)
    if tot == 0:
        return dict(neg_total_Mb=0.0, share_beyond_0p8=None, share_inside_0p5=None, label="NONE")
    b = r >= 0.8 * case.Rcell
    i = r <= 0.5 * case.Rcell
    sb = float(np.trapz(neg[b], r[b]) / tot) if b.sum() > 1 else 0.0
    si = float(np.trapz(neg[i], r[i]) / tot) if i.sum() > 1 else 0.0
    lab = "AT THE CELL EDGE" if sb >= 0.75 else ("INNER" if si >= 0.5 else "SPREAD")
    pos = np.trapz(np.maximum(dq, 0.0), r)
    return dict(neg_total_Mb=float(tot / case.M), pos_total_Mb=float(pos / case.M), share_beyond_0p8=sb,
                share_inside_0p5=si, label=lab)


def cell_mean_density(case, sol, q0=0.0):
    """Cell-averaged law-clock charge density (Msun/kpc^3), from the profile; q0 = Q-bar - 1 (planted I0)."""
    R = case.Rcell
    p = case.profile(sol, np.array([R]))
    QP = p["QP"][0]
    r = np.geomspace(case.r0, R, 20000)
    ph = sol.sol(np.log(r))[0]
    # K part: Int mu^2 (Q - 1)/K dV, Q - 1 = q0 - Phi ; with K = 4 pi G -> (mu^2/G) Int (q0 - Phi) r^2 dr
    QK = case.mu ** 2 / G * (np.trapz((q0 - ph) * r ** 2, r) + q0 * case.r0 ** 3 / 3.0)   # s_K = +1 only
    V = 4.0 / 3.0 * math.pi * R ** 3
    return (QP + QK) / V


# ---------------------------------------------------------------- GSMF (record: compute_population.py convention, h70 = 1)
def gsmf_n_above(logM):
    D = json.load(open(os.path.join(ROOT, "closure_program_2026_10_27", "population", "inputs.json")))["driver2022"]
    ms = 10 ** D["log10_Mstar_h70_minus2"]
    phi = np.array([10 ** D["log10_phi1_h70_cubed"], 10 ** D["log10_phi2_h70_cubed"]]) * 10 ** D["add_log10_phi_for_SDSS_and_z0"]
    al = np.array([D["alpha1"], D["alpha2"]])
    per_dex = lambda lm: math.log(10) * float(np.sum(phi * (10 ** lm / ms) ** (al + 1))) * math.exp(-10 ** lm / ms)
    return quad(per_dex, logM, 14.0, epsabs=0, epsrel=1e-10)[0]


def omega_b():
    I = json.load(open(os.path.join(ROOT, "closure_program_2026_10_27", "population", "inputs.json")))
    return I["cosmology"]["omega_b"]


# ---------------------------------------------------------------- ESD (information only)
def esd(Mfun, dMfun, R, zmax, n=200000):
    """ESD(R) = M(R)/(pi R^2) + (1/(pi R^2)) Int M'(z/r - z^2/r^2) dz - (1/2pi) Int M'/r^2 dz, r^2 = R^2 + z^2."""
    t = np.linspace(0.0, math.asinh(zmax / R), n)
    z = R * np.sinh(t)
    dz = R * np.cosh(t)
    r = np.sqrt(R * R + z * z)
    Mp = dMfun(r)
    I1 = np.trapz(Mp * (z / r - z * z / r ** 2) * dz, t)
    I2 = np.trapz(Mp / r ** 2 * dz, t)
    return Mfun(R) / (math.pi * R * R) + I1 / (math.pi * R * R) - I2 / (2 * math.pi)
