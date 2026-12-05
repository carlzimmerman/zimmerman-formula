#!/usr/bin/env python3
"""DR4RW1: the record's companion RUWE excess, re-implemented from its RUWE part only (FROZEN_CRITERIA.md section 0).

Information only; the registered Gaia DR4 wide-binary label stays UNDECIDED on both footings; kappa = 1/2 and 5.41 FITTED;
adopts nothing.

Copied without change of numbers from the record (no module of the record is imported):
  * population draw: DR4TR1 tr1-core draw_companions (CENTRAL, HI / LO corners from tr1_corners.json, frac(m, sf));
  * orbit fit: DR4CS1 H4 relative_orbit_fit, residual variance only (70 epochs, 5.5 yr, 4-parameter along-scan fit); the
    fitted photocentre motion it also produces is not computed here;
  * light: mg_of_mass_ext with the pipeline's M_G(ln M) cubic (Banik+2024 eq. 6) extended below 0.232 Msun;
  * scale: sig_eff(G) = c_R(G band) x median DR4 per-axis astrometric error at G (an ERROR scale, from
    cs1_field_250pc_tables.npz) x 5.5 yr; c_R per band from cs1_h4_calib.json.
  * per star: exc = var / sig_eff(G_blended)^2; companion-resolved flag (rho >= 1.2 arcsec), companion ipd flag
    (0.15 <= rho < 1.2 and companion dG < 4), blended G.
The caller combines exc with a core draw as RUWE = sqrt(r_core^2 + exc) (the H4 convention).
"""
import sys
sys.dont_write_bytecode = True
import json, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rw1_io as IO  # noqa: E402

CENTRAL = dict(sf=1.0, muP=5.03, sdP=2.28, gq=0.0, ecc="u09")
Q_LO, P_CIRC_D, STAB = 0.1, 12.0, 1.0 / 3.0
T4_YR, NT = 66.0 / 12.0, 70
RHO_RES, RHO_IPD, DG_IPD = 1.2, 0.15, 4.0
M_MLR_LO, MLR_SLOPE, M_DARK = 0.232, 4.8, 0.075
CR_EDGES = np.array([0.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 99.0])
G_LO, GBIN, NGB = 2.0, 0.5, 30
_xg = np.linspace(-1.46, 0.99, 4000)
_MGg = 4.887 - 5.693 * _xg + 0.4164 * _xg ** 2 + 0.9611 * _xg ** 3


def pop_of(name):
    p = dict(CENTRAL)
    if name in ("HI", "LO"):
        cj = json.load(open(os.path.join(IO.TR1, "tr1_corners.json")))
        for _, (k, v) in cj[name].items():
            p[k] = v
    elif name != "C":
        raise ValueError(name)
    return p


def MG_of_mass(m):
    return np.interp(np.log(m), _xg, _MGg)


def mg_of_mass_ext(m):
    m = np.asarray(m, float)
    out = MG_of_mass(np.maximum(m, M_MLR_LO))
    low = m < M_MLR_LO
    out = np.where(low, MG_of_mass(M_MLR_LO) + MLR_SLOPE * np.log(M_MLR_LO / np.maximum(m, 1e-6)), out)
    return np.where(m < M_DARK, np.inf, out)


def frac(m, sf):
    return np.minimum(np.interp(m, [0.6, 0.8], [0.27, 0.46]) * sf, 1.0)


def draw_companions(Mv, s_au, rng, pop):
    n = len(Mv)
    u = rng.random(n)
    logP = rng.normal(pop["muP"], pop["sdP"], n)
    uq = rng.random(n)
    g1 = pop["gq"] + 1.0
    q = (Q_LO ** g1 + uq * (1 - Q_LO ** g1)) ** (1 / g1)
    ue = rng.random(n)
    if pop["ecc"] == "u09":
        e = 0.9 * ue
    elif pop["ecc"] == "u05":
        e = 0.5 * ue
    else:
        e = 0.95 * np.sqrt(ue)
    ci = rng.uniform(-1, 1, n); Om = rng.uniform(0, 2 * np.pi, n); om = rng.uniform(0, 2 * np.pi, n); M0 = rng.uniform(0, 2 * np.pi, n)
    Pd = 10 ** logP
    e = np.where(Pd < P_CIRC_D, 0.0, e)
    Pyr = Pd / 365.25
    a = (Pyr ** 2 * Mv * (1 + q)) ** (1 / 3)
    has = (u < frac(Mv, pop["sf"])) & (a < STAB * s_au)
    return dict(has=has, q=q, Pyr=Pyr, a=a, e=e, ci=ci, Om=Om, om=om, M0=M0, Mc=q * Mv)


def orbit_residual_var(C, idx, rng):
    """residual variance per epoch of the 4-parameter along-scan fit to the relative orbit (units of a^2), and the projected
    separation at mid-baseline (units of a)."""
    n = len(idx)
    if n == 0:
        return np.zeros(0), np.zeros(0)
    e, ci, Om, om, M0, Pyr = (C[k][idx] for k in ("e", "ci", "Om", "om", "M0", "Pyr"))
    A = np.cos(om) * np.cos(Om) - np.sin(om) * np.sin(Om) * ci
    B = np.cos(om) * np.sin(Om) + np.sin(om) * np.cos(Om) * ci
    F = -np.sin(om) * np.cos(Om) - np.cos(om) * np.sin(Om) * ci
    Gt = -np.sin(om) * np.sin(Om) + np.cos(om) * np.cos(Om) * ci
    t = rng.uniform(0, T4_YR, (n, NT)); psi = rng.uniform(0, np.pi, (n, NT))

    def pos(tt):
        Mm = M0[:, None] + 2 * np.pi * tt / Pyr[:, None]
        E = Mm + e[:, None] * np.sin(Mm)
        for _ in range(40):
            E = E - (E - e[:, None] * np.sin(E) - Mm) / (1 - e[:, None] * np.cos(E))
        X = np.cos(E) - e[:, None]; Y = np.sqrt(1 - e[:, None] ** 2) * np.sin(E)
        return B[:, None] * X + Gt[:, None] * Y, A[:, None] * X + F[:, None] * Y
    east, north = pos(t)
    w = east * np.sin(psi) + north * np.cos(psi)
    tc = T4_YR / 2
    X = np.stack([np.sin(psi), np.cos(psi), (t - tc) * np.sin(psi), (t - tc) * np.cos(psi)], -1)
    Nm = np.einsum("nki,nkj->nij", X, X) + 1e-12 * np.eye(4)
    b = np.einsum("nki,nk->ni", X, w)
    p = np.linalg.solve(Nm, b[..., None])[..., 0]
    res = w - np.einsum("nki,ni->nk", X, p)
    var = (res ** 2).sum(1) / (NT - 4)
    em, nm = pos(np.full((n, 1), tc))
    return var, np.hypot(em[:, 0], nm[:, 0])


class Scale:
    def __init__(self):
        z = np.load(os.path.join(IO.HCS, "cs1_field_250pc_tables.npz"))
        self.eg, self.ev = np.asarray(z["dr4_spm_gbin"]), np.asarray(z["dr4_spm_med"], float)
        self.cR = np.asarray(json.load(open(os.path.join(IO.HCS, "cs1_h4_calib.json")))["c_R"], float)

    def sig_eff(self, Gm):
        g = np.clip(np.floor((Gm - G_LO) / GBIN).astype(int), 0, NGB - 1)
        j = np.clip(np.searchsorted(self.eg, g), 0, len(self.eg) - 1)
        c = self.cR[np.clip(np.searchsorted(CR_EDGES, Gm, "right") - 1, 0, len(CR_EDGES) - 2)]
        return c * self.ev[j] * T4_YR


def companion_excess(Mv, Gv, dv, s_au, rng, pop, scale):
    """per star: exc (var / sig_eff^2), has, resolved, ipd flag from the companion, blended G."""
    n = len(Mv)
    C = draw_companions(Mv, s_au, rng, pop)
    idx = np.flatnonzero(C["has"])
    var_u, proj = orbit_residual_var(C, idx, rng)
    MGv = Gv - 5 * np.log10(dv / 10.0)
    MGc = mg_of_mass_ext(C["Mc"][idx])
    lr = np.where(np.isfinite(MGc), 10 ** (-0.4 * (MGc - MGv[idx])), 0.0)
    lum_ratio = lr / (1 + lr)
    Bf = C["q"][idx] / (1 + C["q"][idx])
    G2 = np.where(np.isfinite(MGc), MGc + 5 * np.log10(dv[idx] / 10.0), np.inf)
    a_mas = C["a"][idx] * 1000.0 / dv[idx]
    rho = a_mas * proj / 1000.0
    resolved = rho >= RHO_RES
    fac = np.where(resolved, -Bf, lum_ratio - Bf)
    dMG = np.where(resolved, 0.0, -2.5 * np.log10(1 + lr))
    ipd = (rho >= RHO_IPD) & (rho < RHO_RES) & (G2 - Gv[idx] < DG_IPD)
    var = np.zeros(n); Gb = np.array(Gv, float)
    var[idx] = var_u * (a_mas * fac) ** 2
    Gb[idx] = Gv[idx] + dMG
    f_ipd = np.zeros(n, bool); f_ipd[idx] = ipd
    res = np.zeros(n, bool); res[idx] = resolved
    exc = var / scale.sig_eff(Gb) ** 2
    return dict(exc=exc, has=C["has"], resolved=res, ipd=f_ipd, Gb=Gb)


_o = np.argsort(_MGg)
_MGs, _xs = _MGg[_o], _xg[_o]


def mass_of_MG(MG):
    """inverse of the same cubic (the pipeline's mass_of_MG), clipped to M_G 0.6-11.1."""
    return np.exp(np.interp(np.clip(MG, 0.6, 11.1), _MGs, _xs))
