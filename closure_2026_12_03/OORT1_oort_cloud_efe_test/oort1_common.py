#!/usr/bin/env python3
"""OORT1 common physics: kernel, response tensor, solar anisotropic potential, Galactic tide,
Wisdom-Holman (kick-drift-kick) integrator with an exact Kepler drift, coordinate transforms.

Units: AU, yr, Msun (GM_sun = 4 pi^2 AU^3 yr^-2).  Galactic Cartesian frame: x toward the
Galactic centre (l = 0, b = 0), y toward l = 90 deg, z toward the north Galactic pole.

The external field the Sun sees (the observed solar-neighbourhood field, 1.778e-10 m/s^2 =
1.9 a0 canonical) points toward the Galactic centre: e_hat = +x.  The response is axial in
e_hat (cos^2 theta), so the Galactic centre and anticentre are equivalent.
"""
import numpy as np

GM = 4.0 * np.pi ** 2                    # AU^3 / yr^2
AU_M = 1.495978707e11
YR_S = 3.15576e7
KMSKPC_PER_YR = 1.0227122e-9             # 1 km/s/kpc in 1/yr

# ---------------------------------------------------------------- kernel and tensor (record's)
A0 = {"canonical": 9.36e-11, "alt": 1.13e-10}
GEXT_PHYS = 1.9 * 9.36e-11               # m/s^2, the record's banked solar-neighbourhood field


def nu(y):
    s = np.sqrt(np.maximum(np.asarray(y, float), 1e-300))
    return 1.0 / (1.0 - np.exp(-s))


def dnu_dy(y):
    s = np.sqrt(np.maximum(np.asarray(y, float), 1e-300))
    u = 1.0 - np.exp(-s)
    return -(np.exp(-s) / (2.0 * s)) / u ** 2


_YT = np.logspace(-10, 10, 40001)
_XT = _YT * nu(_YT)


def y_of_x(x):
    return float(np.exp(np.interp(np.log(x), np.log(_XT), np.log(_YT))))


def tensor(footing):
    """AQUAL linear-response point tensor of the record (aqual_efe_full_solve_2026.py PART A)."""
    xe = GEXT_PHYS / A0[footing]
    ye = y_of_x(xe)
    n0 = float(nu(ye))
    dxdy = float(n0 + ye * dnu_dy(ye))
    L0 = n0 / dxdy - 1.0
    bpar, bperp = n0, n0 / np.sqrt(1.0 + L0)
    delta = L0 / (1.0 + L0)              # potential = -K / (r sqrt(1 - delta cos^2 theta))
    rM = np.sqrt(GM * 1.0 / (A0[footing] / AU_M * YR_S ** 2))   # AU
    return dict(x_ext=xe, y_extN=ye, L0=L0, B_par=bpar, B_perp=bperp, ratio=bpar / bperp,
                delta=delta, K=GM * bperp, r_M=rM, r_eq=rM / np.sqrt(ye))


# the record's unscreened Sun quadrupole for Arm A's kernel (ara3_calibrate.out lines 2-3), s^-2
Q2_RECORD = {"canonical": 3.189e-26, "alt": 3.585e-26}
# form B at its registered screen L* = 24 pc (closing statement G1): max Q2 1.9e-34 s^-2
Q2_FORMB = 1.9e-34


def model_params(model, footing, variant="blend"):
    """Solar potential of a model, as a perturbation of Kepler (-GM/r), built from a monotone
    radial boost so the force never dips below Newton in the ramp:
        phi = -GM/r - (k(theta) - 1) GM W(r),   k(theta) = (K_m/GM) (1 - delta_m cos^2 theta)^-1/2,
        W(r) = int_r^inf w(r')/r'^2 dr',  w(r) = r^4/(r^4 + rc^4)
    Far field (r >> rc): exactly the record's point solution -K/(r sqrt(1 - delta cos^2 theta));
    (isotropic part through W, anisotropic part through V: see _V and dphi).  Variants
    'blend' (nominal), 'flip', 'outer' set the inner shape of the anisotropic part.
    rc = radius where the inner quadrupole (record Q2) and the far-field cos^2 amplitude
    K delta/(2r) are equal (about 7,500 AU on both footings).
    model: 'newton' f = 0 | 'formb' f = Q2_formB/Q2_unscreened (~6e-9) | 'unscreened' f = 1 |
           'slight' f = SLIGHT_SCALE (OORT1's reading).  K_m = GM (1 + f (B_perp - 1)),
           delta_m = f delta, Q_m = f Q."""
    t = tensor(footing)
    Kd = t["K"] * t["delta"] / 2.0
    Q = Q2_RECORD[footing] * YR_S ** 2 / 2.0
    f = 0.0
    if model == "unscreened":
        f = 1.0
    elif model == "slight":
        f = SLIGHT_SCALE[footing]
    elif model == "formb":
        f = Q2_FORMB / Q2_RECORD[footing]
    rc = (Kd / Q) ** (1.0 / 3.0)
    return dict(scale=f, K_m=GM * (1.0 + f * (t["B_perp"] - 1.0)), delta_m=f * t["delta"], Q_m=f * Q,
                rc=rc, variant=variant, **t)


# W(r) = (1/rc) Wu(r/rc), Wu(u) = int_u^inf s^2/(s^4+1) ds  (table, log grid)
_U = np.logspace(-5, 5, 20001)
_fu = _U ** 2 / (_U ** 4 + 1.0)
_cum = np.concatenate([[0.0], np.cumsum(0.5 * (_fu[1:] + _fu[:-1]) * np.diff(_U))])
_WU = (_cum[-1] - _cum) + 1.0 / _U[-1]


def Wfun(r, rc):
    u = np.clip(r / rc, _U[0], _U[-1])
    return np.interp(np.log(u), np.log(_U), _WU) / rc


# slight-boost scaling (OORT1's READING of the note's correlated-pair argument): every departure
# from Newton (B_perp - 1, delta, Q2) proportional to (gamma_WB - 1); gamma 1.08 (range 1.07-1.09)
# against the midpoint of Arm A's registered band (canonical 1.1614-1.1814, alt 1.1917-1.2267)
BAND_MID = {"canonical": (1.1614 + 1.1814) / 2.0, "alt": (1.1917 + 1.2267) / 2.0}
SLIGHT_GAMMA = 1.08
SLIGHT_SCALE = {f: (SLIGHT_GAMMA - 1.0) / (BAND_MID[f] - 1.0) for f in BAND_MID}


# ---------------------------------------------------------------- Galactic tide (Newtonian)
# PROVISIONAL (from memory): Oort A = 15.3, B = -11.9 km/s/kpc; local midplane density 0.1 Msun/pc^3
OORT_A, OORT_B, RHO0 = 15.3, -11.9, 0.10
G_KPC = 4.30091e-6                       # kpc (km/s)^2 / Msun
TXX = -4.0 * OORT_A * (OORT_A - OORT_B) * KMSKPC_PER_YR ** 2
TZZ = (4.0 * np.pi * G_KPC * RHO0 * 1e9 - 2.0 * (OORT_B ** 2 - OORT_A ** 2)) * KMSKPC_PER_YR ** 2


def tzz_for(rho0):
    return (4.0 * np.pi * G_KPC * rho0 * 1e9 - 2.0 * (OORT_B ** 2 - OORT_A ** 2)) * KMSKPC_PER_YR ** 2


def _V(r, rc, variant):
    """Radial profile of the anisotropic part: 1/r far, and inside rc
    'blend': r^2/rc^3 (the record's Q2 quadrupole, same sign), 'flip': -r^2/rc^3,
    'outer': r^3/rc^4 (no inner quadrupole).  Returns V, dV/dr."""
    if variant == "blend":
        d = r ** 3 + rc ** 3
        return r * r / d, r * (2 * rc ** 3 - r ** 3) / d ** 2
    w = r ** 4 / (r ** 4 + rc ** 4)
    dw = 4.0 * r ** 3 * rc ** 4 / (r ** 4 + rc ** 4) ** 2
    if variant == "outer":
        return w / r, dw / r - w / r ** 2
    if variant == "flip":
        return (w / r - (1 - w) * r * r / rc ** 3,
                dw / r - w / r ** 2 + dw * r * r / rc ** 3 - (1 - w) * 2 * r / rc ** 3)
    raise ValueError(variant)


def _kbar(dl):
    return 1.0 if dl <= 0 else float(np.arcsin(np.sqrt(dl)) / np.sqrt(dl))


def dphi(x, p):
    """Model's perturbing potential beyond Kepler (no tide):
    dphi = -GM [ (kb - 1) W(r) + (k(theta) - kb) V(r) ],  kb = angle average of k."""
    r = np.sqrt(np.einsum("ij,ij->i", x, x))
    if p["scale"] == 0.0:
        return np.zeros_like(r)
    c = x[:, 0] / r
    k = p["K_m"] / GM / np.sqrt(1.0 - p["delta_m"] * c * c)
    kb = p["K_m"] / GM * _kbar(p["delta_m"])
    V, _ = _V(r, p["rc"], p["variant"])
    return -GM * ((kb - 1.0) * Wfun(r, p["rc"]) + (k - kb) * V)


def accel_pert(x, p, tide=True):
    """Perturbing acceleration (beyond Kepler GM/r^2): Galactic tide + model's solar term."""
    r = np.sqrt(np.einsum("ij,ij->i", x, x))
    ax = np.zeros_like(x)
    if tide:
        ax[:, 0] -= p.get("TXX", TXX) * x[:, 0]
        ax[:, 2] -= p.get("TZZ", TZZ) * x[:, 2]
    if p["scale"] != 0.0:
        rc = p["rc"]
        w = r ** 4 / (r ** 4 + rc ** 4)
        dl = p["delta_m"]
        c = x[:, 0] / r
        s2 = 1.0 - dl * c * c
        Kg = p["K_m"] / GM
        k = Kg / np.sqrt(s2)
        kb = Kg * _kbar(dl)
        W = Wfun(r, rc)
        V, dV = _V(r, rc, p["variant"])
        rh = x / r[:, None]
        # grad dphi = -GM [ (kb-1) W' rhat + (k-kb) V' rhat + V grad k ],  W' = -w/r^2
        radial = -GM * ((kb - 1.0) * (-w / r ** 2) + (k - kb) * dV)
        grad = radial[:, None] * rh
        coef = -GM * V * Kg * dl * c / (r * s2 ** 1.5)      # times (xhat - c rhat)
        grad[:, 0] += coef
        grad -= (coef * c)[:, None] * rh
        ax -= grad
    return ax


# ---------------------------------------------------------------- exact Kepler drift (universal)
def _stumpff(z):
    C = np.empty_like(z)
    S = np.empty_like(z)
    sm = np.abs(z) < 1e-3
    zp = z > 0
    zn = z < 0
    a = zp & ~sm
    sz = np.sqrt(np.where(a, z, 1.0))
    C[a] = (1 - np.cos(sz[a])) / z[a]
    S[a] = (sz[a] - np.sin(sz[a])) / sz[a] ** 3
    b = zn & ~sm
    sz = np.sqrt(np.where(b, -z, 1.0))
    zz = np.minimum(sz, 700.0)
    C[b] = (np.cosh(zz[b]) - 1) / (-z[b])
    S[b] = (np.sinh(zz[b]) - sz[b]) / sz[b] ** 3
    zs = z[sm]
    C[sm] = 0.5 - zs / 24.0 + zs * zs / 720.0
    S[sm] = 1.0 / 6.0 - zs / 120.0 + zs * zs / 5040.0
    return C, S


def kepler_drift(x, v, dt, mu=GM):
    """Universal-variable f,g drift (bound or unbound); dt per particle, any sign.
    Returns x, v and a mask of particles whose solve failed (left untouched)."""
    sm = np.sqrt(mu)
    r0 = np.sqrt(np.einsum("ij,ij->i", x, x))
    v2 = np.einsum("ij,ij->i", v, v)
    sig = np.einsum("ij,ij->i", x, v) / sm
    alpha = 2.0 / r0 - v2 / mu
    T = sm * dt

    def F(ch):
        z = alpha * ch * ch
        Cz, Sz = _stumpff(z)
        return sig * ch * ch * Cz + (1 - alpha * r0) * ch ** 3 * Sz + r0 * ch - T, z, Cz, Sz

    sgn = np.sign(T)
    sgn[sgn == 0] = 1.0
    lo = np.zeros_like(r0)
    hi = T / r0
    with np.errstate(over="ignore", invalid="ignore"):
        for _ in range(80):                      # expand until F(hi) has the sign of T
            Fh = F(hi)[0]
            ok = (sgn * Fh >= 0) & np.isfinite(Fh)
            if ok.all():
                break
            hi = np.where(ok, hi, 2.0 * hi)
        lo_, hi_ = np.minimum(lo, hi), np.maximum(lo, hi)
        ch = np.clip(sm * dt * np.where(alpha > 0, alpha, 0.0), lo_, hi_)
        ch = np.where(alpha > 0, ch, 0.5 * (lo_ + hi_))
        for _ in range(100):
            Fv, z, Cz, Sz = F(ch)
            lo_ = np.where(Fv < 0, ch, lo_)
            hi_ = np.where(Fv > 0, ch, hi_)
            r = ch * ch * Cz + sig * ch * (1 - z * Sz) + r0 * (1 - z * Cz)
            chn = ch - Fv / np.maximum(r, 1e-300)
            bad = (chn <= lo_) | (chn >= hi_) | ~np.isfinite(chn)
            chn = np.where(bad, 0.5 * (lo_ + hi_), chn)
            conv = np.abs(chn - ch) <= 1e-14 * (1.0 + np.abs(ch))
            ch = chn
            if conv.all():
                break
        Fv, z, Cz, Sz = F(ch)
        r = ch * ch * Cz + sig * ch * (1 - z * Sz) + r0 * (1 - z * Cz)
        f = 1 - ch * ch * Cz / r0
        g = dt - ch ** 3 * Sz / sm
        fd = sm / (r * r0) * ch * (z * Sz - 1)
        gd = 1 - ch * ch * Cz / r
    fail = ~(np.isfinite(f) & np.isfinite(g) & np.isfinite(fd) & np.isfinite(gd))
    xn = f[:, None] * x + g[:, None] * v
    vn = fd[:, None] * x + gd[:, None] * v
    xn = np.where(fail[:, None], x, xn)
    vn = np.where(fail[:, None], v, vn)
    return xn, vn, fail


def osc_q_a(x, v, mu=GM):
    r = np.sqrt(np.einsum("ij,ij->i", x, x))
    v2 = np.einsum("ij,ij->i", v, v)
    h = np.cross(x, v)
    h2 = np.einsum("ij,ij->i", h, h)
    inv_a = 2.0 / r - v2 / mu
    p_ = h2 / mu
    e = np.sqrt(np.maximum(0.0, 1.0 - p_ * inv_a))
    q = p_ / (1.0 + e)
    return q, inv_a


# ---------------------------------------------------------------- coordinates
EPS = np.deg2rad(23.4392911)
R_ECL2EQ = np.array([[1, 0, 0], [0, np.cos(EPS), -np.sin(EPS)], [0, np.sin(EPS), np.cos(EPS)]])
R_EQ2GAL = np.array([[-0.0548755604, -0.8734370902, -0.4838350155],
                     [0.4941094279, -0.4448296300, 0.7469822445],
                     [-0.8676661490, -0.1980763734, 0.4559837762]])
R_ECL2GAL = R_EQ2GAL @ R_ECL2EQ
R_GAL2ECL = R_ECL2GAL.T


def perihelion_dir_ecl(i_deg, om_deg, w_deg):
    """Unit vector to perihelion in the ecliptic J2000 frame from (i, Omega, omega)."""
    i, O, w = np.deg2rad(i_deg), np.deg2rad(om_deg), np.deg2rad(w_deg)
    return np.stack([np.cos(w) * np.cos(O) - np.sin(w) * np.sin(O) * np.cos(i),
                     np.cos(w) * np.sin(O) + np.sin(w) * np.cos(O) * np.cos(i),
                     np.sin(w) * np.sin(i)], axis=-1)


def perihelion_dir_ecl_rot(i_deg, om_deg, w_deg):
    """Independent second path: rotation matrices Rz(Omega) Rx(i) Rz(omega) applied to x-hat."""
    out = []
    for i, O, w in zip(np.atleast_1d(i_deg), np.atleast_1d(om_deg), np.atleast_1d(w_deg)):
        i, O, w = np.deg2rad([i, O, w])
        Rz = lambda t: np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]])
        Rx = np.array([[1, 0, 0], [0, np.cos(i), -np.sin(i)], [0, np.sin(i), np.cos(i)]])
        out.append(Rz(O) @ Rx @ Rz(w) @ np.array([1.0, 0, 0]))
    return np.array(out)


def lb_of(u):
    l = np.degrees(np.arctan2(u[..., 1], u[..., 0])) % 360.0
    b = np.degrees(np.arcsin(np.clip(u[..., 2], -1, 1)))
    return l, b


def random_unit(n, rng):
    z = rng.uniform(-1, 1, n)
    ph = rng.uniform(0, 2 * np.pi, n)
    s = np.sqrt(1 - z * z)
    return np.stack([s * np.cos(ph), s * np.sin(ph), z], axis=-1)
