"""SPS6 shared pieces: constants, data reading, the host's pulls, A1/A2 classification, B1 orbits.
Information only; adopts nothing. Rules: FROZEN_CRITERIA.md (0539e89869)."""
import csv, math, os
import numpy as np

G = 6.6743e-11; MSUN = 1.98841e30; KPC = 3.0856776e19; PC = KPC / 1e3; GYR = 3.15576e16; KMS = 1e3
GPC = 4.30091e-3            # G in pc (km/s)^2 / Msun
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
MB = {"mw": {"low": 5e10, "nominal": 6.6e10, "high": 1.5e11}, "m31": {"low": 1.0e11, "nominal": 1.3e11, "high": 2.5e11}}
EPS = [0.01, 0.1, 1.0]
LEFT_OUT = {"sagittarius_1", "lmc", "smc", "m_032", "ngc_0205"}
M31 = dict(ra=10.68471, dec=41.26875, d=776.0, vh=-300.0, vt=57.0)
SUN = dict(R0=8.18, z0=0.0208, v=(12.9, 245.6, 7.8))
DATA = os.environ.get("SPS6_DATA", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "_external_data", "sps6"))


def h(y, a0):
    """the law's extra pull at Newtonian pull y (simple mu)"""
    return 0.5 * (np.sqrt(y * y + 4 * a0 * y) - y)


def law(y, a0):
    return y + h(y, a0)


def fnum(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def err(x, k):
    a, b = fnum(x.get(k + "_em")), fnum(x.get(k + "_ep"))
    v = [e for e in (a, b) if e is not None]
    return sum(v) / len(v) if v else 0.0


def read(name):
    return list(csv.DictReader(open(os.path.join(DATA, name))))


def sample(host):
    """frozen sample rule, before A1"""
    out = []
    if host == "mw":
        for x in read("dwarf_mw.csv"):
            if x["confirmed_galaxy"] != "1" or x["key"] in LEFT_OUT:
                continue
            need = [fnum(x[k]) for k in ("distance", "vlos_systemic", "pmra", "pmdec", "M_V", "rhalf_sph_physical", "distance_gc")]
            if any(v is None for v in need) or need[-1] >= 300:
                continue
            out.append(x)
    else:
        for x in read("dwarf_m31.csv"):
            if x["confirmed_galaxy"] != "1" or x["key"] in LEFT_OUT:
                continue
            need = [fnum(x[k]) for k in ("distance", "vlos_systemic", "M_V", "rhalf_sph_physical", "distance_m31")]
            if any(v is None for v in need) or need[-1] >= 300:
                continue
            out.append(x)
    return out


def props(x, host):
    """M_* (Msun), r_1/2 3D (pc), sigma (km/s or None), r host-centric 3D (kpc), M_1/2, s_*, Q_own"""
    Ms = 2 * 10 ** (-0.4 * (float(x["M_V"]) - 4.83))
    r12 = 4.0 / 3.0 * float(x["rhalf_sph_physical"])
    sig = fnum(x["vlos_sigma"]) if (x.get("vlos_sigma_ul", "") in ("", "0", "nan") and fnum(x["vlos_sigma"])) else None
    r = float(x["distance_gc"]) if host == "mw" else float(x["distance_m31"])
    if sig:
        M12 = 3 * sig ** 2 * r12 / GPC
        s_star = min(1.0, 0.5 * Ms / M12)
        Q = 9.0 / (4 * math.pi * GPC * r12 ** 2 * sig)
    else:
        M12, s_star, Q = None, 1.0, None
    return dict(key=x["key"], Ms=Ms, r12=r12, sig=sig, r=r, M12=M12, s_star=s_star, Q=Q)


def deq(Ms, r_kpc, Mb, a0, version, eps=None):
    """saddle distance (pc) of the satellite's own zone of pull, host side, in the field the calm part answers"""
    yb = G * Mb * MSUN / (r_kpc * KPC) ** 2
    g = yb if version == "a1" else yb + (1 + 1 / eps) * h(yb, a0)
    return math.sqrt(G * Ms * MSUN / g) / PC


def Q_lo():
    M, r = 1e12, 300e3      # Msun, pc
    v2 = GPC * M / r
    rho = v2 / (4 * math.pi * GPC * r ** 2)
    return rho / (v2 / 2) ** 1.5


# ---------- B1: apocentre in the effective potential ----------
class Phi:
    """Phi_eff(r) = -G Mb / r + c * Phi_h(r), Phi_h' = h(y_b); SI; tabulated on a log grid 1 kpc .. 3 Mpc"""
    def __init__(self, Mb, a0, c):
        self.GM = G * Mb * MSUN; self.c = c
        self.r = np.logspace(np.log10(0.5 * KPC), np.log10(3000 * KPC), 6000)
        hh = h(self.GM / self.r ** 2, a0)
        ph = np.concatenate([[0.0], np.cumsum(0.5 * (hh[1:] + hh[:-1]) * np.diff(self.r))])
        self.ph = ph

    def __call__(self, r):
        return -self.GM / r + self.c * np.interp(r, self.r, self.ph)


def transient(phi, r, vr, vt, rcut=1000 * KPC):
    """True if the orbit through (r, vr, vt) reaches rcut (apocentre beyond 1 Mpc). SI arrays."""
    E = 0.5 * (vr ** 2 + vt ** 2) + phi(r)
    L = r * vt
    return E >= phi(np.full_like(r, rcut)) + L ** 2 / (2 * rcut ** 2)


def apocentre(phi, r, vr, vt):
    """apocentre (m): first radius beyond r where the radial effective potential reaches E; root by bisection (scalar)"""
    E = 0.5 * (vr ** 2 + vt ** 2) + phi(r); L = r * vt
    f = lambda x: float(phi(np.array([x]))[0] + L ** 2 / (2 * x ** 2) - E)
    rr = np.logspace(np.log10(r * (1 + 1e-6)), np.log10(3000 * KPC), 20000)
    vals = phi(rr) + L ** 2 / (2 * rr ** 2) - E
    bad = np.where(vals > 0)[0]
    if not len(bad):
        return np.inf
    i = bad[0]
    if i == 0:
        return r
    lo, hi = rr[i - 1], rr[i]
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if f(mid) <= 0 else (lo, mid)
    return 0.5 * (lo + hi)


# ---------- coordinates ----------
def galactocentric(ra, dec, d, vlos, pmra, pmdec):
    """arrays -> Galactocentric position (kpc) and velocity (km/s), Sun as the frozen page"""
    import astropy.units as u
    from astropy.coordinates import SkyCoord, Galactocentric, CartesianDifferential
    fr = Galactocentric(galcen_distance=math.hypot(SUN["R0"], SUN["z0"]) * u.kpc, z_sun=SUN["z0"] * 1e3 * u.pc,
                        galcen_v_sun=CartesianDifferential(list(SUN["v"]) * u.km / u.s))
    c = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, distance=d * u.kpc, pm_ra_cosdec=pmra * u.mas / u.yr,
                 pm_dec=pmdec * u.mas / u.yr, radial_velocity=vlos * u.km / u.s).transform_to(fr)
    x = np.vstack([c.x.to_value(u.kpc), c.y.to_value(u.kpc), c.z.to_value(u.kpc)]).T
    v = np.vstack([c.v_x.to_value(u.km / u.s), c.v_y.to_value(u.km / u.s), c.v_z.to_value(u.km / u.s)]).T
    return x, v


def v_gsr(ra, dec, vh):
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    g = SkyCoord(ra=ra * u.deg, dec=dec * u.deg).galactic
    l, b = g.l.rad, g.b.rad
    U, V, W = SUN["v"]
    return vh + U * np.cos(b) * np.cos(l) + V * np.cos(b) * np.sin(l) + W * np.sin(b)


def sep_deg(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return np.degrees(np.arccos(np.clip(c, -1, 1)))
