"""Profiles for W1/D01+D02: Hernquist, NFW, Miyamoto-Nagai, the record's settled
MOND phantom, and the record's own satellite bodies (read-only import).

Information only; adopts nothing; moves no gate word.
kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt are never pooled.
Cold dark energy is a gravitating field component, never a particle.

Units: kpc, Msun, km/s. G = 4.30091e-6 kpc (km/s)^2 / Msun.
Every profile exposes  phi(r), g(r) = G M(<r)/r^2 (>0, inward), M(<r), rho(r)
and  phi2(r) = d^2 phi/dr^2 = 4 pi G rho - 2 g/r   (used for the Morse index).
"""
import math
import os
import sys

import numpy as np
from scipy.interpolate import CubicSpline

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "scripts"))
from common import FOOTINGS, KPC, gk, D0_H_OVER_H0  # noqa: E402

G = gk()                      # 4.30091e-6
D0 = D0_H_OVER_H0             # 0.0741
A0 = {k: v["a0"] * KPC / 1e6 for k, v in FOOTINGS.items()}   # (km/s)^2/kpc
R_EDGE_1E10 = {"canonical": 50.1099, "alt": 45.5825}
SUPPLY_EDGE = 1.0 / D0        # 13.4953 : total (gravity) mass / M_b at r_edge, point-mass edge
TOT_AT_EDGE = SUPPLY_EDGE   # M_tot/M_b at r_edge (same convention)


def r_edge_of(Mb, foot="canonical", a_scale=None):
    """FTC2 section 7 edge, closed form (point-mass g_N = G M_b/r^2):
    g_N(r_edge) = a0 D0^2/(1-D0)  ->  50.11 sqrt(M_b/1e10) kpc (canonical), 45.58 (alt).
    If a_scale is given (Hernquist a), the edge is solved self-consistently with the
    *enclosed* g_N = G M_b(<r)/r^2 = G M_b/(r+a)^2, which is 2-4 % smaller and closer
    to FTC2's recorded 155/141 kpc for 1e11."""
    target = A0[foot] * D0 * D0 / (1 - D0)
    if a_scale is None:
        return R_EDGE_1E10[foot] * math.sqrt(Mb / 1e10)
    return math.sqrt(G * Mb / target) - a_scale


# ---------------------------------------------------------------- analytic --
class Hernquist:
    """Ordinary-matter Hernquist sphere: M(<r) = M r^2/(r+a)^2."""

    kind = "hernquist"

    def __init__(self, M, a):
        self.M, self.a = float(M), float(a)

    def m(self, r):
        r = np.asarray(r, dtype=float)
        return self.M * r * r / (r + self.a) ** 2

    def g(self, r):
        r = np.asarray(r, dtype=float)
        return G * self.M / (r + self.a) ** 2

    def phi(self, r):
        r = np.asarray(r, dtype=float)
        return -G * self.M / (r + self.a)

    def rho(self, r):
        r = np.asarray(r, dtype=float)
        rr = np.maximum(r, 1e-12)
        return self.M * self.a / (2 * math.pi * rr * (rr + self.a) ** 3)

    def phi2(self, r):
        return 4 * math.pi * G * self.rho(r) - 2 * self.g(r) / np.maximum(np.asarray(r, float), 1e-12)


class Plummer:
    kind = "plummer"

    def __init__(self, M, b):
        self.M, self.b = float(M), float(b)

    def m(self, r):
        r = np.asarray(r, dtype=float)
        return self.M * r ** 3 / (r * r + self.b * self.b) ** 1.5

    def g(self, r):
        r = np.asarray(r, dtype=float)
        return G * self.M * r / (r * r + self.b * self.b) ** 1.5

    def phi(self, r):
        r = np.asarray(r, dtype=float)
        return -G * self.M / np.sqrt(r * r + self.b * self.b)

    def rho(self, r):
        r = np.asarray(r, dtype=float)
        return 3 * self.M / (4 * math.pi * self.b ** 3) * (1 + (r / self.b) ** 2) ** -2.5

    def phi2(self, r):
        return 4 * math.pi * G * self.rho(r) - 2 * self.g(r) / np.maximum(np.asarray(r, float), 1e-12)


class NFW:
    """NFW: M(<r) = 4 pi rho_s r_s^3 [ln(1+x) - x/(1+x)], M200 at r200."""

    kind = "nfw"

    def __init__(self, M200, r200, c):
        self.M200, self.r200, self.c = float(M200), float(r200), float(c)
        self.rs = self.r200 / self.c
        self._mus = math.log(1 + self.c) - self.c / (1 + self.c)
        self._k = self.M200 / self._mus          # 4 pi rho_s r_s^3
        self.rhos = self._k / (4 * math.pi * self.rs ** 3)

    def m(self, r):
        x = np.asarray(r, dtype=float) / self.rs
        return self._k * (np.log1p(x) - x / (1 + x))

    def g(self, r):
        r = np.asarray(r, dtype=float)
        return G * self.m(r) / np.maximum(r, 1e-12) ** 2

    def phi(self, r):
        r = np.asarray(r, dtype=float)
        x = np.maximum(r, 1e-12) / self.rs
        return -G * self._k * np.log1p(x) / np.maximum(r, 1e-12)

    def rho(self, r):
        r = np.asarray(r, dtype=float)
        x = np.maximum(r, 1e-12) / self.rs
        return self.rhos / (x * (1 + x) ** 2)

    def phi2(self, r):
        return 4 * math.pi * G * self.rho(r) - 2 * self.g(r) / np.maximum(np.asarray(r, float), 1e-12)


class MiyamotoNagai:
    """Disc: phi = -G M / sqrt(R^2 + (a + sqrt(z^2+b^2))^2)."""

    kind = "mn"

    def __init__(self, M, a, b):
        self.M, self.a, self.b = float(M), float(a), float(b)

    def phi_cyl(self, R, z):
        R, z = np.asarray(R, float), np.asarray(z, float)
        s = np.sqrt(z * z + self.b * self.b)
        return -G * self.M / np.sqrt(R * R + (self.a + s) ** 2)

    def phi(self, r):
        """Spherical average r -> (R=r, z=0) is wrong; this is the mid-plane value.
        Used only via phi_at(x,y,z); kept so the class matches the others."""
        return self.phi_cyl(np.asarray(r, float), 0.0)

    def phi_at(self, x, y, z):
        return self.phi_cyl(np.sqrt(np.asarray(x, float) ** 2 + np.asarray(y, float) ** 2), z)

    def grad_at(self, x, y, z):
        x, y, z = (np.asarray(v, float) for v in (x, y, z))
        R = np.sqrt(x * x + y * y)
        s = np.sqrt(z * z + self.b * self.b)
        D = np.sqrt(R * R + (self.a + s) ** 2)
        f = G * self.M / D ** 3
        gR = -f * R
        gz = -f * (self.a + s) * (z / np.maximum(s, 1e-12))
        ct = np.where(R > 1e-12, 1.0 / np.maximum(R, 1e-12), 0.0)
        return gR * x * ct, gR * y * ct, gz

    def m_spherical(self, r):
        """Angle-averaged mass inside radius r (Monte Carlo, cached on a grid)."""
        r = np.asarray(r, float)
        if not hasattr(self, "_tab"):
            rr = np.geomspace(1e-3, 3e3, 600)
            u = np.linspace(-1, 1, 400)
            th = np.linspace(0, 2 * math.pi, 200, endpoint=False)
            U, T = np.meshgrid(u, th, indexing="ij")
            ct, st = U.ravel(), np.sqrt(1 - U.ravel() ** 2)
            R = np.sqrt(1 - ct ** 2)  # unit sphere x
            zz = ct
            # mid-plane radius direction: use cylindrical R = sqrt(x^2+y^2) = st
            Rc = np.abs(np.sin(np.arccos(ct)))
            # potential of MN at unit-sphere points, scaled by r
            ph = np.empty_like(Rc)
            chunk = 4000
            for i in range(0, len(Rc), chunk):
                ph[i:i + chunk] = self.phi_cyl(rr[:, None] * Rc[None, i:i + chunk],
                                               rr[:, None] * zz[None, i:i + chunk])
            ph = ph.reshape(len(rr), len(ct))
            # angle average of phi; then M(<r) = r^2/G d<phi>/dr
            av = ph.mean(axis=1)
            gp = np.gradient(av, np.log(rr))
            m = rr * gp / G
            self._tab = (rr, np.maximum.accumulate(m))
        return np.interp(r, self._tab[0], self._tab[1])


# ------------------------------------------------------- settled galaxy -----
class TabProfile:
    """Spherically tabulated profile from an M(<r) array (monotone), cut at r_edge.

    phi(r) = -G int_r^inf M(<r')/r'^2 dr' with M frozen beyond r_edge.
    g(r)   = G M(<r)/r^2  (exact, not a spline derivative).
    """

    kind = "tab"

    def __init__(self, r, M, r_edge, name="tab"):
        r = np.asarray(r, float)
        M = np.maximum.accumulate(np.asarray(M, float))
        keep = r > 0
        r, M = r[keep], M[keep]
        # freeze beyond r_edge
        i = np.searchsorted(r, r_edge)
        if i < len(r):
            M[i:] = M[min(i, len(M) - 1)]
        self.name = name
        self.r_edge = float(r_edge)
        self.r = r
        self.Mtab = M
        self.Mtot = float(M[-1])
        # phi by cumulative integral from r_max inward
        integrand = M / r ** 2
        # int_r^R  M/r'^2 dr'  (+ M_R/R beyond R)
        tail = np.concatenate([[0.0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(r))])
        outer = self.Mtot / r[-1]
        phi = -G * (tail[-1] - tail + outer)
        # tail[-1]-tail[i] = int_{r_i}^{r_max};  + M/r_max
        self._phi = CubicSpline(np.log(r), phi, extrapolate=True)
        self._phival = phi
        self._g = CubicSpline(np.log(r), G * M / r ** 2, extrapolate=True)
        self._m = CubicSpline(np.log(r), M, extrapolate=True)

    def phi(self, r):
        r = np.asarray(r, float)
        out = np.where(r >= self.r[-1], -G * self.Mtot / np.maximum(r, 1e-30),
                       self._phi(np.log(np.maximum(r, self.r[0]))))
        return out

    def g(self, r):
        r = np.asarray(r, float)
        return np.where(r >= self.r[-1], G * self.Mtot / np.maximum(r, 1e-30) ** 2,
                        self._g(np.log(np.maximum(r, self.r[0]))))

    def m(self, r):
        r = np.asarray(r, float)
        return np.where(r >= self.r[-1], self.Mtot, self._m(np.log(np.maximum(r, self.r[0]))))

    def rho(self, r):
        r = np.asarray(r, float)
        rr = np.maximum(r, self.r[0])
        dM = self._m.derivative()(np.log(rr)) / rr
        return np.maximum(dM, 0.0) / (4 * math.pi * rr * rr)

    def phi2(self, r):
        r = np.asarray(r, float)
        return 4 * math.pi * G * self.rho(r) - 2 * self.g(r) / np.maximum(r, 1e-12)


def settled(Mb, a0, foot="canonical", n=6000, rmax_fac=3.0, a_scale=None, rmin=None):
    """The record's settled galaxy: ordinary Hernquist/Plummer + cold charge on the
    law,  M_tot(<r) = M_b(<r)(1 + a0/g) = M_b(<r)/D,  cut at r_edge (R2's reduction).

    Returns dict: total profile, cold profile, r_edge, and the EXACT arrays
    (r, g, gN, D, Mtot, Mc) used for the flatness known-answer test.
    """
    if a_scale is None:
        a_scale = getattr(Mb, "a", None) if hasattr(Mb, "a") else getattr(Mb, "b", None)
    re = r_edge_of(Mb.M, foot, a_scale=a_scale)
    r = np.geomspace(max(1e-8, 1e-7 * re) if rmin is None else rmin, rmax_fac * re, n)
    gb = Mb.g(r)
    g = 0.5 * (gb + np.sqrt(gb * gb + 4 * a0 * gb))
    D = (g - gb) / a0                      # = g_c/a0, the calm pull over a0
    Mtot = r * r * g / G
    Mc = np.maximum(Mtot - Mb.m(r), 0.0)
    prof_t = TabProfile(r, Mtot, re, "total")
    prof_c = TabProfile(r, np.maximum.accumulate(Mc), re, "cold")
    return dict(total=prof_t, cold=prof_c, r_edge=re, a=a_scale,
                r=r, g=g, gN=gb, D=D, Mtot=Mtot, Mc=Mc, Mb=Mb.M)


def plummer_mb(Ms, a):
    return Plummer(Ms, a)


# -------------------------------------------------- record's own satellites --
def satellite_bodies(foot="canonical"):
    """Rebuild the record's 26 satellites exactly from SDR1's own catalogue and body
    solver (read-only import).  Returns a list of dicts with the profile, edge, masses.

    SDR1 body: ordinary Plummer(Ms, Rh); cold charge from the law with the satellite's
    own supply parameter a0s chosen by `gift` to match the observed sigma; edge re is
    where the cold mass reaches 12.5 Ms (or 3 half-light radii, whichever is larger).
    """
    sdr = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..",
                       "closure_2026_12_24", "SDR1_satellites_under_the_drag")
    if sdr not in sys.path:
        sys.path.insert(0, sdr)
    import sdr1_orbits as o
    import sdr1_body as b
    out = []
    for z in o.satellites():
        a0s = b.gift(z["Ms"], z["Rh"], z["sig"])
        r, Mc, g, re, s2, nu = b.body(z["Ms"], z["Rh"], a0s, 3.0)
        # total mass profile: ordinary Plummer + cold (already included in g)
        M_ord = z["Ms"] * r ** 3 / (r * r + z["Rh"] ** 2) ** 1.5
        M_tot = np.maximum.accumulate(M_ord + Mc)
        prof = TabProfile(r, M_tot, re, z["name"])
        out.append(dict(name=z["name"], Ms=z["Ms"], Rh=z["Rh"], sig=z["sig"],
                        peri=z["peri"], apo=z["apo"], classical=bool(z["classical"]),
                        a0s=a0s, re=re, Mc=float(Mc[-1]), M_tot=float(M_tot[-1]),
                        profile=prof, X=z["X"], V=z["V"]))
    return out


# --------------------------------------------------------------- helpers ----
def phi_pair(x, y, z, prof_A, cA, prof_B, cB):
    """Total potential of two spherical profiles at 3-D points (arrays)."""
    rA = np.sqrt((x - cA[0]) ** 2 + (y - cA[1]) ** 2 + (z - cA[2]) ** 2)
    rB = np.sqrt((x - cB[0]) ** 2 + (y - cB[1]) ** 2 + (z - cB[2]) ** 2)
    return prof_A.phi(rA) + prof_B.phi(rB)


def grad_pair(x, y, z, prof_A, cA, prof_B, cB):
    out = []
    for (cx, prof) in ((cA, prof_A), (cB, prof_B)):
        dx, dy, dz = x - cx[0], y - cx[1], z - cx[2]
        r = np.sqrt(dx * dx + dy * dy + dz * dz)
        gc = prof.g(r) / np.maximum(r, 1e-12)
        out.append((gc * dx, gc * dy, gc * dz))
    return tuple(out[0][i] + out[1][i] for i in range(3))


def hess_pair(x, y, z, prof_A, cA, prof_B, cB):
    """3x3 Hessian of the pair potential at a point (frame-free)."""
    H = np.zeros((3, 3))
    for (cx, prof) in ((cA, prof_A), (cB, prof_B)):
        d = np.array([x - cx[0], y - cx[1], z - cx[2]], float)
        r = float(np.linalg.norm(d))
        if r < 1e-9:
            r = 1e-9
        n = d / r
        g = float(prof.g(r))
        p2 = float(prof.phi2(r))
        H += p2 * np.outer(n, n) + (g / r) * (np.eye(3) - np.outer(n, n))
    return H
