#!/usr/bin/env python3
"""OORT1 statistics: the Galactic-latitude (vertical-tide) index V, its predictions per model,
the second-path mixture fit eta, mock catalogues, words.

Headline statistic (frozen in FROZEN_CRITERIA.md):
    V = mean_i [ |sin 2 b_i| - E_iso(|sin 2b| | beta_i) ]
b_i = Galactic latitude of comet i's aphelion direction (minus the perihelion direction of its
orbit); beta_i = ecliptic latitude of the same direction.  Conditioning on beta_i makes V
blind to any discovery selection that depends on ecliptic latitude (and to a north/south
asymmetry in it), because for such selection E[V] under an isotropic population is 0 whatever
the selection.  The Newtonian tide gives V > 0 (aphelia avoid the Galactic equator and poles);
the unscreened law's anisotropic solar potential fills the loss cone in every direction and
erases it (V near 0).

Second path: maximum-likelihood mixture weight eta of the Newtonian template against isotropy,
conditional on beta:  p(lambda_i | beta_i) = (1 - eta) / (2 pi) + eta p_N(lambda_i | beta_i).
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import oort1_common as C

NB_BETA, NB_LAM = 24, 36
SB_EDGES = np.linspace(-1, 1, NB_BETA + 1)
LAM_EDGES = np.linspace(0, 2 * np.pi, NB_LAM + 1)


def gal_to_ecl(u):
    return np.einsum("ij,kj->ik", u, C.R_GAL2ECL)   # = u @ R.T (einsum avoids spurious BLAS FP flags)


def fb(ugal):
    return np.abs(2 * ugal[:, 2] * np.sqrt(np.clip(1 - ugal[:, 2] ** 2, 0, 1)))


def fg(ugal):
    c = np.abs(ugal[:, 0])
    return 2 * c * np.sqrt(np.clip(1 - c * c, 0, 1))


def ecl_lam_sb(ugal):
    e = gal_to_ecl(ugal)
    return np.arctan2(e[:, 1], e[:, 0]) % (2 * np.pi), np.clip(e[:, 2], -1, 1)


# ---- isotropic conditional expectation of f given sin(beta): fine grid in lambda
_SBG = np.linspace(-1, 1, 801)
_LG = np.linspace(0, 2 * np.pi, 1441)[:-1]


def _iso_tables():
    Eb, Vb, Eg = [], [], []
    for sb in _SBG:
        cb = np.sqrt(max(0.0, 1 - sb * sb))
        ue = np.stack([cb * np.cos(_LG), cb * np.sin(_LG), np.full_like(_LG, sb)], 1)
        ug = np.einsum("ij,kj->ik", ue, C.R_ECL2GAL)
        f = fb(ug)
        Eb.append(f.mean()); Vb.append(f.var()); Eg.append(fg(ug).mean())
    return np.array(Eb), np.array(Vb), np.array(Eg)


EISO_B, VISO_B, EISO_G = _iso_tables()


def eiso_b(sb):
    return np.interp(sb, _SBG, EISO_B)


def viso_b(sb):
    return np.interp(sb, _SBG, VISO_B)


def eiso_g(sb):
    return np.interp(sb, _SBG, EISO_G)


class Template:
    """Weighted aphelion directions (Galactic unit vectors) of a model's new comets."""

    def __init__(self, aph, w, name=""):
        m = w > 0
        self.aph, self.w, self.name = aph[m], w[m] / w[m].sum(), name
        lam, sb = ecl_lam_sb(self.aph)
        self.lam, self.sb = lam, sb
        f = fb(self.aph)
        ib = np.clip(np.digitize(sb, SB_EDGES) - 1, 0, NB_BETA - 1)
        num = np.bincount(ib, weights=self.w * f, minlength=NB_BETA)
        den = np.bincount(ib, weights=self.w, minlength=NB_BETA)
        cen = 0.5 * (SB_EDGES[1:] + SB_EDGES[:-1])
        # conditional excess over isotropy per beta bin (isotropic expectation averaged in-bin
        # with the template's own sin(beta) distribution)
        eiso_in = np.bincount(ib, weights=self.w * eiso_b(sb), minlength=NB_BETA)
        self.dex = np.where(den > 0, (num - eiso_in) / np.maximum(den, 1e-300), 0.0)
        self.cen = cen
        # conditional lambda density per beta bin (smoothed 1-2-1 in lambda, periodic)
        il = np.clip(np.digitize(lam, LAM_EDGES) - 1, 0, NB_LAM - 1)
        H = np.zeros((NB_BETA, NB_LAM))
        np.add.at(H, (ib, il), self.w)
        H = 0.25 * np.roll(H, 1, 1) + 0.5 * H + 0.25 * np.roll(H, -1, 1)
        rows = H.sum(1, keepdims=True)
        self.plam = np.where(rows > 0, H / np.maximum(rows, 1e-300), 1.0 / NB_LAM) * NB_LAM / (2 * np.pi)
        self.neff = 1.0 / (self.w ** 2).sum()

    def excess_b(self, sb):
        return np.interp(sb, self.cen, self.dex)

    def p_lam(self, lam, sb):
        ib = np.clip(np.digitize(sb, SB_EDGES) - 1, 0, NB_BETA - 1)
        il = np.clip(np.digitize(lam, LAM_EDGES) - 1, 0, NB_LAM - 1)
        return self.plam[ib, il]

    def draw(self, n, rng):
        return self.aph[rng.choice(len(self.w), size=n, p=self.w)]


def load_template(path, name=""):
    d = np.load(path)
    if "wres" in d.files:
        w = d["wres"] * d["jump"]
        aph = d["aph"]
    else:  # forward run: events after burn-in, catalogue 1/a < 1e-4, weight a0^-2
        s = (d["orb"] >= 5) & (d["inva"] < 1e-4)
        aph, w = d["aph"][s], d["a0"][s] ** -2.0
    return Template(aph, w, name)


def V_stat(aph):
    lam, sb = ecl_lam_sb(aph)
    x = fb(aph) - eiso_b(sb)
    n = len(x)
    return x.mean(), np.sqrt(viso_b(sb).mean() / n), x.std(ddof=1) / np.sqrt(n)


def G_stat(aph):
    lam, sb = ecl_lam_sb(aph)
    x = fg(aph) - eiso_g(sb)
    return x.mean(), x.std(ddof=1) / np.sqrt(len(x))


def V_pred(tpl, aph_sample):
    """Template's predicted V for a sample with these ecliptic latitudes (selection-matched)."""
    _, sb = ecl_lam_sb(aph_sample)
    return tpl.excess_b(sb).mean()


ETAG = np.linspace(-1.0, 2.5, 701)


def eta_fit(aph, tplN):
    lam, sb = ecl_lam_sb(aph)
    pn = tplN.p_lam(lam, sb)
    pi = 1.0 / (2 * np.pi)
    L = np.array([np.sum(np.log(np.maximum((1 - e) * pi + e * pn, 1e-300))) for e in ETAG])
    k = np.argmax(L)
    eh = ETAG[k]
    # 1-sigma from Delta lnL = 0.5
    ok = L >= L[k] - 0.5
    lo, hi = ETAG[ok].min(), ETAG[ok].max()
    return eh, 0.5 * (hi - lo)


# ---- selection and contamination for mocks (PROVISIONAL shapes; V is blind to them by design)
def select(aph, rng, strength=1.0, plane_avoid=0.0):
    """Discovery selection on the PERIHELION direction (= -aphelion): favours low ecliptic
    latitude and the northern (equatorial) sky; optional Galactic-plane avoidance."""
    per = -aph
    e = gal_to_ecl(per)
    beta = np.arcsin(np.clip(e[:, 2], -1, 1))
    eq = np.einsum("ij,jk->ik", per, C.R_EQ2GAL)   # galactic -> equatorial (R_EQ2GAL orthonormal)
    s = (1 + 0.6 * strength * np.cos(beta) ** 2) * (1 + 0.35 * strength * eq[:, 2])
    if plane_avoid > 0:
        s = s * np.where(np.abs(per[:, 2]) < np.sin(np.radians(10)), 1 - plane_avoid, 1.0)
    s = s / s.max()
    return rng.uniform(size=len(s)) < s


def mock(tpl, n, rng, c=0.0, strength=1.0, plane_avoid=0.0, gc_frac=0.0, gc_pole=None):
    out = []
    need = n
    while need > 0:
        m = 4 * need + 50
        nc = rng.binomial(m, c)
        ng = rng.binomial(m - nc, gc_frac) if gc_frac > 0 else 0
        parts = [tpl.draw(m - nc - ng, rng), C.random_unit(nc, rng)]
        if ng:
            parts.append(great_circle(ng, rng, gc_pole))
        a = np.concatenate(parts)
        rng.shuffle(a)
        a = a[select(a, rng, strength, plane_avoid)]
        out.append(a[:need])
        need -= len(a[:need])
    return np.concatenate(out)


def great_circle(n, rng, pole_lb=(135.0, 30.0), width_deg=10.0):
    l, b = np.radians(pole_lb[0]), np.radians(pole_lb[1])
    z = np.array([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)])
    xax = np.cross(z, [0, 0, 1.0]); xax /= np.linalg.norm(xax)
    yax = np.cross(z, xax)
    ph = rng.uniform(0, 2 * np.pi, n)
    off = np.radians(rng.normal(0, width_deg, n))
    u = (np.cos(off) * np.cos(ph))[:, None] * xax + (np.cos(off) * np.sin(ph))[:, None] * yax + np.sin(off)[:, None] * z
    return u / np.linalg.norm(u, axis=1)[:, None]


# ---- words (frozen thresholds; see FROZEN_CRITERIA.md)
C_MAX = 0.40


def word(V, s, VN, VU, power_ok=True):
    """V measured, s its sigma, VN the Newton prediction at zero contamination, VU the
    unscreened law's prediction (same footing).  Newton band: [(1 - C_MAX) VN, VN]."""
    dU = (V - VU) / s
    dNlo = (V - (1 - C_MAX) * VN) / s
    dNhi = (V - VN) / s
    if not power_ok:
        return "NO POWER", dU, dNlo, dNhi
    if abs(dU) <= 2 and dNlo <= -3:
        return "ANISOTROPY AS PREDICTED BY THE UNSCREENED LAW", dU, dNlo, dNhi
    if abs(dU) >= 3 and dNlo >= -2 and dNhi <= 2:
        return "NO ANISOTROPY BEYOND THE NEWTONIAN TIDE", dU, dNlo, dNhi
    if abs(dU) >= 3:
        return "UNSCREENED-LAW SIZE DISFAVOURED", dU, dNlo, dNhi
    return "UNDECIDED", dU, dNlo, dNhi
