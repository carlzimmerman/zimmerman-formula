"""SPS6 blind second program: shared pieces (written from the frozen page only).
Units: kpc, km/s, Msun; time unit kpc/(km/s) = 977.79 Myr. numpy only."""
import csv
import numpy as np

G = 4.30091e-6                      # kpc (km/s)^2 / Msun
ACC_SI = 1e6 / 3.0856776e19         # 1 (km/s)^2/kpc in m/s^2
A0 = {'canonical': 9.3603e-11 / ACC_SI, 'alt': 1.1312e-10 / ACC_SI}
TU_MYR = 3.0856776e16 / 3.15576e13  # Myr per time unit (kpc/(km/s))
MB = {'mw': {'low': 5e10, 'nom': 6.6e10, 'high': 1.5e11},
      'm31': {'low': 1.0e11, 'nom': 1.3e11, 'high': 2.5e11}}
EPS_LIST = [0.01, 0.1, 1.0]
VERSIONS = ['a1'] + ['a3_eps%g' % e for e in EPS_LIST]
FOOTINGS = ['canonical', 'alt']
R0, ZSUN = 8.18, 0.0208
VSUN = np.array([12.9, 245.6, 7.8])
KMS = 4.740470446                   # km/s per (mas/yr kpc)
T_EQ = np.array([[-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
                 [0.4941094278755837, -0.4448296299600112, 0.7469822444972189],
                 [-0.8676661490190047, -0.1980763734312015, 0.4559837761750669]])
_th = np.arcsin(ZSUN / R0)
H = np.array([[np.cos(_th), 0, np.sin(_th)], [0, 1, 0], [-np.sin(_th), 0, np.cos(_th)]])
M31_RA, M31_DEC, M31_D, M31_VH = 10.68471, 41.26875, 776.0, -300.0
EXCLUDE = {'sagittarius_1', 'lmc', 'smc', 'm_032', 'ngc_0205'}


def hfun(y, a0):
    y = np.asarray(y, float)
    return 0.5 * (np.sqrt(y * y + 4 * a0 * y) - y)


def law(y, a0):
    return y + hfun(y, a0)


def gamma_of(version):
    if version == 'a1':
        return None
    return 1.0 + 1.0 / float(version.split('eps')[1])


def g_host_pi(r, Mb, a0, version):
    y = G * Mb / r ** 2
    gam = gamma_of(version)
    return y if gam is None else y + gam * hfun(y, a0)


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def mean_err(row, k):
    a, b = fnum(row.get(k + '_em')), fnum(row.get(k + '_ep'))
    if np.isnan(a) and np.isnan(b):
        return np.nan
    return np.nanmean([a, b])


def load(path):
    return list(csv.DictReader(open(path)))


def unit_icrs(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], -1)


def galactocentric(ra, dec, D, vlos, pmra, pmdec):
    """ra, dec deg (scalar); D kpc, vlos km/s, pm mas/yr (arrays ok). Returns pos, vel (N,3)."""
    a, d = np.radians(ra), np.radians(dec)
    n = np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
    ea = np.array([-np.sin(a), np.cos(a), 0.0])
    ed = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])
    D = np.atleast_1d(D).astype(float)
    vlos = np.atleast_1d(vlos).astype(float)
    pmra = np.atleast_1d(pmra).astype(float)
    pmdec = np.atleast_1d(pmdec).astype(float)
    pos_icrs = D[:, None] * n[None, :]
    vel_icrs = (vlos[:, None] * n[None, :] + KMS * D[:, None] *
                (pmra[:, None] * ea[None, :] + pmdec[:, None] * ed[None, :]))
    pg = pos_icrs @ T_EQ.T
    vg = vel_icrs @ T_EQ.T
    pos = (pg - np.array([R0, 0, 0])) @ H.T
    vel = vg @ H.T + VSUN
    return pos, vel


def v_gsr(ra, dec, vh):
    n_gal = T_EQ @ unit_icrs(ra, dec)
    return vh + n_gal @ (H.T @ VSUN)


class Host:
    """Spherical host: point mass M_b with extra pull c*h(y_b). Phi_eff tabulated."""

    def __init__(self, Mb, a0, c):
        self.Mb, self.a0, self.c = Mb, a0, c
        self.lr = np.linspace(np.log(1e-4), np.log(1e5), 20001)
        r = np.exp(self.lr)
        gh = hfun(G * Mb / r ** 2, a0) * r       # integrand in d ln r
        cum = np.concatenate([[0], np.cumsum(0.5 * (gh[1:] + gh[:-1]) * np.diff(self.lr))])
        self.phih = cum - np.interp(np.log(100.0), self.lr, cum)  # zero at 100 kpc

    def phi(self, r):
        return -G * self.Mb / r + self.c * np.interp(np.log(r), self.lr, self.phih)

    def acc_mag(self, r):
        y = G * self.Mb / r ** 2
        return y + self.c * hfun(y, self.a0)

    def K(self, r, E, L):
        return E - self.phi(r) - L ** 2 / (2 * r ** 2)

    def apocentre(self, r0, vr, vt):
        E = 0.5 * (vr ** 2 + vt ** 2) + self.phi(r0)
        L = r0 * vt
        rr = np.exp(np.linspace(np.log(r0), np.log(1e5), 4000))
        k = self.K(rr, E, L)
        # first sign change after the current point (skip index 0 where K = vr^2/2 >= 0)
        idx = np.where((k[1:] < 0) & (k[:-1] >= 0))[0]
        if vr <= 0 and abs(vr) < 1e-12 and k[1] < 0:
            return r0
        if len(idx) == 0:
            return np.inf
        lo, hi = rr[idx[0]], rr[idx[0] + 1]
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if self.K(mid, E, L) >= 0:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    def transient(self, r0, vr, vt, rlim=1000.0):
        """Vectorised exact test: apocentre > rlim iff K(rlim) > 0 (K unimodal)."""
        E = 0.5 * (vr ** 2 + vt ** 2) + self.phi(r0)
        L = r0 * vt
        return (self.K(np.full_like(np.asarray(r0, float), rlim), E, L) > 0) & (r0 < rlim)
