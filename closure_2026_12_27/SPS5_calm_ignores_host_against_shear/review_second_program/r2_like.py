"""SPS5 blind second program: KiDS-Legacy xi+/xi- likelihood, written from scratch.

357 points (xi+ theta >= 2 arcmin, xi- theta >= 4 arcmin), release covariance, Limber with the
release n(z) and correlated n(z) shifts (prior from Nz_covariance.txt and the uncorr_bias means),
NLA alignment (free amplitude in [-6, 6]; GI term uses sqrt(R), II term none), HMcode-2020 with free
log10 T_AGN in [7.3, 8.3], sigma8 free with Gaussian CMB prior 0.811 +- 0.02 added to chi2.
Lensing power = R(k, z) x HMcode power.
"""
import os
import numpy as np
import warnings
warnings.filterwarnings('ignore', category=RuntimeWarning)  # spurious BLAS matmul warnings on this machine
from astropy.io import fits
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize
from scipy.special import j0, jv

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
REL = os.path.abspath(os.path.join(REPO, '..', '_external_data', 'kl1_kids_legacy_2026_11_10',
                                   'KiDS_Legacy_cosmic_shear_data_release'))
CACHE = os.path.join(HERE, 'cache_r2')

H, OMBH2, OMCH2, MNU = 0.6736, 0.02237, 0.1200, 0.06
OM = (OMBH2 + OMCH2 + MNU / 93.14) / H**2
C_KMS = 299792.458
S8_CMB, S8_SIG = 0.811, 0.02
C1RHO = 0.0134
UNCORR_MEANS = np.array([2.5374, -2.44484, -1.37982, -0.494275, 1.40234, 6.26323])
NB = 6
PAIRS = [(i, j) for i in range(NB) for j in range(i, NB)]


class Data:
    def __init__(self):
        f = fits.open(os.path.join(REL, 'data', 'KiDS_Legacy_xipm.fits'))
        xp, xm = f['xiP'].data, f['xiM'].data
        self.bin1 = np.concatenate([xp['BIN1'], xm['BIN1']]) - 1
        self.bin2 = np.concatenate([xp['BIN2'], xm['BIN2']]) - 1
        self.angbin = np.concatenate([xp['ANGBIN'], xm['ANGBIN']]) - 1
        self.ang = np.concatenate([xp['ANG'], xm['ANG']])
        self.ispm = np.concatenate([np.zeros(len(xp), int), np.ones(len(xm), int)])
        self.y = np.concatenate([xp['VALUE'], xm['VALUE']])
        cov = np.array(f['COVMAT'].data, float)
        self.mask = np.where(self.ispm == 0, self.ang >= 2.0, self.ang >= 4.0)
        self.n = int(self.mask.sum())
        cm = cov[np.ix_(self.mask, self.mask)]
        self.icov = np.linalg.inv(cm)
        nz = f['NZ_SOURCE'].data
        self.zmid = np.array(nz['Z_MID'], float)
        self.nz = np.array([nz[f'BIN{i+1}'] for i in range(NB)], float)
        self.angs = np.unique(np.round(xp['ANG'], 8))
        Cdz = np.loadtxt(os.path.join(REL, 'data', 'Nz_covariance.txt'))
        L = np.linalg.cholesky(Cdz)
        self.dz_mu = L @ UNCORR_MEANS
        self.dz_icov = np.linalg.inv(Cdz)
        self.dz_sig = np.sqrt(np.diag(Cdz))
        # index into the model vector (pair index, angle bin, pm)
        pidx = {p: a for a, p in enumerate(PAIRS)}
        self.pair_of = np.array([pidx[(min(a, b), max(a, b))] for a, b in zip(self.bin1, self.bin2)])


class Model:
    def __init__(self, data, s8_min=0.15):
        self.d = data
        t = np.load(os.path.join(CACHE, 'r2_hmcode_table.npz'))
        self.S8 = t['s8']
        self.LT = t['logT']
        sel = self.S8 >= s8_min - 1e-9
        self.S8 = self.S8[sel]
        P = t['P'][sel]
        kt, zt = t['k'], t['z']
        zc, chic, Hc = t['zc'], t['chi'], t['Hz']
        self.zl = np.linspace(0.01, 3.5, 200)
        self.chil = np.interp(self.zl, zc, chic)
        self.Hl = np.interp(self.zl, zc, Hc)
        self.dchi = np.gradient(self.chil)
        self.Dl = np.interp(self.zl, t['zD'], t['Dz'])
        self.ell = np.logspace(0, np.log10(2e5), 110)
        kl = (self.ell[:, None] + 0.5) / self.chil[None, :]         # (nl, nz)
        self.kl = kl
        # log P on the Limber grid for every table node
        lnk = np.log(kt)
        lnP = np.log(P)                                          # (ns, nt, nzt, nk)
        # interpolate in z (linear in lnP), then in ln k with power-law extrapolation above kmax
        iz = np.clip(np.searchsorted(zt, self.zl) - 1, 0, len(zt) - 2)
        wz = (self.zl - zt[iz]) / (zt[iz + 1] - zt[iz])
        lnPz = lnP[:, :, iz, :] * (1 - wz)[None, None, :, None] + lnP[:, :, iz + 1, :] * wz[None, None, :, None]
        out = np.empty(lnP.shape[:2] + kl.shape)
        lnkl = np.log(kl)
        for a in range(len(self.zl)):
            row = lnPz[:, :, a, :]                                # (ns, nt, nk)
            x = lnkl[:, a]
            v = np.empty(lnP.shape[:2] + (len(x),))
            inside = x <= lnk[-1]
            for i in range(row.shape[0]):
                for j in range(row.shape[1]):
                    v[i, j, inside] = np.interp(x[inside], lnk, row[i, j])
                    slope = (row[i, j, -1] - row[i, j, -6]) / (lnk[-1] - lnk[-6])
                    v[i, j, ~inside] = row[i, j, -1] + slope * (x[~inside] - lnk[-1])
            out[:, :, :, a] = v
        self.spl_s8 = CubicSpline(self.S8, out, axis=0)
        # source grid and kernels
        self.zs = np.arange(0.0025, 6.0, 0.005)
        self.chis = np.interp(self.zs, zc, chic)
        # Hankel (bin-averaged) matrices
        edges = 2.0 * (150.0) ** (np.arange(10) / 9.0)            # arcmin
        self.ellf = np.logspace(0, np.log10(2e5), 8000)
        dln = np.log(self.ellf[1] / self.ellf[0])
        w = self.ellf**2 * dln / (2 * np.pi)
        B0 = np.zeros((9, len(self.ellf)))
        B4 = np.zeros((9, len(self.ellf)))
        for b in range(9):
            th = np.linspace(edges[b], edges[b + 1], 60) * np.pi / 180 / 60
            wt = th / th.sum()
            x = np.outer(th, self.ellf)
            B0[b] = (wt[:, None] * j0(x)).sum(0) * w
            B4[b] = (wt[:, None] * jv(4, x)).sum(0) * w
        self.B0, self.B4 = B0, B4
        self.pref = 1.5 * OM * (100 * H / C_KMS) ** 2
        self.Rl = np.ones_like(kl)

    def set_R(self, zg, kg, R):
        """R table (nzg, nkg) -> Limber grid; constant extrapolation outside."""
        lnkg = np.log(kg)
        Rz = np.array([np.interp(self.zl, zg, R[:, i]) for i in range(len(kg))]).T  # (nzl, nkg)
        lnkl = np.log(self.kl)
        self.Rl = np.array([np.interp(lnkl[:, a], lnkg, Rz[a]) for a in range(len(self.zl))]).T

    def lnP(self, s8, lt):
        v = self.spl_s8(s8)                                      # (nt, nl, nz)
        return CubicSpline(self.LT, v, axis=0)(lt)

    def theory(self, s8, lt, A, dz):
        d = self.d
        P = np.exp(self.lnP(s8, lt))
        # shifted, normalised n(z) on source grid and on lens grid
        ns = np.array([np.interp(self.zs - dz[i], d.zmid, d.nz[i], left=0, right=0) for i in range(NB)])
        norm = ns.sum(1) * 0.005
        ns = ns / norm[:, None]
        nl = np.array([np.interp(self.zl - dz[i], d.zmid, d.nz[i], left=0, right=0) for i in range(NB)]) / norm[:, None]
        # lensing kernels on the lens grid
        g = np.clip(1 - self.chil[:, None] / self.chis[None, :], 0, None)  # (nzl, nzs)
        q = self.pref * self.chil * (1 + self.zl) * ((ns * 0.005) @ g.T)      # (NB, nzl)
        nchi = nl * self.Hl / C_KMS                                            # n(chi)
        F = -A * C1RHO * OM / self.Dl
        base = self.dchi / self.chil**2                                        # (nzl)
        PGG = P * self.Rl
        PGI = P * np.sqrt(self.Rl)
        C = np.empty((len(PAIRS), len(self.ell)))
        for a, (i, j) in enumerate(PAIRS):
            C[a] = PGG @ (base * q[i] * q[j]) + PGI @ (base * F * (q[i] * nchi[j] + nchi[i] * q[j])) \
                + P @ (base * F**2 * nchi[i] * nchi[j])
        lnl = np.log(self.ell)
        lnlf = np.log(self.ellf)
        Cf = np.array([np.interp(lnlf, lnl, c) for c in C])                  # (npair, nlf)
        xip = Cf @ self.B0.T                                                   # (npair, 9)
        xim = Cf @ self.B4.T
        return np.where(d.ispm == 0, xip[d.pair_of, d.angbin], xim[d.pair_of, d.angbin])

    def chi2_parts(self, x):
        s8, lt, A = x[:3]
        dz = np.asarray(x[3:])
        t = self.theory(s8, lt, A, dz)
        r = (self.d.y - t)[self.d.mask]
        c_data = float(r @ self.d.icov @ r)
        e = dz - self.d.dz_mu
        c_dz = float(e @ self.d.dz_icov @ e) / getattr(self, 'dz_widen', 1.0) ** 2
        c_s8 = ((s8 - S8_CMB) / S8_SIG) ** 2
        return c_data, c_dz, c_s8

    def chi2(self, x):
        return sum(self.chi2_parts(x))

    def fit(self, s8_min, starts=None, fix_A0=False, free_amp=False):
        d = self.d
        wd = getattr(self, 'dz_widen', 1.0)
        lo = [s8_min, 7.3, -6.0] + list(d.dz_mu - 6 * wd * d.dz_sig)
        hi = [1.0, 8.3, 6.0] + list(d.dz_mu + 6 * wd * d.dz_sig)
        if fix_A0:
            lo[2] = hi[2] = 0.0
        f = (lambda x: self.chi2(x) - (((x[0] - S8_CMB) / S8_SIG) ** 2 if free_amp else 0.0))
        if starts is None:
            starts = [0.81, 0.70, 0.55, 0.40, 0.25]
        best = None
        for s0 in starts:
            if s0 < s8_min:
                continue
            for A0 in ([0.0] if fix_A0 else [0.5, -1.0]):
                x0 = np.array([s0, 7.8, A0] + list(d.dz_mu))
                # scale parameters for the optimiser
                sc = np.array([0.02, 0.2, 0.5] + list(d.dz_sig))
                g = lambda u: f(x0 + u * sc)
                bl = [((l - x0[i]) / sc[i], (h - x0[i]) / sc[i]) for i, (l, h) in enumerate(zip(lo, hi))]
                res = minimize(g, np.zeros(len(x0)), method='L-BFGS-B', bounds=bl,
                               options=dict(maxiter=2000, eps=1e-4, ftol=1e-12, gtol=1e-6))
                xb = x0 + res.x * sc
                fb = f(xb)
                if best is None or fb < best[0]:
                    best = (fb, xb)
        # polish with Powell from the best point
        fb, xb = best
        sc = np.array([0.02, 0.2, 0.5] + list(d.dz_sig))
        bl = [((l - xb[i]) / sc[i], (h - xb[i]) / sc[i]) for i, (l, h) in enumerate(zip(lo, hi))]
        if fix_A0:
            bl[2] = (0.0, 0.0)
        res = minimize(lambda u: f(xb + u * sc), np.zeros(len(xb)), method='Powell', bounds=bl,
                       options=dict(xtol=1e-4, ftol=1e-10, maxfev=20000))
        x2 = xb + res.x * sc
        if f(x2) < fb:
            fb, xb = f(x2), x2
        return fb, xb
