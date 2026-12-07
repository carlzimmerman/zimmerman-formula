"""VKZ2 stage 2: simultaneous all-ring forward model of an edge-on HI disc (TiRiFiC-type), per VKZ2_STAGE2_CRITERIA.md F.

Cube layout: M[v, y, x] on the rotated, cropped grid (major axis along +x). Units: pixel size p_kpc, channel width dv
(km/s), velocity of channel c is v0 + c * dv. A ring k contributes Sigma_k * (pixel-integrated) emission from in-plane
samples with Gaussian line profile (sigma_k, convolved with a channel boxcar) and a Gaussian vertical layer (h_k),
shifted by y_k, including the inclination shift l cos(i). Spatial beam: FFT convolution with a kernel (Gaussian beam or
the dirty PSF). kappa = 1/2 FITTED. Adopts nothing.
"""
import math
import numpy as np
from scipy.special import erf

SQ2 = math.sqrt(2.0)


def gauss_kernel(bmaj_px, bmin_px, bpa_deg, ny, nx):
    """Peak-1 Gaussian beam on a (ny, nx) grid centred at (ny//2, nx//2); bpa measured from +y toward -x ... in the
    rotated frame the caller passes the beam PA relative to the +y axis (counter-clockwise toward -x)."""
    yy, xx = np.mgrid[0:ny, 0:nx]
    yy = yy - ny // 2; xx = xx - nx // 2
    t = math.radians(bpa_deg)
    # major axis direction: (dx, dy) = (-sin t, cos t)
    u = -xx * math.sin(t) + yy * math.cos(t)       # along major
    w = xx * math.cos(t) + yy * math.sin(t)        # along minor
    sa = bmaj_px / (2 * math.sqrt(2 * math.log(2))); sb = bmin_px / (2 * math.sqrt(2 * math.log(2)))
    return np.exp(-0.5 * (u / sa) ** 2 - 0.5 * (w / sb) ** 2)


class Convolver:
    """Linear FFT convolution of (nv, ny, nx) cubes with a fixed 2-D kernel (centre at kernel's (ky//2, kx//2))."""

    def __init__(self, kernel, ny, nx):
        ky, kx = kernel.shape
        self.ny, self.nx = ny, nx
        self.fy = int(2 ** math.ceil(math.log2(ny + ky))); self.fx = int(2 ** math.ceil(math.log2(nx + kx)))
        self.oy, self.ox = ky // 2, kx // 2
        self.K = np.fft.rfft2(kernel, s=(self.fy, self.fx))

    def __call__(self, cube):
        F = np.fft.rfft2(cube, s=(self.fy, self.fx))
        out = np.fft.irfft2(F * self.K[None], s=(self.fy, self.fx))
        return out[:, self.oy:self.oy + self.ny, self.ox:self.ox + self.nx]


class Disc:
    """Geometry and ring samples. Parameters vector layout:
    [xc, yc, vsys, inc] + per ring [Sig, V, sig, h, yoff] * N  (+ [f, h_thick, dV] if thick)."""

    def __init__(self, nx, ny, nv, p_kpc, v0, dv, r_out, nring=10, thick=False, sgn=1.0, conv=None, vfine=4, sfine=8):
        self.nx, self.ny, self.nv = nx, ny, nv
        self.p, self.v0, self.dv = p_kpc, v0, dv
        self.N = nring; self.edges = np.linspace(0, r_out, nring + 1); self.rc = 0.5 * (self.edges[1:] + self.edges[:-1])
        self.thick, self.sgn, self.conv = thick, sgn, conv
        self.vf = vfine; self.sf = sfine
        self.nvf = nv * vfine
        self.samples = []
        for k in range(nring):
            a, b = self.edges[k], self.edges[k + 1]
            nR = max(6, int(math.ceil(2 * (b - a) / p_kpc)))
            nphi = max(720, int(math.ceil(2 * math.pi * b / (0.4 * p_kpc))))
            rr = a + (np.arange(nR) + 0.5) * (b - a) / nR
            ph = (np.arange(nphi) + 0.5) * 2 * math.pi / nphi
            R = np.repeat(rr, nphi); P = np.tile(ph, nR)
            w = R * ((b - a) / nR) * (2 * math.pi / nphi)                  # area per sample [kpc^2]
            self.samples.append((R, np.cos(P), np.sin(P), w))
        # channel-integrated line-profile matrix uses channel centres v0 + c dv and fine bins
        self.vfc = v0 + (np.arange(self.nvf) + 0.5) * dv / vfine - 0.5 * dv   # fine bin centres
        self.vc = v0 + np.arange(nv) * dv
        self.ypix = np.arange(ny)
        self.npar = 4 + 5 * nring + (3 if thick else 0)

    # ---------------------------------------------------------------- pieces
    def vinterp(self, R, V):
        return np.interp(R, self.rc, V, left=None, right=V[-1]) if True else None

    def hist(self, k, xc, vsys, inc, V, dV=0.0):
        """Fine histogram H[s, vf, x] (CIC in x) for ring k; returns (H, s0) with s = s0 + idx/sfine pixels."""
        R, c, s, w = self.samples[k]
        Vr = np.interp(R, np.concatenate([[0.0], self.rc]), np.concatenate([[0.0], V])) - dV
        Vr = np.maximum(Vr, 0.0)
        si, ci = math.sin(math.radians(inc)), math.cos(math.radians(inc))
        x = xc + R * c / self.p
        v = vsys + self.sgn * Vr * c * si
        sh = -(R * s) * ci / self.p                                       # inclination shift in pixels
        smax = self.edges[k + 1] * abs(ci) / self.p
        ns = 2 * int(math.ceil(smax * self.sf)) + 1
        s0 = -(ns // 2) / self.sf
        si_ = np.clip(np.rint((sh - s0) * self.sf).astype(int), 0, ns - 1)
        vi = np.floor((v - (self.v0 - 0.5 * self.dv)) / (self.dv / self.vf)).astype(int)
        x0 = np.floor(x).astype(int); fx = x - x0
        ok = (vi >= 0) & (vi < self.nvf)
        H = np.zeros(ns * self.nvf * self.nx)
        for xi, ww in ((x0, w * (1 - fx)), (x0 + 1, w * fx)):
            m = ok & (xi >= 0) & (xi < self.nx)
            idx = (si_[m] * self.nvf + vi[m]) * self.nx + xi[m]
            H += np.bincount(idx, weights=ww[m], minlength=H.size)
        return H.reshape(ns, self.nvf, self.nx), s0

    def kv(self, sig):
        """Kv[c, f]: fraction of a Gaussian (sigma) centred at fine-bin f falling in channel c."""
        lo = (self.vc - 0.5 * self.dv)[:, None] - self.vfc[None, :]
        hi = lo + self.dv
        s = max(sig, 1e-3) * SQ2
        return 0.5 * (erf(hi / s) - erf(lo / s))

    def fy(self, yc, yoff, h_kpc, inc, s0, ns):
        """F[s, y]: pixel-integrated vertical Gaussian at shift s (pixels)."""
        si = math.sin(math.radians(inc))
        hp = max(h_kpc * si / self.p, 1e-4)
        cen = yc + yoff + s0 + np.arange(ns) / self.sf                     # (ns,)
        lo = (self.ypix - 0.5)[None, :] - cen[:, None]
        hi = lo + 1.0
        return 0.5 * (erf(hi / (hp * SQ2)) - erf(lo / (hp * SQ2)))

    def ring_cube(self, k, prm, H=None):
        xc, yc, vsys, inc = prm[:4]
        Sig, V, sig, h, yo = self._ring(prm, k)
        Vall = prm[4 + 1::5][:self.N]
        out = 0.0
        layers = [(Vall, 0.0, h, 1.0)]
        if self.thick:
            f, ht, dV = prm[4 + 5 * self.N:]
            layers = [(Vall, 0.0, h, 1.0 - f), (Vall, dV, ht, f)]
        for (VV, dV, hh, frac) in layers:
            if frac <= 0:
                continue
            Hk, s0 = self.hist(k, xc, vsys, inc, VV, dV)
            ns = Hk.shape[0]
            Kv = self.kv(sig)                                              # (nv, nvf)
            A = np.tensordot(Kv, Hk, axes=([1], [1]))                      # (nv, ns, nx)
            Fy = self.fy(yc, yo, hh, inc, s0, ns)                         # (ns, ny)
            C = np.einsum('vsx,sy->vyx', A, Fy, optimize=True)
            out = out + frac * C
        return Sig * out

    def _ring(self, prm, k):
        b = 4 + 5 * k
        return prm[b], prm[b + 1], prm[b + 2], prm[b + 3], prm[b + 4]

    def model(self, prm, per_ring=False):
        rings = [self.ring_cube(k, prm) for k in range(self.N)]
        if self.conv is not None:
            rings = [self.conv(r) for r in rings]
        tot = np.sum(rings, axis=0)
        return (tot, rings) if per_ring else tot


def brute_cube(D, prm, npart=4_000_000, seed=1):
    """Monte Carlo particle cube with the same parameters (control C1); no beam."""
    rng = np.random.default_rng(seed)
    xc, yc, vsys, inc = prm[:4]
    si, ci = math.sin(math.radians(inc)), math.cos(math.radians(inc))
    cube = np.zeros((D.nv, D.ny, D.nx))
    Vall = prm[4 + 1::5][:D.N]
    for k in range(D.N):
        Sig, V, sig, h, yo = D._ring(prm, k)
        a, b = D.edges[k], D.edges[k + 1]
        n = int(npart * (b * b - a * a) / D.edges[-1] ** 2) + 1000
        mass = Sig * math.pi * (b * b - a * a)
        R = np.sqrt(rng.uniform(a * a, b * b, n)); ph = rng.uniform(0, 2 * math.pi, n)
        z = rng.normal(0, h, n)
        Vr = np.interp(R, np.concatenate([[0.0], D.rc]), np.concatenate([[0.0], Vall]))
        v = vsys + D.sgn * Vr * np.cos(ph) * si + rng.normal(0, sig, n)
        x = xc + R * np.cos(ph) / D.p
        y = yc + yo + (z * si - R * np.sin(ph) * ci) / D.p
        ci_ = np.rint((v - D.v0) / D.dv).astype(int); xi = np.rint(x).astype(int); yi = np.rint(y).astype(int)
        m = (ci_ >= 0) & (ci_ < D.nv) & (xi >= 0) & (xi < D.nx) & (yi >= 0) & (yi < D.ny)
        np.add.at(cube, (ci_[m], yi[m], xi[m]), mass / n)
    return cube
