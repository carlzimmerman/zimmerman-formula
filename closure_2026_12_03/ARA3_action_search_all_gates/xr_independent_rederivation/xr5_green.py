"""Green-function quadrupole extraction, written from scratch for the XR re-derivation.

Units: G M = 1, a0 = 1  =>  lengths in r_M = sqrt(GM/a0), potentials in a0 r_M,
second derivatives of the potential in a0/r_M.

If  lap(psi) = div(U)  with U -> 0 at infinity (U = W - W_inf), then
    psi(x) = (1/4pi) Int U(x').(x - x')/|x - x'|^3 d^3x'
and its second derivatives at the origin are
    Q_ij = d_i d_j psi(0) = (1/4pi) Int U_k(x) d_i d_j d_k (1/r) d^3x
(traceless part; U is exponentially small at the origin for this kernel).
For i = j = z, axisymmetric, d^3x = 2 pi R dR dz:
    Q_zz = (1/2) Int [ 6 U_z z / r^5 + (U_R R + U_z z)(3/r^5 - 15 z^2/r^7) ] R dR dz
         = (1/2) Int [ -6 U_r P2(cos th) + 2 U_th dP2/dth ] sin th / r^2 dr dth   (spherical form).
With Q_ij = Q2 (e_i e_j - delta_ij/3):  Q2 = (3/2) Q_zz.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss


def kernel_zz_cyl(R, z, UR, Uz):
    r2 = R * R + z * z
    r = np.sqrt(r2)
    r5 = r2 * r2 * r
    return 6 * Uz * z / r5 + (UR * R + Uz * z) * (3 / r5 - 15 * z * z / (r5 * r2))


def gl_panels(edges, n_per):
    x0, w0 = leggauss(n_per)
    xs, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        xs.append(0.5 * (b - a) * x0 + 0.5 * (b + a))
        ws.append(0.5 * (b - a) * w0)
    return np.concatenate(xs), np.concatenate(ws)


def qzz_spherical_quadrature(U_func, s_edges, n_s, th_edges, n_th, chunk=400):
    """Q_zz = (1/2) Int [-6 U_r P2 + 2 U_th P2'] sin th / r^2 dr dth, with r = e^s (dr = r ds).
    U_func(R, z) -> (U_R, U_z). Tensor Gauss-Legendre on panels in s = ln r and theta."""
    s, ws = gl_panels(s_edges, n_s)
    th, wt = gl_panels(th_edges, n_th)
    ct, st = np.cos(th), np.sin(th)
    P2 = 0.5 * (3 * ct * ct - 1)
    dP2 = -3 * ct * st
    total = 0.0
    for k in range(0, len(s), chunk):
        ss = s[k:k + chunk][:, None]
        r = np.exp(ss)
        R = r * st[None, :]
        z = r * ct[None, :]
        UR, Uz = U_func(R, z)
        Ur = UR * st + Uz * ct
        Uth = UR * ct - Uz * st
        integrand = (-6 * Ur * P2 + 2 * Uth * dP2) * st / r  # (1/r^2) * dr = (1/r^2) r ds
        total += np.sum(integrand * ws[k:k + chunk][:, None] * wt[None, :])
    return 0.5 * total
