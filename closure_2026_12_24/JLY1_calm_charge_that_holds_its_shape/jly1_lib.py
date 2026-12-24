"""JLY1 library: calm charge that holds its shape (FROZEN_CRITERIA.md, sections 1 and 2).
Round average: the law on the ordinary mass inside each sphere. The part of the disc's pull that is not round strains the jelly: first order in the strain, one Legendre order l at a time.
Unknowns per order: displacement a(r) P_l outwards and b(r) dP_l/dtheta sideways, the change f of gravity and y of the push's potential. Energy per volume al * W * [ (e_tt - e_ff)^2/2 + 2 e_rt^2 ], W the push's own energy density.
Information only; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, math
sys.dont_write_bytecode = True
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k, "1")
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import splu
from numpy.polynomial.legendre import leggauss
G = 4.30091e-6; C4 = 4 * math.pi * G; FLUID, STIFF = 1e-4, 1e9
def legs(lmax, m):
    P = np.zeros((lmax + 1,) + np.shape(m)); P[0] = 1; P[1] = m
    for l in range(1, lmax): P[l + 1] = ((2 * l + 1) * m * P[l] - l * P[l - 1]) / (l + 1)
    return P
def law(gN, a0, eps): A = 1 - eps; B = gN + eps * a0; return (B + np.sqrt(B * B + 4 * A * gN * a0)) / (2 * A)      # g^2/(a0+g) - eps g = g_N
_x, _w = leggauss(24); _ed = np.r_[0, np.geomspace(3e-4, 1, 22)]; MU = np.concatenate([lo + (hi - lo) * (_x + 1) / 2 for lo, hi in zip(_ed[:-1], _ed[1:])]); WU = np.concatenate([_w * (hi - lo) / 2 for lo, hi in zip(_ed[:-1], _ed[1:])])
def orders(rho, r, lmax):
    """even Legendre orders of a density symmetric about the plane"""
    P = legs(lmax, MU); d = np.nan_to_num(rho(r[:, None] * np.sqrt(1 - MU * MU)[None], r[:, None] * MU[None])); return np.array([(2 * l + 1) * (d * P[l] * WU).sum(1) for l in range(0, lmax + 1, 2)])
def shells(n=700, lo=.03, hi=1500.): return np.geomspace(lo, hi, n)
class Jelly:
    def __init__(s, r, rl, a0, eps=.003):
        s.r, s.rl, s.a0, s.eps, s.lmax = r, rl, a0, eps, 2 * (len(rl) - 1); lr = np.log(r); h = lr[1] - lr[0]; q = rl[0] * r ** 3; s.Mb = 4 * math.pi * (np.r_[0, np.cumsum(.5 * (q[1:] + q[:-1]) * h)] + q[0] / 3)
        gN = G * s.Mb / r ** 2; s.g0 = law(gN, a0, eps); s.x = s.g0 / a0; s.gc = s.g0 - gN; D = s.gc / a0; s.rc = np.maximum(np.gradient(s.gc * r * r, lr) / (C4 * r ** 3), 1e-30); s.W = a0 ** 2 / C4 * (np.log1p(s.x) - s.x / (1 + s.x) + eps * s.x ** 2 / 2); s.out, s.a, s.b, s.dr = {}, {}, {}, {}
        s.along, s.across = lambda x: 1 / (1 + x) ** 2 + eps, lambda x: 1 / (1 + x) + eps; s.pb = {}; e = math.exp(-h); n = len(r)
        for i, l in enumerate(range(0, s.lmax + 1, 2)):
            q = rl[i]; A, B = np.zeros(n), np.zeros(n); u = .5 * h * q * r * r; e1, e2 = e ** (l + 1), e ** l
            for j in range(1, n): A[j] = A[j - 1] * e1 + u[j - 1] * e1 + u[j]
            for j in range(n - 2, -1, -1): B[j] = B[j + 1] * e2 + u[j + 1] * e2 + u[j]
            s.pb[l] = -C4 / (2 * l + 1) * (A + B)
    def answer(s, al, keep=False):
        r = s.r; n = len(r); rm = np.sqrt(r[1:] * r[:-1]); dr = np.diff(r); mid = lambda q: np.sqrt(q[1:] * q[:-1]); wn = np.zeros(n); wn[1:] += dr / 2; wn[:-1] += dr / 2; o = {}
        Dm = sp.diags([-1 / dr, 1 / dr], [0, 1], shape=(n - 1, n)).tocsr(); Am = sp.diags([np.full(n - 1, .5)] * 2, [0, 1], shape=(n - 1, n)).tocsr(); vm, vn = rm ** 2 * dr, r ** 2 * wn; mu, mum, xm = al * s.W, al * mid(s.W), mid(s.x); Ca = sp.diags(vm * mid(s.rc)) @ Dm; ga = sp.diags(1 / rm); gb = Dm - ga @ Am; DD = Dm.T @ sp.diags(vm) @ Dm; Dy = Dm.T @ sp.diags(vm * s.along(xm)) @ Dm
        for l in range(2, s.lmax + 1, 2):
            L, M = l * (l + 1), (l - 1) * (l + 2); K = sp.diags(vm * mum * L); Cb = sp.diags(vn * L * s.rc / r); bc = np.zeros(n); bc[-1] = (l + 1) * r[-1]; bc[0] += l * r[0]; t = vn * L / r ** 2 + bc
            Kt = sp.bmat([[ga.T @ K @ ga, ga.T @ K @ gb, Ca, Ca], [gb.T @ K @ ga, gb.T @ K @ gb + sp.diags(vn * mu * L * M / r ** 2), Cb, Cb], [Ca.T, Cb.T, (DD + sp.diags(t)) / C4, None], [Ca.T, Cb.T, None, -(Dy + sp.diags(t * s.across(s.x))) / C4]], format="csc")
            rhs = -np.r_[Ca @ s.pb[l], Cb @ s.pb[l], np.zeros(2 * n)]; sc = 1 / np.sqrt(np.abs(Kt).max(1).toarray().ravel()); S = sp.diags(sc); u = sc * splu((S @ Kt @ S).tocsc()).solve(sc * rhs); o[l] = u[2 * n - 1:3 * n - 1]
            if keep: s.a[l], s.b[l] = u[:n - 1], u[n - 1:2 * n - 1]; s.dr[l] = -(np.gradient(r ** 2 * s.rc * np.interp(r, rm, s.a[l]), r) / r ** 2 - s.rc * L * s.b[l] / r)
        return o
    def solve(s, al, f=0., keep=False):
        """al: stiffness in the push's own energy; f: share of the disc's pull the charge has already given way to, as a fluid does"""
        o = s.answer(al, keep) if al < 1e6 else {}
        if f: q = s.answer(FLUID); o = {l: (1 - f) * o.get(l, 0.) + f * q[l] for l in q}
        s.out = o; return s
    def cold(s, R, z):
        """pull of the cold part, both components counted towards the centre and the plane"""
        R, z = np.broadcast_arrays(np.asarray(R, float), np.abs(np.asarray(z, float))); r = np.hypot(R, z); m = z / r; lr, q = np.log(s.r), np.log(r); gc = np.interp(q, lr, s.gc); gR, gz = gc * R / r, gc * m
        if s.out:
            P = legs(s.lmax, m); st2 = np.maximum(1 - m * m, 1e-14)
            for l, f in s.out.items(): fl, fp = np.interp(q, lr, f), np.interp(q, lr, np.gradient(f, lr)) / r; dP = l * (P[l - 1] - m * P[l]) / st2; gR = gR + fp * P[l] * R / r - fl * dP * m * R / r ** 2; gz = gz + fp * P[l] * m + fl * dP * st2 / r
        return gR, gz
    def density(s, R, z):
        """cold charge per volume; needs keep"""
        R, z = np.broadcast_arrays(np.asarray(R, float), np.abs(np.asarray(z, float))); r = np.hypot(R, z); q, lr = np.log(r), np.log(s.r); d = np.interp(q, lr, s.rc)
        if s.dr and s.out:
            P = legs(s.lmax, z / r)
            for l, f in s.dr.items(): d = d + np.interp(q, lr, f) * P[l]
        return d
    def strain(s, R, z):
        """(e_tt - e_ff) and e_rt; needs keep"""
        R, z = np.broadcast_arrays(np.asarray(R, float), np.abs(np.asarray(z, float))); r = np.hypot(R, z); m = z / r; P = legs(s.lmax, m); st = np.sqrt(np.maximum(1 - m * m, 1e-14)); t, q = 0 * r, 0 * r; rm = np.sqrt(s.r[1:] * s.r[:-1])
        for l in s.b: b, bp, a = np.interp(r, s.r, s.b[l]), np.interp(r, s.r, np.gradient(s.b[l], s.r)), np.interp(r, rm, s.a[l]); Pt = -l * (P[l - 1] - m * P[l]) / st; t = t + b / r * (-l * (l + 1) * P[l] - 2 * m / st * Pt); q = q + .5 * Pt * (a / r + bp - b / r)
        return t, q
