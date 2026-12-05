#!/usr/bin/env python3
"""XF2 kernel: the NONLINEAR force kernel of the A1 system on XF1's (ln r, theta) finite-volume grid, computed directly.

FROZEN_CRITERIA.md (e301144cbb) section 1. Extends XF1's xf1_field.FVPoisson (whose stencils it reproduces, vectorised
and with a variable 2x2 tensor at every face) to the nonlinear constraint of XF1 Stage A (A1d):

    div[ F(A_h + grad chi) - F(A_h) ] = kq dq ,     F(G) = G / (1 + |G| / a0c),   A_h = x_e a0c z^

and the nonlinear static state of the body at rest in the host (A2):

    div[ grad phi1 - (F(A_h + grad phi1) - F(A_h)) ] = sigma_b ,     kq dq_static = div[ F(A_h + grad phi1) - F(A_h) ].

Code units L0 = R_A, velocity w, kq dq is the source density (sigma_b = 4 pi G rho_b R_A^2 / w^2).
Face stencils (XF1 FVPoisson): radial face m: u_r two-point, u_th/r the mean of the two cells' central theta differences
(clamped at the axes); theta face p: u_th/r two-point, u_r the mean of the two cells' central radial differences
(one-sided at the ends). Face 0 (r_in): flux prescribed (a source on cell 0). Face NR: ghost u = 0 (Dirichlet).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. POST HOC, information only. Adopts nothing.
"""
import math
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl


class Ops:
    def __init__(self, re, te):
        self.re, self.te = np.asarray(re, float), np.asarray(te, float)
        NR, NT = self.NR, self.NT = len(re) - 1, len(te) - 1
        n = self.n = NR * NT
        re, te = self.re, self.te
        self.rc = 0.75 * (re[1:] ** 4 - re[:-1] ** 4) / (re[1:] ** 3 - re[:-1] ** 3)
        self.tc = 0.5 * (te[1:] + te[:-1]); dth = self.dth = te[1] - te[0]
        cm, cp = np.cos(te[:-1]), np.cos(te[1:])
        self.vol = ((re[1:] ** 3 - re[:-1] ** 3) / 3)[:, None] * (cm - cp)[None, :]          # dV / (2 pi)
        self.dV = 2 * np.pi * self.vol
        self.AR = (re ** 2)[:, None] * (cm - cp)[None, :]                                    # (NR+1, NT), area / (2 pi)
        self.AT = np.sin(te)[None, :] * ((re[1:] ** 2 - re[:-1] ** 2) / 2)[:, None]          # (NR, NT+1)
        k = lambda i, j: i * NT + j
        I_, J_ = np.meshgrid(np.arange(NR), np.arange(NT), indexing="ij")
        # ---------------- radial faces (NR+1) x NT: rows f = m*NT + j
        rows, cols, vals = [], [], []                                                       # GrR: u_r
        rows_t, cols_t, vals_t = [], [], []                                                 # GtR: u_th / r
        m = np.arange(1, NR)[:, None] * np.ones((1, NT), int); j = np.ones((NR - 1, 1), int) * np.arange(NT)[None, :]
        dr = (self.rc[1:] - self.rc[:-1])[:, None] * np.ones((1, NT))
        f = (m * NT + j).ravel()
        rows += [f, f]; cols += [k(m, j).ravel(), k(m - 1, j).ravel()]; vals += [(1 / dr).ravel(), (-1 / dr).ravel()]
        jp = np.minimum(j + 1, NT - 1); jm = np.maximum(j - 1, 0); rf = re[1:NR][:, None] * np.ones((1, NT))
        c_ = (0.5 / (2 * dth * rf)).ravel()
        for ii in (m - 1, m):
            rows_t += [f, f]; cols_t += [k(ii, jp).ravel(), k(ii, jm).ravel()]; vals_t += [c_, -c_]
        # outer face NR: ghost u = 0 at rg
        jo = np.arange(NT); fo = NR * NT + jo
        rg = re[NR] * math.exp(0.5 * math.log(re[NR] / re[NR - 1])); dro = rg - self.rc[NR - 1]
        rows += [fo]; cols += [k(NR - 1, jo)]; vals += [np.full(NT, -1 / dro)]
        jpo = np.minimum(jo + 1, NT - 1); jmo = np.maximum(jo - 1, 0); co = np.full(NT, 0.5 / (2 * dth * re[NR]))
        rows_t += [fo, fo]; cols_t += [k(NR - 1, jpo), k(NR - 1, jmo)]; vals_t += [co, -co]
        nfR = (NR + 1) * NT
        cat = lambda L: np.concatenate([np.asarray(x).ravel() for x in L])
        self.GrR = sp.csr_matrix((cat(vals), (cat(rows), cat(cols))), shape=(nfR, n))
        self.GtR = sp.csr_matrix((cat(vals_t), (cat(rows_t), cat(cols_t))), shape=(nfR, n))
        # ---------------- theta faces NR x (NT+1): rows f = i*(NT+1) + p, p = 1..NT-1
        rows, cols, vals = [], [], []; rows_r, cols_r, vals_r = [], [], []
        i = np.arange(NR)[:, None] * np.ones((1, NT - 1), int); p = np.ones((NR, 1), int) * np.arange(1, NT)[None, :]
        f = (i * (NT + 1) + p).ravel(); rr = self.rc[:, None] * np.ones((1, NT - 1))
        rows += [f, f]; cols += [k(i, p).ravel(), k(i, p - 1).ravel()]; vals += [(1 / (rr * dth)).ravel(), (-1 / (rr * dth)).ravel()]
        ip = np.minimum(i + 1, NR - 1); im = np.maximum(i - 1, 0); den = (self.rc[ip] - self.rc[im])
        cr = (0.5 / den).ravel()
        for jj in (p - 1, p):
            rows_r += [f, f]; cols_r += [k(ip, jj).ravel(), k(im, jj).ravel()]; vals_r += [cr, -cr]
        nfT = NR * (NT + 1)
        self.GtT = sp.csr_matrix((cat(vals), (cat(rows), cat(cols))), shape=(nfT, n))
        self.GrT = sp.csr_matrix((cat(vals_r), (cat(rows_r), cat(cols_r))), shape=(nfT, n))
        # ---------------- divergence: cell (i, j) = [F_{i+1} AR_{i+1} - F_i AR_i + Ft_{j+1} AT_{j+1} - Ft_j AT_j] / vol   (face 0 omitted: source)
        cells = k(I_, J_).ravel(); vo = self.vol.ravel()
        fr_out = ((I_ + 1) * NT + J_).ravel(); fr_in = (I_ * NT + J_).ravel()
        ar_out = self.AR[1:].ravel(); ar_in = self.AR[:-1].ravel()
        msk = (I_ > 0).ravel()
        self.DivR = sp.csr_matrix((np.concatenate([ar_out / vo, -ar_in[msk] / vo[msk]]), (np.concatenate([cells, cells[msk]]), np.concatenate([fr_out, fr_in[msk]]))), shape=(n, nfR))
        ft_out = (I_ * (NT + 1) + J_ + 1).ravel(); ft_in = (I_ * (NT + 1) + J_).ravel()
        at_out = self.AT[:, 1:].ravel(); at_in = self.AT[:, :-1].ravel()
        mo = ((J_ + 1) < NT).ravel(); mi = (J_ > 0).ravel()
        self.DivT = sp.csr_matrix((np.concatenate([at_out[mo] / vo[mo], -at_in[mi] / vo[mi]]), (np.concatenate([cells[mo], cells[mi]]), np.concatenate([ft_out[mo], ft_in[mi]]))), shape=(n, nfT))
        # face angles
        self.thR = (np.ones((NR + 1, 1)) * self.tc[None, :]).ravel()
        self.thT = (np.ones((NR, 1)) * te[None, :]).ravel()
        self.maskR = np.ones(nfR); self.maskR[:NT] = 0.0                                    # face 0 flux handled as a source
        self.maskT = np.ones((NR, NT + 1)); self.maskT[:, 0] = 0.0; self.maskT[:, -1] = 0.0; self.maskT = self.maskT.ravel()
        self.LI = (self.DivR @ self.GrR + self.DivT @ self.GtT).tocsc()                    # isotropic Laplacian (XF1 LI)
        self.LI_lu = spl.splu(self.LI)

    # ------------------------------------------------------------------ helpers
    def inner_source(self, f0):
        """face-0 flux f0 (scalar or per-theta, outward radial component) as the source on cell 0 (XF1 inner_source)."""
        s = np.zeros((self.NR, self.NT)); s[0] = np.asarray(f0, float) * self.AR[0] / self.vol[0]; return s.ravel()

    def grads(self, u):
        u = np.asarray(u).ravel()
        return self.GrR @ u, self.GtR @ u, self.GrT @ u, self.GtT @ u

    def centroid_grad(self, u):
        """(u_r, u_th/r) at the centroids: mean of the bounding radial faces (XF1 centroid_grad; face 0 carries 0)."""
        gr = (self.GrR @ np.asarray(u).ravel()).reshape(self.NR + 1, self.NT); gt = (self.GtR @ np.asarray(u).ravel()).reshape(self.NR + 1, self.NT)
        gr[0] = 0.0; gt[0] = 0.0
        return 0.5 * (gr[1:] + gr[:-1]), 0.5 * (gt[1:] + gt[:-1])

    def poisson(self, rhs):
        return self.LI_lu.solve(np.asarray(rhs, float).ravel())


class Nonlinear:
    """F(G) = G/(1+|G|/a0c) about the host field A_h = x_e a0c z^; flux dF = F(A_h + grad u) - F(A_h)."""

    def __init__(self, ops, a0c, x_e, sign_leg=1.0):
        self.o, self.a0, self.xe = ops, float(a0c), float(x_e)
        Ah = self.xe * self.a0
        self.AhR = (Ah * np.cos(ops.thR), -Ah * np.sin(ops.thR)); self.AhT = (Ah * np.cos(ops.thT), -Ah * np.sin(ops.thT))
        self.FAR = tuple(c / (1 + abs(Ah) / self.a0) for c in self.AhR); self.FAT = tuple(c / (1 + abs(Ah) / self.a0) for c in self.AhT)
        self.lu = None; self.nfact = 0

    def _F(self, Gr, Gt):
        s = np.hypot(Gr, Gt) / self.a0
        return Gr / (1 + s), Gt / (1 + s)

    def _J(self, Gr, Gt):
        g = np.hypot(Gr, Gt); s = g / self.a0; inv = 1 / (1 + s); c = 1 / (self.a0 * np.maximum(g, 1e-300) * (1 + s) ** 2)
        return inv - c * Gr * Gr, -c * Gr * Gt, -c * Gt * Gr, inv - c * Gt * Gt

    def flux(self, u):
        o = self.o; grR, gtR, grT, gtT = o.grads(u)
        FrR, FtR = self._F(self.AhR[0] + grR, self.AhR[1] + gtR); FrT, FtT = self._F(self.AhT[0] + grT, self.AhT[1] + gtT)
        return (FrR - self.FAR[0]) * o.maskR, (FtT - self.FAT[1]) * o.maskT, (grR, gtR, grT, gtT)

    def N(self, u):
        """interior nonlinear divergence div_int[F(A + grad u) - F(A)] (face 0 omitted)."""
        fR, fT, _ = self.flux(u); return self.o.DivR @ fR + self.o.DivT @ fT

    def jac(self, u):
        o = self.o; grR, gtR, grT, gtT = o.grads(u)
        jrr, jrt, _, _ = self._J(self.AhR[0] + grR, self.AhR[1] + gtR); _, _, jtr, jtt = self._J(self.AhT[0] + grT, self.AhT[1] + gtT)
        JR = sp.diags(jrr * o.maskR) @ o.GrR + sp.diags(jrt * o.maskR) @ o.GtR
        JT = sp.diags(jtr * o.maskT) @ o.GrT + sp.diags(jtt * o.maskT) @ o.GtT
        return (o.DivR @ JR + o.DivT @ JT).tocsc()

    def solve_chi(self, rhs, u0, tol=1e-8, maxit=30):
        """N(chi) = rhs by chord iterations with the stored LU (refactorised at the current iterate when the contraction is
        poor or on the first call). Returns chi, info."""
        rhs = np.asarray(rhs, float); bn = max(float(np.linalg.norm(rhs)), 1e-300); u = np.asarray(u0, float).ravel().copy()
        r = rhs - self.N(u); rn = float(np.linalg.norm(r)) / bn; it = 0; refac = 0; fresh = False
        if self.lu is None:
            self.lu = spl.splu(self.jac(u)); self.nfact += 1; refac += 1; fresh = True
        while rn > tol and it < maxit:
            du = self.lu.solve(r); it += 1; lam = 1.0
            for _ in range(25):                                                             # backtracking
                un = u + lam * du; rn_new = float(np.linalg.norm(rhs - self.N(un))) / bn
                if np.isfinite(rn_new) and rn_new < rn: break
                lam *= 0.5
            if not (np.isfinite(rn_new) and rn_new < rn):
                if fresh: break                                                             # no descent even with a fresh Jacobian
                self.lu = spl.splu(self.jac(u)); self.nfact += 1; refac += 1; fresh = True; continue
            u = un; r = rhs - self.N(u); fresh = False
            if rn_new > 0.3 * rn and rn_new > tol:
                self.lu = spl.splu(self.jac(u)); self.nfact += 1; refac += 1; fresh = True
            rn = rn_new
        return u, dict(it=it, res=rn, refac=refac, ok=bool(rn <= tol))


def static_solve(ops, nl, sigma_b, f_in, tol=1e-10, maxit=60):
    """nonlinear static state: S(u) = LI(u) - N(u) = sigma_b + inner_source(f_in). Newton with exact Jacobian.
    Returns phi1, kq*dq_static (cells, incl. the face-0 core term), core flux dF_r0 per theta, info."""
    rhs = np.asarray(sigma_b, float).ravel() + ops.inner_source(f_in); bn = float(np.linalg.norm(rhs))
    u = ops.poisson(rhs)                                                                     # Newtonian start
    hist = []
    for it in range(maxit):
        r = rhs - (ops.LI @ u - nl.N(u)); rn = float(np.linalg.norm(r)) / bn; hist.append(rn)
        if rn <= tol: break
        Jm = (ops.LI - nl.jac(u)).tocsc(); du = spl.splu(Jm).solve(r)
        lam = 1.0                                                                            # damped Newton
        for _ in range(30):
            un = u + lam * du; rn2 = float(np.linalg.norm(rhs - (ops.LI @ un - nl.N(un)))) / bn
            if rn2 < rn or lam < 1e-3: break
            lam *= 0.5
        u = un
    # core phantom flux at face 0 (XF2 D1): the first cell's charge is set equal to the second cell's (the unresolved core
    # takes the rest of the Gauss flux). Any choice keeps the static state an exact fixed point of the force kernel
    # (chi = phi_b + Phi_q holds for every dF0), and the charge inside r_in is then the Gauss flux of dF through face 0.
    Nin = nl.N(u).reshape(ops.NR, ops.NT)
    kdq = Nin.copy(); kdq[0] = Nin[1]
    dF0 = (Nin[0] - kdq[0]) * ops.vol[0] / ops.AR[0]
    kdq = kdq.ravel()
    return u, kdq, dF0, dict(newton_it=len(hist), res=hist[-1], hist=hist[:8])


def q_enclosed(ops, kdq, core_flux0, radii):
    """kq * charge inside each radius in radii (code units; 2 pi included): core (2 pi sum dF_r0 AR0) + cells, cumulative over
    shells, linear in ln r between radial faces. kdq per cell (kq dq), core_flux0 per theta at face 0."""
    shell = 2 * np.pi * (np.asarray(kdq).reshape(ops.NR, ops.NT) * ops.vol).sum(1)
    core = 2 * np.pi * float(np.sum(np.asarray(core_flux0) * ops.AR[0]))
    cum = core + np.concatenate([[0.0], np.cumsum(shell)])                                    # at the radial faces re
    lr = np.log(ops.re)
    return np.interp(np.log(np.asarray(radii, float)), lr, cum)


def _disc_cells(re, te, Rd, z0, nsub_r, nsub_t):
    c = 1.0 / (2 * Rd ** 2 * z0)                                                             # integral over all space = 2 pi
    def dens(r, t):
        R = r * np.sin(t); z = r * np.cos(t); return c * np.exp(-R / Rd) / np.cosh(np.clip(z / z0, -300, 300)) ** 2
    lre = np.log(re); dth = te[1] - te[0]; sig = np.zeros((len(re) - 1, len(te) - 1))
    ur = (np.arange(nsub_r) + 0.5) / nsub_r; ut = (np.arange(nsub_t) + 0.5) / nsub_t
    for a in ur:
        r = np.exp(lre[:-1] + a * (lre[1:] - lre[:-1])); wr = r ** 3 * (lre[1:] - lre[:-1]) / nsub_r
        for b in ut:
            t = te[:-1] + b * dth; wt = np.sin(t) * dth / nsub_t
            sig += dens(r[:, None], t[None, :]) * wr[:, None] * wt[None, :]
    vol = ((re[1:] ** 3 - re[:-1] ** 3) / 3)[:, None] * (np.cos(te[:-1]) - np.cos(te[1:]))[None, :]
    return sig / vol, dens


def disc_source(ops, Rd, z0, nsub_r=4, nsub_t=8, point=False, kin=80):
    """sigma_b per cell (code units; total 2 pi = 4 pi G M_b/(R_A w^2)) for rho proportional to exp(-R/Rd) sech^2(z/z0),
    by sub-sampling each cell. The face-0 flux f_in(theta) is the disc's own Newtonian radial field at r_in, from one
    Poisson solve on the grid extended kin cells inward (XF2 D1: a uniform f_in seeded spurious charge in the first cells).
    point=True: all mass in the core (uniform flux)."""
    if point:
        return np.zeros(ops.n), np.full(ops.NT, 2 * np.pi / (4 * np.pi * ops.re[0] ** 2)), dict(frac_in_domain=0.0, frac_core=1.0)
    sig, dens = _disc_cells(ops.re, ops.te, Rd, z0, nsub_r, nsub_t)
    dln = math.log(ops.re[1] / ops.re[0]); re_x = ops.re[0] * np.exp(dln * np.arange(-kin, ops.NR + 1))
    ox = Ops(re_x, ops.te); sx, _ = _disc_cells(re_x, ops.te, Rd, z0, nsub_r, nsub_t)
    rr = np.linspace(0, re_x[0], 100)[1:] - re_x[0] / 200; tt = (np.arange(200) + 0.5) * np.pi / 200
    m_in_x = 2 * np.pi * np.sum(dens(rr[:, None], tt[None, :]) * rr[:, None] ** 2 * np.sin(tt)[None, :]) * (re_x[0] / 99) * (np.pi / 200)
    phx = ox.poisson(sx.ravel() + ox.inner_source(m_in_x / (4 * np.pi * re_x[0] ** 2)))
    f_in = (ox.GrR @ phx).reshape(ox.NR + 1, ox.NT)[kin].copy()                              # radial gradient at r_in per theta
    m_dom = 2 * np.pi * np.sum(sig * ops.vol)
    m_core = 2 * np.pi * float(np.sum(f_in * ops.AR[0]))
    return sig.ravel(), f_in, dict(frac_in_domain=m_dom / (2 * np.pi), frac_core=m_core / (2 * np.pi), f_in_min=float(f_in.min()), f_in_max=float(f_in.max()))
