#!/usr/bin/env python3
"""MBF7 core: COPIED from ../MBF5_hosted_numerics/mbf5_core.py (MBF5's solver, itself copied from MBF3; never edited
there) and EXTENDED to 3-D for a hosted body on a circular orbit (FROZEN_CRITERIA_CIRCULAR_ADDENDUM.md C2).

Frame: co-rotating with the orbit, origin at the body's centre; x from the host to the body, z along Omega, y the
direction of motion. Grid: spherical (r, theta, varphi), log-spaced in r, POLAR AXIS ALONG x (the push), varphi about
x measured from +y towards +z, nphi cells, periodic. With nphi = 1 (Delta varphi = 2 pi) every volume, face and
stencil reduces to MBF5's axisymmetric (r, theta) problem.

Equations (V3_FULL_PICTURE lines 47, 53-56), scaled units G = M = a0 = 1:
    hold     div[c(|grad Xi|) grad Xi] - muK^2 Xi = 4 pi G (rho_tau - rho_unif),   c = 1 - mu = 1/(1 + |grad Xi|/a0)
    Poisson  lap phi = 4 pi G (rho_b + rho_tau - rho_unif)
    AQUAL    div[mu grad psi] + muK^2 psi = 4 pi G rho_b       (line 47, the static held state; Xi = phi = psi)
    charge   d_t rho + div(rho v) = 0,   Dv/Dt = grad(Xi - phi) + P + C + K
with the host's uniform field g_ext along -x through the outer Dirichlet value g_ext x on both Xi and phi
(Xi_host - phi_host = const, X-D5 / T3: the host's pull on the charge cancels), and the switches
    P   push               g_ext x-hat (analytic, exact uniform force)
    C   centrifugal grad.  Omega^2 (x - (x.z) z)
    K   Coriolis           -2 Omega z x v   (applied as an exact rotation of v by -2 Omega dt about z)
    T   host field gradient: NOT carried (uniform host field over the box).
Velocities are carried in cylindrical components about the polar axis (v_x, v_varpi, v_varphi); the basis-rotation
(curvature) terms v_varphi^2/varpi and -v_varpi v_varphi/varpi are applied as an exact rotation of (v_varpi, v_varphi)
by the angle v_varphi dt / varpi. Across the polar axis the ghost cell is the one at varphi + pi (with the sign flips of
the varpi and varphi basis vectors); for nphi = 1 this is MBF5's axis mirror.
MUTATE (env MBF7_MUTATE): "1" drops the +grad Xi force on the charge (MBF5's mutation 1).
"""
import math
import os

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

G = 1.0                                         # scaled units: G = M = a0 = 1
FOURPIG = 4.0 * math.pi * G
A0S = 1.0
MUTATE_MODE = os.environ.get("MBF7_MUTATE", "0")
MUTATE = MUTATE_MODE != "0"
STATS = dict(lu=0, chord=0, gmres=0, gmres_it=0, newton=0)


def law_g(gN, a0):
    """simple-mu law S: g^2/(a0+g) = gN."""
    return 0.5 * (gN + np.sqrt(gN * gN + 4.0 * gN * a0))


class Grid:
    def __init__(self, r_in, r_out, dlnr, ntheta, nphi=1):
        if nphi != 1 and (nphi % 2 or nphi < 4):
            raise ValueError("nphi must be 1 or an even number >= 4")
        self.nr = int(math.ceil(math.log(r_out / r_in) / dlnr))
        self.dlnr, self.r_in, self.r_out = dlnr, r_in, r_out
        self.nt = ntheta
        self.nph = nphi
        self.rf = r_in * np.exp(np.arange(self.nr + 1) * math.log(r_out / r_in) / self.nr)
        self.rc = np.sqrt(self.rf[:-1] * self.rf[1:])
        self.tf = np.linspace(0.0, math.pi, ntheta + 1)
        self.tc = 0.5 * (self.tf[:-1] + self.tf[1:])
        self.dth = math.pi / ntheta
        self.dph = 2 * math.pi / nphi
        self.pc = (np.arange(nphi) + 0.5) * self.dph
        rf, tf = self.rf, self.tf
        dcos = np.cos(tf[:-1]) - np.cos(tf[1:])
        one = np.ones((1, 1, nphi))
        self.V = (self.dph / 3) * (rf[1:] ** 3 - rf[:-1] ** 3)[:, None, None] * dcos[None, :, None] * one
        self.Ar = self.dph * (rf ** 2)[:, None, None] * dcos[None, :, None] * one                   # (nr+1, nt, np)
        self.At = 0.5 * self.dph * (rf[1:] ** 2 - rf[:-1] ** 2)[:, None, None] * np.sin(tf)[None, :, None] * one
        self.At[:, 0] = 0.0
        self.At[:, -1] = 0.0
        # varphi faces (between cell k and k+1, periodic): the meridional half-plane piece
        self.Ap = (0.5 * (rf[1:] ** 2 - rf[:-1] ** 2)[:, None, None] * self.dth * np.ones((1, ntheta, nphi))
                   if nphi > 1 else None)
        self.dr_int = np.diff(self.rc)
        self.dr_out = rf[-1] - self.rc[-1]
        self.st1 = np.sin(self.tc)[None, :, None]
        self.ct1 = np.cos(self.tc)[None, :, None]
        self.sp1 = np.sin(self.pc)[None, None, :]
        self.cp1 = np.cos(self.pc)[None, None, :]
        r3 = self.rc[:, None, None]
        self.X = r3 * self.ct1 * one                      # Cartesian position of the cell centres (x, y, z)
        self.W = r3 * self.st1 * one                      # varpi (distance from the polar axis)
        self.Y = self.W * self.cp1
        self.Zc = self.W * self.sp1
        self.ct = self.ct1 * np.ones((1, 1, nphi))
        self.st = self.st1 * np.ones((1, 1, nphi))
        self.cp = self.cp1 * np.ones((1, ntheta, 1))
        self.sp = self.sp1 * np.ones((1, ntheta, 1))
        n = self.nr * self.nt * nphi
        self.n = n
        idx = np.arange(n).reshape(self.nr, self.nt, nphi)
        self.idx = idx
        self.kopp = (np.arange(nphi) + nphi // 2) % nphi if nphi > 1 else np.zeros(1, dtype=int)
        self.rp_a = idx[:-1].ravel()
        self.rp_b = idx[1:].ravel()
        self.tp_a = idx[:, :-1].ravel()
        self.tp_b = idx[:, 1:].ravel()
        if nphi > 1:
            self.pp_a = idx.ravel()
            self.pp_b = np.roll(idx, -1, axis=2).ravel()
        self.Tr = self.Ar[1:-1] / self.dr_int[:, None, None]                                  # (nr-1, nt, np)
        self.Tt = self.At[:, 1:-1] / (self.rc[:, None, None] * self.dth)                      # (nr, nt-1, np)
        self.hp = r3 * self.st1 * self.dph * one                                               # varphi spacing
        self.Tp = self.Ap / self.hp if nphi > 1 else None
        self.Tout = self.Ar[-1] / self.dr_out                                                  # (nt, np)
        self.hmin_r = (self.rf[1:] - self.rf[:-1])[:, None, None] * np.ones((1, ntheta, nphi))
        self.hmin_t = r3 * self.dth * np.ones((1, ntheta, nphi))
        # area weights for the direction average at fixed r
        self.wdir = ((dcos / 2.0)[:, None] * np.ones((1, nphi)) / nphi)

    # ---------------------------------------------------------------- gradients
    def cell_grad(self, u, u_out=None):
        """central differences (d_r u, (1/r) d_theta u, (1/(r sin)) d_varphi u) at cell centres; across the axis the
        ghost is the cell at varphi + pi (MBF5's mirror for nphi = 1); outer uses u_out."""
        rc = self.rc
        gr = np.empty_like(u)
        gr[1:-1] = (u[2:] - u[:-2]) / (rc[2:] - rc[:-2])[:, None, None]
        gr[0] = (u[1] - u[0]) / (rc[1] - rc[0])
        if u_out is None:
            gr[-1] = (u[-1] - u[-2]) / (rc[-1] - rc[-2])
        else:
            gr[-1] = (u_out - u[-2]) / (self.rf[-1] - rc[-2])
        gt = np.empty_like(u)
        gt[:, 1:-1] = (u[:, 2:] - u[:, :-2]) / (2 * self.dth)
        gt[:, 0] = (u[:, 1] - u[:, 0][:, self.kopp]) / (2 * self.dth)
        gt[:, -1] = (u[:, -1][:, self.kopp] - u[:, -2]) / (2 * self.dth)
        gt /= rc[:, None, None]
        if self.nph > 1:
            gp = (np.roll(u, -1, axis=2) - np.roll(u, 1, axis=2)) / (2 * self.hp)
        else:
            gp = np.zeros_like(u)
        return gr, gt, gp

    def face_grads(self, u, u_out):
        """normal gradient and squared tangential gradient on interior radial, theta, varphi faces and the outer
        face."""
        gr_c, gt_c, gp_c = self.cell_grad(u, u_out)
        gn_r = (u[1:] - u[:-1]) / self.dr_int[:, None, None]
        tr2 = (0.5 * (gt_c[1:] + gt_c[:-1])) ** 2 + (0.5 * (gp_c[1:] + gp_c[:-1])) ** 2
        gn_t = (u[:, 1:] - u[:, :-1]) / (self.rc[:, None, None] * self.dth)
        tt2 = (0.5 * (gr_c[:, 1:] + gr_c[:, :-1])) ** 2 + (0.5 * (gp_c[:, 1:] + gp_c[:, :-1])) ** 2
        if self.nph > 1:
            gn_p = (np.roll(u, -1, axis=2) - u) / self.hp
            tp2 = ((0.5 * (gr_c + np.roll(gr_c, -1, axis=2))) ** 2
                   + (0.5 * (gt_c + np.roll(gt_c, -1, axis=2))) ** 2)
        else:
            gn_p = tp2 = None
        gn_o = (u_out - u[-1]) / self.dr_out
        to2 = gt_c[-1] ** 2 + gp_c[-1] ** 2
        return (gn_r, tr2), (gn_t, tt2), (gn_p, tp2), (gn_o, to2)

    def dir_avg(self, q):
        """area-weighted average over directions at each radius: q (nr, nt, np) -> (nr,)"""
        return (q * self.wdir[None]).sum(axis=(1, 2))


def _coef(kind, gn, gt2, a0):
    """face coefficient c(|g|) and d(c g_n)/d g_n."""
    if kind == "lin":
        one = np.ones_like(gn)
        return one, one
    g = np.sqrt(gn * gn + gt2) + 1e-30
    if kind == "hold":
        c = 1.0 / (1.0 + g / a0)
        dc = -1.0 / (a0 * (1.0 + g / a0) ** 2)
    elif kind == "aqual":
        g = np.maximum(g, 1e-9 * a0)
        c = g / (a0 + g)
        dc = a0 / (a0 + g) ** 2
    else:
        raise ValueError(kind)
    return c, c + dc * gn * gn / g


class Elliptic:
    """sum_faces A c(|g|) g_n + sgn * muK^2 V u = rhs_vol (rhs_vol = 4 pi G x mass in the cell), inner face flux
    prescribed (outward from the cell = -F_in[j, k]), outer Dirichlet u_out[j, k]."""

    def __init__(self, grid, kind, a0=None, muK=0.0, sgn=-1.0):
        self.g, self.kind, self.a0, self.muK, self.sgn = grid, kind, a0, muK, sgn
        self._lu = None

    def residual(self, u, rhs, F_in, u_out, want_jac=False):
        gd = self.g
        (gnr, tr2), (gnt, tt2), (gnp, tp2), (gno, to2) = gd.face_grads(u, u_out)
        cr, dr = _coef(self.kind, gnr, tr2, self.a0)
        ct_, dt_ = _coef(self.kind, gnt, tt2, self.a0)
        co, do = _coef(self.kind, gno, to2, self.a0)
        fr = gd.Ar[1:-1] * cr * gnr
        ft = gd.At[:, 1:-1] * ct_ * gnt
        fo = gd.Ar[-1] * co * gno
        div = np.zeros_like(u)
        div[:-1] += fr
        div[1:] -= fr
        div[:, :-1] += ft
        div[:, 1:] -= ft
        if gd.nph > 1:
            cp_, dp_ = _coef(self.kind, gnp, tp2, self.a0)
            fp = gd.Ap * cp_ * gnp
            div += fp
            div -= np.roll(fp, 1, axis=2)
        div[-1] += fo
        div[0] -= F_in
        res = div + self.sgn * self.muK ** 2 * gd.V * u - rhs
        if not want_jac:
            return res
        wr = (gd.Tr * dr).ravel()
        wt = (gd.Tt * dt_).ravel()
        wo = gd.Tout * do
        n = gd.n
        ra, rb, ta, tb = gd.rp_a, gd.rp_b, gd.tp_a, gd.tp_b
        rows = [ra, rb, ta, tb, ra, rb, ta, tb]
        cols = [rb, ra, tb, ta, ra, rb, ta, tb]
        vals = [wr, wr, wt, wt, -wr, -wr, -wt, -wt]
        if gd.nph > 1:
            wp = (gd.Tp * dp_).ravel()
            pa, pb = gd.pp_a, gd.pp_b
            rows += [pa, pb, pa, pb]
            cols += [pb, pa, pa, pb]
            vals += [wp, wp, -wp, -wp]
        diag = np.zeros(u.shape)
        diag[-1] -= wo
        diag += self.sgn * self.muK ** 2 * gd.V
        rows.append(np.arange(n))
        cols.append(np.arange(n))
        vals.append(diag.ravel())
        J = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
        return res, J

    def _factor(self, J):
        STATS["lu"] += 1
        self._lu = spla.splu(J)

    def solve(self, u0, rhs, F_in, u_out, tol=1e-10, maxit=25):
        u = u0.copy()
        scale = np.abs(rhs).sum() + np.abs(F_in).sum() + 1e-30
        shp = u.shape
        if self.kind == "lin":
            if self._lu is None:
                _, J = self.residual(u, rhs, F_in, u_out, want_jac=True)
                self._factor(J)
            res = self.residual(u, rhs, F_in, u_out)
            u = u - self._lu.solve(res.ravel()).reshape(shp)
            res = self.residual(u, rhs, F_in, u_out)
            return u, float(np.abs(res).sum() / scale), 1
        if self._lu is not None:
            # (1) chord iterations with the last factorisation (MBF5)
            res = self.residual(u, rhs, F_in, u_out)
            rn = np.abs(res).sum() / scale
            for it in range(6):
                if rn < tol:
                    STATS["chord"] += 1
                    return u, float(rn), it
                un = u - self._lu.solve(res.ravel()).reshape(shp)
                res_n = self.residual(un, rhs, F_in, u_out)
                rn_n = np.abs(res_n).sum() / scale
                if not rn_n < 0.5 * rn:
                    break
                u, res, rn = un, res_n, rn_n
            # (2) Newton steps on MBF5's approximate Jacobian, solved by GMRES preconditioned by the last factorisation
            M = spla.LinearOperator((self.g.n, self.g.n), matvec=lambda v: self._lu.solve(v))
            for it in range(maxit):
                res, J = self.residual(u, rhs, F_in, u_out, want_jac=True)
                rn = np.abs(res).sum() / scale
                if rn < tol:
                    STATS["gmres"] += 1
                    return u, float(rn), it
                cnt = [0]

                def cb(_x):
                    cnt[0] += 1
                with np.errstate(all="ignore"):     # macOS Accelerate matmul raises spurious FP flags in gmres
                    du, info = spla.gmres(J, res.ravel(), M=M, rtol=1e-7, restart=40, maxiter=2, callback=cb,
                                          callback_type="pr_norm")
                STATS["gmres_it"] += cnt[0]
                if info != 0 or not np.isfinite(du).all():
                    break
                if cnt[0] > 12:
                    # the preconditioner has gone stale: refactor at the current Jacobian (used from the next step)
                    self._factor(J)
                    M = spla.LinearOperator((self.g.n, self.g.n), matvec=lambda v: self._lu.solve(v))
                du = du.reshape(shp)
                lam, ok = 1.0, False
                for _ in range(20):
                    un = u - lam * du
                    rn_new = np.abs(self.residual(un, rhs, F_in, u_out)).sum() / scale
                    if rn_new < rn:
                        ok = True
                        break
                    lam *= 0.5
                if not ok:
                    break
                u = un
        # (3) MBF5's Newton with a fresh factorisation each iteration
        res, J = self.residual(u, rhs, F_in, u_out, want_jac=True)
        rn = np.abs(res).sum() / scale
        for it in range(maxit):
            if rn < tol:
                STATS["newton"] += 1
                return u, float(rn), it
            self._factor(J)
            du = self._lu.solve(res.ravel()).reshape(shp)
            lam = 1.0
            for _ in range(30):
                un = u - lam * du
                rn_new = np.abs(self.residual(un, rhs, F_in, u_out)).sum() / scale
                if rn_new < rn or lam < 1e-6:
                    break
                lam *= 0.5
            u = un
            res, J = self.residual(u, rhs, F_in, u_out, want_jac=True)
            rn = np.abs(res).sum() / scale
        if rn > 1e-6 and getattr(self, "retry", False):
            # (4) solver check only (--retry): MBF5's plain Newton from the previous step's solution u0, fresh
            # factorisation each iteration, 50 iterations; reached only where stages (1)-(3) failed
            STATS["retry"] = STATS.get("retry", 0) + 1
            u = u0.copy()
            res, J = self.residual(u, rhs, F_in, u_out, want_jac=True)
            rn = np.abs(res).sum() / scale
            for it in range(max(maxit, 50)):
                if rn < tol:
                    STATS["retry_ok"] = STATS.get("retry_ok", 0) + 1
                    return u, float(rn), it
                self._factor(J)
                du = self._lu.solve(res.ravel()).reshape(shp)
                lam = 1.0
                for _ in range(30):
                    un = u - lam * du
                    rn_new = np.abs(self.residual(un, rhs, F_in, u_out)).sum() / scale
                    if rn_new < rn or lam < 1e-6:
                        break
                    lam *= 0.5
                u = un
                res, J = self.residual(u, rhs, F_in, u_out, want_jac=True)
                rn = np.abs(res).sum() / scale
            if rn <= 1e-6:
                STATS["retry_ok"] = STATS.get("retry_ok", 0) + 1
        if rn > 1e-6:
            raise RuntimeError(f"hold/AQUAL Newton did not converge (relative residual {rn:.2e})")
        return u, float(rn), maxit


# ==================================================================== bodies
class PointBody:
    def __init__(self, M):
        self.M = M

    def m_in(self, r_in):
        return self.M

    def rho(self, grid):
        return np.zeros((grid.nr, grid.nt, grid.nph))

    def gN(self, r):
        return G * self.M / np.asarray(r) ** 2


class PlummerBody:
    def __init__(self, M, a):
        self.M, self.a = M, a

    def menc(self, r):
        r = np.asarray(r, dtype=float)
        return self.M * r ** 3 / (r * r + self.a * self.a) ** 1.5

    def m_in(self, r_in):
        return float(self.menc(r_in))

    def rho(self, grid):
        mshell = np.diff(self.menc(grid.rf))
        frac = (np.cos(grid.tf[:-1]) - np.cos(grid.tf[1:])) / 2.0 / grid.nph
        return (mshell[:, None, None] * frac[None, :, None] * np.ones((1, 1, grid.nph))) / grid.V

    def gN(self, r):
        return G * self.menc(r) / np.asarray(r) ** 2


# ==================================================================== the model
class Model:
    def __init__(self, grid, body, muK=0.0, g_ext=0.0):
        self.g = grid
        self.body = body
        self.a0 = A0S
        self.muK = muK
        self.g_ext = g_ext                      # host field: grad psi -> g_ext x-hat far away (host at -x)
        self.aq = Elliptic(grid, "aqual", self.a0, self.muK, sgn=+1.0)
        self.hold = Elliptic(grid, "hold", self.a0, self.muK, sgn=-1.0)
        self.pois = Elliptic(grid, "lin", None, 0.0, sgn=-1.0)
        self.hold_tol = 1e-10
        self.rho_b = body.rho(grid)
        self.Mb_in = body.m_in(grid.rf[0])

    def outer_value(self):
        gd = self.g
        return self.g_ext * gd.rf[-1] * gd.ct[0]           # (nt, np): the host's linear potential on the outer sphere

    def static_held(self):
        """line 47 on the grid; the held charge density (minus the ambient) and M_in0. The S-EFE state is axisymmetric
        about x, so the AQUAL solve is done on the nphi = 1 grid (MBF5's problem) and broadcast; the held charge is then
        re-evaluated with the 3-D hold operator (so the discrete held state is exact on the 3-D stencil) and the 3-D
        AQUAL residual of the broadcast solution is returned as a check."""
        gd, a0 = self.g, self.a0
        if gd.nph > 1:
            g2 = Grid(gd.r_in, gd.r_out, gd.dlnr, gd.nt, 1)
            m2 = Model(g2, self.body, self.muK, self.g_ext)
            s2 = m2.static_held()
            psi = s2["psi"] * np.ones((1, 1, gd.nph))
            r_in = gd.rf[0]
            gN_in = G * self.Mb_in / r_in ** 2
            g_in = float(law_g(gN_in, a0))
            u_out = self.outer_value()
            res3 = self.aq.residual(psi, FOURPIG * self.rho_b * gd.V, gd.Ar[0] * gN_in, u_out)
            aq3 = float(np.abs(res3).sum() / (np.abs(FOURPIG * self.rho_b * gd.V).sum() + np.abs(gd.Ar[0] * gN_in).sum()))
            F_in_h = gd.Ar[0] * (g_in - gN_in)
            resid0 = self.hold.residual(psi, np.zeros_like(psi), F_in_h, u_out)
            m_held = resid0 / FOURPIG / gd.V
            gr, gt, gp = gd.cell_grad(psi, u_out)
            x = np.sqrt(gr ** 2 + gt ** 2 + gp ** 2) / a0
            om2 = FOURPIG * np.abs(m_held) * x * (x + 2.0)
            return dict(psi=psi, m_held=m_held, M_in0=s2["M_in0"], aq_res=s2["aq_res"], aq_it=s2["aq_it"],
                        aq_res3d=aq3, g_in=g_in, omega_max=float(np.sqrt(om2.max())))
        r_in = gd.rf[0]
        gN_in = G * self.Mb_in / r_in ** 2
        g_in = float(law_g(gN_in, a0))
        M_in0 = (g_in - gN_in) * r_in ** 2 / G
        F_in_aq = gd.Ar[0] * gN_in
        rhs = FOURPIG * self.rho_b * gd.V
        u_out = self.outer_value()
        rr = gd.rc
        gl = law_g(self.body.gN(rr), a0)
        psi0 = -np.cumsum((gl * np.gradient(rr))[::-1])[::-1][:, None, None] * np.ones((1, gd.nt, 1)) + u_out[None]
        psi0 = psi0 + self.g_ext * gd.X
        psi, rn, it = self.aq.solve(psi0, rhs, F_in_aq, u_out, tol=1e-11, maxit=200)
        F_in_h = gd.Ar[0] * (g_in - gN_in)
        resid0 = self.hold.residual(psi, np.zeros_like(psi), F_in_h, u_out)
        m_held = resid0 / FOURPIG / gd.V
        gr, gt, gp = gd.cell_grad(psi, u_out)
        x = np.sqrt(gr ** 2 + gt ** 2 + gp ** 2) / a0
        om2 = FOURPIG * np.abs(m_held) * x * (x + 2.0)
        self.aq._lu = None
        return dict(psi=psi, m_held=m_held, M_in0=M_in0, aq_res=rn, aq_it=it, aq_res3d=rn, g_in=g_in,
                    omega_max=float(np.sqrt(om2.max())))

    def fields(self, drho, M_in, Xi0, phi0):
        gd = self.g
        r_in = gd.rf[0]
        u_out = self.outer_value()
        F_in_h = gd.Ar[0] * G * M_in / r_in ** 2
        Xi, rnx, itx = self.hold.solve(Xi0, FOURPIG * drho * gd.V, F_in_h, u_out, tol=self.hold_tol,
                                       maxit=getattr(self, "hold_maxit", 25))
        F_in_p = gd.Ar[0] * G * (self.Mb_in + M_in) / r_in ** 2
        phi, rnp, _ = self.pois.solve(phi0, FOURPIG * (self.rho_b + drho) * gd.V, F_in_p, u_out)
        return Xi, phi, rnx, itx

    def force(self, Xi, phi, push_pot=0.0):
        """body part of grad(Xi - phi) at cell centres, as (x, varpi, varphi) components. MUTATE 1: -grad phi
        (the +grad Xi force dropped; the host's pull then acts on the charge, MBF5's mutation 1). push_pot != 0 adds
        the push as MBF5 did, through the potential push_pot * x differenced on the grid (used only to show that
        nphi = 1 reproduces MBF5's stored runs to round-off; the graded runs apply the push analytically)."""
        gd = self.g
        u_out = self.outer_value()
        if MUTATE_MODE == "1":
            d, d_out = -phi, -u_out
        else:
            d, d_out = Xi - phi, 0.0 * u_out
        if push_pot:
            d = d + push_pot * gd.X
            d_out = d_out + push_pot * gd.rf[-1] * gd.ct[0]
        fr, ft, fp = gd.cell_grad(d, d_out)
        Fx = fr * gd.ct - ft * gd.st
        Fw = fr * gd.st + ft * gd.ct
        return Fx, Fw, fp


# ==================================================================== frame and stream
class Frame:
    """the rotating frame's switches and the host stream v_s(x, t) = U0 + A t - Omega z x x (Cartesian x, y, z)."""

    def __init__(self, grid, push=0.0, Omega=0.0, C=False, K=False, U0=(0.0, 0.0, 0.0), A=(0.0, 0.0, 0.0),
                 stream_rot=True):
        self.g = grid
        self.push, self.Omega, self.C, self.K = push, Omega, C, K
        self.U0, self.A = np.array(U0, float), np.array(A, float)
        self.stream_rot = stream_rot
        if grid.nph == 1 and (Omega != 0.0 or abs(self.U0[1]) + abs(self.U0[2]) + abs(self.A[1]) + abs(self.A[2]) > 0):
            raise ValueError("nphi = 1 carries only the axisymmetric (rotation-off, axial) problem")
        gd = grid
        if C and Omega != 0.0:
            O2 = Omega * Omega
            self.Cx = O2 * gd.X
            self.Cw = O2 * gd.W * gd.cp * gd.cp
            self.Cp = -O2 * gd.W * gd.cp * gd.sp
        else:
            self.Cx = self.Cw = self.Cp = None
        # outer boundary points (r_out, theta_c, varphi_c)
        rb = gd.rf[-1]
        self.Xb = rb * gd.ct[0]
        self.Wb = rb * gd.st[0]
        self.Yb = self.Wb * gd.cp[0]
        self.Zb = self.Wb * gd.sp[0]

    def body_forces(self, Fx, Fw, Fp):
        if self.push:
            Fx = Fx + self.push
        if self.Cx is not None and getattr(self, "carrier", "cyl") != "cart":
            Fx = Fx + self.Cx
            Fw = Fw + self.Cw
            Fp = Fp + self.Cp
        return Fx, Fw, Fp

    def stream_cart(self, X, Y, Z, t):
        vx = self.U0[0] + self.A[0] * t + 0.0 * X
        vy = self.U0[1] + self.A[1] * t + 0.0 * X
        vz = self.U0[2] + self.A[2] * t + 0.0 * X
        if self.stream_rot and self.Omega != 0.0:
            vx = vx + self.Omega * Y          # -Omega z x (x, y, z) = (Omega y, -Omega x, 0)
            vy = vy - self.Omega * X
        return vx, vy, vz

    def stream_boundary(self, t):
        """the stream at the outer face: radial component and (v_x, v_varpi, v_varphi) components, each (nt, np)."""
        gd = self.g
        vx, vy, vz = self.stream_cart(self.Xb, self.Yb, self.Zb, t)
        cp, sp_ = gd.cp[0], gd.sp[0]
        vw = vy * cp + vz * sp_
        vp = -vy * sp_ + vz * cp
        vr = vx * gd.ct[0] + vw * gd.st[0]
        return vr, vx, vw, vp


def cart_to_cyl(grid, vx, vy, vz):
    vw = vy * grid.cp + vz * grid.sp
    vp = -vy * grid.sp + vz * grid.cp
    return vx, vw, vp


# ==================================================================== pressureless clock fluid
class Fluid:
    """one pressureless clock stream: density (total, ambient included), velocity (v_x, v_varpi, v_varphi)."""

    def __init__(self, grid, frame, rho, vx, vw, vp, inflow_rho):
        self.g = grid
        self.fr = frame
        self.rho, self.vx, self.vw, self.vp = rho, vx, vw, vp
        self.in_rho = inflow_rho
        self.inner_reflect = False

    def vel_rtp(self, vx=None, vw=None):
        gd = self.g
        vx = self.vx if vx is None else vx
        vw = self.vw if vw is None else vw
        vr = vx * gd.ct + vw * gd.st
        vt = -vx * gd.st + vw * gd.ct
        return vr, vt

    def max_rate(self):
        gd = self.g
        vr, vt = self.vel_rtp()
        live = np.abs(self.rho) > 0
        rate = np.abs(vr) / gd.hmin_r + np.abs(vt) / gd.hmin_t
        if gd.nph > 1:
            rate = rate + np.abs(self.vp) / gd.hp
        return float(np.max(rate[live])) if live.any() else 0.0

    def _upwind_adv(self, q, vr, vt, vp, q_out, sgn_axis):
        """v.grad q with first-order upwind differences (q a velocity component)."""
        gd = self.g
        rc = gd.rc
        qm = np.empty_like(q)
        qm[1:] = q[:-1]
        qm[0] = q[0]
        qp = np.empty_like(q)
        qp[:-1] = q[1:]
        qp[-1] = q_out
        dm = np.empty(gd.nr)
        dm[1:] = np.diff(rc)
        dm[0] = rc[1] - rc[0]
        dp = np.empty(gd.nr)
        dp[:-1] = np.diff(rc)
        dp[-1] = gd.dr_out
        dqr = np.where(vr > 0, (q - qm) / dm[:, None, None], (qp - q) / dp[:, None, None])
        tm = np.empty_like(q)
        tm[:, 1:] = q[:, :-1]
        tm[:, 0] = sgn_axis * q[:, 0][:, gd.kopp]
        tp = np.empty_like(q)
        tp[:, :-1] = q[:, 1:]
        tp[:, -1] = sgn_axis * q[:, -1][:, gd.kopp]
        dqt = np.where(vt > 0, (q - tm), (tp - q)) / gd.hmin_t
        out = vr * dqr + vt * dqt
        if gd.nph > 1:
            dqp = np.where(vp > 0, q - np.roll(q, 1, axis=2), np.roll(q, -1, axis=2) - q) / gd.hp
            out += vp * dqp
        return out

    def step(self, dt, Fx, Fw, Fp, t):
        """returns the charge that crossed the inner sphere this step (absorbed)."""
        gd = self.g
        fr = self.fr
        vr_b, vx_b, vw_b, vp_b = fr.stream_boundary(t)
        # ---- velocity first (kick, then drift: MBF5's symplectic order)
        vr0, vt0 = self.vel_rtp()
        vp0 = self.vp
        inflow = vr0[-1] < 0
        ox = np.where(inflow, vx_b, self.vx[-1])
        ow = np.where(inflow, vw_b, self.vw[-1])
        op = np.where(inflow, vp_b, self.vp[-1])
        ax = self._upwind_adv(self.vx, vr0, vt0, vp0, ox, +1.0)
        aw = self._upwind_adv(self.vw, vr0, vt0, vp0, ow, -1.0)
        if gd.nph > 1:
            ap = self._upwind_adv(self.vp, vr0, vt0, vp0, op, -1.0)
        vx = self.vx + dt * (Fx - ax)
        vw = self.vw + dt * (Fw - aw)
        vp = self.vp + dt * (Fp - ap) if gd.nph > 1 else self.vp
        if gd.nph > 1:
            # basis rotation (curvature terms) as an exact rotation by beta = v_varphi dt / varpi
            beta = vp0 * dt / gd.W
            cb, sb = np.cos(beta), np.sin(beta)
            vw, vp = vw * cb + vp * sb, -vw * sb + vp * cb
            if fr.K and fr.Omega != 0.0:
                # Coriolis -2 Omega z x v: exact rotation of (v_x, v_y) by -2 Omega dt about z
                al = 2.0 * fr.Omega * dt
                ca, sa = math.cos(al), math.sin(al)
                vy = vw * gd.cp - vp * gd.sp
                vz = vw * gd.sp + vp * gd.cp
                vx, vy = vx * ca + vy * sa, -vx * sa + vy * ca
                vw = vy * gd.cp + vz * gd.sp
                vp = -vy * gd.sp + vz * gd.cp
        self.vx, self.vw, self.vp = vx, vw, vp
        vr, vt = self.vel_rtp()
        return self._continuity(vr, vt, self.vp, vr_b, dt)

    def _continuity(self, vr, vt, vp, vr_b, dt):
        """donor-cell continuity with the new velocity; returns the charge absorbed at the inner sphere."""
        gd = self.g
        rho = self.rho
        vrf = 0.5 * (vr[1:] + vr[:-1])
        fr_ = gd.Ar[1:-1] * vrf * np.where(vrf > 0, rho[:-1], rho[1:])
        vtf = 0.5 * (vt[:, 1:] + vt[:, :-1])
        ft = gd.At[:, 1:-1] * vtf * np.where(vtf > 0, rho[:, :-1], rho[:, 1:])
        vo = np.where(vr[-1] > 0, vr[-1], np.minimum(vr_b, 0.0))
        fo = gd.Ar[-1] * vo * np.where(vo > 0, rho[-1], self.in_rho)
        vi = np.minimum(vr[0], 0.0) * (0.0 if self.inner_reflect else 1.0)
        fi = gd.Ar[0] * vi * rho[0]
        dm = np.zeros_like(rho)
        dm[:-1] -= fr_
        dm[1:] += fr_
        dm[:, :-1] -= ft
        dm[:, 1:] += ft
        if gd.nph > 1:
            vpf = 0.5 * (vp + np.roll(vp, -1, axis=2))
            fp = gd.Ap * vpf * np.where(vpf > 0, rho, np.roll(rho, -1, axis=2))
            dm -= fp
            dm += np.roll(fp, 1, axis=2)
        dm[-1] -= fo
        dm[0] += fi
        absorbed = -float(fi.sum()) * dt
        self.rho = rho + dt * dm / gd.V
        return absorbed


class FluidCart(Fluid):
    """nphi > 1: the velocity is carried as u = v + Omega z x x, the velocity relative to the body centre in the
    non-rotating frame, in Cartesian components of the rotating basis. Then du/dt + (v . grad) u = F - Omega z x u with
    v = u - Omega z x x the velocity through the co-rotating grid: the centrifugal and Coriolis terms are carried exactly
    (C and K both on), a uniform stream is advected without error, and a charge at rest in the non-rotating frame
    (u = 0) stays at rest whatever the grid. The frame's C terms are therefore not added to the force
    (Frame.carrier = "cart")."""

    def __init__(self, grid, frame, rho, vx, vw, vp, inflow_rho):
        if grid.nph == 1:
            raise ValueError("the Cartesian carrier needs nphi > 1")
        if frame.Omega != 0.0 and not (frame.C and frame.K):
            raise ValueError("the Cartesian carrier holds the full rotating frame only (C and K both on)")
        self.g = grid
        self.fr = frame
        self.rho = rho
        self.in_rho = inflow_rho
        self.inner_reflect = False
        vy = vw * grid.cp - vp * grid.sp
        vz = vw * grid.sp + vp * grid.cp
        Om = frame.Omega
        self.ux = vx - Om * grid.Y
        self.uy = vy + Om * grid.X
        self.uz = vz.copy()
        self._vector_areas()

    def _vector_areas(self):
        """exact vector areas (integral of n dA) of every face: they close each cell exactly, so a uniform flow has
        zero discrete divergence (the scalar areas with centre normals do not, at 45 degrees in varphi)."""
        gd = self.g
        rf, tf = gd.rf, gd.tf
        pf = np.arange(gd.nph + 1) * gd.dph
        t1, t2 = tf[:-1], tf[1:]
        p1, p2 = pf[:-1], pf[1:]
        Ixt = 0.5 * (np.sin(t2) ** 2 - np.sin(t1) ** 2)
        Ist = 0.5 * (t2 - t1) - 0.25 * (np.sin(2 * t2) - np.sin(2 * t1))
        dsp = np.sin(p2) - np.sin(p1)
        dcp = np.cos(p1) - np.cos(p2)
        r2 = (rf ** 2)[:, None, None]
        one_p = np.ones((1, 1, gd.nph))
        self.Sr = np.stack([r2 * Ixt[None, :, None] * gd.dph * one_p,
                            r2 * Ist[None, :, None] * dsp[None, None, :],
                            r2 * Ist[None, :, None] * dcp[None, None, :]], axis=-1)          # (nr+1, nt, np, 3)
        h = 0.5 * (rf[1:] ** 2 - rf[:-1] ** 2)[:, None, None]
        stf, ctf = np.sin(tf)[None, :, None], np.cos(tf)[None, :, None]
        self.St = np.stack([h * stf * (-stf) * gd.dph * one_p,
                            h * stf * ctf * dsp[None, None, :],
                            h * stf * ctf * dcp[None, None, :]], axis=-1)                    # (nr, nt+1, np, 3)
        self.St[:, 0] = 0.0
        self.St[:, -1] = 0.0
        ph = p2[None, None, :]
        self.Sp = np.stack([0.0 * h * gd.dth * np.ones((1, gd.nt, gd.nph)),
                            -h * gd.dth * np.sin(ph) * np.ones((1, gd.nt, 1)),
                            h * gd.dth * np.cos(ph) * np.ones((1, gd.nt, 1))], axis=-1)        # (nr, nt, np, 3)

    def closure_error(self):
        """max over cells of |sum of outward vector areas| / (cell surface): zero to round-off."""
        net = (self.Sr[1:] - self.Sr[:-1]) + (self.St[:, 1:] - self.St[:, :-1]) + (self.Sp - np.roll(self.Sp, 1, axis=2))
        tot = (np.linalg.norm(self.Sr[1:], axis=-1) + np.linalg.norm(self.Sr[:-1], axis=-1)
               + np.linalg.norm(self.St[:, 1:], axis=-1) + np.linalg.norm(self.St[:, :-1], axis=-1)
               + 2 * np.linalg.norm(self.Sp, axis=-1))
        return float(np.max(np.linalg.norm(net, axis=-1) / tot))

    def _continuity_cart(self, dt, t):
        gd = self.g
        fr = self.fr
        rho = self.rho
        v = np.stack(self.v_cart(), axis=-1)                                                     # (nr, nt, np, 3)
        Fr = np.einsum("ijkc,ijkc->ijk", 0.5 * (v[:-1] + v[1:]), self.Sr[1:-1])
        fr_ = Fr * np.where(Fr > 0, rho[:-1], rho[1:])
        Ft = np.einsum("ijkc,ijkc->ijk", 0.5 * (v[:, :-1] + v[:, 1:]), self.St[:, 1:-1])
        ft = Ft * np.where(Ft > 0, rho[:, :-1], rho[:, 1:])
        Fp_ = np.einsum("ijkc,ijkc->ijk", 0.5 * (v + np.roll(v, -1, axis=2)), self.Sp)
        fp = Fp_ * np.where(Fp_ > 0, rho, np.roll(rho, -1, axis=2))
        Fo = np.einsum("jkc,jkc->jk", v[-1], self.Sr[-1])
        bx, by, bz = fr.stream_cart(fr.Xb, fr.Yb, fr.Zb, t)
        Fb = bx * self.Sr[-1][..., 0] + by * self.Sr[-1][..., 1] + bz * self.Sr[-1][..., 2]
        fo = np.where(Fo > 0, Fo * rho[-1], np.minimum(Fb, 0.0) * self.in_rho)
        Fi = np.einsum("jkc,jkc->jk", v[0], self.Sr[0])
        fi = np.minimum(Fi, 0.0) * rho[0] * (0.0 if self.inner_reflect else 1.0)
        dm = np.zeros_like(rho)
        dm[:-1] -= fr_
        dm[1:] += fr_
        dm[:, :-1] -= ft
        dm[:, 1:] += ft
        dm -= fp
        dm += np.roll(fp, 1, axis=2)
        dm[-1] -= fo
        dm[0] += fi
        absorbed = -float(fi.sum()) * dt
        self.rho = rho + dt * dm / gd.V
        return absorbed

    def v_cart(self):
        Om = self.fr.Omega
        return self.ux + Om * self.g.Y, self.uy - Om * self.g.X, self.uz

    @property
    def vx(self):
        return self.v_cart()[0]

    @property
    def vw(self):
        _, vy, vz = self.v_cart()
        return vy * self.g.cp + vz * self.g.sp

    @property
    def vp(self):
        _, vy, vz = self.v_cart()
        return -vy * self.g.sp + vz * self.g.cp

    def _vrtp(self):
        gd = self.g
        vx, vy, vz = self.v_cart()
        vw = vy * gd.cp + vz * gd.sp
        vp = -vy * gd.sp + vz * gd.cp
        return vx * gd.ct + vw * gd.st, -vx * gd.st + vw * gd.ct, vp

    def step(self, dt, Fx, Fw, Fp, t):
        gd = self.g
        fr = self.fr
        Om = fr.Omega
        Fy = Fw * gd.cp - Fp * gd.sp
        Fz = Fw * gd.sp + Fp * gd.cp
        vr_b = fr.stream_boundary(t)[0]
        bx, by, bz = fr.stream_cart(fr.Xb, fr.Yb, fr.Zb, t)
        bx, by = bx - Om * fr.Yb, by + Om * fr.Xb          # the stream's u at the outer face
        vr0, vt0, vp0 = self._vrtp()
        inflow = vr0[-1] < 0
        ox = np.where(inflow, bx, self.ux[-1])
        oy = np.where(inflow, by, self.uy[-1])
        oz = np.where(inflow, bz, self.uz[-1])
        ax = self._upwind_adv(self.ux, vr0, vt0, vp0, ox, +1.0)
        ay = self._upwind_adv(self.uy, vr0, vt0, vp0, oy, +1.0)
        az = self._upwind_adv(self.uz, vr0, vt0, vp0, oz, +1.0)
        ux = self.ux + dt * (Fx - ax)
        uy = self.uy + dt * (Fy - ay)
        uz = self.uz + dt * (Fz - az)
        if Om != 0.0:
            # du/dt = -Omega z x u: rotation of (u_x, u_y) by -Omega dt about z
            c, s_ = math.cos(Om * dt), math.sin(Om * dt)
            ux, uy = ux * c + uy * s_, -ux * s_ + uy * c
        self.ux, self.uy, self.uz = ux, uy, uz
        return self._continuity_cart(dt, t)


# ==================================================================== observables
def radial_g(grid, phi, u_out):
    gr, _, _ = grid.cell_grad(phi, u_out)
    return gr


class Sampler:
    """g at chosen radii (linear interpolation in ln r of every (theta, varphi) column), direction-averaged (area
    weights) and along +x (front, away from the host), -x (back), +y (side, direction of motion), -y, +z (pole)."""

    def __init__(self, grid, r_list):
        self.g = grid
        lr = np.log(grid.rc)
        self.r = list(r_list)
        x = np.log(np.asarray(r_list))
        i = np.clip(np.searchsorted(lr, x) - 1, 0, grid.nr - 2)
        self.i = i
        self.w = (x - lr[i]) / (lr[i + 1] - lr[i])
        nt, nph = grid.nt, grid.nph
        jt = nt // 2
        self.jeq = [jt - 1, jt] if nt % 2 == 0 else [jt]
        self.k = {}
        if nph > 1:
            pc = grid.pc
            for lab, ang in (("py", 0.0), ("my", math.pi), ("pz", math.pi / 2)):
                d = np.abs(np.angle(np.exp(1j * (pc - ang))))
                self.k[lab] = list(np.nonzero(d <= d.min() + 1e-9)[0])

    def __call__(self, gfield):
        gd = self.g
        rows = gfield[self.i] * (1 - self.w)[:, None, None] + gfield[self.i + 1] * self.w[:, None, None]
        out = {}
        for n, r in enumerate(self.r):
            row = rows[n]
            d = dict(avg=float((row * gd.wdir).sum()), front=float(row[0].mean()), back=float(row[-1].mean()))
            eq = row[self.jeq].mean(axis=0)
            if gd.nph > 1:
                for lab, ks in self.k.items():
                    d[lab] = float(eq[ks].mean())
            else:
                d["across"] = float(eq.mean())
            out[r] = d
        return out
