#!/usr/bin/env python3
"""MBF9 core: COPIED from ../MBF5_hosted_numerics/mbf5_core.py (MBF5's file is never edited), which MBF5 copied from
MBF3's solver. MBF9 changes (CANDIDATES section 1): the mutation switch is read from MBF9_MUTATE; the stiffness force
-gamma_L grad rho_+ is available as a separate per-step function (stiff_force); the body's baryons can be rescaled or
re-shaped in time (Model.set_baryons); a friction factor and a velocity constraint are available to the driver.
MBF5's header follows.

MBF5 core: COPIED from ../MBF3_nonlinear_time/mbf3_core.py (MBF3's solver, never edited there) and EXTENDED for a
hosted, accelerated body (FROZEN_CRITERIA_HOSTED_ADDENDUM.md H2):

  * scaled units G = M = a0 = 1 (length r_M = sqrt(GM/a0), speed v_M = (G M a0)^(1/4), time r_M/v_M);
  * the host's uniform field enters both the hold and the Poisson solve through the outer Dirichlet value g_ext z, so
    Xi_host - phi_host = const (X-D5 / T3);
  * the host's pull accelerates the body's baryons at a_body (along the axis); in the body frame every charge stream
    feels the pseudo-force -a_body in addition to grad(Xi - phi);
  * the inflow velocity of the host stream at the outer sphere is set by the driver each step (time-dependent).

Equations (V3_FULL_PICTURE lines 47, 53-56), body frame:
    hold     div[c(|grad Xi|) grad Xi] - muK^2 Xi = 4 pi G (rho_tau - rho_unif),   c = 1 - mu = 1/(1 + |grad Xi|/a0)
    Poisson  lap phi = 4 pi G (rho_b + rho_tau - rho_unif)
    AQUAL    div[mu grad psi] + muK^2 psi = 4 pi G rho_b       (line 47, the static held state; Xi = phi = psi)
    charge   d_t rho + div(rho v) = 0,   d_t v + v.grad v = grad(Xi - phi) - a_body
MUTATE (env MBF9_MUTATE in this copy): "1" drops the +grad Xi force on the charge (MBF3's mutation); "2" drops the pseudo-force
-a_body (the charge then falls with the body as if the host pulled it too).
"""
import math
import os

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

G = 1.0                                         # scaled units: G = M = a0 = 1
FOURPIG = 4.0 * math.pi * G
A0S = 1.0
MUTATE_MODE = os.environ.get("MBF9_MUTATE", "0")
MUTATE = MUTATE_MODE != "0"


def law_g(gN, a0):
    """simple-mu law S: g^2/(a0+g) = gN."""
    return 0.5 * (gN + np.sqrt(gN * gN + 4.0 * gN * a0))


class Grid:
    def __init__(self, r_in, r_out, dlnr, ntheta):
        self.nr = int(math.ceil(math.log(r_out / r_in) / dlnr))
        self.nt = ntheta
        self.rf = r_in * np.exp(np.arange(self.nr + 1) * math.log(r_out / r_in) / self.nr)
        self.rc = np.sqrt(self.rf[:-1] * self.rf[1:])
        self.tf = np.linspace(0.0, math.pi, ntheta + 1)
        self.tc = 0.5 * (self.tf[:-1] + self.tf[1:])
        self.dth = math.pi / ntheta
        rf, tf = self.rf, self.tf
        dcos = np.cos(tf[:-1]) - np.cos(tf[1:])
        self.V = (2 * math.pi / 3) * (rf[1:] ** 3 - rf[:-1] ** 3)[:, None] * dcos[None, :]
        self.Ar = 2 * math.pi * (rf ** 2)[:, None] * dcos[None, :]                         # (nr+1, nt)
        self.At = math.pi * (rf[1:] ** 2 - rf[:-1] ** 2)[:, None] * np.sin(tf)[None, :]   # (nr, nt+1)
        self.At[:, 0] = 0.0
        self.At[:, -1] = 0.0
        self.dr_int = np.diff(self.rc)                    # between centres i-1, i  (nr-1)
        self.dr_out = rf[-1] - self.rc[-1]
        self.R = self.rc[:, None] * np.sin(self.tc)[None, :]
        self.Z = self.rc[:, None] * np.cos(self.tc)[None, :]
        self.ct = np.cos(self.tc)[None, :]
        self.st = np.sin(self.tc)[None, :]
        n = self.nr * self.nt
        self.n = n
        idx = np.arange(n).reshape(self.nr, self.nt)
        self.idx = idx
        # interior face neighbour pairs
        self.rp_a = idx[:-1, :].ravel()
        self.rp_b = idx[1:, :].ravel()
        self.tp_a = idx[:, :-1].ravel()
        self.tp_b = idx[:, 1:].ravel()
        self.Tr = (self.Ar[1:-1, :] / self.dr_int[:, None])                    # (nr-1, nt)
        self.Tt = (self.At[:, 1:-1] / (self.rc[:, None] * self.dth))          # (nr, nt-1)
        self.Tout = self.Ar[-1, :] / self.dr_out                              # (nt,)
        self.hmin_r = (self.rf[1:] - self.rf[:-1])[:, None] * np.ones((1, ntheta))
        self.hmin_t = self.rc[:, None] * self.dth * np.ones((1, ntheta))

    # ---------------------------------------------------------------- gradients
    def cell_grad(self, u, u_out=None):
        """central-difference (d_r u, (1/r) d_theta u) at cell centres; axis mirror; outer uses u_out."""
        gr = np.empty_like(u)
        rc = self.rc
        gr[1:-1] = (u[2:] - u[:-2]) / (rc[2:] - rc[:-2])[:, None]
        gr[0] = (u[1] - u[0]) / (rc[1] - rc[0])
        if u_out is None:
            gr[-1] = (u[-1] - u[-2]) / (rc[-1] - rc[-2])
        else:
            gr[-1] = (u_out - u[-2]) / (self.rf[-1] - rc[-2])
        gt = np.empty_like(u)
        gt[:, 1:-1] = (u[:, 2:] - u[:, :-2]) / (2 * self.dth)
        gt[:, 0] = (u[:, 1] - u[:, 0]) / (2 * self.dth)
        gt[:, -1] = (u[:, -1] - u[:, -2]) / (2 * self.dth)
        gt /= rc[:, None]
        return gr, gt

    def face_grads(self, u, u_out):
        """normal and tangential gradient on interior radial faces, theta faces, and the outer face."""
        gr_c, gt_c = self.cell_grad(u, u_out)
        gn_r = (u[1:] - u[:-1]) / self.dr_int[:, None]
        gt_r = 0.5 * (gt_c[1:] + gt_c[:-1])
        gn_t = (u[:, 1:] - u[:, :-1]) / (self.rc[:, None] * self.dth)
        gt_t = 0.5 * (gr_c[:, 1:] + gr_c[:, :-1])
        gn_o = (u_out - u[-1]) / self.dr_out
        gt_o = gt_c[-1]
        return (gn_r, gt_r), (gn_t, gt_t), (gn_o, gt_o)


def _coef(kind, gn, gt, a0):
    """face coefficient c(|g|) and d(c g_n)/d g_n."""
    if kind == "lin":
        one = np.ones_like(gn)
        return one, one
    g = np.sqrt(gn * gn + gt * gt) + 1e-30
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
    """sum_faces A c(|g|) g_n  + sgn * muK^2 V u = rhs_vol   (rhs_vol = 4 pi G x mass in the cell),
    inner face flux prescribed (outward from the cell = -F_in[j]), outer Dirichlet u_out[j]."""

    def __init__(self, grid, kind, a0=None, muK=0.0, sgn=-1.0):
        self.g, self.kind, self.a0, self.muK, self.sgn = grid, kind, a0, muK, sgn
        self._lu = None

    def residual(self, u, rhs, F_in, u_out, want_jac=False):
        gd = self.g
        (gnr, gtr), (gnt, gtt), (gno, gto) = gd.face_grads(u, u_out)
        cr, dr = _coef(self.kind, gnr, gtr, self.a0)
        ct_, dt_ = _coef(self.kind, gnt, gtt, self.a0)
        co, do = _coef(self.kind, gno, gto, self.a0)
        fr = gd.Ar[1:-1] * cr * gnr            # flux through interior radial faces, +r direction
        ft = gd.At[:, 1:-1] * ct_ * gnt
        fo = gd.Ar[-1] * co * gno
        div = np.zeros_like(u)
        div[:-1] += fr
        div[1:] -= fr
        div[:, :-1] += ft
        div[:, 1:] -= ft
        div[-1] += fo
        div[0] -= F_in
        res = div + self.sgn * self.muK ** 2 * gd.V * u - rhs
        if not want_jac:
            return res
        wr = (gd.Tr * dr).ravel()
        wt = (gd.Tt * dt_).ravel()
        wo = gd.Tout * do
        n = gd.n
        rows = np.concatenate([gd.rp_a, gd.rp_b, gd.tp_a, gd.tp_b, gd.rp_a, gd.rp_b, gd.tp_a, gd.tp_b])
        cols = np.concatenate([gd.rp_b, gd.rp_a, gd.tp_b, gd.tp_a, gd.rp_a, gd.rp_b, gd.tp_a, gd.tp_b])
        vals = np.concatenate([wr, wr, wt, wt, -wr, -wr, -wt, -wt])
        diag = np.zeros((gd.nr, gd.nt))
        diag[-1] -= wo
        diag += self.sgn * self.muK ** 2 * gd.V
        rows = np.concatenate([rows, np.arange(n)])
        cols = np.concatenate([cols, np.arange(n)])
        vals = np.concatenate([vals, diag.ravel()])
        J = sp.csc_matrix((vals, (rows, cols)), shape=(n, n))
        return res, J

    def solve(self, u0, rhs, F_in, u_out, tol=1e-10, maxit=25):
        u = u0.copy()
        scale = np.abs(rhs).sum() + np.abs(F_in).sum() + getattr(self, "scale_floor", 0.0) + 1e-30
        if self.kind == "lin":
            if self._lu is None:
                _, J = self.residual(u, rhs, F_in, u_out, want_jac=True)
                self._lu = spla.splu(J)
            res = self.residual(u, rhs, F_in, u_out)
            u = u - self._lu.solve(res.ravel()).reshape(u.shape)
            res = self.residual(u, rhs, F_in, u_out)
            return u, float(np.abs(res).sum() / scale), 1
        # chord iterations with the last factorisation first (cheap when the source changed little)
        if self._lu is not None:
            res = self.residual(u, rhs, F_in, u_out)
            rn = np.abs(res).sum() / scale
            for it in range(6):
                if rn < tol:
                    return u, float(rn), it
                un = u - self._lu.solve(res.ravel()).reshape(u.shape)
                res_n = self.residual(un, rhs, F_in, u_out)
                rn_n = np.abs(res_n).sum() / scale
                if not rn_n < 0.5 * rn:
                    break
                u, res, rn = un, res_n, rn_n
        res, J = self.residual(u, rhs, F_in, u_out, want_jac=True)
        rn = np.abs(res).sum() / scale
        for it in range(maxit):
            if rn < tol:
                return u, float(rn), it
            self._lu = spla.splu(J)
            du = self._lu.solve(res.ravel()).reshape(u.shape)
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
        return np.zeros((grid.nr, grid.nt))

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
        # exact shell masses spread over the cells (mass-conserving)
        mshell = np.diff(self.menc(grid.rf))
        frac = (np.cos(grid.tf[:-1]) - np.cos(grid.tf[1:])) / 2.0
        return (mshell[:, None] * frac[None, :]) / grid.V

    def gN(self, r):
        return G * self.menc(r) / np.asarray(r) ** 2


# ==================================================================== the model
class Model:
    def __init__(self, grid, body, muK=0.0, g_ext=0.0, stiff_gammaL=0.0):
        self.g = grid
        self.body = body
        self.a0 = A0S
        self.muK = muK                          # scaled (1/r_M)
        self.g_ext = g_ext                      # host field along +z (grad psi -> g_ext z-hat far away)
        self.a_body = 0.0                       # body acceleration along +z (pseudo-force -a_body on all charge)
        self.gammaL = stiff_gammaL
        self.aq = Elliptic(grid, "aqual", self.a0, self.muK, sgn=+1.0)
        self.hold = Elliptic(grid, "hold", self.a0, self.muK, sgn=-1.0)
        self.pois = Elliptic(grid, "lin", None, 0.0, sgn=-1.0)
        self.hold_tol = 1e-10
        self.rho_b = body.rho(grid)
        self.Mb_in = body.m_in(grid.rf[0])

    def set_baryons(self, body, scale=1.0):
        """MBF9: replace the body (shape) and scale its mass (S-FORM1 growth, S-FORM2 contraction)."""
        self.body = body
        self.bscale = scale
        self.rho_b = scale * body.rho(self.g)
        self.Mb_in = scale * body.m_in(self.g.rf[0])

    def outer_value(self):
        """Dirichlet value on the outer sphere: the external field's linear term (the body's own part is a
        constant on the sphere for an isolated body; for the external-field case its 1/r part is below 1e-3)."""
        gd = self.g
        return self.g_ext * gd.rf[-1] * np.cos(gd.tc)

    def static_held(self, isolated=False):
        """line 47 on the grid; returns psi, the held charge density (minus the ambient) and M_in0.
        isolated=True: the same solve with g_ext = 0 (the S-ISO start)."""
        if isolated:
            ge, self.g_ext = self.g_ext, 0.0
            try:
                return self.static_held(False)
            finally:
                self.g_ext = ge
        gd, a0 = self.g, self.a0
        r_in = gd.rf[0]
        gN_in = G * self.Mb_in / r_in ** 2
        # inner face: mu(g) g = gN_in, i.e. total gradient g_in = law (isolated, spherical inside r_in)
        g_in = float(law_g(gN_in, a0)) if self.g_ext == 0 else float(law_g(gN_in, a0))
        M_in0 = (g_in - gN_in) * r_in ** 2 / G
        F_in_aq = gd.Ar[0] * gN_in
        rhs = FOURPIG * self.rho_b * gd.V
        u_out = self.outer_value()
        # start: analytic spherical law integrated in r
        rr = gd.rc
        gl = law_g(self.body.gN(rr), a0)
        psi0 = -np.cumsum((gl * np.gradient(rr))[::-1])[::-1][:, None] * np.ones((1, gd.nt)) + u_out[None, :]
        psi0 = psi0 + self.g_ext * gd.Z
        psi, rn, it = self.aq.solve(psi0, rhs, F_in_aq, u_out, tol=1e-11, maxit=200)
        # held charge per cell from the hold operator applied to psi (same discretisation)
        F_in_h = gd.Ar[0] * (g_in - gN_in)
        resid0 = self.hold.residual(psi, np.zeros_like(psi), F_in_h, u_out)
        m_held = resid0 / FOURPIG / gd.V          # density of held charge (minus ambient)
        # fastest held mode (H4: omega^2 <= 4 pi G rho_tau ((1+x)^2 - 1))
        gr, gt = gd.cell_grad(psi, u_out)
        x = np.hypot(gr, gt) / a0
        om2 = FOURPIG * np.abs(m_held) * x * (x + 2.0)
        return dict(psi=psi, m_held=m_held, M_in0=M_in0, aq_res=rn, aq_it=it, g_in=g_in,
                    omega_max=float(np.sqrt(om2.max())))

    def fields(self, drho, M_in, Xi0, phi0):
        """drho = rho_tau - rho_bar per cell; M_in = clock charge inside r_in; returns Xi, phi."""
        gd = self.g
        r_in = gd.rf[0]
        u_out = self.outer_value()
        F_in_h = gd.Ar[0] * G * M_in / r_in ** 2
        Xi, rnx, itx = self.hold.solve(Xi0, FOURPIG * drho * gd.V, F_in_h, u_out, tol=self.hold_tol)
        F_in_p = gd.Ar[0] * G * (self.Mb_in + M_in) / r_in ** 2
        phi, rnp, _ = self.pois.solve(phi0, FOURPIG * (self.rho_b + drho) * gd.V, F_in_p, u_out)
        return Xi, phi, rnx, itx

    def force(self, Xi, phi, rho_tot=None):
        """acceleration of the clock charge (z, R components) at cell centres."""
        gd = self.g
        u_out = self.outer_value()
        a_b = 0.0 if MUTATE_MODE == "2" else self.a_body
        if MUTATE_MODE == "1":
            d = -phi - a_b * gd.Z
            d_out = -u_out - a_b * gd.rf[-1] * np.cos(gd.tc)
        else:
            d = Xi - phi - a_b * gd.Z
            d_out = 0.0 * u_out - a_b * gd.rf[-1] * np.cos(gd.tc)
        fr, ft = gd.cell_grad(d, d_out)
        if self.gammaL > 0 and rho_tot is not None:
            pr, pt = gd.cell_grad(np.maximum(rho_tot, 0.0), None)
            fr = fr - self.gammaL * pr
            ft = ft - self.gammaL * pt
        Fz = fr * gd.ct - ft * gd.st
        FR = fr * gd.st + ft * gd.ct
        return Fz, FR


def stiff_force(grid, rho_tot, gammaL):
    """MBF9: the v3s stiffness as a charge force -gamma_L grad rho_+ (MBF3's form), (z, R) components at cell centres,
    and the local sound speed sqrt(gamma_L rho_+)."""
    rp = np.maximum(rho_tot, 0.0)
    pr, pt = grid.cell_grad(rp, None)
    fr, ft = -gammaL * pr, -gammaL * pt
    return fr * grid.ct - ft * grid.st, fr * grid.st + ft * grid.ct, np.sqrt(gammaL * rp)


# ==================================================================== pressureless clock fluid
class Fluid:
    """one pressureless clock stream: density (total, ambient included), velocity (v_z, v_R) at cell centres."""

    def __init__(self, grid, rho, vz, vR, inflow_rho, inflow_vz):
        self.g = grid
        self.rho, self.vz, self.vR = rho, vz, vR
        self.in_rho, self.in_vz = inflow_rho, inflow_vz
        self.inner_reflect = False      # True: the inner sphere (a rigid held core) neither absorbs nor emits
        self.momentum = False           # True: sticky-charge reading, momentum rho v conserved (donor cell)

    def vel_rt(self):
        gd = self.g
        vr = self.vz * gd.ct + self.vR * gd.st
        vt = -self.vz * gd.st + self.vR * gd.ct
        return vr, vt

    def max_rate(self):
        vr, vt = self.vel_rt()
        live = np.abs(self.rho) > 0
        rate = np.abs(vr) / self.g.hmin_r + np.abs(vt) / self.g.hmin_t
        return float(np.max(rate[live])) if live.any() else 0.0

    def _upwind_adv(self, q, vr, vt, q_out, sgn_axis):
        """v.grad q with first-order upwind differences."""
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
        dqr = np.where(vr > 0, (q - qm) / dm[:, None], (qp - q) / dp[:, None])
        tm = np.empty_like(q)
        tm[:, 1:] = q[:, :-1]
        tm[:, 0] = sgn_axis * q[:, 0]
        tp = np.empty_like(q)
        tp[:, :-1] = q[:, 1:]
        tp[:, -1] = sgn_axis * q[:, -1]
        h = rc[:, None] * gd.dth
        dqt = np.where(vt > 0, (q - tm) / h, (tp - q) / h)
        return vr * dqr + vt * dqt

    def _donor(self, q, vr, vt, q_in_out, dt):
        """donor-cell update of a conserved density q (per volume) with face velocities; returns new q and the
        amount that crossed the inner sphere."""
        gd = self.g
        vrf = 0.5 * (vr[1:] + vr[:-1])
        fr = gd.Ar[1:-1] * vrf * np.where(vrf > 0, q[:-1], q[1:])
        vtf = 0.5 * (vt[:, 1:] + vt[:, :-1])
        ft = gd.At[:, 1:-1] * vtf * np.where(vtf > 0, q[:, :-1], q[:, 1:])
        vin_r = self.in_vz * np.cos(gd.tc)
        vo = np.where(vr[-1] > 0, vr[-1], np.minimum(vin_r, 0.0))
        fo = gd.Ar[-1] * vo * np.where(vo > 0, q[-1], q_in_out)
        vi = np.minimum(vr[0], 0.0) * (0.0 if self.inner_reflect else 1.0)
        fi = gd.Ar[0] * vi * q[0]
        dm = np.zeros_like(q)
        dm[:-1] -= fr
        dm[1:] += fr
        dm[:, :-1] -= ft
        dm[:, 1:] += ft
        dm[-1] -= fo
        dm[0] += fi
        return q + dt * dm / gd.V, -float(fi.sum()) * dt

    def step_momentum(self, dt, Fz, FR):
        # kick first (symplectic order, as in step), then donor-cell drift of rho and rho v
        self.vz = self.vz + dt * Fz
        self.vR = self.vR + dt * FR
        vr, vt = self.vel_rt()
        mz, mR = self.rho * self.vz, self.rho * self.vR
        rho_n, absorbed = self._donor(self.rho, vr, vt, self.in_rho, dt)
        mz_n, _ = self._donor(mz, vr, vt, self.in_rho * self.in_vz, dt)
        mR_n, _ = self._donor(mR, vr, vt, 0.0, dt)
        floor = 1e-30
        safe = np.where(np.abs(rho_n) > floor, rho_n, floor)
        self.vz, self.vR = mz_n / safe, mR_n / safe
        self.rho = rho_n
        return absorbed

    def step(self, dt, Fz, FR):
        """returns the charge that crossed the inner sphere this step (absorbed)."""
        if self.momentum:
            return self.step_momentum(dt, Fz, FR)
        gd = self.g
        # ---- velocity first (kick, then drift: the symplectic order keeps the stiff held mode bounded)
        vr0, vt0 = self.vel_rt()
        out_vz = np.where(vr0[-1] < 0, self.in_vz, self.vz[-1])
        out_vR = np.where(vr0[-1] < 0, 0.0, self.vR[-1])
        az = self._upwind_adv(self.vz, vr0, vt0, out_vz, +1.0)
        aR = self._upwind_adv(self.vR, vr0, vt0, out_vR, -1.0)
        self.vz = self.vz + dt * (Fz - az)
        self.vR = self.vR + dt * (FR - aR)
        vr, vt = self.vel_rt()
        # ---- continuity (donor cell) with the new velocity
        rho = self.rho
        vrf = 0.5 * (vr[1:] + vr[:-1])
        fr = gd.Ar[1:-1] * vrf * np.where(vrf > 0, rho[:-1], rho[1:])
        vtf = 0.5 * (vt[:, 1:] + vt[:, :-1])
        ft = gd.At[:, 1:-1] * vtf * np.where(vtf > 0, rho[:, :-1], rho[:, 1:])
        # outer face
        vin_r = self.in_vz * np.cos(gd.tc)                 # inflow radial velocity of the ambient
        vo = np.where(vr[-1] > 0, vr[-1], np.minimum(vin_r, 0.0))
        fo = gd.Ar[-1] * vo * np.where(vo > 0, rho[-1], self.in_rho)
        # inner face: absorbing
        vi = np.minimum(vr[0], 0.0) * (0.0 if self.inner_reflect else 1.0)
        fi = gd.Ar[0] * vi * rho[0]                        # negative = into the inner sphere
        dm = np.zeros_like(rho)
        dm[:-1] -= fr
        dm[1:] += fr
        dm[:, :-1] -= ft
        dm[:, 1:] += ft
        dm[-1] -= fo
        dm[0] += fi
        absorbed = -float(fi.sum()) * dt
        self.rho = rho + dt * dm / gd.V
        return absorbed

    def crossing(self, thr):
        """cells where the flow converges by more than thr across one face (a sticky shock in this scheme)."""
        gd = self.g
        vr, vt = self.vel_rt()
        conv_r = (vr[:-1] - vr[1:])          # >0: inner cell moves out faster than outer one moves out -> converging
        conv_t = (vt[:, :-1] - vt[:, 1:])
        live_r = (np.abs(self.rho[:-1]) + np.abs(self.rho[1:])) > 0
        live_t = (np.abs(self.rho[:, :-1]) + np.abs(self.rho[:, 1:])) > 0
        cr = (conv_r > thr) & live_r
        ct = (conv_t > thr) & live_t
        hits = []
        if cr.any():
            i, j = np.argwhere(cr)[0]
            hits.append((float(gd.rf[i + 1]), float(gd.tc[j])))
        if ct.any():
            i, j = np.argwhere(ct)[0]
            hits.append((float(gd.rc[i]), float(gd.tf[j + 1])))
        return hits, int(cr.sum() + ct.sum())


# ==================================================================== observables
def self_pull_z(grid, drho):
    """Newtonian pull (along +z) of the box charge drho on a body at the origin: G sum drho V cos(theta) / r^2."""
    return float(G * (drho * grid.V * grid.ct / (grid.rc[:, None] ** 2)).sum())


def radial_g(grid, phi, u_out):
    gr, _ = grid.cell_grad(phi, u_out)
    return gr                                  # d phi / dr  (attractive g = +d phi/dr > 0 for a well)


def sample(grid, gfield, r_list):
    """g at r (interpolated in ln r) for up (theta first cell), down (last), across (nearest pi/2), avg (V-weighted)."""
    lr = np.log(grid.rc)
    jt = grid.nt // 2
    w = (np.cos(grid.tf[:-1]) - np.cos(grid.tf[1:])) / 2.0
    out = {}
    for r in r_list:
        row = np.array([np.interp(math.log(r), lr, gfield[:, j]) for j in range(grid.nt)])
        across = 0.5 * (row[jt - 1] + row[jt]) if grid.nt % 2 == 0 else row[jt]
        out[r] = dict(up=float(row[0]), down=float(row[-1]), across=float(across), avg=float((row * w).sum()))
    return out
