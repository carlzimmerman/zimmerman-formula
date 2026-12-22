#!/usr/bin/env python3
"""MBF2 blind check: a point mass moving at constant w through form B's clock field.

Body-frame, axisymmetric (r, theta), time-dependent solve of the weak-field system
  Xi = phi - d_t sigma + |grad sigma|^2/2
  4 pi G (rho - rho_bar) = div[(1 - mu(|grad Xi|/a0)) grad Xi] - muK^2 Xi      (hold constraint, convex)
  lap phi = 4 pi G (rho_b + rho - rho_bar)
  d_t rho + div(rho v) = 0,  v = -grad sigma                                     (the clock equation)
so d_t sigma = |grad sigma|^2/2 - chi, chi = Xi - phi, and the clock charge is pushed by grad chi.
Test particles feel -grad phi.  Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Usage: mbf2_solver.py M_msun footing muK_perMpc w_kms start out_prefix [--mutate] [--tend Gyr] [--rhofac x]
start in {boosted_held, unheld}.  --mutate sets the charge's force to -grad phi + 0.5 grad Xi (a planted wrong term).
"""
import sys, json, time, argparse
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

G = 6.674e-11; MSUN = 1.989e30; KPC = 3.0857e19; MPC = 1e3 * KPC; GYR = 3.156e16
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
# cosmic cold background: X = 5.41 per baryon, Omega_b h^2 = 0.0224, rho_crit/h^2 = 1.8785e-26 kg/m^3
RHO_BAR = 5.41 * 0.0224 * 1.8785e-26
R_TARGET = [1.0, 3.0, 10.0, 30.0, 100.0]  # kpc


def law_g(gN, a0):
    return 0.5 * (gN + np.sqrt(gN * gN + 4.0 * gN * a0))


class Grid:
    def __init__(self, r_in, r_out, Nr, Nt):
        self.Nr, self.Nt = Nr, Nt
        self.rf = np.geomspace(r_in, r_out, Nr + 1)
        self.rc = np.sqrt(self.rf[:-1] * self.rf[1:])
        self.tf = np.linspace(0, np.pi, Nt + 1)
        self.tc = 0.5 * (self.tf[:-1] + self.tf[1:])
        self.dth = np.pi / Nt
        dcos = np.cos(self.tf[:-1]) - np.cos(self.tf[1:])          # (Nt,)
        self.dcos = dcos
        self.V = ((self.rf[1:] ** 3 - self.rf[:-1] ** 3) / 3.0)[:, None] * dcos[None, :]   # (Nr,Nt), 2pi dropped
        self.Ar = (self.rf ** 2)[:, None] * dcos[None, :]          # (Nr+1, Nt) radial faces
        self.At = (np.sin(self.tf))[None, :] * ((self.rf[1:] ** 2 - self.rf[:-1] ** 2) / 2.0)[:, None]  # (Nr, Nt+1)
        self.drc = np.diff(self.rc)                                 # (Nr-1,) centre spacing
        self.dr_out = self.rf[-1] - self.rc[-1]                     # last centre to outer face (Dirichlet)
        self.rdt = self.rc * self.dth                               # (Nr,) theta spacing
        self.r_ghost = self.rc[-1] * self.rc[-1] / self.rc[-2]
        self.N = Nr * Nt
        self.idx = np.arange(self.N).reshape(Nr, Nt)


def face_grads(g, u):
    """normal and tangential gradients on radial faces (interior Nr-1 + outer) and theta faces (interior Nt-1)."""
    Nr, Nt = g.Nr, g.Nt
    # cell-centred gradients
    gr_c = np.zeros_like(u)
    gr_c[1:-1] = (u[2:] - u[:-2]) / (g.rc[2:] - g.rc[:-2])[:, None]
    gr_c[0] = (u[1] - u[0]) / g.drc[0]
    gr_c[-1] = (0.0 - u[-1]) / g.dr_out
    gt_c = np.zeros_like(u)
    gt_c[:, 1:-1] = (u[:, 2:] - u[:, :-2]) / (2 * g.rdt[:, None])
    # radial faces: interior i+1/2 for i=0..Nr-2 ; outer face
    gn_r = np.empty((Nr, Nt))
    gn_r[:-1] = (u[1:] - u[:-1]) / g.drc[:, None]
    gn_r[-1] = (0.0 - u[-1]) / g.dr_out
    gt_r = np.empty((Nr, Nt))
    gt_r[:-1] = 0.5 * (gt_c[1:] + gt_c[:-1])
    gt_r[-1] = gt_c[-1]
    # theta faces j+1/2 for j=0..Nt-2
    gn_t = (u[:, 1:] - u[:, :-1]) / g.rdt[:, None]
    gt_t = 0.5 * (gr_c[:, 1:] + gr_c[:, :-1])
    return gn_r, gt_r, gn_t, gt_t


def assemble(g, cr, ct, diag_extra):
    """matrix of sum over faces A c (u_nb - u)/d  + diag_extra*u ; cr (Nr,Nt) radial-face coeff for faces
    i+1/2 (last = outer Dirichlet face), ct (Nr, Nt-1)."""
    Nr, Nt = g.Nr, g.Nt
    idx = g.idx
    rows, cols, vals = [], [], []
    diag = np.array(diag_extra, dtype=float).reshape(Nr, Nt).copy()
    # interior radial faces
    wr = g.Ar[1:Nr] * cr[:-1] / g.drc[:, None]            # (Nr-1, Nt)
    a, b = idx[:-1].ravel(), idx[1:].ravel()
    w = wr.ravel()
    rows += [a, b]; cols += [b, a]; vals += [w, w]
    diag[:-1] -= wr; diag[1:] -= wr
    # outer Dirichlet face
    diag[-1] -= g.Ar[Nr] * cr[-1] / g.dr_out
    # theta faces
    wt = g.At[:, 1:Nt] * ct / g.rdt[:, None]               # (Nr, Nt-1)
    a, b = idx[:, :-1].ravel(), idx[:, 1:].ravel()
    w = wt.ravel()
    rows += [a, b]; cols += [b, a]; vals += [w, w]
    diag[:, :-1] -= wt; diag[:, 1:] -= wt
    rows.append(idx.ravel()); cols.append(idx.ravel()); vals.append(diag.ravel())
    return sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(g.N, g.N))


def apply_flux(g, u, cr_val, ct_val):
    """sum over faces of A * F_n where F_n = c * grad_n (given face flux densities)."""
    out = np.zeros((g.Nr, g.Nt))
    Fr = g.Ar[1:] * cr_val                     # (Nr, Nt) outward through face i+1/2
    out += Fr
    out[1:] -= Fr[:-1]
    Ft = g.At[:, 1:g.Nt] * ct_val
    out[:, :-1] += Ft
    out[:, 1:] -= Ft
    return out


class Model:
    def __init__(self, M_msun, footing, muK_perMpc, w_kms, start, mutate=False, rhofac=1.0, Nr=80, Nt=24,
                 r_out_kpc=3000.0, rcut_kpc=None):
        self.M = M_msun * MSUN
        self.a0 = A0[footing]
        self.muK = muK_perMpc / MPC
        self.w = w_kms * 1e3
        self.start = start
        self.mutate = mutate
        self.rho_bar = RHO_BAR * rhofac
        self.maxwall = 30 * 60.0
        self.newton_tol = 1e-8
        self.rcut = rcut_kpc * KPC if rcut_kpc else None
        rM = np.sqrt(G * self.M / self.a0)
        self.r_in = rM / 3.0
        self.g = Grid(self.r_in, r_out_kpc * KPC, Nr, Nt)
        self.static_profile()
        # Poisson matrix (constant)
        g = self.g
        self.Lp = assemble(g, np.ones((g.Nr, g.Nt)), np.ones((g.Nr, g.Nt - 1)), np.zeros(g.N))
        self.Lp_lu = spla.splu(self.Lp)
        self.Xi = None

    # ---------- static held solution (1D, discrete, exact discrete equilibrium in 2D) ----------
    def static_profile(self):
        g, a0, muK = self.g, self.a0, self.muK
        rf, rc = g.rf, g.rc
        Vr = (rf[1:] ** 3 - rf[:-1] ** 3) / 3.0
        Nr = g.Nr
        GM = G * self.M
        gface0 = law_g(GM / rf[1:] ** 2, a0)               # muK = 0: the law at every face
        psi = np.zeros(Nr)
        psi[-1] = -gface0[-1] * g.dr_out
        for i in range(Nr - 2, -1, -1):
            psi[i] = psi[i + 1] - gface0[i] * g.drc[i]
        gface = gface0

        def resid(psi):
            gp = np.empty(Nr); gp[:-1] = np.diff(psi) / g.drc; gp[-1] = -psi[-1] / g.dr_out
            s = np.abs(gp) / a0
            F = rf[1:] ** 2 * (s / (1 + s)) * gp
            res = F.copy(); res[1:] -= F[:-1]; res[0] -= GM
            return res + muK ** 2 * psi * Vr, gp, s
        if muK > 0.0:
            res, gp, s = resid(psi)
            for it in range(200):
                c = rf[1:] ** 2 * s * (2 + s) / (1 + s) ** 2   # d(mu gp)/d gp
                d = np.empty(Nr); d[:-1] = c[:-1] / g.drc; d[-1] = c[-1] / g.dr_out
                main = -d.copy(); main[1:] -= d[:-1]; main += muK ** 2 * Vr
                J = sp.diags([main, d[:-1], d[:-1]], [0, 1, -1], format="csc")
                dpsi = spla.spsolve(J, -res)
                lam = 1.0; n0 = np.linalg.norm(res)
                while lam > 1e-4:
                    r2, gp2, s2 = resid(psi + lam * dpsi)
                    if np.all(np.isfinite(r2)) and np.linalg.norm(r2) < n0:
                        break
                    lam *= 0.5
                psi = psi + lam * dpsi; res, gp, s = r2, gp2, s2
                if np.max(np.abs(res)) < 1e-11 * GM:
                    break
            self.static_newton = (it, float(np.max(np.abs(res)) / GM))
            gface = gp
        s = np.abs(gface) / a0
        mu = s / (1 + s)
        # held charge: (1-mu) psi' flux; core held charge from inner face
        gin = law_g(GM / rf[0] ** 2, a0)  # inner face: muK negligible inside the core
        self.Mtau_core0 = rf[0] ** 2 * (gin - GM / rf[0] ** 2) / G
        Fh = rf[1:] ** 2 * (1 - mu) * gface
        net = Fh.copy(); net[1:] -= Fh[:-1]; net[0] -= G * self.Mtau_core0
        net -= muK ** 2 * psi * Vr
        self.drho_s = net / (4 * np.pi * G * Vr)         # (Nr,) static held density excess
        self.psi_s = psi
        self.gface_s = gface                             # static radial pull at faces i+1/2

    # ---------- solves ----------
    def solve_phi(self, drho, Mcore):
        g = self.g
        rhs = 4 * np.pi * G * drho * g.V
        rhs[0, :] += g.Ar[0] * G * (self.M + Mcore) / g.rf[0] ** 2
        return self.Lp_lu.solve(rhs.ravel()).reshape(g.Nr, g.Nt)

    def solve_Xi(self, drho, Mtc, Xi0, maxit=60):
        g, a0, muK = self.g, self.a0, self.muK
        u = Xi0.copy()
        rhs = 4 * np.pi * G * drho * g.V
        qin = np.zeros((g.Nr, g.Nt)); qin[0, :] = g.Ar[0] * G * Mtc / g.rf[0] ** 2
        scale = np.max(np.abs(rhs)) + np.max(np.abs(qin)) + 1e-300

        def resid(u):
            gn_r, gt_r, gn_t, gt_t = face_grads(g, u)
            mr = np.sqrt(gn_r ** 2 + gt_r ** 2); mt = np.sqrt(gn_t ** 2 + gt_t ** 2)
            sr, st = mr / a0, mt / a0
            ar, at = 1 / (1 + sr), 1 / (1 + st)
            res = apply_flux(g, u, ar * gn_r, at * gn_t) - qin - muK ** 2 * u * g.V - rhs
            cr = ar - gn_r ** 2 / (np.maximum(mr, 1e-300) * a0 * (1 + sr) ** 2)
            ct = at - gn_t ** 2 / (np.maximum(mt, 1e-300) * a0 * (1 + st) ** 2)
            return res, cr, ct
        res, cr, ct = resid(u)
        err = np.max(np.abs(res)) / scale
        for it in range(maxit):
            if err < self.newton_tol:
                return u, it, err
            J = assemble(g, cr, ct, -muK ** 2 * g.V.ravel())
            du = spla.splu(J).solve(-res.ravel()).reshape(g.Nr, g.Nt)
            lam = 1.0; n0 = np.linalg.norm(res)
            while True:
                r2, cr2, ct2 = resid(u + lam * du)
                if (np.all(np.isfinite(r2)) and np.linalg.norm(r2) < n0) or lam < 1e-3:
                    break
                lam *= 0.5
            u = u + lam * du; res, cr, ct = r2, cr2, ct2
            err = np.max(np.abs(res)) / scale
        return u, maxit, err

    # ---------- initial states ----------
    def init_state(self):
        g = self.g
        Z = g.rc[:, None] * np.cos(g.tc)[None, :]
        if self.start == "held_sphere":
            # held charge at rest with the body inside R_c, the at-rest clock (rho_bar, moving at -w in the body
            # frame) outside, flowing around the sphere as a potential flow; smoothed over one cell
            Rc = self.rcut
            r = g.rc[:, None]; ct_ = np.cos(g.tc)[None, :]
            inside = (g.rc < Rc)
            rho = self.rho_bar + np.where(inside, self.drho_s, 0.0)[:, None] * np.ones(g.Nt)[None, :]
            sig_out = self.w * ct_ * (r + Rc ** 3 / (2 * r ** 2))
            ramp = np.clip((np.log(g.rc / Rc) / np.log(g.rf[1] / g.rf[0]) + 0.5), 0, 1)[:, None]
            sigma = ramp * sig_out
            Mtc = self.Mtau_core0
            Xi0 = np.repeat(self.psi_s[:, None], g.Nt, axis=1)
        elif self.start == "boosted_held":
            drs = self.drho_s
            h = self.rho_bar / (self.rho_bar + drs - drs[-1])
            rho = self.rho_bar + drs[:, None] * np.ones(g.Nt)[None, :]
            sigma = self.w * Z * h[:, None]
            Mtc = self.Mtau_core0
            Xi0 = np.repeat(self.psi_s[:, None], g.Nt, axis=1)
        else:
            rho = self.rho_bar * np.ones((g.Nr, g.Nt))
            sigma = self.w * Z
            Mtc = 0.0
            Xi0 = np.zeros((g.Nr, g.Nt))
        return rho, sigma, Mtc, Xi0

    def diag(self, rho, sigma, Xi, t):
        g = self.g
        gn_r, gt_r, gn_t, gt_t = face_grads(g, Xi)
        sr = np.sqrt(gn_r ** 2 + gt_r ** 2) / self.a0
        held_flux = float(np.max(sr / (1 + sr)))
        vr = -(sigma[1:] - sigma[:-1]) / g.drc[:, None]
        k = np.unravel_index(np.argmax(np.abs(vr)), vr.shape)
        # inward-moving front on the upstream axis: innermost radius where v_r < -w (body frame)
        fast = np.where(vr[:, 0] < -1.2 * self.w)[0] if self.w > 0 else []
        return dict(max_held_flux_over_a0=held_flux, max_abs_vr_kms=float(np.abs(vr[k]) / 1e3),
                    r_max_vr_kpc=float(g.rf[k[0] + 1] / KPC), th_max_vr_deg=float(np.degrees(g.tc[k[1]])),
                    upstream_fast_front_kpc=(float(g.rf[fast[0] + 1] / KPC) if len(fast) else None),
                    max_rho_over_static=float(np.max((rho - self.rho_bar) / np.maximum(self.drho_s[:, None], 1e-300))))

    def stripped_steady(self, hist):
        if self.w <= 0 or len(hist) < 3:
            return False
        h = hist[-1]
        old = [x for x in hist if x["t_gyr"] <= h["t_gyr"] - 1.0 + 1e-6]
        if not old:
            return False
        o = old[-1]
        graded = [rk for rk, v in h["f"].items() if v is not None and v["extra_over_newton"] >= 0.1]
        if not graded:
            return False
        lost = all(h["f"][rk]["avg"] < 0.5 for rk in graded)
        still = all(abs(h["f"][rk]["avg"] - o["f"][rk]["avg"]) < 0.02 for rk in graded)
        return lost and still

    def ghost_sigma(self, t):
        g = self.g
        return self.w * g.r_ghost * np.cos(g.tc) + 0.5 * self.w ** 2 * t

    def ghost_rho(self):
        return self.rho_bar + max(self.drho_s[-1], 0.0)

    # ---------- observables ----------
    def pulls(self, phi):
        """inward radial pull at the target radii: up (theta~0), down (theta~pi), across (pi/2), avg."""
        g = self.g
        gn_r = np.empty((g.Nr, g.Nt))
        gn_r[:-1] = (phi[1:] - phi[:-1]) / g.drc[:, None]
        gn_r[-1] = (0.0 - phi[-1]) / g.dr_out
        rfx = g.rf[1:]
        out = {}
        j_ac = [g.Nt // 2 - 1, g.Nt // 2]
        for rk in R_TARGET:
            r = rk * KPC
            if r < g.rf[1] or r > rfx[-1]:
                out[rk] = None
                continue
            k = np.searchsorted(rfx, r) - 1
            tlin = np.log(r / rfx[k]) / np.log(rfx[k + 1] / rfx[k])
            prof = (1 - tlin) * gn_r[k] + tlin * gn_r[k + 1]
            gs = (1 - tlin) * self.gface_s[k] + tlin * self.gface_s[k + 1]
            out[rk] = dict(up=prof[0], down=prof[-1], across=0.5 * (prof[j_ac[0]] + prof[j_ac[1]]),
                           avg=float(np.sum(prof * g.dcos) / 2.0), gstat=gs, gN=G * self.M / r ** 2,
                           glaw=law_g(G * self.M / r ** 2, self.a0))
        return out

    def fvals(self, phi):
        P = self.pulls(phi)
        F = {}
        for rk, d in P.items():
            if d is None:
                F[rk] = None
                continue
            den = d["gstat"] - d["gN"]
            F[rk] = {k: (d[k] - d["gN"]) / den for k in ("up", "down", "across", "avg")}
            F[rk]["extra_over_newton"] = den / d["gN"]
            F[rk]["static_vs_law"] = d["gstat"] / d["glaw"] - 1.0
        return F

    # ---------- evolution ----------
    def run(self, t_end_gyr=10.0, out_times=tuple(0.5 * k for k in range(21)), log=None,
            cfl_fac=0.4, om_fac=0.3):
        g = self.g
        rho, sigma, Mtc, Xi = self.init_state()
        t = 0.0; t_end = t_end_gyr * GYR
        outs = [x for x in out_times if x <= t_end_gyr + 1e-9]
        self.snaps = {}
        hist = []
        nstep = 0; tstart = time.time(); maxnewton = 0; fail = None
        prev = None; dt_scale = 1.0; nretry = 0; calm = 0; stop = None
        while True:
            drho = rho - self.rho_bar
            phi = self.solve_phi(drho, Mtc)
            Xi_try, nit, err = self.solve_Xi(drho, Mtc, Xi)
            bad = nit >= 60 or not np.all(np.isfinite(Xi_try)) or np.min(rho) < 0
            if bad and prev is not None and dt_scale > 1.0 / 64 and time.time() - tstart < self.maxwall:
                rho, sigma, Mtc, Xi, t = prev
                dt_scale *= 0.25; nretry += 1; calm = 0
                continue
            if time.time() - tstart > self.maxwall and not bad:
                fail = f"wall-time cap reached at t={t / GYR:.3f} Gyr"
            if bad:
                fail = (f"hold constraint has no converged solution at t={t / GYR:.3f} Gyr (err {err:.2e}) "
                        f"even with dt reduced by {1 / dt_scale:.0f}")
            Xi = Xi_try
            maxnewton = max(maxnewton, nit)
            calm += 1
            if calm > 50 and dt_scale < 1.0:
                dt_scale = min(1.0, dt_scale * 2); calm = 0
            if self.mutate:
                chi = 0.5 * Xi - phi
            else:
                chi = Xi - phi
            if outs and t >= outs[0] * GYR - 1e-6 * GYR or fail:
                F = self.fvals(phi)
                self.snaps[f"t{t / GYR:.3f}"] = dict(rho=rho.copy(), sigma=sigma.copy(), chi=chi.copy(),
                                                     phi=phi.copy(), Xi=Xi.copy())
                hist.append(dict(t_gyr=t / GYR, f=F, Mtau_core=Mtc / MSUN, nstep=nstep,
                                 total_excess_msun=float(2 * np.pi * np.sum(drho * g.V) / MSUN),
                                 chi_core=float(np.mean(chi[0])), wall=time.time() - tstart,
                                 **self.diag(rho, sigma, Xi, t)))
                if log:
                    print(f"t={t / GYR:6.3f} step={nstep} newton_max={maxnewton} "
                          + " ".join(f"{rk}:{F[rk]['avg']:.3f}" for rk in F if F[rk]), file=log, flush=True)
                while outs and t >= outs[0] * GYR - 1e-6 * GYR:
                    outs.pop(0)
                if self.stripped_steady(hist):
                    stop = f"stripped and steady at t={t / GYR:.2f} Gyr (graded f_avg < 0.5, moved < 0.02 over 1 Gyr)"
                    break
                if fail or not outs:
                    break
            # ---- time step ----
            sg = self.ghost_sigma(t)
            vr_f = np.empty((g.Nr + 1, g.Nt))
            vr_f[1:-1] = -(sigma[1:] - sigma[:-1]) / g.drc[:, None]
            vr_f[-1] = -(sg - sigma[-1]) / (g.r_ghost - g.rc[-1])
            vr_f[0] = np.minimum(vr_f[1], 0.0)
            vt_f = -(sigma[:, 1:] - sigma[:, :-1]) / g.rdt[:, None]
            dr_cell = (g.rf[1:] - g.rf[:-1])
            cfl = min(np.min(dr_cell[:, None] / (np.abs(vr_f[1:]) + 1e-30)),
                      np.min(g.rdt[:, None] / (np.abs(vt_f) + 1e-30)))
            gn_r, gt_r, gn_t, gt_t = face_grads(g, Xi)
            s_c = np.sqrt(np.concatenate([gn_r[:1], gn_r[:-1]]) ** 2 + 0 * gt_r ** 2) / self.a0
            om2 = 4 * np.pi * G * np.max(np.abs(rho) * s_c * (2 + s_c))
            dt = dt_scale * min(cfl_fac * cfl, om_fac / np.sqrt(om2 + 1e-60), 0.02 * GYR)
            if outs:
                dt = min(dt, outs[0] * GYR - t + 1e-9 * GYR)
            prev = (rho.copy(), sigma.copy(), Mtc, Xi.copy(), t)
            # kick: sigma_t = |grad sigma|^2/2 - chi, Godunov upwind per direction (Hhat = -p^2/2 concave)
            pm = np.empty_like(sigma); pp = np.empty_like(sigma)
            pp[:-1] = (sigma[1:] - sigma[:-1]) / g.drc[:, None]
            pp[-1] = (sg - sigma[-1]) / (g.r_ghost - g.rc[-1])
            pm[1:] = pp[:-1]; pm[0] = 0.0
            H = godunov_concave(pm, pp)
            qm = np.zeros_like(sigma); qp = np.zeros_like(sigma)
            qp[:, :-1] = (sigma[:, 1:] - sigma[:, :-1]) / g.rdt[:, None]
            qm[:, 1:] = qp[:, :-1]
            H += godunov_concave(qm, qp)
            sigma = sigma + dt * (-H - chi)
            # drift: continuity with the new face velocities, donor cell
            vr_f[1:-1] = -(sigma[1:] - sigma[:-1]) / g.drc[:, None]
            vr_f[-1] = -(sg + 0.5 * self.w ** 2 * dt - sigma[-1]) / (g.r_ghost - g.rc[-1])
            vr_f[0] = np.minimum(vr_f[1], 0.0)
            vt_f = -(sigma[:, 1:] - sigma[:, :-1]) / g.rdt[:, None]
            rho_ext = np.vstack([rho[:1], rho, np.full((1, g.Nt), self.ghost_rho())])  # index shift: cell i -> i+1
            up_r = np.where(vr_f > 0, rho_ext[:-1], rho_ext[1:])     # face i (between cell i-1 and i)
            up_r[0] = rho[0]                                          # inner face: only inflow to core
            Fr = g.Ar * vr_f * up_r                                   # (Nr+1, Nt) outward
            up_t = np.where(vt_f > 0, rho[:, :-1], rho[:, 1:])
            Ft = g.At[:, 1:-1] * vt_f * up_t
            div = Fr[1:] - Fr[:-1]
            div[:, :-1] += Ft; div[:, 1:] -= Ft
            rho = rho - dt * div / g.V
            Mtc += dt * 2 * np.pi * np.sum(-Fr[0])
            t += dt; nstep += 1
        return dict(hist=hist, fail=fail, stop=stop, nstep=nstep, nretry=nretry, wall=time.time() - tstart, maxnewton=maxnewton,
                    r_in_kpc=self.r_in / KPC, rho_bar=self.rho_bar, Mtau_core0=self.Mtau_core0 / MSUN)


def godunov_concave(pm, pp):
    """Godunov numerical Hamiltonian for Hhat(p) = -p^2/2 (concave): min over [pm,pp] if pm<=pp, max over [pp,pm] else."""
    lo = np.minimum(pm, pp); hi = np.maximum(pm, pp)
    Hmin = -0.5 * np.maximum(pm ** 2, pp ** 2)
    zero_in = (lo <= 0) & (hi >= 0)
    Hmax = np.where(zero_in, 0.0, -0.5 * np.minimum(pm ** 2, pp ** 2))
    return np.where(pm <= pp, Hmin, Hmax)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("M", type=float); ap.add_argument("footing"); ap.add_argument("muK", type=float)
    ap.add_argument("w", type=float); ap.add_argument("start"); ap.add_argument("out")
    ap.add_argument("--mutate", action="store_true"); ap.add_argument("--tend", type=float, default=10.0)
    ap.add_argument("--rhofac", type=float, default=1.0)
    ap.add_argument("--Nr", type=int, default=None); ap.add_argument("--Nt", type=int, default=24)
    ap.add_argument("--rout", type=float, default=None, help="outer radius, kpc")
    ap.add_argument("--rcut", type=float, default=None, help="held_sphere start: cloud radius, kpc")
    ap.add_argument("--cfl", type=float, default=0.4); ap.add_argument("--omfac", type=float, default=0.3)
    a = ap.parse_args()
    rout = a.rout if a.rout else 2000.0
    if a.Nr is None:   # keep d ln r of the 80-cell, 3 Mpc grid
        ri = np.sqrt(G * a.M * MSUN / A0[a.footing]) / 3.0
        a.Nr = int(round(80 * np.log(rout * KPC / ri) / np.log(3000 * KPC / ri)))
    m = Model(a.M, a.footing, a.muK, a.w, a.start, mutate=a.mutate, rhofac=a.rhofac, Nr=a.Nr, Nt=a.Nt,
              r_out_kpc=rout, rcut_kpc=a.rcut)
    if np.min(m.rho_bar + m.drho_s) <= 0:
        raise SystemExit("static held charge density negative inside the domain")
    with open(a.out + ".log", "w") as log:
        res = m.run(a.tend, log=log, cfl_fac=a.cfl, om_fac=a.omfac)
    res.update(dict(M_msun=a.M, footing=a.footing, muK_perMpc=a.muK, w_kms=a.w, start=a.start, mutate=a.mutate,
                    rhofac=a.rhofac, Nr=a.Nr, Nt=a.Nt, r_out_kpc=rout, cfl=a.cfl, omfac=a.omfac, rcut=a.rcut,
                    static_newton=getattr(m, "static_newton", None), newton_tol=m.newton_tol,
                    maxwall_s=m.maxwall))
    np.savez_compressed(a.out + "_snaps.npz", rc=m.g.rc, tc=m.g.tc, rho_bar=m.rho_bar, drho_s=m.drho_s,
                        **{f"{k}_{q}": v for k, d in m.snaps.items() for q, v in d.items()})
    with open(a.out + ".json", "w") as fh:
        json.dump(res, fh, indent=1, default=float)


if __name__ == "__main__":
    main()
