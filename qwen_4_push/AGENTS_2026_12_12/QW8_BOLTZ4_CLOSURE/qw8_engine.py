#!/usr/bin/env python3
"""QW8 engine: the QW6_BOLTZ3_RECONCILE solver with (i) the Weyl potential carried on the
line of sight (for C_l^phiphi) and (ii) a late-time matter growth readout for P(k, z=0).

Nothing else changes: the RHS is the predecessor's correction module (imported, not copied),
the recombination, the background and the potential algebra are the predecessor's verbatim.

kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import time

import numpy as np

import qw5_tc_recomb as R
import qw5_tc_rhs_core as RHS
import qw5_tc_scheme as T
import qw6_b3_engine as E
import qw8_correction as C8


class SolverW(E.SolverRep):
    """Adds the Weyl source W = Phi + Psi to the stored line of sight, and routes the RHS
    through this lane's correction module (which carries the T3 mono_psi switch)."""

    def rhs(self, eta, k, y, full=True):
        if self.repair == "none":
            if not full:
                return T.rhs_tc_scheme(eta, k, y, self.cos, self.L, self.Lnu, tc="first")
            return T.rhs_full_scheme(eta, k, y, self.cos, self.L, self.Lnu, drag="mc")
        if not full:
            return C8.rhs_tc(eta, k, y, self.cos, self.L, self.Lnu, repair=self.repair,
                             mutate=self.mutate)
        d = C8.rhs_full(eta, k, y, self.cos, self.L, self.Lnu, repair=self.repair,
                        mutate=self.mutate)
        return d[:8]

    def sources(self, eta, k, y):
        s, H, om, slip, Psi, dPhi, Phi = RHS.potentials(y, k, self.cos, self.L, self.Lnu, eta)
        g = self.g_of(eta)
        tau = self.tau_of(eta)
        d = self.rhs(eta, k, y, full=True)
        if self.repair == "none":
            dPsi = d[7] - self._dslip(eta, k, s, d, om, H)
        else:
            dPsi = C8.rhs_full(eta, k, y, self.cos, self.L, self.Lnu, repair=self.repair,
                               mutate=self.mutate)[8]
        vf = 1.0 if self.repair == "none" else 3.0
        return (g * (s["Th"][:, 0] + Psi), vf * g * s["Th"][:, 1],
                np.exp(-tau) * (dPhi + dPsi), g * (s["Th"][:, 2] + s["El"][:, 2]),
                s["Phi"] + Psi)


def integrate(sol, k, eta_start, eta0):
    """Phase 1 (full k, to eta_late) + phase 2 (k < K_SPLIT to eta0), 5-source line of sight."""
    L, Lnu = sol.L, sol.Lnu
    y = sol._init_state(k, eta_start)
    eta = eta_start
    phase = "tc" if eta < sol.eta_tc else "full"
    if phase == "tc":
        sol._alg_seed(eta, k, y)
    los = {q: [] for q in ("eta", "S0", "S1", "S2", "SE", "W")}
    nstep = 0
    last_store = -1e9

    def store(eta, y):
        S0, S1, S2, SE, Wl = sol.sources(eta, k, y)
        los["eta"].append(eta)
        los["S0"].append(S0); los["S1"].append(S1); los["S2"].append(S2)
        los["SE"].append(SE); los["W"].append(Wl)

    while eta < sol.eta_late - 1e-9:
        dt = min(sol.dtmax, 0.1 * 2.0 * np.pi / np.max(k))
        if phase == "full":
            tp = max(sol.cos.tauprime(eta), 1e-6)
            om_ = sol.cos.omega(eta)
            Rl = max(3.0 * om_["b"] / (4.0 * om_["gamma"]), 1e-12)
            dt = min(dt, sol.cfl / (tp * (1.0 + 1.0 / Rl)))
        dt = min(dt, sol.eta_late - eta)
        full = (phase == "full")
        k1 = sol.rhs_packed(eta, k, y, full=full)
        k2 = sol.rhs_packed(eta + dt / 2, k, y + dt / 2 * k1, full=full)
        k3 = sol.rhs_packed(eta + dt / 2, k, y + dt / 2 * k2, full=full)
        k4 = sol.rhs_packed(eta + dt, k, y + dt * k3, full=full)
        y = y + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
        eta += dt
        nstep += 1
        if phase == "tc":
            sol._alg_seed(eta, k, y)
            if eta >= sol.eta_tc:
                phase = "full"
                sol._seed_switch(k, y, eta)
        if sol._step_ok(eta, (eta - last_store) > 60.0, sol.eta_rec):
            store(eta, y)
            last_store = eta
    res1 = dict(y=y, eta=eta, nstep=nstep)
    # ---- phase 2: only k < K_SPLIT keeps evolving (the late ISW is a low-l effect)
    sol.algebraic_phi = True
    m = k < E.K_SPLIT
    if np.any(m):
        dt = 5.0
        last_store = eta - 1e9
        while eta < eta0 - 1e-9:
            dtl = min(dt, eta0 - eta)
            iPhi = RHS.layout(sol.L, sol.Lnu)[1]["Phi"]
            HA = sol.bg.H_of_eta(eta)
            alg = k ** 2 > 10.0 * HA ** 2
            if np.any(alg):
                sA, HA2, omA, slipA, PsiA, dPA, PhiA = RHS.potentials(y, k, sol.cos, sol.L, sol.Lnu, eta)
                dsumA = (omA["gamma"] * 4.0 * sA["Th"][:, 0] + omA["nu"] * 4.0 * sA["Nu"][:, 0]
                         + omA["b"] * sA["db"] + omA["c"] * sA["dc"])
                wthA = ((4.0 / 3.0) * omA["gamma"] * (3.0 * k * sA["Th"][:, 1])
                        + (4.0 / 3.0) * omA["nu"] * (3.0 * k * sA["Nu"][:, 1])
                        + omA["b"] * sA["thb"] + omA["c"] * sA["thc"])
                Phi_alg = -1.5 * HA2 ** 2 * (dsumA + 3.0 * HA2 * wthA / k ** 2) / k ** 2
                y[alg, iPhi] = Phi_alg[alg]
            k1 = sol.rhs_packed(eta, k, y, full=True)
            k2 = sol.rhs_packed(eta + dtl / 2, k, y + dtl / 2 * k1, full=True)
            k3 = sol.rhs_packed(eta + dtl / 2, k, y + dtl / 2 * k2, full=True)
            k4 = sol.rhs_packed(eta + dtl, k, y + dtl * k3, full=True)
            ynew = y + dtl / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
            ynew[~m] = y[~m]
            y = ynew
            eta += dtl
            nstep += 1
            if eta - last_store > 40.0 or eta >= eta0 - 1e-9:
                store(eta, y)
                last_store = eta
    return dict(y=y, los=los, nstep=nstep, eta=eta, y_late=res1["y"], eta_late=res1["eta"])


def phase2_all(sol, k, y_late, eta_late, eta0):
    """Matter + potential evolution to eta0 for EVERY k: the P(k) readout.
    The record's own matter RHS (qw5_tc_solve_core.Solver.rhs_matter), algebraic subhorizon
    Phi -- the same late-time physics as the line of sight, for every k."""
    y = y_late.copy()
    eta = eta_late
    n, o = RHS.layout(sol.L, sol.Lnu)
    iPhi = o["Phi"]
    while eta < eta0 - 1e-9:
        dtl = min(5.0, eta0 - eta)
        HA = sol.bg.H_of_eta(eta)
        alg = k ** 2 > 10.0 * HA ** 2
        if np.any(alg):
            sA, HA2, omA, slipA, PsiA, dPA, PhiA = RHS.potentials(y, k, sol.cos, sol.L, sol.Lnu, eta)
            dsumA = (omA["gamma"] * 4.0 * sA["Th"][:, 0] + omA["nu"] * 4.0 * sA["Nu"][:, 0]
                     + omA["b"] * sA["db"] + omA["c"] * sA["dc"])
            wthA = ((4.0 / 3.0) * omA["gamma"] * (3.0 * k * sA["Th"][:, 1])
                    + (4.0 / 3.0) * omA["nu"] * (3.0 * k * sA["Nu"][:, 1])
                    + omA["b"] * sA["thb"] + omA["c"] * sA["thc"])
            Phi_alg = -1.5 * HA2 ** 2 * (dsumA + 3.0 * HA2 * wthA / k ** 2) / k ** 2
            y[alg, iPhi] = Phi_alg[alg]
        y = y + dtl * sol.rhs_matter(eta, k, y)
        eta += dtl
    return y[:, o["dc"]], y[:, o["thc"]], y[:, iPhi]


def run(nmax=120, lmax=500, tcl=2.0, dtmax=0.2, repair="all", n_ref=16, eta_thin=1,
        n_blocks=4, doppler="rec", dsign=+1.0, bg=None, rec=None, label="run", pk=True,
        mutate="none"):
    t0 = time.time()
    import qw8_proj as P8
    if bg is None:
        bg = R.Background(R.load_params())
    if rec is None:
        rec = R.solve_recombination(bg)
    k = np.exp(np.linspace(np.log(3e-5), np.log(0.22), nmax))
    sol = SolverW(bg, rec, lmax, 20, tcl, dtmax, repair=repair, n_ref=n_ref,
                  eta_thin=eta_thin, n_blocks=n_blocks, mutate=mutate)
    eta_start = 0.01 / np.max(k)
    res = integrate(sol, k, eta_start, bg.eta0)
    pr = R.load_params()
    As = float(np.exp(pr["lnA"]) * 1e-10)
    out = P8.project(k, res["los"], lmax, As, pr["ns"], bg.eta0, n_ref=n_ref,
                     eta_thin=eta_thin, n_blocks=n_blocks, eta_rec=sol.eta_rec,
                     doppler=doppler, dsign=dsign)
    l = np.arange(lmax + 1)
    d = dict(label=label, nmax=nmax, lmax=lmax, tcl=tcl, dtmax=dtmax, repair=repair,
             n_ref=n_ref, eta_thin=eta_thin, n_blocks=n_blocks, doppler=doppler,
             dsign=dsign, wall=time.time() - t0, nstep=res["nstep"],
             z_rec=rec["z_rec"], rs=rec["rs"], lA=rec["lA"], eta_rec=rec["eta_rec"],
             eta_tc=sol.eta_tc, eta0=bg.eta0, l=l[2:].tolist(),
             TT=out["clT"][2:].tolist(), TE=out["clTE"][2:].tolist(),
             EE=out["clE"][2:].tolist(), PP=out["clP"][2:].tolist(), k=k.tolist())
    if pk:
        dc0, thc0, phi0 = phase2_all(sol, k, res["y_late"], res["eta_late"], bg.eta0)
        d["dc0"] = dc0.tolist()
        d["dc_late"] = res["y_late"][:, RHS.layout(sol.L, sol.Lnu)[1]["dc"]].tolist()
        d["eta_late"] = float(res["eta_late"])
    return d, out, sol, res, bg, rec
