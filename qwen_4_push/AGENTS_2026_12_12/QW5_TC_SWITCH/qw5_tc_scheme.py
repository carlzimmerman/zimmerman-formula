#!/usr/bin/env python3
"""QW5_TC_SWITCH engine: the first-order tight-coupling scheme with the momentum-conserving
photon-baryon drag and an adaptive time step (FROZEN_CRITERIA section 3).

Contains
  * rhs_full_scheme : the full hierarchy with the momentum-conserving drag
                      (-Gamma(Theta_1-v_b); the reference's +Gamma sign is kept selectable as the
                      twin X3 and is the DEPARTURES D1 correction);
  * rhs_tc_scheme   : the first-order tight-coupling phase (algebraic slip S and quadrupole
                      Theta_2 = 2k Theta_1/(5Gamma), E_2 = Theta_2/9), zeroth order selectable
                      (twin X4);
  * SolverTC        : the solver (switch seeding from the same first-order relations, dt guard
                      dt <= cfl/(Gamma(1+1/R)) in the full phase only), twins X1/X2/X3/X4 and the
                      inherited mutations M1/M2 selectable;
  * run_one         : the run driver (mirrors the reference's run_one, writes <tag>.json).

Units: eta, k in 1/Mpc; H in 1/Mpc; Gamma = tau' >= 0 in 1/Mpc; R = 3 Omega_b/(4 Omega_gamma).
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; no a0 enters; adopts nothing.
"""
import json
import os
import time

import numpy as np

import qw5_tc_recomb as R
import qw5_tc_rhs_core as RHS
import qw5_tc_solve_core as S

HERE = os.path.dirname(os.path.abspath(__file__))
K_SPLIT = 0.02
ETA_LATE_PAD = 100.0


# ---------------------------------------------------------------- full hierarchy (a)
def rhs_full_scheme(eta, k, y, cos, L, Lnu, drag="mc", mutate="none"):
    Nk = y.shape[0]
    s, H, om, slip, Psi, dPhi, Phi = RHS.potentials(y, k, cos, L, Lnu, eta)
    Th, El, Nu = s["Th"], s["El"], s["Nu"]
    tp = cos.tauprime(eta)
    Pi = Th[:, 2] + El[:, 2]
    dTh = RHS._streaming(Th, k, L, Nk)
    dNu = RHS._streaming(Nu, k, Lnu, Nk)
    dEl = RHS._streaming(El, k, L, Nk)
    sgn = +1.0 if drag == "legacy" else -1.0
    dTh[:, 1] += k * Psi + sgn * tp * (Th[:, 1] - s["thb"] / k)
    dTh[:, 2] += -tp * Th[:, 2] + tp * Pi / 10.0
    if L >= 3:
        dTh[:, 3:] += -tp * Th[:, 3:]
    dEl[:, 0] += tp * np.sqrt(6.0) * Pi
    dEl[:, 1] += k * Psi
    dEl[:, 2] += -tp * El[:, 2] + tp * Pi / 10.0
    if L >= 3:
        dEl[:, 3:] += -tp * El[:, 3:]
    w_tot = (om["gamma"] + om["nu"]) / 3.0
    Hp = -1.5 * H ** 2 * (1.0 + w_tot)
    q = om["gamma"] * Th[:, 2] + om["nu"] * Nu[:, 2]
    dq = (3.0 * H * om["gamma"] * (w_tot - 1.0 / 3.0)) * Th[:, 2] + om["gamma"] * dTh[:, 2] \
        + (3.0 * H * om["nu"] * (w_tot - 1.0 / 3.0)) * Nu[:, 2] + om["nu"] * dNu[:, 2]
    dslip = 3.0 / k ** 2 * (2.0 * H * Hp * q + H ** 2 * dq)
    dPsi = dPhi - dslip
    dTh[:, 0] += -dPsi
    ddc = -s["thc"] + 3.0 * dPhi
    dthc = -H * s["thc"] + k ** 2 * Psi
    ddb = -s["thb"] + 3.0 * dPhi
    Rb = 3.0 * om["b"] / (4.0 * om["gamma"])
    dthb = (-H * s["thb"] + cos.cb2(eta) * k ** 2 * s["db"] + k ** 2 * Psi
            + (tp / Rb) * (k * Th[:, 1] - s["thb"]))
    if mutate == "sign":                      # M1: +k Psi -> -k Psi and -Psi' -> +Psi'
        dTh[:, 0] += 2.0 * dPsi
        dTh[:, 1] += -2.0 * k * Psi
    return dTh, dNu, dEl, ddc, dthc, ddb, dthb, dPhi


# ---------------------------------------------------------------- tight coupling (b)
def rhs_tc_scheme(eta, k, y, cos, L, Lnu, tc="first", slip_sign=1.0, mutate="none"):
    Nk = y.shape[0]
    s, H, om, slip, Psi, dPhi, Phi = RHS.potentials(y, k, cos, L, Lnu, eta)
    Th, Nu, El = s["Th"], s["Nu"], s["El"]
    k2 = k ** 2
    tp = max(cos.tauprime(eta), 1e-12)
    theta_g = k * Th[:, 1]
    theta_b = s["thb"]
    Rb = 3.0 * om["b"] / (4.0 * om["gamma"])
    Th2 = 2.0 * k * Th[:, 1] / (5.0 * tp)
    Pi = 10.0 * Th2 / 9.0
    cb2 = cos.cb2(eta)
    dNu = RHS._streaming(Nu, k, Lnu, Nk)
    dTh = np.zeros_like(Th)
    dEl = np.zeros_like(El)
    dTh[:, 0] = -theta_g / 3.0 + dPhi
    if tc == "first":
        Ssl = slip_sign * (Rb / (1.0 + Rb)) * (
            k2 * ((Th[:, 0] - 2.0 * Th2) / 3.0 - cb2 * s["db"]) + H * theta_b) / tp
        dTh[:, 1] = (k2 * Th[:, 0] + k2 * Psi - tp * Ssl) / k
        ddb = -theta_b + 3.0 * dPhi
        dthb = -H * theta_b + cb2 * k2 * s["db"] + k2 * Psi + (tp / Rb) * Ssl / slip_sign
    else:                                     # zeroth order (twin X4)
        dTh[:, 1] = (k2 * Th[:, 0] + k2 * Psi * (1.0 + Rb) - Rb * H * theta_g
                     + Rb * cb2 * k2 * s["db"]) / (k * (1.0 + Rb))
        ddb = -theta_g + 3.0 * dPhi
        dthb = np.zeros_like(theta_b)
    ddc = -s["thc"] + 3.0 * dPhi
    dthc = -H * s["thc"] + k2 * Psi
    # E sector (leading order; does not feed the temperature sector)
    dEl[:, 0] = -k * El[:, 1] - dPhi + tp * np.sqrt(6.0) * Pi
    dEl[:, 1] = k * (El[:, 0] - 2.0 * El[:, 2]) / 3.0 + k * Psi
    if mutate == "sign":                      # M1 in the tc phase
        dTh[:, 0] += 2.0 * dPhi
        dTh[:, 1] += -2.0 * k * Psi
    return dTh, dNu, dEl, ddc, dthc, ddb, dthb, dPhi


# ---------------------------------------------------------------- the solver
class SolverTC(S.Solver):
    def __init__(self, bg, rec, L, Lnu, tau_tc_line, dtmax, drag="mc", tc="first",
                 slip_sign=1.0, cfl=0.25, mutate="none", no_tc=False, store="auto"):
        super().__init__(bg, rec, L, Lnu, tau_tc_line, dtmax, store=store)
        self.drag, self.tc, self.slip_sign = drag, tc, slip_sign
        self.cfl, self.mutate, self.no_tc = cfl, mutate, no_tc
        if no_tc:                             # twin X1: the full hierarchy from eta_start
            self.eta_tc = 0.0

    def rhs(self, eta, k, y, full=True):
        if not full:
            return rhs_tc_scheme(eta, k, y, self.cos, self.L, self.Lnu, tc=self.tc,
                                 slip_sign=self.slip_sign, mutate=self.mutate)
        if self.mutate == "nooct":            # M2: neutrino hierarchy truncated at l = 2
            d = rhs_full_scheme(eta, k, y, self.cos, self.L, self.Lnu, drag=self.drag)
            Nu = RHS.unpack(y, y.shape[0], self.L, self.Lnu)["Nu"]
            dNu = RHS._streaming(Nu, k, 2, y.shape[0])
            if self.Lnu >= 3:
                dNu[:, 3:] = 0.0
            return (d[0], dNu) + tuple(d[2:])
        return rhs_full_scheme(eta, k, y, self.cos, self.L, self.Lnu, drag=self.drag,
                               mutate=self.mutate)

    def sources(self, eta, k, y):
        s, H, om, slip, Psi, dPhi, Phi = RHS.potentials(y, k, self.cos, self.L, self.Lnu, eta)
        g = self.g_of(eta)
        tau = self.tau_of(eta)
        d = self.rhs(eta, k, y, full=True)
        dPsi = d[7] - self._dslip(eta, k, s, d, om, H)
        return (g * (s["Th"][:, 0] + Psi), g * s["Th"][:, 1],
                np.exp(-tau) * (dPhi + dPsi), g * (s["Th"][:, 2] + s["El"][:, 2]))

    # ---- algebraic first-order quadrupole inside the tc phase
    def _alg_seed(self, eta, k, y):
        tp = max(self.cos.tauprime(eta), 1e-12)
        n, o = RHS.layout(self.L, self.Lnu)
        Th1 = y[:, o["Th"] + 1]
        Th2 = 2.0 * k * Th1 / (5.0 * tp)
        y[:, o["Th"] + 2] = Th2
        y[:, o["El"] + 2] = Th2 / 9.0

    def _seed_switch(self, k, y, eta):
        tp = max(self.cos.tauprime(eta), 1e-6)
        n, o = RHS.layout(self.L, self.Lnu)
        Th = y[:, o["Th"]:o["Th"] + self.L + 1]
        s, H, om, slip, Psi, dPhi, Phi = RHS.potentials(y, k, self.cos, self.L, self.Lnu, eta)
        Th2 = 2.0 * k * Th[:, 1] / (5.0 * tp)
        y[:, o["Th"] + 2] = Th2
        y[:, o["El"] + 2] = Th2 / 9.0
        Rb = 3.0 * om["b"] / (4.0 * om["gamma"])
        cb2 = self.cos.cb2(eta)
        if self.tc == "first":
            Ssl = self.slip_sign * (Rb / (1.0 + Rb)) * (
                k ** 2 * ((Th[:, 0] - 2.0 * Th2) / 3.0 - cb2 * s["db"])
                + H * s["thb"]) / tp
            y[:, o["thb"]] = k * Th[:, 1] - Ssl
        else:
            y[:, o["thb"]] = k * Th[:, 1] + (k ** 2 / tp) * (Th[:, 0] / 3.0 + Phi)
        if self.L >= 3:
            y[:, o["Th"] + 3:o["Th"] + self.L + 1] = 0.0
            y[:, o["El"] + 3:o["El"] + self.L + 1] = 0.0

    def integrate(self, k, eta_start, eta_stop, eta_late, phase2=False, phase1_res=None):
        L, Lnu = self.L, self.Lnu
        n, o = RHS.layout(L, Lnu)
        if phase1_res is None:
            y = RHS.init_state(k, self.cos, L, Lnu, eta_start=eta_start)
            eta = eta_start
            phase = "tc" if eta < self.eta_tc else "full"
            if phase == "tc":
                self._alg_seed(eta, k, y)
            los = dict(eta=[], S0=[], S1=[], S2=[], SE=[])
            nstep = 0
            last_store = -1e9
            while eta < eta_stop - 1e-9:
                dt = min(self.dtmax, 0.1 * 2.0 * np.pi / np.max(k))
                if phase == "full":
                    tp = max(self.cos.tauprime(eta), 1e-6)
                    om_ = self.cos.omega(eta)
                    Rloc = max(3.0 * om_["b"] / (4.0 * om_["gamma"]), 1e-12)
                    dt = min(dt, self.cfl / (tp * (1.0 + 1.0 / Rloc)))
                dt = min(dt, eta_stop - eta)
                full = (phase == "full")
                k1 = self.rhs_packed(eta, k, y, full=full)
                k2 = self.rhs_packed(eta + dt / 2, k, y + dt / 2 * k1, full=full)
                k3 = self.rhs_packed(eta + dt / 2, k, y + dt / 2 * k2, full=full)
                k4 = self.rhs_packed(eta + dt, k, y + dt * k3, full=full)
                y = y + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
                eta += dt
                nstep += 1
                if phase == "tc":
                    self._alg_seed(eta, k, y)
                    if eta >= self.eta_tc:
                        phase = "full"
                        self._seed_switch(k, y, eta)
                do_store = self._step_ok(eta, (eta - last_store) > 60.0, self.eta_rec)
                if do_store:
                    S0, S1, S2, SE = self.sources(eta, k, y)
                    los["eta"].append(eta)
                    los["S0"].append(S0)
                    los["S1"].append(S1)
                    los["S2"].append(S2)
                    los["SE"].append(SE)
                    last_store = eta
            res = dict(y=y, los=los, nstep=nstep, eta=eta)
            if not phase2:
                return res
        else:
            res = phase1_res
            y, eta = res["y"], res["eta"]
            los = res["los"]
        self.algebraic_phi = True
        m = k < K_SPLIT
        if not np.any(m):
            return res
        dt = 5.0
        last_store = eta - 1e9
        nstep = res["nstep"]
        while eta < eta_stop - 1e-9:
            dtl = min(dt, eta_stop - eta)
            iPhi = RHS.layout(self.L, self.Lnu)[1]["Phi"]
            HA = self.bg.H_of_eta(eta)
            alg = k ** 2 > 10.0 * HA ** 2
            if np.any(alg):
                sA, HA2, omA, slipA, PsiA, dPA, PhiA = RHS.potentials(y, k, self.cos, self.L,
                                                                     self.Lnu, eta)
                dsumA = (omA["gamma"] * 4.0 * sA["Th"][:, 0] + omA["nu"] * 4.0 * sA["Nu"][:, 0]
                         + omA["b"] * sA["db"] + omA["c"] * sA["dc"])
                wthA = ((4.0 / 3.0) * omA["gamma"] * (k * sA["Th"][:, 1])
                        + (4.0 / 3.0) * omA["nu"] * (k * sA["Nu"][:, 1])
                        + omA["b"] * sA["thb"] + omA["c"] * sA["thc"])
                Phi_alg = -1.5 * HA2 ** 2 * (dsumA + 3.0 * HA2 * wthA / k ** 2) / k ** 2
                y[alg, iPhi] = Phi_alg[alg]
            k1 = self.rhs_packed(eta, k, y, full=True)
            k2 = self.rhs_packed(eta + dtl / 2, k, y + dtl / 2 * k1, full=True)
            k3 = self.rhs_packed(eta + dtl / 2, k, y + dtl / 2 * k2, full=True)
            k4 = self.rhs_packed(eta + dtl, k, y + dtl * k3, full=True)
            ynew = y + dtl / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
            ynew[~m] = y[~m]
            y = ynew
            eta += dtl
            nstep += 1
            if eta - last_store > 40.0 or eta >= eta_stop - 1e-9:
                S0, S1, S2, SE = self.sources(eta, k, y)
                los["eta"].append(eta)
                los["S0"].append(S0)
                los["S1"].append(S1)
                los["S2"].append(S2)
                los["SE"].append(SE)
                last_store = eta
        res.update(y=y, los=los, nstep=nstep, eta=eta)
        return res


def run_one(nmax, lmax, tcl, dtmax, tag, lnu=20, drag="mc", tc="first", slip_sign=1.0,
            cfl=0.25, mutate="none", no_tc=False, rec_override=None, verbose=True):
    """Mirror of the reference run_one, with the scheme selectable."""
    t0 = time.time()
    bg = R.Background(R.load_params())
    rec = R.solve_recombination(bg)
    if rec_override is not None:
        rec = rec_override
    k = S.k_grid(nmax)
    sol = SolverTC(bg, rec, lmax, lnu, tcl, dtmax, drag=drag, tc=tc, slip_sign=slip_sign,
                   cfl=cfl, mutate=mutate, no_tc=no_tc, store="auto")
    eta_start = 0.01 / np.max(k)
    res1 = sol.integrate(k, eta_start, sol.eta_late, sol.eta_late)
    res = sol.integrate(k, eta_start, bg.eta0, sol.eta_late, phase2=True, phase1_res=res1)
    pr = R.load_params()
    As = float(np.exp(pr["lnA"]) * 1e-10)
    clT, clTE, clE, DT, DE = S.project_TT_TE_EE(k, res["los"], lmax, As, pr["ns"], eta0=bg.eta0)
    Dpk = np.arange(lmax + 1) * (np.arange(lmax + 1) + 1.0) * clT / (2.0 * np.pi)
    mwin = (np.arange(lmax + 1) >= 150) & (np.arange(lmax + 1) <= 300)
    l_peak = int(np.argmax(np.where(mwin, Dpk, -1e300))) if np.any(mwin) else 0
    out = dict(lane="QW5_TC_SWITCH", tag=tag, nmax=nmax, lmax=lmax, tcl=tcl, dtmax=dtmax,
               lnu=lnu, drag=drag, tc=tc, slip_sign=slip_sign, cfl=cfl, mutate=mutate,
               no_tc=bool(no_tc), nstep=res["nstep"], wall=time.time() - t0,
               z_rec=rec["z_rec"], rs=rec["rs"], lA=rec["lA"], eta_rec=rec["eta_rec"],
               l_peak=l_peak, tcl_eta=sol.eta_tc, eta0=bg.eta0,
               k=k.tolist(), l=np.arange(2, lmax + 1).tolist(),
               TT=clT[2:].tolist(), TE=clTE[2:].tolist(), EE=clE[2:].tolist())
    if verbose:
        print(f"[{tag}] Nk={nmax} L={lmax} tcl={tcl} dt={dtmax} drag={drag} tc={tc} "
              f"cfl={cfl} no_tc={no_tc} steps={res['nstep']} wall={out['wall']:.1f}s "
              f"l_peak={l_peak} eta_tc={sol.eta_tc:.2f}", flush=True)
    with open(os.path.join(HERE, f"qw5_tc_{tag}.json"), "w") as f:
        json.dump(out, f)
    return out


def load_run(tag):
    with open(os.path.join(HERE, f"qw5_tc_{tag}.json")) as f:
        return json.load(f)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
