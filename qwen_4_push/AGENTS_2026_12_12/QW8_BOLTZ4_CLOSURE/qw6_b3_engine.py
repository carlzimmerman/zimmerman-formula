#!/usr/bin/env python3
"""QW6_BOLTZ3_RECONCILE engine (development copy): the predecessor solver with the correction
module and the repaired projection selectable."""
import json
import os
import time

import numpy as np

import qw5_tc_recomb as R
import qw5_tc_rhs_core as RHS
import qw5_tc_solve_core as S
import qw5_tc_scheme as T
import qw6_b3_correction as C
import qw6_b3_proj as P

HERE = os.path.dirname(os.path.abspath(__file__))
K_SPLIT = 0.02
ETA_LATE_PAD = 100.0


class SolverRep(S.Solver):
    def __init__(self, bg, rec, L, Lnu, tau_tc_line, dtmax, repair="all", proj="rep",
                 cfl=0.25, n_ref=16, eta_thin=1, n_blocks=4, mutate="none"):
        super().__init__(bg, rec, L, Lnu, tau_tc_line, dtmax, store="auto")
        self.repair, self.proj, self.cfl = repair, proj, cfl
        self.n_ref, self.eta_thin, self.n_blocks, self.mutate = n_ref, eta_thin, n_blocks, mutate

    def rhs(self, eta, k, y, full=True):
        if self.repair == "none":
            if not full:
                return T.rhs_tc_scheme(eta, k, y, self.cos, self.L, self.Lnu, tc="first")
            return T.rhs_full_scheme(eta, k, y, self.cos, self.L, self.Lnu, drag="mc")
        if not full:
            return C.rhs_tc(eta, k, y, self.cos, self.L, self.Lnu, repair=self.repair,
                            mutate=self.mutate)
        d = C.rhs_full(eta, k, y, self.cos, self.L, self.Lnu, repair=self.repair,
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
            dPsi = C.rhs_full(eta, k, y, self.cos, self.L, self.Lnu, repair=self.repair,
                              mutate=self.mutate)[8]
        vf = 1.0 if self.repair == "none" else 3.0
        return (g * (s["Th"][:, 0] + Psi), vf * g * s["Th"][:, 1],
                np.exp(-tau) * (dPhi + dPsi), g * (s["Th"][:, 2] + s["El"][:, 2]))

    def _init_state(self, k, eta_start):
        y = RHS.init_state(k, self.cos, self.L, self.Lnu, eta_start=eta_start)
        if self.repair != "none":
            n, o = RHS.layout(self.L, self.Lnu)
            y[:, o["Th"] + 1] /= 3.0          # v_gamma = 3 Theta_1
            y[:, o["Nu"] + 1] /= 3.0
        return y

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
        if self.repair == "none":
            Ssl = (Rb / (1.0 + Rb)) * (
                k ** 2 * ((Th[:, 0] - 2.0 * Th2) / 3.0 - self.cos.cb2(eta) * s["db"])
                + H * s["thb"]) / tp
            y[:, o["thb"]] = k * Th[:, 1] - Ssl
        else:
            A = k ** 2 * (Th[:, 0] - 2.0 * Th2) + k ** 2 * Psi
            B = -H * s["thb"] + self.cos.cb2(eta) * k ** 2 * s["db"] + k ** 2 * Psi
            S = (Rb / (1.0 + Rb)) * (A - B) / tp
            y[:, o["thb"]] = 3.0 * k * Th[:, 1] - S
        if self.L >= 3:
            y[:, o["Th"] + 3:o["Th"] + self.L + 1] = 0.0
            y[:, o["El"] + 3:o["El"] + self.L + 1] = 0.0

    def integrate(self, k, eta_start, eta_stop, eta_late, phase2=False, phase1_res=None):
        L, Lnu = self.L, self.Lnu
        n, o = RHS.layout(L, Lnu)
        if phase1_res is None:
            y = self._init_state(k, eta_start)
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
                vf = 1.0 if self.repair == "none" else 3.0
                wthA = ((4.0 / 3.0) * omA["gamma"] * (vf * k * sA["Th"][:, 1])
                        + (4.0 / 3.0) * omA["nu"] * (vf * k * sA["Nu"][:, 1])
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


def run_one(nmax, lmax, tcl, dtmax, tag, lnu=20, repair="all", proj="rep", n_ref=16,
            eta_thin=1, cfl=0.25, bg=None, rec=None, verbose=True, quiet=False, n_blocks=4,
            mutate="none", dump_los=None, legacy_weights=False):
    t0 = time.time()
    if bg is None:
        bg = R.Background(R.load_params())
    if rec is None:
        rec = R.solve_recombination(bg)
    k = S.k_grid(nmax)
    sol = SolverRep(bg, rec, lmax, lnu, tcl, dtmax, repair=repair, proj=proj, cfl=cfl,
                    n_ref=n_ref, eta_thin=eta_thin, n_blocks=n_blocks, mutate=mutate)
    eta_start = 0.01 / np.max(k)
    res1 = sol.integrate(k, eta_start, sol.eta_late, sol.eta_late)
    res = sol.integrate(k, eta_start, bg.eta0, sol.eta_late, phase2=True, phase1_res=res1)
    pr = R.load_params()
    As = float(np.exp(pr["lnA"]) * 1e-10)
    if dump_los:
        np.savez(dump_los, eta=np.array(res["los"]["eta"]), S0=np.array(res["los"]["S0"]),
                 S1=np.array(res["los"]["S1"]), S2=np.array(res["los"]["S2"]),
                 SE=np.array(res["los"]["SE"]), k=k)
    if proj == "rep":
        clT, clTE, clE, DT, DE = P.project_TT_TE_EE(k, res["los"], lmax, As, pr["ns"],
                                                   eta0=bg.eta0, n_ref=n_ref, eta_thin=eta_thin,
                                                   n_blocks=n_blocks,
                                                   legacy_weights=legacy_weights)
    elif proj == "legacy":
        clT, clTE, clE, DT, DE = S.project_TT_TE_EE(k, res["los"], lmax, As, pr["ns"],
                                                   eta0=bg.eta0)
    else:
        clT, clTE, clE, DT, DE = P.project_TT_TE_EE(k, res["los"], lmax, As, pr["ns"],
                                                   eta0=bg.eta0, n_ref=1, eta_thin=eta_thin,
                                                   n_blocks=n_blocks, legacy=True,
                                                   legacy_weights=True)
    Dpk = np.arange(lmax + 1) * (np.arange(lmax + 1) + 1.0) * clT / (2.0 * np.pi)
    mwin = (np.arange(lmax + 1) >= 150) & (np.arange(lmax + 1) <= 300)
    l_peak = int(np.argmax(np.where(mwin, Dpk, -1e300))) if np.any(mwin) else 0
    out = dict(lane="QW6_BOLTZ3_RECONCILE", tag=tag, nmax=nmax, lmax=lmax, tcl=tcl,
               dtmax=dtmax, lnu=lnu, repair=repair, proj=proj, n_ref=n_ref, eta_thin=eta_thin,
               cfl=cfl, mutate=mutate, nstep=res["nstep"], wall=time.time() - t0,
               z_rec=rec["z_rec"], rs=rec["rs"], lA=rec["lA"], eta_rec=rec["eta_rec"],
               l_peak=l_peak, tcl_eta=sol.eta_tc, eta0=bg.eta0,
               k=k.tolist(), l=np.arange(2, lmax + 1).tolist(),
               TT=clT[2:].tolist(), TE=clTE[2:].tolist(), EE=clE[2:].tolist())
    if verbose and not quiet:
        print(f"[{tag}] Nk={nmax} L={lmax} tcl={tcl} dt={dtmax} repair={repair} proj={proj} "
              f"steps={res['nstep']} wall={out['wall']:.1f}s l_peak={l_peak}", flush=True)
    with open(os.path.join(HERE, f"qw6_b3_{tag}.json"), "w") as f:
        json.dump(out, f)
    return out

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
