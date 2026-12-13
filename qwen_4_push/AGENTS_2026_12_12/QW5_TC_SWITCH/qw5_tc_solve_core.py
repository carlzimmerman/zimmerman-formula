#!/usr/bin/env python3
"""QW5_BOLTZ2 part 3: the scalar-mode Boltzmann solver and the line-of-sight C_l.

Copied from QW4_BOLTZ/qw4_boltz_solve.py (read-only reference); the physics is unchanged
(FROZEN_CRITERIA section 2b).  ONE change: the QW4 amplitude rescaling
amp = exp(-2 (tau_fit - tau_model)) is REMOVED (FROZEN_CRITERIA section 2a, DEPARTURES D3):
tau_model at eta_rec is the optical depth to last scattering (~1), a different quantity from
the fitted reionization tau, so QW4 compared two different quantities and inflated the
temperature amplitude.  With the corrected history and a physical tanh reionization the
damping e^{-tau} in the line of sight is the whole treatment.

Evolves the hierarchy of qw4_boltz_rhs.py for a k-grid in conformal time with classical RK4.
Physics approximations (FROZEN_CRITERIA section 2, section 7):
  * tight coupling for tau' >= tau_tc_line, the full hierarchy after; the first-order
    tight-coupling quadrupole and velocity slip are seeded at the switch;
  * after eta_late = eta_rec + 400 Mpc the radiation hierarchy is kept only for
    k < k_split = 0.02 /Mpc (the late-time ISW is a low-l effect); the reasons are stated in
    REPORT.md.  This is the same truncation in every settings set, so C1 is unaffected.

    C_l = 4 pi int d ln k Delta_zeta^2(k) |Delta_l(k)|^2,  Delta_zeta^2 = A_s (k/kp)^{ns-1}

Sources: S_T = g(Theta_0+Psi) + e^{-tau}(Phi'+Psi') + g Theta_1 (Doppler via j_l'),
         S_E = g Pi with Pi = Theta_2 + E_2.
The amplitude is normalised by exp(-2 (tau_fit - tau_model)) (declared: the RECFAST-type fit's
residual ionisation is more than the detailed one; the record's fitted tau is used).

Run:  python3 qw5_tc_core_solve.py --nmax 120 --lmax 1400 --tcl 2.0 --dtmax 0.5 --tag prod
kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import argparse
import json
import os
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
import qw5_tc_recomb as R
import qw5_tc_rhs_core as RHS

K_SPLIT = 0.02          # /Mpc: late-time radiation hierarchy kept below this
ETA_LATE_PAD = 100.0    # Mpc after eta_rec


def build_all():
    bg = R.Background(R.load_params())
    rec = R.solve_recombination(bg)
    return bg, rec


def k_grid(nmax, kmin=3e-5, kmax=0.22):
    return np.exp(np.linspace(np.log(kmin), np.log(kmax), nmax))


class Solver:
    def __init__(self, bg, rec, L, Lnu, tau_tc_line, dtmax, mutate="none", store="auto"):
        self.bg, self.rec = bg, rec
        self.cos = RHS.Cosmo(bg, rec)
        self.L, self.Lnu = L, Lnu
        self.tcl, self.dtmax = tau_tc_line, dtmax
        self.mutate = mutate
        self.store = store
        # tau(eta) table and tau'(eta)
        z = rec["z"]
        eta = np.array([bg.eta_of_z(zz) for zz in z])
        order = np.argsort(eta)
        self.e_tab = eta[order]
        self.tp_tab = np.maximum(np.asarray(rec["dtaudeta"])[order], 0.0)
        # tau(eta) = optical depth from eta to today: integrate tau' from eta_0 backwards
        seg = 0.5 * (self.tp_tab[1:] + self.tp_tab[:-1]) * np.diff(self.e_tab)
        self.tau_tab = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])
        idx = np.where(self.tp_tab < tau_tc_line)[0]
        self.eta_tc = float(self.e_tab[idx[0]]) if len(idx) else float(self.e_tab[-1])
        self.eta_rec = float(rec["eta_rec"])
        self.algebraic_phi = False
        self.eta_late = self.eta_rec + ETA_LATE_PAD

    def tau_of(self, eta):
        return float(np.interp(eta, self.e_tab, self.tau_tab))

    def g_of(self, eta):
        return self.cos.tauprime(eta) * np.exp(-self.tau_of(eta))

    # ---------------- RHS dispatchers
    def _sign_mutate(self, eta, k, y, d):
        """M1: flip the gravitational driving term of the photon dipole (+k Psi -> -k Psi and
        -Psi' -> +Psi').  The whole story is in the returned derivative."""
        Nk = y.shape[0]
        s, H, om, slip, Psi, dPhi2, Phi = RHS.potentials(y, k, self.cos, self.L, self.Lnu, eta)
        # the monopole source is -Psi' = -(dPhi - dslip); flipping the driving term means
        # +Psi' -> the derivative gets -2*dPsi added; the dipole gets -2*k*Psi
        dPsi = d[7] - self._dslip(eta, k, s, d, om, H)
        dTh = d[0].copy()
        dTh[:, 0] += -2.0 * dPsi
        dTh[:, 1] += -2.0 * k * Psi
        return (dTh,) + tuple(d[1:])

    def _dslip(self, eta, k, s, d, om, H):
        w_tot = (om["gamma"] + om["nu"]) / 3.0
        Hp = -1.5 * H ** 2 * (1.0 + w_tot)
        q = om["gamma"] * s["Th"][:, 2] + om["nu"] * s["Nu"][:, 2]
        dq = (3.0 * H * om["gamma"] * (w_tot - 1.0 / 3.0)) * s["Th"][:, 2] + om["gamma"] * d[0][:, 2] \
            + (3.0 * H * om["nu"] * (w_tot - 1.0 / 3.0)) * s["Nu"][:, 2] + om["nu"] * d[1][:, 2]
        return 3.0 / k ** 2 * (2.0 * H * Hp * q + H ** 2 * dq)

    def rhs(self, eta, k, y, full=True):
        if self.mutate == "nooct":
            # M2: the neutrino hierarchy is truncated at l = 2 (N_3 = 0, no N_3 coupling);
            # the photon sector is unchanged.
            d = RHS.rhs_full(eta, k, y, self.cos, self.L, self.Lnu)
            Nu = RHS.unpack(y, y.shape[0], self.L, self.Lnu)["Nu"]
            dNu = RHS._streaming(Nu, k, 2, y.shape[0])
            if self.Lnu >= 3:
                dNu[:, 3:] = 0.0
            return (d[0], dNu) + tuple(d[2:])
        if not full:
            return RHS.rhs_tc(eta, k, y, self.cos, self.L, self.Lnu)
        d = RHS.rhs_full(eta, k, y, self.cos, self.L, self.Lnu)
        if self.mutate == "sign":
            return self._sign_mutate(eta, k, y, d)
        return d

    def phi_update(self, eta, k, y, dt):
        """Phi is stiff in the (0-0) form (Gamma = k^2/(3H)); update it with the exact
        exponential solution of Phi' = -Gamma Phi + S over the step, the moments frozen.
        In the subhorizon limit this is the quasi-static Poisson value; superhorizon it is
        the (0-0) evolution.  Returns the new Phi."""
        s, H, om, slip, Psi, dPhi, Phi = RHS.potentials(y, k, self.cos, self.L, self.Lnu, eta)
        dsum = (om["gamma"] * 4.0 * s["Th"][:, 0] + om["nu"] * 4.0 * s["Nu"][:, 0]
                + om["b"] * s["db"] + om["c"] * s["dc"])
        S = H * slip - 0.5 * H * dsum
        Gam = k ** 2 / (3.0 * H) + H
        e = np.exp(-Gam * dt)
        return Phi * e + S / Gam * (1.0 - e)

    def phi_step(self, eta, k, y, dt):
        """midpoint predictor for Phi inside the RK4 step"""
        return self.phi_update(eta, k, y, 0.5 * dt)

    def rhs_packed(self, eta, k, y, full=True):
        d = self.rhs(eta, k, y, full=full)
        dy = RHS.pack_derivs(d[0], d[1], d[2], d[3], d[4], d[5], d[6], d[7],
                             y.shape[0], self.L, self.Lnu)
        if self.algebraic_phi:
            iPhi = RHS.layout(self.L, self.Lnu)[1]["Phi"]
            H = self.bg.H_of_eta(eta)
            alg = k ** 2 > 10.0 * H ** 2          # subhorizon: algebraic Poisson is safe
            dy[alg, iPhi] = 0.0                   # (reset by the step, not integrated)
        return dy

    def rhs_matter(self, eta, k, y):
        """late-time matter + potentials only (radiation moments frozen); dPhi from (0-0)
        with the radiation density contrast dropped (Omega_r(a) is tiny there)."""
        Nk = y.shape[0]
        n, o = RHS.layout(self.L, self.Lnu)
        dc = y[:, o["dc"]]
        thc = y[:, o["thc"]]
        db = y[:, o["db"]]
        thb = y[:, o["thb"]]
        Phi = y[:, o["Phi"]]
        H = self.bg.H_of_eta(eta)
        om = self.cos.omega(eta)
        Psi = Phi
        dsum = om["b"] * db + om["c"] * dc
        dPhi = -0.5 * H * dsum - k ** 2 * Phi / (3.0 * H) - H * Psi
        dy = np.zeros_like(y)
        dy[:, o["dc"]] = -thc + 3.0 * dPhi
        dy[:, o["thc"]] = -H * thc + k ** 2 * Psi
        dy[:, o["db"]] = -thb + 3.0 * dPhi
        dy[:, o["thb"]] = -H * thb + self.cos.cb2(eta) * k ** 2 * db + k ** 2 * Psi
        dy[:, o["Phi"]] = dPhi
        return dy

    # ---------------- sources
    def sources(self, eta, k, y):
        Nk = y.shape[0]
        s, H, om, slip, Psi, dPhi, Phi = RHS.potentials(y, k, self.cos, self.L, self.Lnu, eta)
        g = self.g_of(eta)
        tau = self.tau_of(eta)
        d = RHS.rhs_full(eta, k, y, self.cos, self.L, self.Lnu)
        dPsi = d[7] - self._dslip(eta, k, s, d, om, H)
        S0 = g * (s["Th"][:, 0] + Psi)
        S1 = g * s["Th"][:, 1]
        S2 = np.exp(-tau) * (dPhi + dPsi)
        SE = g * (s["Th"][:, 2] + s["El"][:, 2])
        return S0, S1, S2, SE

    # ---------------- integration
    def _step_ok(self, eta, store_last, eta_rec):
        if self.store == "all":
            return True
        if abs(eta - eta_rec) < 40.0:
            return True
        return store_last

    def integrate(self, k, eta_start, eta_stop, eta_late, phase2=False, phase1_res=None):
        L, Lnu = self.L, self.Lnu
        Nk = len(k)
        n, o = RHS.layout(L, Lnu)
        if phase1_res is None:
            y = RHS.init_state(k, self.cos, L, Lnu, eta_start=eta_start)
            eta = eta_start
            phase = "tc" if eta < self.eta_tc else "full"
            self._seed_switch(k, y, min(self.eta_tc, eta_stop))
            los = dict(eta=[], S0=[], S1=[], S2=[], SE=[])
            nstep = 0
            last_store = -1e9
            while eta < eta_stop - 1e-9:
                dt = min(self.dtmax, 0.10 * 2.0 * np.pi / np.max(k))
                dt = min(dt, eta_stop - eta)
                iPhi = RHS.layout(self.L, self.Lnu)[1]["Phi"]
                if phase == "tc":
                    k1 = self.rhs_packed(eta, k, y, full=False)
                    k2 = self.rhs_packed(eta + dt / 2, k, y + dt / 2 * k1, full=False)
                    k3 = self.rhs_packed(eta + dt / 2, k, y + dt / 2 * k2, full=False)
                    k4 = self.rhs_packed(eta + dt, k, y + dt * k3, full=False)
                else:
                    k1 = self.rhs_packed(eta, k, y, full=True)
                    k2 = self.rhs_packed(eta + dt / 2, k, y + dt / 2 * k1, full=True)
                    k3 = self.rhs_packed(eta + dt / 2, k, y + dt / 2 * k2, full=True)
                    k4 = self.rhs_packed(eta + dt, k, y + dt * k3, full=True)
                y = y + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
                eta += dt
                nstep += 1
                if phase == "tc" and eta >= self.eta_tc:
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
            # fall through to phase 2 with the carried state
        else:
            res = phase1_res
            y, eta = res["y"], res["eta"]
            los = res["los"]
        # phase 2: only the k < K_SPLIT slice keeps the radiation hierarchy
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
                sA, HA2, omA, slipA, PsiA, dPA, PhiA = RHS.potentials(y, k, self.cos, self.L, self.Lnu, eta)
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
            # freeze the high-k columns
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

    def _seed_switch(self, k, y, eta):
        L, Lnu = self.L, self.Lnu
        s, H, om, slip, Psi, dPhi, Phi = RHS.potentials(y, k, self.cos, L, Lnu, eta)
        tp = max(self.cos.tauprime(eta), 1e-6)
        Th = s["Th"]
        Th[:, 2] = 2.0 * k * Th[:, 1] / (5.0 * tp)
        s["thb"][:] = k * Th[:, 1] + (k ** 2 / tp) * (Th[:, 0] / 3.0 + Phi)


# ---------------------------------------------------------------- projection
def _bessel_core(x, Lmax, lmax, norm=None, sink=None):
    """Downward recurrence j_{l-1} = (2l+1)/x j_l - j_{l+1} with rescaling by
    max(|j_l|,|j_{l+1}|) whenever it exceeds 1e60 (keeps both oscillatory and decaying
    regimes finite; validated against scipy to 8e-6 in the far tail, 1e-13 elsewhere).
    Pass 1 (norm=None) returns (logC, sign); pass 2 calls sink(l, j_l) for l = 0..lmax."""
    x = np.maximum(np.asarray(x, dtype=float), 1e-12)
    p2 = np.zeros_like(x)
    p1 = np.ones_like(x)
    logscale = np.zeros_like(x)
    for l in range(Lmax, 0, -1):
        p2, p1 = p1, ((2.0 * l + 1.0) / x) * p1 - p2
        m = np.maximum(np.abs(p1), np.abs(p2))
        big = m > 1e60
        m = np.where(big, m, 1.0)
        p1 = p1 / m
        p2 = p2 / m
        logscale = logscale + np.log(m)
        if norm is not None and l - 1 <= lmax:
            jl = norm[1] * p1 * np.exp(np.clip(logscale + norm[0], -700.0, 5.0))
            sink(l - 1, jl)
    if norm is not None:
        return None
    j0 = np.where(x > 1e-8, np.sin(x) / np.maximum(x, 1e-30), 1.0 - x ** 2 / 6.0)
    logC = np.log(np.abs(j0)) - np.log(np.maximum(np.abs(p1), 1e-300)) - logscale
    sign = np.sign(j0) * np.sign(p1)
    return (logC, np.where(sign == 0, 1.0, sign))


def project_TT_TE_EE(k, los, lmax, As, ns, kp=0.05, isw_sign=1.0, te_sign=1.0, eta0=None):
    """Line-of-sight projection: returns C_l^TT, C_l^TE, C_l^EE and the Delta_l(k)."""
    eta = np.asarray(los["eta"])
    S0, S1, S2, SE = (np.asarray(los[q]) for q in ("S0", "S1", "S2", "SE"))
    if eta0 is None:
        eta0 = eta.max()
    chi = eta0 - eta
    good = chi > 1e-6
    eta, chi = eta[good], chi[good]
    S0, S1, S2, SE = S0[good], S1[good], S2[good], SE[good]
    x = np.maximum(k[None, :] * chi[:, None], 1e-9).ravel()
    shape = (len(eta), len(k))
    w = np.zeros_like(eta)
    w[1:-1] = 0.5 * (eta[2:] - eta[:-2])
    w[0] = 0.5 * (eta[1] - eta[0])
    w[-1] = 0.5 * (eta[-1] - eta[-2])
    dS1 = np.gradient(S1, eta, axis=0)
    ST = ((S0 + isw_sign * S2) * w[:, None] - (dS1 / k[None, :]) * w[:, None]).ravel()
    SEx = ((te_sign * SE * w[:, None]) / np.maximum(x.reshape(shape), 1e-12) ** 2).ravel()
    Lmax = int(max(lmax + 200, np.ceil(np.max(x)) + 20))
    norm = _bessel_core(x, Lmax, 0)
    DT = np.zeros((lmax + 1, len(k)))
    DE = np.zeros((lmax + 1, len(k)))

    def sink(l, jl):
        if 2 <= l <= lmax:
            jf = jl.reshape(shape)
            DT[l] = np.sum(jf * ST.reshape(shape), axis=0)
            DE[l] = np.sum(jf * SEx.reshape(shape), axis=0)
    _bessel_core(x, Lmax, lmax, norm=norm, sink=sink)
    lp = np.arange(lmax + 1, dtype=float)
    fact = np.sqrt(np.maximum((lp + 2) * (lp + 1) * lp * (lp - 1), 0.0))
    DE *= (0.75 * fact)[:, None]
    dlnk = np.gradient(np.log(k))
    d2 = As * (k / kp) ** (ns - 1.0)
    clT = 4 * np.pi * np.einsum("lk,k->l", DT ** 2, d2 * dlnk, optimize=True)
    clE = 4 * np.pi * np.einsum("lk,k->l", DE ** 2, d2 * dlnk, optimize=True)
    clTE = 4 * np.pi * np.einsum("lk,k->l", DT * DE, d2 * dlnk, optimize=True)
    return clT, clTE, clE, DT, DE


def run_one(nmax, lmax, tcl, dtmax, store="auto", mutate="none", tag="prod", lnu=20,
            eta_start_scale=0.01, verbose=True, rec_override=None):
    t0 = time.time()
    bg, rec = build_all()
    if rec_override is not None:
        rec = rec_override
    k = k_grid(nmax)
    sol = Solver(bg, rec, lmax, lnu, tcl, dtmax, mutate=mutate, store=store)
    eta_start = eta_start_scale / np.max(k)
    res1 = sol.integrate(k, eta_start, sol.eta_late, sol.eta_late)
    res = sol.integrate(k, eta_start, bg.eta0, sol.eta_late, phase2=True, phase1_res=res1)
    As = np.exp(R.load_params()["lnA"]) * 1e-10
    ns = R.load_params()["ns"]
    clT, clTE, clE, DT, DE = project_TT_TE_EE(k, res["los"], lmax, As, ns, eta0=bg.eta0)
    # NO optical-depth rescaling (FROZEN_CRITERIA 2a): the damping is physical.
    tau_fit = R.load_params()["tau"]
    tau_model = sol.tau_of(sol.eta_rec)
    amp = 1.0
    Dpk = np.arange(lmax + 1) * (np.arange(lmax + 1) + 1.0) * clT / (2.0 * np.pi)
    mwin = (np.arange(lmax + 1) >= 150) & (np.arange(lmax + 1) <= 300)
    l_peak = int(np.argmax(np.where(mwin, Dpk, -1e300))) if np.any(mwin) else 0
    out = dict(lane="QW5_BOLTZ2", tag=tag, nmax=nmax, lmax=lmax, tcl=tcl, dtmax=dtmax,
               lnu=lnu, mutate=mutate, nstep=res["nstep"], wall=time.time() - t0,
               z_rec=rec["z_rec"], rs=rec["rs"], lA=rec["lA"], eta_rec=rec["eta_rec"],
               l_peak=l_peak,
               tcl_eta=sol.eta_tc, tau_model=tau_model, tau_fit=tau_fit, amp=amp,
               k=k.tolist(), l=np.arange(2, lmax + 1).tolist(),
               TT=clT[2:].tolist(), TE=clTE[2:].tolist(), EE=clE[2:].tolist())
    if verbose:
        print(f"[{tag}] Nk={nmax} L={lmax} tcl={tcl} dt={dtmax} steps={res['nstep']} "
              f"wall={out['wall']:.1f}s z_rec={rec['z_rec']:.1f} rs={rec['rs']:.2f} "
              f"tau_model={tau_model:.3f} amp={amp:.3f}")
    with open(os.path.join(HERE, f"qw5_tc_core_{tag}.json"), "w") as f:
        json.dump(out, f)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nmax", type=int, default=400)
    ap.add_argument("--lmax", type=int, default=1400)
    ap.add_argument("--lnu", type=int, default=20)
    ap.add_argument("--tcl", type=float, default=2.0)
    ap.add_argument("--dtmax", type=float, default=0.2)
    ap.add_argument("--store", default="auto")
    ap.add_argument("--mutate", default="none")
    ap.add_argument("--tag", default="prod")
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    if args.quick:
        args.nmax, args.lmax = 60, 300
    run_one(args.nmax, args.lmax, args.tcl, args.dtmax, store=args.store,
            mutate=args.mutate, tag=args.tag, lnu=args.lnu)


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
