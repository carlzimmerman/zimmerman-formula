#!/usr/bin/env python3
"""QW5_TC_SWITCH rhs core (copied verbatim from QW5_BOLTZ2 part 2; the reference engine): every right-hand side, written out, plus the Lean CDM reductions.

Copied verbatim from QW4_BOLTZ/qw4_boltz_rhs.py (read-only reference) so this lane is
self-contained and rerunnable; the physics is unchanged and FROZEN_CRITERIA section 2b fixes it.

State layout for one k (arrays are (Nk, ...) so a whole k-grid is one state):
    Th  : (Nk, Lp1)   photon Theta_0 .. Theta_L
    El  : (Nk, Lp1)   E-mode E_0 .. E_L
    Nu  : (Nk, Lnp1)  neutrino N_0 .. N_Lnu
    dc, thc, db, thb : (Nk,)   CDM and baryon density contrasts and theta = k v
    Phi : (Nk,)       the (0-0)-evolved potential; Psi is algebraic (slip)
Conformal Newtonian gauge, qw4_boltz_einstein.py:
    Psi = Phi - 3 H^2 (Om_g Th_2 + Om_nu N_2)/k^2                            (used)
    Phi' = -(1/2) H sum_i Om_i delta_i - k^2 Phi/(3H) - H Psi                (used, 0-0)
    k^2 (Phi' + H Psi) = (3/2) H^2 sum_i Om_i (1+w_i) theta_i / k^2          (checked, K3)
Photon hierarchy (Ma & Bertschinger 1995; FROZEN_CRITERIA section 2):
    Th_0' = -k Th_1 - Psi'
    Th_1' = k(Th_0 - 2 Th_2)/3 + k Psi + tau'(Th_1 - v_b)
    Th_2' = 2k(Th_1 - 3 Th_3)/5 - tau' Th_2 + tau' Pi/10
    Th_l' = k[l Th_{l-1} - (l+1) Th_{l+1}]/(2l+1) - tau' Th_l        (l >= 3)
    Pi = Th_2 + E_2;  E_0' = -k E_1 - Psi' + tau' sqrt(6) Pi,
    E_1' = k(E_0 - 2 E_2)/3 + k Psi,  E_2' = 2k(E_1 - 3 E_3)/5 - tau' E_2 + tau' Pi/10,
    E_l' = k[l E_{l-1} - (l+1) E_{l+1}]/(2l+1) - tau' E_l.
Neutrinos: same streaming, tau' = 0.  CDM/baryons as printed in the code.
Tight coupling (used for tau' >= tau_tc_line): delta_g' = -(4/3) theta + 4 Phi',
delta_b' = -theta + 3 Phi', (1+R) theta' = k^2 delta_g/4 + k^2 Psi (1+R) - R H theta
+ R c_b^2 k^2 delta_b;  Theta_l = 0 (l>=2), E_l = 0.

Also: the Lean DRV1 closed forms (Perturb.lean dDelta/dTheta, Hierarchy.lean
hierDelta/hierTheta/hierRHS) and the reduction checks L4a-L4e at 1e-12.

Run:  python3 qw5_boltz2_rhs.py [--dump]   (writes qw5_tc_rhs_core.out)
kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RNG_SEED = 20261211


def layout(L, Lnu):
    n = (L + 1) + (L + 1) + (Lnu + 1) + 4 + 1
    off = dict(Th=0, El=L + 1, Nu=2 * (L + 1), dc=2 * (L + 1) + (Lnu + 1),
               thc=2 * (L + 1) + (Lnu + 1) + 1, db=2 * (L + 1) + (Lnu + 1) + 2,
               thb=2 * (L + 1) + (Lnu + 1) + 3, Phi=2 * (L + 1) + (Lnu + 1) + 4)
    return n, off


def unpack(y, Nk, L, Lnu):
    n, o = layout(L, Lnu)
    return dict(Th=y[:, o["Th"]:o["Th"] + L + 1], El=y[:, o["El"]:o["El"] + L + 1],
                Nu=y[:, o["Nu"]:o["Nu"] + Lnu + 1], dc=y[:, o["dc"]], thc=y[:, o["thc"]],
                db=y[:, o["db"]], thb=y[:, o["thb"]], Phi=y[:, o["Phi"]])


# ---------------------------------------------------------------- Lean DRV1 closed forms
def dDelta(w, cs2, eps, H, theta, phid, delta, Q):
    return -(1.0 + w) * (theta - 3.0 * phid) - 3.0 * H * (cs2 - w) * delta + eps * Q


def dTheta(w, cs2, eps, H, k, theta, delta, psi, Q):
    return -H * (1.0 - 3.0 * w) * theta + cs2 / (1.0 + w) * k ** 2 * delta + k ** 2 * psi + eps * Q


def hierDelta(v, k, theta, phid, m1):
    return -theta + 3.0 * phid - v * k * m1


def hierTheta(v, k, H, theta, psi, delta, m2):
    return -H * theta + k ** 2 * psi + v ** 2 * k ** 2 * (delta / 3.0 - m2)


def hierRHS(v, k, lmax, m, l):
    mlp1 = m(l + 1) if l + 1 <= lmax else 0.0
    return v * k / (2.0 * l + 1.0) * (l * m(l - 1) - (l + 1.0) * mlp1)


def cdm_rhs(H, k, theta, phid, delta, psi):
    return -theta + 3.0 * phid, -H * theta + k ** 2 * psi


def lean_reduction_checks(n=4096, seed=RNG_SEED):
    rng = np.random.default_rng(seed)
    H = rng.uniform(1e-6, 1e-2, n)
    k = 10.0 ** rng.uniform(-4, 0.5, n)
    theta, phid = rng.normal(0, 1e-3, n), rng.normal(0, 1e-3, n)
    delta, psi, Q = rng.normal(0, 1e-2, n), rng.normal(0, 1e-3, n), rng.normal(0, 1e-3, n)
    m1, m2 = rng.normal(0, 1e-3, n), rng.normal(0, 1e-3, n)

    def rel(a, b):
        return float(np.max(np.abs(a - b) / np.maximum(np.abs(a) + np.abs(b), 1e-300)))

    r_a = max(np.max(np.abs(dDelta(0, 0, 0, H, theta, phid, delta, Q) - (-theta + 3 * phid))),
              np.max(np.abs(dTheta(0, 0, 0, H, k, theta, delta, psi, Q) - (-H * theta + k ** 2 * psi))))
    r_b = max(np.max(np.abs(hierDelta(0, k, theta, phid, m1) - dDelta(0, 0, 0, H, theta, phid, delta, Q))),
              np.max(np.abs(hierTheta(0, k, H, theta, psi, delta, m2) - dTheta(0, 0, 0, H, k, theta, delta, psi, Q))))
    r_c = 0.0
    for lmax in (2, 3, 7, 12):
        mv = rng.normal(0, 1e-3, 32)

        def mfun(l, mv=mv):
            return float(mv[l]) if 0 <= l < 32 else 0.0
        for l in range(2, lmax + 1):
            r_c = max(r_c, float(np.max(np.abs(hierRHS(0.0, k, lmax, mfun, l)))))
    d0, t0 = cdm_rhs(H, k, theta, phid, delta, psi)
    r_d = max(rel(d0, dDelta(0, 0, 0, H, theta, phid, delta, Q)),
              rel(t0, dTheta(0, 0, 0, H, k, theta, delta, psi, Q)))
    hD = hierDelta(0.1, k, theta, phid, m1)
    hT = hierTheta(0.1, k, H, theta, psi, delta, m2)
    r_e = max(float(np.max(np.abs(hD - dDelta(0, 0, 0, H, theta, phid, delta, Q)) / np.maximum(np.abs(hD), 1e-300))),
              float(np.max(np.abs(hT - dTheta(0, 0, 0, H, k, theta, delta, psi, Q)) / np.maximum(np.abs(hT), 1e-300))))
    return dict(seed=seed, n=n,
                L4a=dict(val=float(r_a), thr=1e-12, pass_=bool(r_a <= 1e-12)),
                L4b=dict(val=float(r_b), thr=1e-12, pass_=bool(r_b <= 1e-12)),
                L4c=dict(val=float(r_c), thr=1e-12, pass_=bool(r_c <= 1e-12)),
                L4d=dict(val=float(r_d), thr=1e-12, pass_=bool(r_d <= 1e-12)),
                L4e=dict(val=float(r_e), thr=1e-12, must_fail=True,
                         fails_as_predicted=bool(r_e > 1e-12)))


# ---------------------------------------------------------------- cosmology at one eta
class Cosmo:
    def __init__(self, bg, rec):
        self.bg = bg
        self.rec = rec
        z = rec["z"]
        eta = np.array([bg.eta_of_z(zz) for zz in z])
        order = np.argsort(eta)
        self.eta_tab = eta[order]
        self.dtaudeta_tab = np.maximum(np.asarray(rec["dtaudeta"])[order], 0.0)
        self.z_tab = z[order]
        self.xe_tab = np.asarray(rec["xe"])[order]
        self.Tm_tab = np.asarray(rec["Tm"])[order]

    def tauprime(self, eta):
        return float(np.interp(eta, self.eta_tab, self.dtaudeta_tab))

    def z_of_eta(self, eta):
        return float(self.bg.z_of_eta(eta))

    def omega(self, eta):
        return self.bg.rho_frac(self.bg.a_of_eta(eta))

    def cb2(self, eta):
        z = self.z_of_eta(eta)
        Tm = float(np.interp(z, self.z_tab, self.Tm_tab))
        return 1.380649e-23 * max(Tm, 0.0) / (1.6735575e-27 * 2.99792458e8 ** 2)


def _streaming(F, k, L, Nk):
    """k[l F_{l-1} - (l+1) F_{l+1}]/(2l+1) for l>=2, and the l=0,1 recursions."""
    l = np.arange(L + 1, dtype=float)
    d = np.zeros_like(F)
    d[:, 0] = -k * F[:, 1]
    d[:, 1] = k * (F[:, 0] - 2.0 * F[:, 2]) / 3.0
    if L >= 2:
        up = np.concatenate([F[:, 3:], np.zeros((Nk, 1))], axis=1)
        d[:, 2] = k * (2.0 * F[:, 1] - 3.0 * up[:, 0]) / 5.0
        if L >= 3:
            d[:, 3:] = k[:, None] * ((l[3:] * F[:, 2:-1] - (l[3:] + 1.0) * up[:, 1:])
                                     / (2.0 * l[3:] + 1.0))
    return d


def potentials(y, k, cos, L, Lnu, eta):
    """Metric potentials and their derivatives, algebraic in the moments:
       k^2 Phi = -(3/2) H^2 sum_i Omega_i [delta_i + 3 H (1+w_i) theta_i / k^2]     (0-0, used)
       Psi     = Phi - 3 H^2 (Omega_g Th_2 + Omega_nu N_2)/k^2                     (slip, used)
       Phi'    = -H Psi + (3/2) H^2 sum_i Omega_i (1+w_i) theta_i / k^2            (0-i, used)
    The two must satisfy Phi' = dPhi/deta; that residual is the solver's check K3."""
    s = unpack(y, y.shape[0], L, Lnu)
    H = cos.bg.H_of_eta(eta)
    om = cos.omega(eta)
    k2 = k ** 2
    Th, Nu = s["Th"], s["Nu"]
    slip = -3.0 * H ** 2 * (om["gamma"] * Th[:, 2] + om["nu"] * Nu[:, 2]) / k2
    theta_g = k * Th[:, 1]
    theta_nu = k * Nu[:, 1]
    dsum = om["gamma"] * 4.0 * Th[:, 0] + om["nu"] * 4.0 * Nu[:, 0] \
        + om["b"] * s["db"] + om["c"] * s["dc"]
    wtheta = ((4.0 / 3.0) * om["gamma"] * theta_g + (4.0 / 3.0) * om["nu"] * theta_nu
              + om["b"] * s["thb"] + om["c"] * s["thc"])
    Phi = s["Phi"]                      # carried in the state, evolved with the (0-0)
    Psi = Phi - slip
    dPhi = -0.5 * H * dsum - k2 * Phi / (3.0 * H) - H * Psi
    return s, H, om, slip, Psi, dPhi, Phi


def rhs_full(eta, k, y, cos, L, Lnu):
    """Full hierarchy derivatives (post tight coupling)."""
    Nk = y.shape[0]
    s, H, om, slip, Psi, dPhi, Phi = potentials(y, k, cos, L, Lnu, eta)
    Th, El, Nu = s["Th"], s["El"], s["Nu"]
    tp = cos.tauprime(eta)
    Pi = Th[:, 2] + El[:, 2]
    # --- moment derivatives (needed for Psi' before the monopole equation)
    dTh = _streaming(Th, k, L, Nk)
    dNu = _streaming(Nu, k, Lnu, Nk)
    dEl = _streaming(El, k, L, Nk)
    dTh[:, 1] += k * Psi + tp * (Th[:, 1] - s["thb"] / k)
    dTh[:, 2] += -tp * Th[:, 2] + tp * Pi / 10.0
    if L >= 3:
        dTh[:, 3:] += -tp * Th[:, 3:]
    dEl[:, 0] += tp * np.sqrt(6.0) * Pi
    dEl[:, 1] += k * Psi
    dEl[:, 2] += -tp * El[:, 2] + tp * Pi / 10.0
    if L >= 3:
        dEl[:, 3:] += -tp * El[:, 3:]
    # --- Psi' = Phi' - slip'  (slip = 3H^2 q/k^2, q = Om_g Th_2 + Om_nu N_2)
    w_tot = (om["gamma"] + om["nu"]) / 3.0
    Hp = -1.5 * H ** 2 * (1.0 + w_tot)
    q = om["gamma"] * Th[:, 2] + om["nu"] * Nu[:, 2]
    dq = (3.0 * H * om["gamma"] * (w_tot - 1.0 / 3.0)) * Th[:, 2] + om["gamma"] * dTh[:, 2] \
        + (3.0 * H * om["nu"] * (w_tot - 1.0 / 3.0)) * Nu[:, 2] + om["nu"] * dNu[:, 2]
    dslip = 3.0 / k ** 2 * (2.0 * H * Hp * q + H ** 2 * dq)
    dPsi = dPhi - dslip
    dTh[:, 0] += -dPsi
    # --- matter
    ddc = -s["thc"] + 3.0 * dPhi
    dthc = -H * s["thc"] + k ** 2 * Psi
    ddb = -s["thb"] + 3.0 * dPhi
    R = 3.0 * om["b"] / (4.0 * om["gamma"])
    dthb = (-H * s["thb"] + cos.cb2(eta) * k ** 2 * s["db"] + k ** 2 * Psi
            + (tp / R) * (k * Th[:, 1] - s["thb"]))
    return dTh, dNu, dEl, ddc, dthc, ddb, dthb, dPhi


def rhs_tc(eta, k, y, cos, L, Lnu):
    """Tight-coupling derivatives: photon-baryon single fluid, Theta_l = 0 (l>=2), E = 0."""
    Nk = y.shape[0]
    s, H, om, slip, Psi, dPhi, Phi = potentials(y, k, cos, L, Lnu, eta)
    Th, Nu = s["Th"], s["Nu"]
    k2 = k ** 2
    tp = 0.0
    dNu = _streaming(Nu, k, Lnu, Nk)
    theta = k * Th[:, 1]
    R = 3.0 * om["b"] / (4.0 * om["gamma"])
    dTh = np.zeros_like(Th)
    dTh[:, 0] = -0.25 * 1.0 * (4.0 / 3.0) * theta * 0.25 * 4.0  # placeholder, replaced below
    # delta_gamma = 4 Th_0 ; delta_gamma' = -(4/3) theta + 4 Phi'  -> Th_0' = -(1/3)theta + Phi'
    dTh[:, 0] = -theta / 3.0 + dPhi
    dTh[:, 1] = (k2 * (4.0 * Th[:, 0]) / 4.0 + k2 * Psi * (1.0 + R)
                 - R * H * theta + R * cos.cb2(eta) * k2 * s["db"]) / (k * (1.0 + R))
    ddc = -s["thc"] + 3.0 * dPhi
    dthc = -H * s["thc"] + k2 * Psi
    ddb = -theta + 3.0 * dPhi
    # baryon theta' is the common theta' (same as the photon fluid); thb is slaved to theta
    dthb = np.zeros_like(s["thb"])
    return dTh, dNu, np.zeros_like(s["El"]), ddc, dthc, ddb, dthb, dPhi


def pack_derivs(dTh, dNu, dEl, ddc, dthc, ddb, dthb, dPhi, Nk, L, Lnu):
    n, o = layout(L, Lnu)
    dy = np.zeros((Nk, n))
    dy[:, o["Th"]:o["Th"] + L + 1] = dTh
    dy[:, o["El"]:o["El"] + L + 1] = dEl
    dy[:, o["Nu"]:o["Nu"] + Lnu + 1] = dNu
    dy[:, o["dc"]] = ddc
    dy[:, o["thc"]] = dthc
    dy[:, o["db"]] = ddb
    dy[:, o["thb"]] = dthb
    dy[:, o["Phi"]] = dPhi
    return dy


def init_state(k, cos, L, Lnu, zeta=1.0, eta_start=0.01):
    Nk = len(k)
    n, o = layout(L, Lnu)
    y = np.zeros((Nk, n))
    Phi0 = -2.0 / 3.0 * zeta
    H0 = cos.bg.H_of_eta(eta_start)
    y[:, o["Th"]] = -Phi0 / 2.0
    y[:, o["Nu"]] = -Phi0 / 2.0
    y[:, o["Th"] + 1] = k * Phi0 / (2.0 * H0)
    y[:, o["Nu"] + 1] = k * Phi0 / (2.0 * H0)
    y[:, o["dc"]] = -1.5 * Phi0
    y[:, o["db"]] = -1.5 * Phi0
    y[:, o["thc"]] = k ** 2 * Phi0 / (2.0 * H0)
    y[:, o["thb"]] = k ** 2 * Phi0 / (2.0 * H0)
    y[:, o["Phi"]] = Phi0
    return y


def main():
    out = []

    def P(s=""):
        print(s, flush=True)
        out.append(s)
    res = lean_reduction_checks()
    P("QW4_BOLTZ RHS: the Lean DRV1 CDM reductions, checked on 4096 random points "
      f"(seed {res['seed']})")
    P("")
    for key in ("L4a", "L4b", "L4c", "L4d"):
        r = res[key]
        P(f"  {key}: max |residual| = {r['val']:.3e} against {r['thr']:.0e} -> "
          f"{'PASS' if r['pass_'] else 'FAIL'}")
    r = res["L4e"]
    P(f"  L4e (record MUTATE, v = 1/10): relative residual = {r['val']:.3e} against "
      f"{r['thr']:.0e} -> {'FAILS as predicted' if r['fails_as_predicted'] else 'DOES NOT FAIL'}")
    P("")
    if "--dump" in sys.argv:
        from qw5_boltz2_recomb import Background, load_params, solve_recombination
        bg = Background(load_params())
        rec = solve_recombination(bg)
        cos = Cosmo(bg, rec)
        k = np.array([1e-3, 1e-2, 0.05, 0.1])
        L, Lnu = 6, 4
        y = init_state(k, cos, L, Lnu)
        eta = 200.0
        dTh, dNu, dEl, ddc, dthc, ddb, dthb, dPhi = rhs_full(eta, k, y, cos, L, Lnu)
        s, H, om, slip, Psi, dPhi, Phi = potentials(y, k, cos, L, Lnu, eta)
        P("RHS dump at eta = 200 Mpc, k = [1e-3, 1e-2, 0.05, 0.1] /Mpc, adiabatic state:")
        P(f"  H = {H:.6e} /Mpc; tau' = {cos.tauprime(eta):.6e} /Mpc")
        P(f"  Psi = {np.array2string(Psi, precision=6)}")
        P(f"  slip = {np.array2string(slip, precision=6)}")
        P(f"  Phi' = {np.array2string(dPhi, precision=6)}")
        P(f"  Theta' (l=0..3) = {np.array2string(dTh[:, :4], precision=6)}")
        P(f"  neutrino' (l=0..3) = {np.array2string(dNu[:, :4], precision=6)}")
        P(f"  E' (l=0..2) = {np.array2string(dEl[:, :3], precision=6)}")
        P(f"  delta_c' = {np.array2string(ddc, precision=6)}")
        P(f"  theta_c' = {np.array2string(dthc, precision=6)}")
    P("")
    P("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P("footings never pooled; adopts nothing; changes no gate word.")
    with open(os.path.join(HERE, "qw5_tc_rhs_core.out"), "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
