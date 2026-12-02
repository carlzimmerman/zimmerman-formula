#!/usr/bin/env python3
"""XR item 5, part A -- QUMOND external-field quadrupole by direct 2-D quadrature (no PDE solve).

QUMOND: lap(phi) = div[ nu(|grad phi_N|) grad phi_N ],  phi_N = -1/r + eta_N z  (units GM = a0 = 1).
psi = phi + 1/r obeys lap(psi) = div U,  U = (nu - 1) grad phi_N - (nu_e - 1) eta_N z_hat,
so Q_zz = d_z^2 psi(0) is a closed quadrature (xr5_green). The external MOND field is
eta = nu(eta_N) eta_N; the record value 0.2748 a0/r_M is quoted at g_e/a0 = 2.479 (canonical),
read here both as the MOND field (eta = 2.479) and, for safety, as the Newtonian field.
Validation of the quadrature itself:
  V1 a test field vanishing at the origin, U_r = u(r) P2, U_th = v(r) dP2/dth, u = r e^{-1/r - r^2},
     v = e^{-1/r - r}; reference from the SOURCE form Q_zz = -(2/5) Int s(r)/r dr,
     s = (r^2 u)'/r^2 - 6 v/r (no integration by parts; 1-D mpmath quadrature).
     (A field linear at the origin, e.g. grad[r^2 P2 e^{-r^2}], is NOT a valid test of the U-form:
     its integration by parts leaves a boundary term at r = 0; the physical U is constant to
     exponential accuracy near the Sun, where the boundary term vanishes by parity.)
  V2 Newton (nu = 1) gives U = 0 -> Q_zz = 0.
  V3 QUMOND by the SOURCE form Q_zz = -Int s P2 sin(th)/r dr dth, s = div[(nu-1) grad phi_N]
     = nu'(y) G.(grad G).G/|G|, grad G = (delta - 3 rhat rhat)/r^3 (analytic), against the U-form.
Convergence: panels / nodes doubled.
"""
import json
import numpy as np
from xr_kernel import nu_minus_1, y_of_x
from xr5_green import qzz_spherical_quadrature

CLAIM_QUMOND = 0.2748


def u_t(r):
    return r * np.exp(-1 / r - r * r)


def v_t(r):
    return np.exp(-1 / r - r)


def U_test(R, z):
    r = np.sqrt(R * R + z * z)
    c, s_ = z / r, R / r
    P2 = 0.5 * (3 * c * c - 1)
    dP2 = -3 * c * s_
    Ur = u_t(r) * P2
    Uth = v_t(r) * dP2
    # r_hat = (s, c), th_hat = (c, -s) in (R, z)
    return Ur * s_ + Uth * c, Ur * c - Uth * s_


def test_reference():
    import mpmath as mp
    mp.mp.dps = 30
    u = lambda r: r * mp.exp(-1 / r - r * r)
    v = lambda r: mp.exp(-1 / r - r)
    src = lambda r: mp.diff(lambda q: q * q * u(q), r) / r**2 - 6 * v(r) / r
    return float(-mp.mpf(2) / 5 * mp.quad(lambda r: src(r) / r, [0, 0.05, 0.2, 1, 3, 10, 40]))


def qzz_source_form(eta_N, n_pan_s=60, n_s=16, n_pan_t=40, n_t=16, s_lo=np.log(1e-3), s_hi=np.log(1e5)):
    from xr5_green import gl_panels
    s_edges = np.unique(np.concatenate([np.linspace(s_lo, s_hi, n_pan_s + 1), [np.log(1 / np.sqrt(eta_N))]]))
    s, ws = gl_panels(s_edges, n_s)
    th, wt = gl_panels(np.linspace(0, np.pi, n_pan_t + 1), n_t)
    ct, st = np.cos(th), np.sin(th)
    P2 = 0.5 * (3 * ct * ct - 1)
    tot = 0.0
    for k in range(0, len(s), 400):
        r = np.exp(s[k:k + 400])[:, None]
        GR = st / r**2
        Gz = ct / r**2 + eta_N
        y = np.sqrt(GR**2 + Gz**2)
        rdotG = GR * st + Gz * ct
        GgG = (y * y - 3 * rdotG**2) / r**3
        t = np.sqrt(y)
        em = -np.expm1(-t)
        nup = -np.exp(-t) / (em * em * 2 * t)
        src = nup * GgG / y
        tot += np.sum(-src * P2 * st / r * r * ws[k:k + 400][:, None] * wt[None, :])  # dr = r ds
    return tot


def make_U_qumond(eta_N):
    nue_m1 = float(nu_minus_1(np.array([eta_N]))[0])

    def U(R, z):
        r2 = R * R + z * z
        r3 = r2 * np.sqrt(r2)
        GR = R / r3
        Gz = z / r3 + eta_N
        y = np.sqrt(GR * GR + Gz * Gz)
        f = nu_minus_1(np.maximum(y, 1e-300))
        return f * GR, f * Gz - nue_m1 * eta_N
    return U


def edges_s(lo, hi, n_pan):
    return np.linspace(lo, hi, n_pan + 1)


def qumond_qzz(eta_N, n_pan_s=60, n_s=16, n_pan_t=40, n_t=16, s_lo=np.log(1e-3), s_hi=np.log(1e5)):
    U = make_U_qumond(eta_N)
    # saddle radius 1/sqrt(eta_N) on the axis (theta = pi): add panel edges there
    s_edges = np.unique(np.concatenate([edges_s(s_lo, s_hi, n_pan_s),
                                        [np.log(1 / np.sqrt(eta_N))]]))
    th_edges = np.linspace(0, np.pi, n_pan_t + 1)
    return qzz_spherical_quadrature(U, s_edges, n_s, th_edges, n_t)


def main():
    out, checks = {}, {}
    # validation 1: test field vanishing at the origin, reference from the source form
    th_edges = np.linspace(0, np.pi, 21)
    q_test = qzz_spherical_quadrature(U_test, np.linspace(np.log(1e-2), np.log(60), 121), 12, th_edges, 12)
    q_ref = test_reference()
    print(f"V1 test field (u, v bumps): U-form Q_zz = {q_test:.12f}; source-form reference = {q_ref:.12f}")
    checks["V1_test_field"] = abs(q_test - q_ref) < 1e-9 * max(1, abs(q_ref))
    # validation 2: Newton
    q_newt = qzz_spherical_quadrature(lambda R, z: (0 * R, 0 * z), np.linspace(-5, 5, 11), 8, th_edges, 8)
    print(f"V2 Newton (nu = 1): Q_zz = {q_newt}")
    checks["V2_newton_zero"] = q_newt == 0.0

    eta_rec = 2.479
    cases = {}
    for label, eta_N in [("eta(MOND)=2.479 -> eta_N", float(y_of_x(np.array([eta_rec]))[0])),
                         ("eta_N(Newtonian)=2.479", eta_rec)]:
        vals = []
        for res in [(30, 12, 20, 12), (60, 16, 40, 16), (120, 20, 80, 20)]:
            vals.append(qumond_qzz(eta_N, *res))
        cases[label] = {"eta_N": eta_N, "qzz_by_resolution": vals}
        print(f"{label}: eta_N = {eta_N:.6f}; Q_zz at 3 resolutions = " + ", ".join(f"{v:.6f}" for v in vals)
              + f";  Q2 = 1.5 Q_zz = {1.5*vals[-1]:.6f}")
    q_main = cases["eta(MOND)=2.479 -> eta_N"]["qzz_by_resolution"]
    checks["C1_quadrature_converged"] = abs(q_main[-1] - q_main[-2]) < 1e-5
    checks["C2_record_0p2748_is_Qzz_at_MOND_field"] = abs(abs(q_main[-1]) - CLAIM_QUMOND) < 5e-4
    eN0 = cases["eta(MOND)=2.479 -> eta_N"]["eta_N"]
    q_src = [qzz_source_form(eN0, *res) for res in [(60, 16, 40, 16), (120, 24, 80, 24), (240, 24, 160, 24)]]
    print("V3 QUMOND source form at eta = 2.479 (3 resolutions): " + ", ".join(f"{v:.6f}" for v in q_src))
    checks["V3_source_form_equals_U_form"] = abs(q_src[-1] - q_main[-1]) < 2e-4
    # outer cut-off sensitivity
    eta_N = cases["eta(MOND)=2.479 -> eta_N"]["eta_N"]
    q_cut = [qumond_qzz(eta_N, s_hi=np.log(h)) for h in (1e2, 1e3, 1e4, 1e5)]
    print("outer cut-off r_max = 1e2..1e5: " + ", ".join(f"{v:.7f}" for v in q_cut))
    # inner cut-off
    q_in = [qumond_qzz(eta_N, s_lo=np.log(lo)) for lo in (3e-2, 1e-2, 1e-3)]
    print("inner cut-off r_min = 3e-2, 1e-2, 1e-3: " + ", ".join(f"{v:.7f}" for v in q_in))
    # the same at the six fields used for AQUAL, for reference (eta = MOND field)
    a0 = {"canonical": 9.36032483e-11, "alt": 1.13120354e-10}
    ref = {}
    for foot, a in a0.items():
        for ge in (1.778e-10, 2.078e-10, 2.32e-10):
            eta = ge / a
            eN = float(y_of_x(np.array([eta]))[0])
            ref[f"{foot}_{ge:.3e}"] = {"eta": eta, "eta_N": eN, "qzz_qumond": qumond_qzz(eN)}
            print(f"QUMOND {foot:9s} g_e={ge:.3e}: eta={eta:.4f} eta_N={eN:.4f}  Q_zz={ref[f'{foot}_{ge:.3e}']['qzz_qumond']:.5f}")
    for k, v in checks.items():
        print(f"{k}: {'PASS' if v else 'FAIL'}")
    out.update(dict(test_field=q_test, test_reference=q_ref, source_form=q_src, newton=q_newt, cases=cases, outer_cut=q_cut, inner_cut=q_in,
                    qumond_at_six_fields=ref, checks={k: bool(v) for k, v in checks.items()}))
    with open(__file__.replace(".py", ".json"), "w") as f:
        json.dump(out, f, indent=1)
    print("ALL PASS" if all(checks.values()) else "SOME FAIL")


if __name__ == "__main__":
    main()
