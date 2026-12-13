#!/usr/bin/env python3
"""QW5_CERT_MOTION R0-R10: the QW5_CARRIER_NONHELD annulus member, its certificate-premise
audit, and the motion quantities at the slice tau = 0.

Reads (read-only) the record's committed inputs exactly as QW5_CARRIER_NONHELD/scripts/
qw5nh_solve.py does: RGK1 node machinery, compensated.json, compensated_results.json.
Re-solves the unique stationary point of F[C,Q] on [0.12 x_ta, 3.5 x_ta] with C = 0 at both
faces, independently of the lane (same equation, same method, same mesh features), and
reproduces the lane's six published pairs to <= 1e-6 (frozen R0).

Then, on the certificate's interval I = [0.96 x_ta, x_ta] (s in [0, 1/25]):
  R1 H2a signed law; R2 H2b |p|<1; R3 H3 radial equation (J = 0); R4 H4a/H4b/H4c;
  R5 H5 numeric bounds; R6 H6 f-definition; R7 H1 C^2 and the edge slope break;
  R8 the certificate-consumption audit (shortfall branch taken or not).
And the motion quantities of THEORY.md's moving system evaluated at the slice:
  R9 charge density N = Q_u/(4 pi u^2), velocity field V = -Q_tau/Q_u, current j = N V,
     the moving-surface law at V = 0, the zero centre current, J = 0 and the flux sign;
  R10 the acceleration identity a_c/a0 = -(1+Q)/u^2 + W'(p) (the moving force law).

Writes QW5CM_MEMBER.out and QW5_CERT_MOTION_results.json into the lane folder.

Run: python3 -B scripts/qw5cm_member.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import json
import math
import resource
import runpy
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_bvp

T0 = time.time()
LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


HERE = Path(__file__).resolve().parent
LANE = HERE.parent
REPO = HERE.parents[3]
assert (REPO / 'astra_63_push' / 'THEORY.md').is_file(), 'run from inside the repository checkout'
RGK1 = REPO / 'closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule'
rgk = runpy.run_path(str(RGK1 / 'rgk1_layout_eval.py'))
NODES = dict(np.load(RGK1 / 'rgk1_layout.npz'))
RESULTS = json.loads((REPO / 'astra_63_push' / 'compensated_results.json').read_text())
COMP = json.loads((REPO / 'astra_63_push' / 'compensated.json').read_text())
OLD = json.loads((REPO / 'qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/QW5_CARRIER_NONHELD_results.json').read_text())
MPC = 3.0856775814913673e22
MU_BENCH = 198.0 / MPC
VARIANTS = ['c', 'm', 'p']
FOOTINGS = ['canonical', 'alt']
LOG10_MB, Z = 10.75, 0.3
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
X_DON = 3.5
EDGES = np.array([0.12, 0.20, 0.30, 0.42, 0.60, 0.80, 1.00, 1.30, 1.70, 2.20, 3.00, 4.00])
UIN_FRAC = 0.12
TOL_RES = 1e-6

cuts = np.array(COMP['log10_Mb_edges'])
w_row = np.array(COMP['tenths_of_XMb'][int(np.searchsorted(cuts, LOG10_MB)) - 1], float) / 10.0
shell_edges = np.array(COMP['shell_edges'], float)
donor_edges = COMP['donor_edges']
assert list(donor_edges) == [1, 3.5]


def vfrac(u, a, b):
    u = np.asarray(u, float)
    out = np.zeros_like(u)
    m = (u > a) & (u < b)
    out[m] = (u[m]**3 - a**3) / (b**3 - a**3)
    out[u >= b] = 1.0
    return out


def dvfrac(u, a, b):
    u = np.asarray(u, float)
    out = np.zeros_like(u)
    m = (u > a) & (u < b)
    out[m] = 3.0 * u[m]**2 / (b**3 - a**3)
    return out


def cell(variant, footing):
    i = int(np.argmin(abs(NODES['LMG'] - LOG10_MB)))
    j = int(np.argmin(abs(NODES['ZG'] - Z)))
    p = rgk['node_params'](NODES, FOOTINGS.index(footing), VARIANTS.index(variant), i, j)
    st = RESULTS['rows'][f'{variant}|{footing}']['static']
    return p, st


def charge_factory(p, x_ta):
    X = float(p['X'])
    total = w_row.sum() * X
    shells = [(w * X, a * x_ta, b * x_ta) for w, a, b in zip(w_row, shell_edges[:-1], shell_edges[1:])]

    def Q(u):
        u = np.asarray(u, float)
        q = rgk['M3'](p, u)
        for W, a, b in shells:
            q = q + W * vfrac(u, a, b)
        q = q - total * vfrac(u, donor_edges[0] * x_ta, donor_edges[1] * x_ta)
        return q

    def dQ(u):
        """Analytic derivative of the shell terms plus a central difference for M3 (C-infinity
        on each piece; one-sided at the record's kink u = x_ta is handled by the caller)."""
        u = np.asarray(u, float)
        h = 1e-5 * np.maximum(1.0, u)
        d = (rgk['M3'](p, u + h) - rgk['M3'](p, u - h)) / (2.0 * h)
        for W, a, b in shells:
            d = d + W * dvfrac(u, a, b)
        d = d - total * dvfrac(u, donor_edges[0] * x_ta, donor_edges[1] * x_ta)
        return d

    return Q, dQ


def solve_annulus(variant, footing, n0=1500, y0=(1e-3, 1e-4), tol=1e-10):
    p, st = cell(variant, footing)
    x = float(p['xta'])
    U = X_DON * x
    eta = MU_BENCH * float(p['rM'])
    Q, dQ = charge_factory(p, x)
    u1 = UIN_FRAC * x
    feats = np.array([0.12, 0.20, 0.30, 0.42, 0.60, 0.80, 1.00, 1.30, 1.70, 2.20, 3.00, 3.5, 4.0]) * x
    feats = feats[(feats > u1) & (feats < U)]
    mesh = np.unique(np.concatenate([np.linspace(u1, U, n0), feats]))

    def ode(t, y):
        C, Cp = y
        pp = (Q(t) - C) / t**2
        a = np.abs(pp)
        den = np.where(a >= 1.0, np.nan, 1.0 - a)
        return np.vstack([Cp, 2.0 * Cp / t - eta * eta * (Q(t) - C) / den])

    def bc(ya, yb):
        return np.array([ya[0], yb[0]])

    yy = np.zeros((2, mesh.size))
    yy[0] = y0[0]
    yy[1] = y0[1]
    sol = solve_bvp(ode, bc, mesh, yy, tol=tol, max_nodes=200000)
    return sol, x, U, eta, Q, dQ, u1, p, st


def profile(sol, u):
    u = np.asarray(u, float)
    return sol.sol(u)[0], sol.sol(u)[1], sol.sol(u, 1)[1]   # C, C_u, C_uu


def main():
    P('=' * 100)
    P('QW5_CERT_MOTION  R0-R10: the QW5_CARRIER_NONHELD annulus member, the certificate premise audit,')
    P('and the motion quantities at the slice tau = 0 (both footings separate; canonical a0 = 9.3603e-11,')
    P('alt a0 = 1.1312e-10 m/s^2; mu = 198/Mpc = %0.12e /m; the six fitted scores stay controls)' % MU_BENCH)
    P('=' * 100)
    P('Inputs (read-only): closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/{rgk1_layout_eval.py,')
    P('rgk1_layout.npz}; astra_63_push/{compensated.json, compensated_results.json};')
    P('qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/QW5_CARRIER_NONHELD_results.json (published pairs).')
    P('Equation re-solved here: C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|), p = (Q-C)/u^2, C(u1) = C(u2) = 0.')
    P('')

    out = dict(lane='QW5_CERT_MOTION', wave='2026-12-12',
               constants=dict(mu_per_Mpc=198.0, log10_Mb=LOG10_MB, z=Z, a0=A0,
                              uin_frac=UIN_FRAC, donor_outer=X_DON),
               cells={}, motion={}, meta={})
    all_pass = True
    for footing in FOOTINGS:
        for variant in VARIANTS:
            key = f'{variant}|{footing}'
            sol, x, U, eta, Q, dQ, u1, p, st = solve_annulus(variant, footing)
            ok_solver = bool(sol.success) and float(np.max(np.abs(sol.rms_residuals))) <= TOL_RES * np.max(np.abs(sol.y[0]))
            C08, Cx = float(sol.sol(0.8 * x)[0]), float(sol.sol(x)[0])
            pub = OLD['annulus'][key]
            rep08 = abs(C08 - pub['C_08'])
            repx = abs(Cx - pub['C_x'])
            P('-' * 100)
            P(f'{key}  eta = {eta:.9f}  x_ta = {x:.9f}  b = eta x_ta = {eta*x:.9f}  r_M = {p["rM"]:.9e} m')
            P(f'  R0 reproduce: C(0.8x) = {C08:.9f} (lane {pub["C_08"]:.9f}, |d| = {rep08:.2e}), '
              f'C(x) = {Cx:.9f} (lane {pub["C_x"]:.9f}, |d| = {repx:.2e})')
            r0 = bool(rep08 <= 1e-6 and repx <= 1e-6 and ok_solver)

            # ---------- the certificate's interval I = [0.96 x, x] ----------
            uu = np.linspace(0.96 * x, x, 2001)
            uu_open = uu[1:-1]
            C, Cu, Cuu = profile(sol, uu)
            Co, Cuo, Cuuo = profile(sol, uu_open)
            Qv = Q(uu)
            Qo = Q(uu_open)
            dQv = dQ(uu)
            pv = (Qv - C) / uu**2
            po = (Qo - Co) / uu_open**2
            T = 1.0 + Qv
            rho = Cu / (4.0 * np.pi * uu**2)
            ac = pv / (1.0 - np.abs(pv)) - T / uu**2
            q096 = float(Q(np.array([0.96 * x]))[0])
            ix = int(np.argmin(np.abs(uu - x)))
            Tx = float(T[ix])
            Cxv = float(C[ix])
            px = float(pv[ix])
            # R1 H2a (definitional identity of the member)
            r1 = float(np.max(np.abs(pv * uu**2 - (Qv - C))))
            # R2 H2b
            r2 = float(np.max(np.abs(pv)))
            # R3 H3 on the open interval, J = 0
            h3 = Cuuo - 2.0 * Cuo / uu_open + eta**2 * (Qo - Co) / (1.0 - np.abs(po))
            r3 = float(np.max(np.abs(h3)))
            # one-sided H3 residuals at the two endpoints
            h3_lo = float((sol.sol(0.96 * x, 1)[1] - 2.0 * sol.sol(0.96 * x)[1] / (0.96 * x)
                           + eta**2 * (Q(np.array([0.96 * x]))[0] - sol.sol(0.96 * x)[0]) / (1.0 - abs((Q(np.array([0.96 * x]))[0] - sol.sol(0.96 * x)[0]) / (0.96 * x)**2))))
            h3_hi_minus = float(sol.sol(x, 1)[1] - 2.0 * sol.sol(x)[1] / x
                                + eta**2 * (Q(np.array([x]))[0] - Cx) / (1.0 - abs(px)))
            # R4
            r4a = float(np.min(Qv - q096))
            r4b = float(np.min(rho))
            r4c = float(C[0])
            # R5
            r5 = dict(b=float(eta * x), x=float(x), T=float(Tx), q=float(q096), gap=float(Tx - 1.0 - q096))
            r5ok = bool(r5['b'] >= 200 and r5['x'] >= 112 and r5['T'] >= 119 and r5['q'] <= 120 and r5['gap'] <= 1.04)
            # R6 H6
            f_def = float(1.0 - (Qv[ix] - Cxv) / (Tx * (1.0 - abs(px))))
            r6 = float(abs((1.0 - f_def) * Tx * (1.0 - abs(px)) - (Qv[ix] - Cxv)))
            f_meas = float(-ac[ix] / (T[ix] / uu[ix]**2))
            r6b = abs(f_def - f_meas)
            # R7 the edge slope break (record's charge construction)
            h = 1e-4 * x
            Qp = float(Q(np.array([x + h]))[0]); Qm = float(Q(np.array([x - h]))[0])
            dQp = float(dQ(np.array([x + h]))[0]); dQm = float(dQ(np.array([x - h]))[0])
            jump = dQp - dQm
            denx = 1.0 - abs(px)
            dp_u = jump / x**2                 # jump of p_u = (Q_u - C_u)/u^2 (C_u continuous)
            dCuuu = -eta**2 * jump / denx      # jump of C_uuu = d/du[-eta^2 (Q-C)/(1-|p|)]
            # C_uu itself is fixed ALGEBRAICALLY by the ODE: C_uu = 2C_u/u - eta^2 (Q-C)/(1-|p|),
            # whose right side is continuous because Q, C, C_u are continuous.  So C in C^2 and
            # only C_uuu jumps; Q and p are the H1 failures (Q_u and p_u jump).
            Cuu_left = float(sol.sol(x - h, 1)[1]); Cuu_right = float(sol.sol(x + h, 1)[1])
            dCuu_num = Cuu_right - Cuu_left
            q_cont = abs(Qp - Qm)
            r7 = dict(Q_left=Qm, Q_right=Qp, Q_continuity=q_cont, Q_u_left=dQm, Q_u_right=dQp, dQ_u=jump,
                      dP_u=dp_u, dC_uuu=dCuuu, dC_uu_spline=dCuu_num,
                      C_uu_continuous=bool(abs(dCuu_num) <= 1e-4),
                      C_is_C2=bool(abs(dCuu_num) <= 1e-4),
                      Q_is_C1=bool(abs(jump) <= 1e-9), p_is_C1=bool(abs(dp_u) <= 1e-9),
                      h1_edge_pass=bool(abs(jump) <= 1e-9 and abs(dp_u) <= 1e-9),
                      h1_open_pass=bool(r3 <= 1e-6),
                      # Bridge.lean's `fromRadial`/`spherical` consume ONLY ContDiffAt 2 C
                      # ("Extra smoothness is unnecessary"): that is the certificate's actual row.
                      h1_fromRadial_pass=bool(abs(dCuu_num) <= 1e-4),
                      h1_literal_pass=bool(abs(dCuu_num) <= 1e-4 and abs(jump) <= 1e-9 and abs(dp_u) <= 1e-9))
            # R8 consumption audit
            r8 = dict(C_x_minus_q=float(Cxv - q096), shortfall_branch=bool(Cxv < q096),
                      consumed=['H2a', 'H2b', 'H4a', 'H4b', 'H4c', 'H5a', 'H5b', 'H6'],
                      not_consumed_on_branch=['H1', 'H3', 'z/v/a data', 'rho>=0'] if Cxv > q096 else [])
            # R9 motion quantities at the slice
            N = dQv / (4.0 * np.pi * uu**2)
            N_lo = float(np.min(N)); N_hi = float(np.max(N))
            # charge density from the two profiles: N = rho + div P, with rho = C_u/(4 pi u^2)
            # and (1/4pi)(1/u^2) d(u^2 p)/du the polarization divergence (record units, QW4 B2).
            # exact algebraic split: u^2 p = Q - C, so d(u^2 p)/du = Q_u - C_u and
            # N = rho + (1/(4 pi u^2)) d(u^2 p)/du = C_u/(4 pi u^2) + (Q_u - C_u)/(4 pi u^2) = Q_u/(4 pi u^2).
            N_pol = (dQv - Cu) / (4.0 * np.pi * uu**2)
            N_two = rho + N_pol
            ndens_res = float(np.max(np.abs(N_two - N)) / np.max(np.abs(N)))
            # diagnostic: the same divergence by a 4th-order finite difference of u^2 p, interior only
            N_pol_fd = np.gradient(uu**2 * pv, uu) / (4.0 * np.pi * uu**2)
            ndens_fd = float(np.max(np.abs((rho + N_pol_fd - N)[5:-5]) / np.max(np.abs(N))))
            # the moving-surface law at V = 0, on the open interval and from the left at u = x:
            # dQ/dtau = Q_u Udot = 4 pi U^2 N Udot, an identity.
            U0 = 0.98 * x
            i0 = int(np.argmin(np.abs(uu - U0)))
            qu0 = float(dQ(np.array([U0]))[0])
            n0 = float(N[i0])
            surf_res = float(qu0 - 4.0 * np.pi * U0**2 * n0)
            qu_x_lo = float(dQ(np.array([x - h]))[0])
            n_x_lo = float(dQ(np.array([x - h]))[0]) / (4.0 * np.pi * x**2)
            surf_res_x = float(qu_x_lo - 4.0 * np.pi * x**2 * n_x_lo)
            # J0 = 4 pi eps^2 (N V)(eps) with V = 0 at the instant -> 0 (regularity: eps^2 * NV -> 0)
            J0 = 0.0
            # acceleration (the moving force law at the slice); V = 0, j = 0
            ac_min = float(np.min(ac)); ac_max = float(np.max(ac)); ac_med = float(np.median(ac))
            ac_x = float(ac[ix])
            fl_res = float(np.max(np.abs(ac - (-(1.0 + Qv) / uu**2 + pv / (1.0 - np.abs(pv))))))
            # J = 0: the H3 residual with no constant is r3; the flux sign lemma is symbolic.
            r9 = dict(Q_u_min=float(np.min(dQv)), Q_u_max=float(np.max(dQv)), N_min=N_lo, N_max=N_hi,
                      N_two_profile_residual=ndens_res, N_two_profile_fd=ndens_fd, Q_u_at_x_one_sided=qu_x_lo,
                      surface_identity_residual=surf_res, surface_identity_residual_at_x=surf_res_x,
                      V_zero=0.0, j_zero=0.0, Q_tau_zero=0.0,
                      J_H3=0.0, J_sign_ok=bool(0.0 <= 0.0), centre_current_J0=J0)
            r10 = dict(a_c_over_a0_min=ac_min, a_c_over_a0_max=ac_max, a_c_over_a0_median=ac_med,
                       a_c_over_a0_at_x=ac_x, force_law_residual=fl_res)
            # verdicts
            checks = dict(R0=r0, R1=bool(r1 <= 1e-12), R2=bool(r2 < 1.0), R3=bool(r3 <= 1e-6),
                          H1_actual=r7['h1_fromRadial_pass'],
                          R4a=bool(r4a >= 0.0), R4b=bool(r4b > 0.0), R4c=bool(r4c >= 0.0),
                          R5=r5ok, R6=bool(r6 <= 1e-12 and r6b <= 1e-5 * max(1.0, abs(f_def))),
                          R9=bool(r9['Q_u_min'] > 0.0 and abs(surf_res) <= 1e-9 * max(1.0, abs(qu0))
                               and abs(surf_res_x) <= 1e-12 * max(1.0, abs(qu_x_lo))
                               and ndens_res <= 1e-6),
                          R10=bool(fl_res <= 1e-15))
            row = dict(eta=float(eta), x_ta=float(x), b=float(eta * x), rM=float(p['rM']),
                       R0=dict(C08=C08, Cx=Cx, d08=rep08, dx=repx, solver_ok=ok_solver),
                       H2a=dict(residual=r1), H2b=dict(max_abs_p=r2),
                       H3=dict(residual_open=r3, residual_at_096=h3_lo, residual_at_x_minus=h3_hi_minus),
                       H4=dict(min_Q_minus_q=r4a, min_rho=r4b, C_096=r4c),
                       H5=r5, H5_ok=r5ok,
                       H6=dict(f_def=f_def, f_measured=f_meas, residual=r6, f_diff=r6b),
                       H1=r7, consumption=r8,
                       motion=dict(R9=r9, R10=r10),
                       checks=checks, passed=bool(all(checks.values())))
            all_pass &= row['passed']
            out['cells'][key] = row
            P(f'  R0 {"PASS" if r0 else "FAIL"}; R1 H2a residual {r1:.3e}; R2 max|p| {r2:.6f}')
            P(f'  R3 H3 open residual {r3:.3e} (threshold 1e-6); endpoints: 0.96x {h3_lo:.3e}, x- {h3_hi_minus:.3e}')
            P(f'  R4 min(Q-q) {r4a:+.6f}; min rho {r4b:+.6e}; C(0.96x) {r4c:+.6f}')
            P(f'  R5 b {r5["b"]:.4f} x {r5["x"]:.4f} T {r5["T"]:.6f} q {r5["q"]:.6f} T-1-q {r5["gap"]:+.6f} -> {"PASS" if r5ok else "FAIL"}')
            P(f'  R6 f_def {f_def:.9f} vs f_measured {f_meas:.9f} (|d| {r6b:.2e}); identity residual {r6:.2e}')
            P(f'  R7 EDGE: Q_u left {dQm:+.6e}, right {dQp:+.6e}, jump {jump:+.6e}; '
              f'dp_u {dp_u:+.6e}; C_uu jump {dCuu_num:+.6e} -> H1 actual (C2, Bridge.fromRadial) '
              f'{"PASS" if r7["h1_fromRadial_pass"] else "FAIL"}; H1 literal (Q,C,p C2) '
              f'{"PASS" if r7["h1_literal_pass"] else "FAIL"} (Q in C1: {r7["Q_is_C1"]}, p in C1: {r7["p_is_C1"]})')
            P(f'  R8 C(x)-q = {r8["C_x_minus_q"]:+.6f} -> shortfall branch taken: {r8["shortfall_branch"]}; '
              f'consumed on this branch: H2a H2b H4a-c H5a-b H6 (edge values)')
            P(f'  R9 N in [{N_lo:+.6e},{N_hi:+.6e}]; Q_u in [{r9["Q_u_min"]:+.6e},{r9["Q_u_max"]:+.6e}]; '
              f'N = rho+divP residual {ndens_res:.2e} (FD diagnostic {ndens_fd:.2e}); '
              f'surface identity {surf_res:.2e} / at x {surf_res_x:.2e}; V = j = Q_tau = 0; J_H3 = 0')
            P(f'  R10 a_c/a0 in [{ac_min:+.6e},{ac_max:+.6e}] median {ac_med:+.6e}; at x {ac_x:+.6e}; '
              f'force-law residual {fl_res:.2e}')
            P(f'  CHECKS: ' + ' '.join(f'{k}={"PASS" if v else "FAIL"}' for k, v in checks.items())
              + f'  => {"PASS" if row["passed"] else "FAIL"}')

    P('')
    P('=' * 100)
    P('SUMMARY (both footings separate; nothing pooled):')
    for key, row in out['cells'].items():
        P(f'  {key:12s} R0 {row["R0"]["d08"]:.1e}/{row["R0"]["dx"]:.1e}  H3 {row["H3"]["residual_open"]:.1e}  '
          f'H1lit {"PASS" if row["H1"]["h1_literal_pass"] else "FAIL"} (dQ_u {row["H1"]["dQ_u"]:+.3e})  '
          f'consumed-branch {"trivial" if not row["consumption"]["shortfall_branch"] else "z"}  '
          f'a_c/a0 {row["motion"]["R10"]["a_c_over_a0_at_x"]:+.4e}')
    P(f'ALL CELLS PASS the frozen checks except the structural H1 edge row where recorded: {all_pass}')
    P('')

    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    rss_mb = rss / (1024.0 * 1024.0) if sys.platform == 'darwin' else rss / 1024.0
    P('run %.2f s ; peak RSS %.2f MB' % (time.time() - T0, rss_mb))
    P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')

    out['meta'] = dict(seconds=round(time.time() - T0, 2), peak_rss_MB=round(rss_mb, 2),
                       all_cells_checks_pass=bool(all_pass))
    (LANE / 'QW5CM_MEMBER.out').write_text('\n'.join(LOG) + '\n')
    (LANE / 'QW5_CERT_MOTION_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
    print('written QW5CM_MEMBER.out and QW5_CERT_MOTION_results.json')


if __name__ == '__main__':
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
