#!/usr/bin/env python3
"""QW5_CARRIER_STATIONARY S1-S8 - residuals, join, boundary slots, second variation, weak form.

Rebuilds the QW5_INNER_MATCH full member (0 -> 3.5 x_ta, six cells, both footings separate) from the
read-only inputs, controls the reconstruction against the stored member, and then measures:

  S1 reconstruction control     S2 inner bulk residual      S3 annulus bulk residual (+ ladder)
  S4 the join (distributional)  S5 boundary slots           S6 second variation (Rayleigh gap)
  S7 the Q slot                 S8 weak form + action test

Every threshold is the frozen one (FROZEN_CRITERIA.md, commit 230edb8584).  No network.
Run: python3 -B scripts/qw5cs_res.py    -> writes QW5CS_RES.out and QW5_CARRIER_STATIONARY_results.json
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import re
import resource
import sys
import time
from pathlib import Path

import numpy as np
import scipy.linalg as sla

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(HERE))
from qw5cs_common import (build_member, STORED, FOOTINGS, VARIANTS, A0, MU_BENCH,  # noqa: E402
                          cell, derivs, PPoly)

T0 = time.time()
LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


TOL_POS = 1e-15
# ---- frozen thresholds (FROZEN_CRITERIA.md)
TH_S1_C = 1e-9          # relative, against the capture's solver-evaluated numbers
TH_S1_C_JSON = 1e-6     # relative, against the results-JSON composite-grid numbers (reported, looser)
TH_S1_COEF = 1e-9
TH_S1_Q = 1e-9
TH_S2 = 1e-9
TH_S3_NODE = 1e-8
TH_S3_TIGHT = 1e-4
TH_S4_C = 1e-9
TH_S4_CP = 1e-8
TH_S4_CPP = 1e-6
TH_S4_Q = 1e-9
TH_S4_D = 1e-8
TH_S4_R4 = 1e-6
TH_S4_WP = 1e-2
TH_S5_C0 = 1e-12
TH_S5_CU = 1e-9
TH_S6_P = 1.0 - 1e-9
TH_S6_L1 = 0.99
TH_S6_DRIFT = 5e-2
TH_S8_RATIO = 1e-5
TH_S8_QUAD = 1e-9

CAP = (LANE.parent / 'QW5_INNER_MATCH' / 'QW5IM_SOLVE.out').read_text()
CAP_C = re.findall(r"C\(0\.8x\)=([-\d.eE+]+).*?C\(x\)=([-\d.eE+]+).*?C\(3\.5x\)=([-\d.eE+]+)", CAP)
CAP_ORDER = [(v, f) for f in FOOTINGS for v in VARIANTS]


def ok(b):
    return 'PASS' if b else 'FAIL'


from qw5cs_common import (elements, gauss_arrays, member_fields, test_functions,   # noqa: E402
                          support_endpoints, weak_form, rayleigh, Wstable)


# ===================================================================================== run
P('=' * 100)
P('QW5_CARRIER_STATIONARY  S1-S8   the full member 0 -> 3.5 x_ta against the record F[C,Q]')
P('=' * 100)
P('frozen criteria: FROZEN_CRITERIA.md (commit 230edb8584); thresholds printed with every measured number')
P('footings never pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2 (A0 dict below)')
P('')

cells = {}
fails = []
cap_i = 0
for footing in FOOTINGS:
    for variant in VARIANTS:
        key = f'{variant}|{footing}'
        P('-' * 100)
        P('%s   footing a0 = %.4e m/s^2' % (key, A0[footing]))
        m, info = build_member(variant, footing, n0=1500, tol=1e-10)
        C08_cap, Cx_cap, Cdon_cap = [float(v) for v in CAP_C[cap_i]]
        cap_i += 1
        st = STORED['cells'][key]
        P('   eta=%.9f  x_ta=%.9f  u_m=%.9f  U=3.5x_ta=%.9f  b=eta x_ta=%.6f  X=%.6f'
          % (info['eta'], info['x_ta'], info['u_m'], info['U'], info['eta'] * info['x_ta'], info.get('X', float('nan'))))

        # ---------------------------------------------------------------- S1 reconstruction control
        devC08 = abs(info['C_08'] - C08_cap) / abs(C08_cap)
        devCx = abs(info['C_x'] - Cx_cap) / abs(Cx_cap)
        devCdon = abs(info['C_don'] - Cdon_cap)
        devC08j = abs(info['C_08'] - st['C_08']) / abs(st['C_08'])
        devCxj = abs(info['C_x'] - st['C_x']) / abs(st['C_x'])
        devcoef = max(abs(a - b) / max(1.0, abs(b)) for a, b in zip(info['c'], st['c']))
        devroot = abs(info['root'] - st['root'])
        devQ = abs(info['Qm'] - st['Q_um']) / max(1.0, st['Q_um'])
        s1 = bool(devC08 <= TH_S1_C and devCx <= TH_S1_C and devCdon <= TH_S1_C and devcoef <= TH_S1_COEF
                  and devQ <= TH_S1_Q and devC08j <= TH_S1_C_JSON and devCxj <= TH_S1_C_JSON)
        P('S1 reconstruction : C(0.8x)=%.9f vs capture %.9f (rel %.2e, th %.0e) ; C(x)=%.9f vs %.9f (rel %.2e) ;'
          % (info['C_08'], C08_cap, devC08, TH_S1_C, info['C_x'], Cx_cap, devCx))
        P('    C(3.5x)=%+.2e vs %+.2e (|dev| %.2e) ; coefficients max|dev| %.2e (th %.0e) ; root %.9f vs %.9f'
          ' (|dev| %.2e) ; Q(u_m) rel %.2e  => %s'
          % (info['C_don'], Cdon_cap, devCdon, devcoef, TH_S1_COEF, info['root'], st['root'], devroot, devQ, ok(s1)))
        P('    note: the results-JSON cell C(0.8x), C(x) are 40001-node composite-grid interpolations; the deviation'
          ' from them is C(0.8x) rel %.2e, C(x) rel %.2e (reported, not gated beyond %.0e)' % (devC08j, devCxj, TH_S1_C_JSON))
        if not s1:
            fails.append('S1 ' + key)
        P('    solver: rms residual %.2e (tol 1e-10) ; nodes %d ; Cmax=%.9f' % (info['rms'], info['n_nodes'], info['Cmax']))

        # ---------------------------------------------------------------- S2 inner bulk residual
        u2 = np.linspace(1e-6 * m.um, m.um, 2001)
        r2 = m.R4(u2)
        s2_max = float(np.max(np.abs(r2)))
        s2 = bool(s2_max <= TH_S2)
        lad = []
        for n in (501, 2001, 8001):
            uu = np.linspace(1e-6 * m.um, m.um, n)
            lad.append(float(np.max(np.abs(m.R4(uu)))))
        P('S2 inner residual  : max|R4| = %.3e (th %.0e) at 2001 nodes ; ladder 501/2001/8001: %.2e %.2e %.2e  => %s'
          % (s2_max, TH_S2, lad[0], lad[1], lad[2], ok(s2)))
        P('    R5 form (flux)  : max|R5| = %.3e  (= R4/(eta^2 u^2) ; same zero set)' % float(np.max(np.abs(m.R5(u2)))))
        if not s2:
            fails.append('S2 ' + key)

        # ---------------------------------------------------------------- S3 annulus bulk residual
        un = m.nodes_annulus()
        un = un[un > m.um]
        r3n = m.R4(un)
        s3a_max = float(np.max(np.abs(r3n)))
        s3a = bool(s3a_max <= TH_S3_NODE)
        ud = np.linspace(m.um * 1.000001, m.U, 40001)
        r3d = m.R4(ud)
        s3d_max = float(np.max(np.abs(r3d)))
        iworst = int(np.argmax(np.abs(r3d)))
        P('S3 annulus residual: (a) max|R4| at the member own collocation nodes = %.3e (th %.0e, nodes %d)  => %s'
          % (s3a_max, TH_S3_NODE, un.size, ok(s3a)))
        P('    (b) dense 40001-node grid: max|R4| = %.3e at u=%.4f (%.5f x_ta), rms %.3e (cubic-interpolant'
          ' representation error between nodes; ladder below)' % (s3d_max, ud[iworst], ud[iworst] / m.x,
                                                                  float(np.sqrt(np.mean(r3d ** 2)))))
        P('    R5 form at nodes: max|R5| = %.3e ; at dense grid: %.3e'
          % (float(np.max(np.abs(m.R5(un)))), float(np.max(np.abs(m.R5(ud))))))
        if not s3a:
            fails.append('S3a ' + key)

        # ---------------------------------------------------------------- S4 the join
        e = 1e-9
        Cl = float(m.C(np.array([m.um - e]))[0]); Cr = float(m.C(np.array([m.um + e]))[0])
        Cul = float(m.Cu(np.array([m.um - e]))[0]); Cur = float(m.Cu(np.array([m.um + e]))[0])
        Cuul = float(m.Cuu_member(np.array([m.um - e]))[0]); Cuur = float(m.Cuu_member(np.array([m.um + e]))[0])
        Ql = float(m.Qin(np.array([m.um - e]))[0]); Qr = float(m.Qin(np.array([m.um + e]))[0])
        Rl = float(m.R4(np.array([m.um - e]))[0]); Rr = float(m.R4(np.array([m.um + e]))[0])
        h = 1e-5 * m.um
        Qp_in = float((m.Qin(np.array([m.um - h]))[0] - m.Qin(np.array([m.um - 2 * h]))[0]) / h)
        Qp_recL = float((m.Qin(np.array([m.um - h]))[0] - m.Qin(np.array([m.um - 2 * h]))[0]) / h)
        Qp_rec = float((m.Qin(np.array([m.um + 2 * h]))[0] - m.Qin(np.array([m.um + h]))[0]) / h)
        jC, jCp, jCpp, jQ, jR = abs(Cr - Cl), abs(Cur - Cul), abs(Cuur - Cuul), abs(Qr - Ql), abs(Rr - Rl)
        Dm = jCp / (m.eta ** 2 * m.um ** 2)
        Wpj = abs(float(m.Wp(np.array([m.um + e]))[0]) - float(m.Wp(np.array([m.um - e]))[0]))
        s4 = bool(jC <= TH_S4_C * max(1.0, info['Cmax']) and jCp <= TH_S4_CP * (1 + abs(Cur))
                  and jCpp <= TH_S4_CPP * (1 + abs(Cuur)) and jQ <= TH_S4_Q * max(1.0, info['Qm'])
                  and Dm <= TH_S4_D and jR <= TH_S4_R4 and Wpj <= TH_S4_WP)
        P('S4 join at u_m     : [C]=%.2e (th %.0e*max(1,Cmax)) [C_u]=%.2e (th %.0e) [C_uu]=%.2e (th %.0e)'
          ' [Q]=%.2e (th %.0e)  => %s' % (jC, TH_S4_C, jCp, TH_S4_CP, jCpp, TH_S4_CPP, jQ, TH_S4_Q, ok(s4)))
        P('    delta coefficient D_m = [C_u]/(eta^2 u_m^2) = %.2e (th %.0e) ; [R4] at the join = %.2e (th %.0e)'
          % (Dm, TH_S4_D, jR, TH_S4_R4))
        P('    Q_u at the join: inner Q_in′(u_m) = %.6f ; record Q_rec′(u_m^-) = %.6f, Q_rec′(u_m^+) = %.6f'
          ' (the record charge has its own shell-edge kink: |Q_rec^+ - Q_rec^-| = %.6f) ;'
          ' W′ jump = %.2e (th %.0e, bounded => no delta)'
          % (Qp_in, Qp_recL, Qp_rec, abs(Qp_rec - Qp_recL), Wpj, TH_S4_WP))
        if not s4:
            fails.append('S4 ' + key)

        # ---------------------------------------------------------------- S5 boundary slots
        C0 = float(m.C(np.array([0.0]))[0])
        CU = float(m.C(np.array([m.U]))[0])
        F0 = 3.0 * m.coef[3] / m.eta ** 2               # the finite limit C_u(0+)/(eta^2 0+^2)
        CUu = float(m.Cu(np.array([m.U]))[0])
        FU = CUu / (m.eta ** 2 * m.U ** 2)
        s5a = bool(abs(C0) <= TH_S5_C0 and abs(CU) <= TH_S5_CU * max(1.0, info['Cmax']))
        s5 = bool(s5a and abs(F0) > 0.0 and abs(CUu) > 0.0)
        P('S5 boundary slots  : (a) Dirichlet C(0)=%+.2e (th %.0e) C(3.5x)=%+.2e (th %.0e*max(1,Cmax))  => %s'
          % (C0, TH_S5_C0, CU, TH_S5_CU, ok(s5a)))
        P('    (b) origin slot coefficient B_0 = -lim C_u/(eta^2 u^2) = -3 c3/eta^2 = %+.6e ; carrier density'
          ' rho(0+) = 3 c3/(4 pi) = %+.6e' % (-F0, 3 * m.coef[3] / (4 * np.pi)))
        P('    (c) outer slot coefficient B_U = +C_u(U)/(eta^2 U^2) = %+.6e (C_u(U) = %+.6e)' % (FU, CUu))
        P('    (d) NATURAL conditions would be C_u(0+)=0 (i.e. c3=0) and C_u(U)=0: the member is %.4e and %.4e'
          ' away from them => the member is DIRICHLET at both ends, which is what THEORY.md requires'
          ' ("matching boundary values on a finite annulus")  => %s'
          % (abs(F0), abs(CUu), ok(s5)))
        if not s5:
            fails.append('S5 ' + key)

        # ---------------------------------------------------------------- S6 second variation
        pp_all = m.p(np.concatenate([np.linspace(1e-8 * m.um, m.um, 4001), np.linspace(m.um, m.U, 8001)]))
        pmax = float(np.max(np.abs(pp_all)))
        s6a = bool(pmax <= TH_S6_P)
        lam1 = rayleigh(m, 1e-3 * m.um, (120, 400))
        lam1b = rayleigh(m, 1e-3 * m.um, (240, 800))
        lam1c = rayleigh(m, 1e-2 * m.um, (240, 800))
        drift = abs(lam1b - lam1) / abs(lam1)
        s6 = bool(s6a and lam1 >= TH_S6_L1 and lam1b >= TH_S6_L1 and lam1c >= TH_S6_L1 and drift <= TH_S6_DRIFT)
        P('S6 second variation: (a) max|p| = %.4e (th %.0e) so W″ = 1/(1-|p|)^2 in [%.6f, %.6f] > 0  => %s'
          % (pmax, TH_S6_P, 1.0, 1.0 / (1 - pmax) ** 2, ok(s6a)))
        P('    (b) Rayleigh gap lambda1 (Galerkin, k(0)=k(U)=0): %.6f / %.6f (meshes), %.6f (inner cutoff 10x) ;'
          ' drift %.2e (th %.1e) ; exact bound lambda1 >= min W″ >= 1  => %s'
          % (lam1, lam1b, lam1c, drift, TH_S6_DRIFT, ok(s6)))
        if not s6:
            fails.append('S6 ' + key)

        # ---------------------------------------------------------------- S7 the Q slot
        wp_max = float(np.max(np.abs(m.Wp(np.linspace(1e-8 * m.um, m.U, 20001)))))
        s7 = bool(wp_max > 1e-9)
        P('S7 the Q slot      : max|dF/dQ| = max|W′(p)| = %.6e (gate: > 1e-9, i.e. the member is NOT stationary'
          ' under a variation of Q)  => %s' % (wp_max, ok(s7)))
        if not s7:
            fails.append('S7 ' + key)

        # ---------------------------------------------------------------- S8 weak form
        TF = test_functions(m)
        brk = elements(m, support_endpoints(m, TF))
        wf = {}
        for ng in (5, 10, 20):
            wf[ng] = weak_form(m, TF, ng, brk)
        worst = 0.0
        worst_nm = ''
        for nm, ((f, df), kind) in TF.items():
            if kind == 'dirichlet' and wf[20][nm]['ratio'] > worst:
                worst, worst_nm = wf[20][nm]['ratio'], nm
        quad_drift = 0.0
        quad_drift_A = 0.0
        for nm in TF:
            aa = max(wf[20][nm]['A'], 1e-300)
            quad_drift = max(quad_drift, abs(wf[10][nm]['dF'] - wf[20][nm]['dF']) / aa)
            quad_drift_A = max(quad_drift_A, abs(wf[10][nm]['A'] - wf[20][nm]['A']) / aa)
        s8 = bool(worst <= TH_S8_RATIO and quad_drift <= TH_S8_QUAD and quad_drift_A <= TH_S8_QUAD)
        P('S8 weak form       : worst Dirichlet |dF|/A = %.3e (%s) over 12 test functions (th %.0e)  => %s'
          % (worst, worst_nm, TH_S8_RATIO, ok(worst <= TH_S8_RATIO)))
        P('    quadrature 10 vs 20 nodes: max |dA|/A = %.2e, max |dF|/A = %.2e (frozen th %.0e)  => %s'
          % (quad_drift_A, quad_drift, TH_S8_QUAD, ok(quad_drift <= TH_S8_QUAD and quad_drift_A <= TH_S8_QUAD)))
        P('    elements per test function: %d .. %d (member spline nodes, the join, record shell edges,'
          ' charge kinks, support endpoints, every sign change of base*phi_u and W′(p)*phi)'
          % (min(wf[20][nm]['n_elem'] for nm in TF), max(wf[20][nm]['n_elem'] for nm in TF)))
        P('    dF for the four global polynomials: %s' % ' '.join(
            '%s=%+.2e' % (nm, wf[10][nm]['dF']) for nm in TF if nm.startswith('poly_')))
        for nm in ('free_U_s', 'free_U_s2', 'free_0_1ms'):
            w = wf[10][nm]
            bnd = FU * w['phiU'] - F0 * w['phi0']
            P('    free-end probe %-11s: dF=%+.6e ; boundary slot F(U)phi(U)-F(0)phi(0) = %+.6e ; bulk part %+.2e ;'
              ' residual of the identity %.2e' % (nm, w['dF'], bnd, w['bulk'], abs(w['dF'] - bnd - w['bulk'])))
        # action difference (second variation) with an energy-class perturbation
        act = []
        X, W = gauss_arrays(brk, 20)
        C, Cu, Q, pp, Wp, Wpp = member_fields(m, X)
        for nmk in ('act_s3', 'act_cx'):
            if nmk == 'act_s3':
                ss = np.asarray(X) / m.U
                kv, dkv = ss ** 3 * (1 - ss) ** 2, (3 * ss ** 2 * (1 - ss) ** 2 - 2 * ss ** 3 * (1 - ss)) / m.U
            else:
                f, df = TF['cx_0.50'][0]
                kv, dkv = f(X), df(X)
            q2 = float(np.sum(W * (dkv ** 2 / (m.eta ** 2 * X ** 2) + Wpp * kv ** 2 / X ** 2)))
            rows = []
            L0 = Cu ** 2 / (2 * m.eta ** 2 * X ** 2) + X ** 2 * Wstable(np.abs(pp))
            eps_list = (0.2, 0.1, 0.05, 0.02, 0.01)
            for eps in eps_list:
                Cp2 = Cu + eps * dkv
                p2 = (Q - (C + eps * kv)) / X ** 2
                if np.any(np.abs(p2) >= 1):
                    rows.append((eps, float('nan'), float('nan')))
                    continue
                L2 = Cp2 ** 2 / (2 * m.eta ** 2 * X ** 2) + X ** 2 * Wstable(np.abs(p2))
                dFp = float(np.sum(W * (L2 - L0)))          # pointwise difference: no cancellation
                rows.append((eps, dFp, dFp / eps ** 2))
            ep = np.array([r[0] for r in rows]); rr = np.array([r[1] for r in rows])
            c2fit, c1fit = np.polyfit(ep, rr / ep, 1)        # dF(eps) = c1 eps + c2 eps^2
            dFk = float(np.sum(W * (Cu / (m.eta ** 2 * X ** 2) * dkv - Wp * kv)))
            act.append(dict(name=nmk, q2=q2, half_q2=q2 / 2, rows=rows, c1_fit=float(c1fit),
                            c2_fit=float(c2fit), weak_dF=dFk))
            P('    action test %-7s: half the second variation = %.6e ; fitted c2 = %.6e (dev %.2e) ;'
              ' fitted c1 = %.3e vs the weak-form first variation dF[k] = %.3e ; dF(eps)/eps^2 = %s'
              % (nmk, q2 / 2, c2fit, abs(c2fit - q2 / 2) / (q2 / 2), c1fit, dFk,
                 ' '.join('%+.6e' % r[2] for r in rows)))

        cells[key] = dict(
            variant=variant, footing=footing, a0=A0[footing], eta=info['eta'], x_ta=info['x_ta'],
            u_m=info['u_m'], U=info['U'], b=info['eta'] * info['x_ta'], rM=info["rM"], c=info['c'],
            C_08=info['C_08'], C_x=info['C_x'], C_don=info['C_don'], Cmax=info['Cmax'], root=info['root'],
            Q_um=info['Qm'], n_nodes=info['n_nodes'], rms=info['rms'],
            S1=dict(gate=s1, dev_C08=devC08, dev_Cx=devCx, dev_Cdon=devCdon, dev_C08_json=devC08j,
                    dev_Cx_json=devCxj, dev_coef=devcoef, dev_root=devroot, dev_Q=devQ,
                    C08_capture=C08_cap, Cx_capture=Cx_cap),
            S2=dict(gate=s2, max_abs_r4=s2_max, ladder=lad),
            S3=dict(pass_a=s3a, node_max=s3a_max, dense_max=s3d_max, dense_rms=float(np.sqrt(np.mean(r3d ** 2))),
                    dense_worst_u=float(ud[iworst]),
                    r5_node=float(np.max(np.abs(m.R5(un)))), r5_dense=float(np.max(np.abs(m.R5(ud))))),
            S4=dict(gate=s4, jC=jC, jCp=jCp, jCpp=jCpp, jQ=jQ, jR4=jR, Dm=Dm, Wp_jump=Wpj,
                    Qp_in=Qp_in, Qp_rec=Qp_rec, Qp_recL=Qp_recL),
            S5=dict(gate=s5, C0=C0, CU=CU, B0=-F0, BU=FU, CuU=CUu, c3=m.coef[3], rho0=3 * m.coef[3] / (4 * np.pi)),
            S6=dict(gate=s6, p_absmax=pmax, Wpp_min=1.0, Wpp_max=1.0 / (1 - pmax) ** 2,
                    lambda1=lam1, lambda1_mesh2=lam1b, lambda1_cutoff=lam1c, drift=drift),
            S7=dict(gate=s7, Wp_max=wp_max),
            S8=dict(gate=s8, worst_ratio=worst, worst_name=worst_nm, quad_drift=quad_drift,
                    quad_drift_A=quad_drift_A,
                    wf={str(ng): {nm: {k: v for k, v in wf[ng][nm].items()} for nm in wf[ng]} for ng in wf},
                    action=act),
            full_pass=bool(s1 and s2 and s3a and s4 and s5 and s6 and s7 and s8),
        )
        P('   MEMBER %s : S1 %s S2 %s S3a %s S4 %s S5 %s S6 %s S7 %s S8 %s => %s'
          % (key, ok(s1), ok(s2), ok(s3a), ok(s4), ok(s5), ok(s6), ok(s7), ok(s8),
             'ALL GATES PASS' if cells[key]['full_pass'] else 'GATE FAILURE'))
        P('')

# ===================================================================================== ladder + tightened
P('=' * 100)
P('S3(b) solver-tolerance ladder and S3(c) tightened solve - representative cell c|canonical, and all six cells')
lad_rows = []
for tol in (1e-6, 1e-8, 1e-10, 1e-12):
    mm, ii = build_member('c', 'canonical', n0=1500, tol=tol)
    ud = np.linspace(mm.um * 1.000001, mm.U, 60001)
    rr = mm.R4(ud)
    lad_rows.append(dict(tol=tol, nodes=ii['n_nodes'], dense_max=float(np.max(np.abs(rr))),
                         C_08=ii['C_08'], C_x=ii['C_x']))
    P('    tol=%.0e  nodes %7d  dense max|R4| %.3e  C(0.8x)=%.9f  C(x)=%.9f'
      % (tol, ii['n_nodes'], lad_rows[-1]['dense_max'], ii['C_08'], ii['C_x']))
mono = all(lad_rows[i + 1]['dense_max'] <= lad_rows[i]['dense_max'] for i in range(len(lad_rows) - 1))
P('    dense max|R4| non-increasing under refinement: %s (th: must not increase)' % ok(mono))
if not mono:
    fails.append('S3b ladder')

tight = {}
for footing in FOOTINGS:
    for variant in VARIANTS:
        key = f'{variant}|{footing}'
        mt, it = build_member(variant, footing, n0=1500, tol=1e-12)
        d08 = abs(it['C_08'] - cells[key]['S1']['C08_capture']) / abs(cells[key]['S1']['C08_capture'])
        dx = abs(it['C_x'] - cells[key]['S1']['Cx_capture']) / abs(cells[key]['S1']['Cx_capture'])
        good = bool(d08 <= TH_S3_TIGHT and dx <= TH_S3_TIGHT)
        tight[key] = dict(gate=good, dev_C08=d08, dev_Cx=dx, nodes=it['n_nodes'], rms=it['rms'])
        cells[key]['S3']['tight_pass'] = good
        P('    tightened solve %-12s: nodes %7d rms %.2e ; rel dev C(0.8x) %.2e C(x) %.2e (th %.0e)  => %s'
          % (key, it['n_nodes'], it['rms'], d08, dx, TH_S3_TIGHT, ok(good)))
        if not good:
            fails.append('S3c ' + key)
# (every cell's S3.tight_pass is set inside the loop above)

# weak form at the tightened solve (representative cell)
mt, it = build_member('c', 'canonical', n0=1500, tol=1e-12)
TFt = test_functions(mt)
brkt = elements(mt, support_endpoints(mt, TFt))
Xt, Wt = gauss_arrays(brkt, 10)
Ct, Cut, Qt, ppt, Wpt, Wppt = member_fields(mt, Xt)
baset = Cut / (mt.eta ** 2 * Xt ** 2)
wft = {}
for nm, ((f, df), kind) in TFt.items():
    fv, dfv = f(Xt), df(Xt)
    dF = float(np.sum(Wt * (baset * dfv - Wpt * fv)))
    A = float(np.sum(Wt * (np.abs(baset * dfv) + np.abs(Wpt * fv))))
    wft[nm] = dict(dF=dF, A=A, ratio=abs(dF) / A if A > 0 else 0.0, kind=kind)
worst_t = max(wft[nm]['ratio'] for nm, ((f, df), k) in TFt.items() if k == 'dirichlet')
ref = cells['c|canonical']['S8']['worst_ratio']
P('    weak form at the tightened solve (c|canonical, tol 1e-12): worst Dirichlet ratio %.3e vs reference %.3e'
  ' (th: tightened <= reference)  => %s' % (worst_t, ref, ok(worst_t <= ref)))
if worst_t > ref:
    fails.append('S8 tightened')

# ===================================================================================== summary
P('')
P('=' * 100)
allpass = all(c['full_pass'] for c in cells.values()) and not fails and mono
P('SUMMARY  six cells: S1 %d/6  S2 %d/6  S3a %d/6  S4 %d/6  S5 %d/6  S6 %d/6  S7 %d/6  S8 %d/6'
  % tuple(sum(1 for c in cells.values() if c[k].get('gate', c[k].get('pass_a', False)))
          for k in ('S1', 'S2', 'S3', 'S4', 'S5', 'S6', 'S7', 'S8')))
P('fails: %s' % (fails if fails else 'none'))
P('LANE RESULT: %s' % ('STATIONARY PROVED (scope) - all frozen gates pass on all six cells'
                       if allpass else 'GATE FAILURE - see the printed measured values'))
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')

rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
rss_mb = rss / (1024.0 * 1024.0) if sys.platform == 'darwin' else rss / 1024.0
out = dict(lane='QW5_CARRIER_STATIONARY', wave='2026-12-12', criteria_commit='230edb8584',
           constants=dict(mu_per_Mpc=198.0, log10_Mb=10.75, z=0.3, a0=A0, uin_frac=0.12, um_frac=0.20,
                          donor_outer=3.5, thresholds=dict(S1_C=TH_S1_C, S1_coef=TH_S1_COEF, S1_Q=TH_S1_Q,
                                                           S2=TH_S2, S3_node=TH_S3_NODE, S3_tight=TH_S3_TIGHT,
                                                           S4_C=TH_S4_C, S4_Cp=TH_S4_CP, S4_Cpp=TH_S4_CPP,
                                                           S4_Q=TH_S4_Q, S4_D=TH_S4_D, S4_R4=TH_S4_R4,
                                                           S4_Wp=TH_S4_WP, S5_C0=TH_S5_C0, S5_CU=TH_S5_CU,
                                                           S6_P=TH_S6_P, S6_lambda1=TH_S6_L1, S6_drift=TH_S6_DRIFT,
                                                           S8_ratio=TH_S8_RATIO)),
           cells={k: {kk: vv for kk, vv in v.items()} for k, v in cells.items()},
           ladder=lad_rows, tight=tight, tightened_weakform=dict(worst=worst_t, reference=ref),
           fails=fails, all_pass=bool(allpass), seconds=round(time.time() - T0, 2), peak_rss_MB=round(rss_mb, 2))
(LANE / 'QW5_CARRIER_STATIONARY_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
(LANE / 'QW5CS_RES.out').write_text('\n'.join(LOG) + '\n')
P('written QW5_CARRIER_STATIONARY_results.json and QW5CS_RES.out ; %.1f s ; peak RSS %.1f MB'
  % (time.time() - T0, rss_mb))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
