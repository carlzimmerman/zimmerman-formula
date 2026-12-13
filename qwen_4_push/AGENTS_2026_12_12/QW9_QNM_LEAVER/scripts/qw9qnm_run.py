"""QW9_QNM_LEAVER -- main run.

Produces every number of the lane:
  * the Leaver recurrence artifact (Lambda = 0) and its minimal-solution leg;
  * the Schwarzschild anchor through the S1 instrument (frozen parameters);
  * the anchor stability set (C1b);
  * the SdS Lambda ladder and the ell=2 axial coefficient c1 (C3, C4, C7);
  * the observation grade at M87*, Sgr A*, 30 Msun (C6);
  * the convergence witnesses (R_far, WKB order, integrator tolerance);
  * the mass-function potential sensitivity (DEPARTURES).

Usage:  python3 qw9qnm_run.py            (writes ../QW9_QNM_LEAVER_results.json)
"""
import json
import time
import numpy as np

import qw9leaver_core as C
import qw9leaver_outward as S2   # documented negative; kept for the record
import qw9leaver_cheb_negative as S2CH

ANCHOR_TARGET = 0.3736716843 - 0.0889623158j   # QW8_QNM_SOLVER validated value
TRANSCRIPTION = 0.373672 - 0.088962j          # Berti-Cardoso-Will, 6 d.p.

PRIMARY_LADDER = [1e-6, 3e-6, 1e-5, 3e-5, 1e-4]
STRESS_LADDER = [3e-4, 1e-3]
SMALL_WINDOW = [1e-6, 3e-6]
LARGE_WINDOW = [3e-5, 1e-4]

def rel(a, b):
    return abs(a-b)/abs(b)

def solve_ladder(FN, ladder, N=12, rtol=1e-13, delta=1e-10, Vfun=C.V_rw,
                 start=None, verbose=False):
    """Continuation upward in Lambda from the anchor."""
    out = []
    om = complex(start if start is not None else ANCHOR_TARGET)
    for Lam in sorted(ladder):
        t0 = time.time()
        rh, rc = C.horizons(Lam)
        R = C.far_radius(Lam)
        om, res, it = C.newton_s1(om, Lam, FN, N=N, R=R, delta=delta,
                                 rtol=rtol, Vfun=Vfun)
        out.append(dict(Lambda=Lam, R_far=R, r_h=rh, r_c=rc,
                        Re=om.real, Im=om.imag, residual=res, iters=it,
                        seconds=time.time()-t0))
        if verbose:
            print("  Lambda=%.0e R=%6.2f  om=%.13f %+.13f i  |F|=%.1e  %.1fs"
                  % (Lam, R, om.real, om.imag, res, time.time()-t0))
    return out

def polyfit_c1(rows, oms, deg):
    """Fit omega(Lambda) = sum_k c_k Lambda^k; return coefficients and c1=coef1/coef0."""
    Lam = np.array([r['Lambda'] for r in rows], dtype=float)
    A = np.zeros((len(Lam), deg+1), dtype=complex)
    for k in range(deg+1):
        A[:, k] = Lam**k
    coef, *_ = np.linalg.lstsq(A, np.array(oms, dtype=complex), rcond=None)
    resid = A @ coef - np.array(oms, dtype=complex)
    return coef, float(np.max(np.abs(resid)))

def main():
    t_start = time.time()
    R = {}
    # ---------------------------------------------------------------- symbolic
    eq, rph, bc, dOm = C.eikonal_symbolic()
    R['eikonal'] = dict(rf_minus_2f=str(eq), r_ph=[float(x) for x in rph],
                        b_c=str(bc), dOmega_rel=str(dOm))
    # ---------------------------------------------------------------- footings
    R['footings'] = C.footing_diagnostics()
    R['lambda_record'] = C.lambda_record()

    FN12 = C.riccati_numeric(12)
    FN16 = C.riccati_numeric(16)

    # ------------------------------------------------------------ Leaver (L1)
    print("[L1] Leaver recurrence (Lambda = 0), derived symbolically")
    coef, A4, B3, C2 = C.leaver_recurrence()
    print("     A(x) =", A4.as_expr(), " B(x) =", B3.as_expr(), " C(x) =", C2.as_expr())
    leaver = dict(A=str(A4.as_expr()), B=str(B3.as_expr()), C=str(C2.as_expr()))
    omL = complex(ANCHOR_TARGET)
    mil = []
    for Ncf in [50, 100, 200, 400, 800]:
        v = C.leaver_condition(omL, N=Ncf)
        mil.append(dict(N=Ncf, residual=abs(v)))
        print("     CF depth N=%4d  |minimal-solution residual| = %.6e"
              % (Ncf, abs(v)))
    # the degenerate condition's own root
    def dcond(w, h=1e-7):
        return (C.leaver_condition(w+h) - C.leaver_condition(w-h))/(2*h)
    wcf = complex(0.3928500627, -0.0958635112)
    for _ in range(30):
        f = C.leaver_condition(wcf)
        d = dcond(wcf)
        st = f/d
        wcf -= st
        if abs(st) < 1e-14*abs(wcf):
            break
    leaver['condition_root'] = [wcf.real, wcf.imag]
    leaver['condition_root_residual'] = abs(C.leaver_condition(wcf))
    leaver['condition_root_rel_dist_to_anchor'] = rel(wcf, ANCHOR_TARGET)
    leaver['depth_scan'] = mil
    leaver['verdict'] = ('degenerate: the 4-term recurrence has a triple root at '
                         'unit ratio (three power-law solutions n^s, n^s log n, '
                         'n^s log^2 n), so the minimal-solution condition has no '
                         'isolated minimal branch; its root is %.10f %+.10f i, '
                         '%.2f%% from the anchor' % (wcf.real, wcf.imag,
                                                     100*rel(wcf, ANCHOR_TARGET)))
    R['leaver'] = leaver
    print("     minimal-solution condition root: %.10f %+.10f i  (rel. dist. %.2e)"
          % (wcf.real, wcf.imag, rel(wcf, ANCHOR_TARGET)))

    # ----------------------------------------------------------------- anchor
    print("[C1] Schwarzschild anchor through S1 (N=16, R=60, delta=1e-10, rtol=1e-12)")
    om_a, res_a, it_a = C.newton_s1(ANCHOR_TARGET, 0.0, FN16, N=16, R=60.0,
                                    delta=1e-10, rtol=1e-12)
    print("     M omega = %.13f %+.13f i   |F|=%.2e  (%d it)" % (om_a.real, om_a.imag, res_a, it_a))
    R['anchor'] = dict(Re=om_a.real, Im=om_a.imag, residual=res_a,
                       rel_to_QW8=rel(om_a, ANCHOR_TARGET),
                       rel_to_transcription=rel(om_a, TRANSCRIPTION),
                       abs_re_vs_transcription=abs(om_a.real-TRANSCRIPTION.real),
                       abs_im_vs_transcription=abs(om_a.imag-TRANSCRIPTION.imag))
    print("     rel. distance to QW8 anchor 0.3736716843-0.0889623158i : %.3e" % rel(om_a, ANCHOR_TARGET))
    print("     rel. distance to transcription 0.373672-0.088962 i      : %.3e" % rel(om_a, TRANSCRIPTION))

    # ----------------------------------------------------------- C1b stability
    print("[C1b] anchor stability")
    stab = []
    for (Nn, RR, rt, dl) in [(12, 60.0, 1e-13, 1e-10), (12, 50.0, 1e-13, 1e-10),
                             (12, 70.0, 1e-13, 1e-10), (12, 60.0, 1e-11, 1e-10),
                             (12, 60.0, 1e-12, 1e-10), (16, 60.0, 1e-12, 1e-10),
                             (10, 60.0, 1e-13, 1e-10), (8, 60.0, 1e-13, 1e-10)]:
        FN = FN16 if Nn == 16 else (FN12 if Nn == 12 else C.riccati_numeric(Nn))
        om, res, it = C.newton_s1(ANCHOR_TARGET, 0.0, FN, N=Nn, R=RR, delta=dl, rtol=rt)
        stab.append(dict(N=Nn, R=RR, rtol=rt, delta=dl, Re=om.real, Im=om.imag,
                         residual=res, rel_to_QW8=rel(om, ANCHOR_TARGET)))
        print("     N=%2d R=%4.1f rtol=%.0e  om=%.13f %+.13f i  rel=%.2e"
              % (Nn, RR, rt, om.real, om.imag, rel(om, ANCHOR_TARGET)))
    res_re = max(abs(s['Re']-om_a.real) for s in stab)
    res_im = max(abs(s['Im']-om_a.imag) for s in stab)
    spread = max(rel(complex(s['Re'], s['Im']), om_a) for s in stab)
    R['anchor_stability'] = dict(rows=stab, spread_rel=spread,
                                 max_abs_dRe=res_re, max_abs_dIm=res_im)
    print("     spread = %.3e (C1b line 1e-6)" % spread)

    # -------------------------------------------------------------- SdS ladder
    print("[ladder] SdS ell=2 axial, primary window")
    prim = solve_ladder(FN16, PRIMARY_LADDER, N=16, rtol=1e-12, verbose=True)
    oms_prim = [complex(r['Re'], r['Im']) for r in prim]
    print("[ladder] stress points (truncation floor expected)")
    stress = solve_ladder(FN16, STRESS_LADDER, N=16, rtol=1e-12,
                          start=complex(prim[-1]['Re'], prim[-1]['Im']), verbose=True)
    oms_stress = [complex(r['Re'], r['Im']) for r in stress]
    # frozen-parameter variant (N=12, rtol=1e-13) for the same primary window
    print("[ladder] primary window, frozen-parameter variant (N=12, rtol=1e-13)")
    prim_n12 = solve_ladder(FN12, PRIMARY_LADDER, N=12, rtol=1e-13, verbose=True)
    oms_n12 = [complex(r['Re'], r['Im']) for r in prim_n12]

    def window_c1(rows, oms, deg):
        c, rms = polyfit_c1(rows, oms, deg)
        return dict(c1=[float((c[1]/c[0]).real), float((c[1]/c[0]).imag)],
                    omega0=[float(c[0].real), float(c[0].imag)],
                    quad=[float(c[2].real), float(c[2].imag)] if deg >= 2 else None,
                    max_resid=rms)

    prim_c = window_c1(prim, oms_prim, 2)
    prim_n12_c = window_c1(prim_n12, oms_n12, 2)
    small_c = window_c1([prim[0], prim[1]], oms_prim[:2], 1)
    large_c = window_c1([prim[3], prim[4]], oms_prim[3:], 1)
    all_c = window_c1(prim + stress, oms_prim + oms_stress, 2)
    stressonly_c = window_c1(stress, oms_stress, 1)
    # per-point difference quotients
    quot = []
    for r in prim:
        q = (complex(r['Re'], r['Im']) - om_a)/(om_a*r['Lambda'])
        quot.append(dict(Lambda=r['Lambda'], c1_re=q.real, c1_im=q.imag))
    print("     c1 (quadratic, primary)     = %.8f %+.8f i" % tuple(prim_c['c1']))
    print("     c1 (quadratic, N=12/rtol13) = %.8f %+.8f i" % tuple(prim_n12_c['c1']))
    print("     c1 (linear, small window)   = %.8f %+.8f i" % tuple(small_c['c1']))
    print("     c1 (linear, large window)   = %.8f %+.8f i" % tuple(large_c['c1']))
    print("     c1 (quadratic, +stress)     = %.8f %+.8f i" % tuple(all_c['c1']))
    print("     c1 (linear, stress only)    = %.8f %+.8f i" % tuple(stressonly_c['c1']))
    for q in quot:
        print("       per-point Lambda=%.0e  c1 = %.8f %+.8f i" % (q['Lambda'], q['c1_re'], q['c1_im']))

    c1 = complex(*prim_c['c1'])
    # C3: intercept of the primary quadratic fit vs the anchor
    om0_fit = complex(*prim_c['omega0'])
    c3 = rel(om0_fit, om_a)
    # C4 stability: all c1 estimates vs the primary
    estimates = dict(primary=complex(*prim_c['c1']), N12=complex(*prim_n12_c['c1']),
                     small=complex(*small_c['c1']), large=complex(*large_c['c1']),
                     with_stress=complex(*all_c['c1']))
    c4_rows = []
    for k, v in estimates.items():
        if k == 'primary':
            continue
        c4_rows.append(dict(estimator=k, c1=[v.real, v.imag],
                            rel_diff=abs(v-c1)/abs(c1)))
    c4_max = max(r['rel_diff'] for r in c4_rows)
    print("     C3 intercept rel. distance to anchor = %.3e (line 1e-4)" % c3)
    print("     C4 max c1 spread = %.3e (line 5e-2)" % c4_max)

    R['ladder'] = dict(primary=prim, stress=stress, primary_N12=prim_n12)
    R['fits'] = dict(primary=prim_c, primary_N12=prim_n12_c, small=small_c,
                     large=large_c, with_stress=all_c, stress_only=stressonly_c,
                     per_point=quot)
    R['c1'] = dict(value=[c1.real, c1.imag], modulus=abs(c1),
                   C3_intercept_rel=c3, C4_max_rel_spread=c4_max, C4_rows=c4_rows)
    print("     c1 = %.10f %+.10f i   |c1| = %.6f" % (c1.real, c1.imag, abs(c1)))
    print("     C7: |c1| <= 45 ?  %s" % (abs(c1) <= 45.0))

    # ------------------------------------------------------------- convergence
    print("[K7] R_far scan at Lambda = 1e-5 and 1e-4")
    rscan = {}
    for Lam in [1e-5, 1e-4]:
        rows = []
        t0 = time.time()
        for RR in [40.0, 50.0, 60.0, 70.0, 80.0]:
            om, res, it = C.newton_s1(ANCHOR_TARGET, Lam, FN16, N=16, R=RR,
                                      delta=1e-10, rtol=1e-12)
            rows.append(dict(R=RR, Re=om.real, Im=om.imag, residual=res))
            print("   Lambda=%.0e R=%3.0f  om=%.13f %+.13f i  |F|=%.1e"
                  % (Lam, RR, om.real, om.imag, res))
        diffs = []
        for i in range(1, len(rows)):
            d = abs(complex(rows[i]['Re'], rows[i]['Im']) -
                    complex(rows[i-1]['Re'], rows[i-1]['Im']))/abs(om)
            diffs.append(d)
        rscan[Lam] = dict(rows=rows, diffs=diffs)
        print("   successive differences:", ["%.2e" % x for x in diffs])
    R['R_scan'] = rscan

    print("[N] WKB order scan at Lambda = 1e-5")
    nscan = []
    for Nn in [6, 8, 10, 12, 14, 16]:
        FN = C.riccati_numeric(Nn)
        om, res, it = C.newton_s1(ANCHOR_TARGET, 1e-5, FN, N=Nn, R=60.0,
                                  delta=1e-10, rtol=1e-12)
        nscan.append(dict(N=Nn, Re=om.real, Im=om.imag, residual=res))
        print("   N=%2d  om=%.13f %+.13f i  |F|=%.1e" % (Nn, om.real, om.imag, res))
    R['N_scan'] = nscan

    # ---------------------------------------------------- Schwarzschild limit
    print("[K8] SdS instrument at Lambda = 1e-9 (r_c = 5.5e4)")
    om9, res9, it9 = C.newton_s1(ANCHOR_TARGET, 1e-9, FN16, N=16, R=60.0,
                                 delta=1e-10, rtol=1e-12)
    R['Lambda_1e9'] = dict(Re=om9.real, Im=om9.imag, residual=res9,
                           rel_to_anchor=rel(om9, om_a))
    print("     om(1e-9) = %.13f %+.13f i   rel. to anchor = %.3e"
          % (om9.real, om9.imag, rel(om9, om_a)))

    # ------------------------------------------------------------- sensitivity
    print("[sensitivity] mass-function potential V - Lambda f")
    mf = solve_ladder(FN16, [1e-6, 1e-5, 1e-4], N=16, rtol=1e-12, Vfun=C.V_massfunction)
    omf = [complex(r['Re'], r['Im']) for r in mf]
    mf_c = window_c1(mf, omf, 1)
    R['mass_function'] = dict(rows=mf, c1=mf_c['c1'],
                              delta_c1=[mf_c['c1'][0]-c1.real, mf_c['c1'][1]-c1.imag])
    print("     c1(mass-function) = %.8f %+.8f i  (Delta from frozen form: %.6f %+.6f i)"
          % (mf_c['c1'][0], mf_c['c1'][1], mf_c['c1'][0]-c1.real, mf_c['c1'][1]-c1.imag))

    # ------------------------------------------------------------------- grade
    lre = R['lambda_record']
    LIGO = 0.10
    grade = []
    holes = [('M87*', 'M87*', lre['Lambda_rg2_M87*']),
             ('Sgr A*', 'Sgr_A*', lre['Lambda_rg2_Sgr_A*']),
             ('30 Msun', '30_Msun', lre['Lambda_rg2_30_Msun'])]
    for label, key, LamM2 in holes:
        dw = abs(c1)*LamM2
        grade.append(dict(hole=label, key=key, Lambda_rg2=LamM2,
                          domega_over_omega=dw, margin_LIGO=LIGO/dw,
                          margin_1e6=1e-6/dw, within_1e6=dw <= 1e-6))
        print("   %-8s Lambda r_g^2 = %.4e   |domega/omega| = %.3e   margin vs 0.10 = %.3e"
              % (label, LamM2, dw, LIGO/dw))
    R['grade'] = dict(LIGO_precision=LIGO, tighter=1e-6, rows=grade,
                      C6_pass=all(g['within_1e6'] for g in grade))

    # ------------------------------------------------------- S2 negative result
    print("[S2] independent-instrument attempts (negative, DEPARTURES D2)")
    s2out = []
    try:
        om2, r2, it2 = S2.newton_s2(ANCHOR_TARGET, 0.0, FN12, C, N=12, R=60.0)
        s2out.append(dict(instrument='outward shooting', Re=om2.real, Im=om2.imag,
                          residual=r2, rel_to_anchor=rel(om2, ANCHOR_TARGET)))
    except Exception as e:
        s2out.append(dict(instrument='outward shooting', error=str(e)))
    # Chebyshev collocation: the determinant is not an eigenvalue condition.
    # Record the scan that shows it (|det| varies smoothly, no zero).
    try:
        scan = []
        d0 = np.linalg.det(S2CH.build_matrix(ANCHOR_TARGET, 0.0, 60.0, 40,
                                             FN12, 12, C.V_rw, C))
        for dRe, dIm in [(-1e-2, 0.0), (1e-2, 0.0), (0.0, -1e-2), (0.0, 1e-2),
                         (0.0, 0.0)]:
            d = np.linalg.det(S2CH.build_matrix(ANCHOR_TARGET + dRe + 1j*dIm,
                                                0.0, 60.0, 40, FN12, 12,
                                                C.V_rw, C))
            scan.append(dict(dRe=dRe, dIm=dIm, abs_det=float(abs(d)),
                             ratio_to_anchor=float(abs(d)/abs(d0))))
        s2out.append(dict(instrument='Chebyshev collocation (Nspec=40)',
                          determinant_scan=scan,
                          note='|det| varies by O(1) across a 1e-2 box around the '
                               'anchor: no zero, no eigenvalue condition (D2)'))
    except Exception as e:
        s2out.append(dict(instrument='Chebyshev collocation', error=str(e)))
    R['S2_negative'] = s2out
    for s in s2out:
        print("   ", s)

    R['meta'] = dict(seconds=time.time()-t_start, python='3.13.9',
                     numpy=np.__version__, anchor_target=[ANCHOR_TARGET.real, ANCHOR_TARGET.imag],
                     transcription=[TRANSCRIPTION.real, TRANSCRIPTION.imag])
    with open('../QW9_QNM_LEAVER_results.json', 'w') as fh:
        json.dump(R, fh, indent=1)
    print("\nwrote ../QW9_QNM_LEAVER_results.json  (%.1f s)" % (time.time()-t_start))

if __name__ == '__main__':
    main()
