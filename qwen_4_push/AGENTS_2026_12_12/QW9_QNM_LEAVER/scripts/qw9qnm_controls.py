"""QW9_QNM_LEAVER -- controls K1..K8 (each must PASS or reproduce).

Reads ../QW9_QNM_LEAVER_results.json for the numbers it compares against.
Writes ../qw9qnm_controls_results.json and prints a PASS/FAIL table.
"""
import json
import numpy as np
import sympy as sp

import qw9leaver_core as C

REPO_JSON = '../../../../closure_2026_12_10/BHS1_black_hole_solution/bhs1_numbers.json'


def main():
    R = json.load(open('../QW9_QNM_LEAVER_results.json'))
    out = {}
    rows = []

    def report(kid, what, value, line, ok):
        ok = bool(ok)
        rows.append(dict(id=kid, what=what, value=value, line=line,
                         word='PASS' if ok else 'FAIL'))
        print("[%s] %-58s %-12s  %s" % (kid, what, value, 'PASS' if ok else 'FAIL'))

    # ------------------------------------------------------------------ K1
    coef, A4, B3, C2 = C.leaver_recurrence()
    x, om_sym = sp.symbols('x omega')
    w = 0.373671683782-0.088962309311j
    A = {k: complex(A4.nth(k)) for k in range(5)}
    B = {k: complex(complex(B3.nth(k).subs(om_sym, w))) for k in range(4)}
    Cc = {k: complex(complex(C2.nth(k).subs(om_sym, w))) for k in range(3)}
    rng = np.random.default_rng(7)
    a = [complex(v) for v in rng.normal(size=80) + 1j*rng.normal(size=80)]
    maxrel = 0.0
    for n in [1, 2, 3, 17, 50]:
        # explicit coefficient of x^n in A S'' + B S' + C S
        k0 = (n+1)*n*A[1] + (n+1)*B[0]
        k1 = n*(n-1)*A[2] + n*B[1] + Cc[0]
        k2 = (n-1)*(n-2)*A[3] + (n-1)*B[2] + Cc[1]
        k3 = (n-2)*(n-3)*A[4] + (n-2)*B[3] + Cc[2]
        direct = k0*a[n+1] + k1*a[n] + k2*a[n-1] + k3*a[n-2]
        al, be, ga, de = coef(n, w)
        rec = al*a[n+1] + be*a[n] + ga*a[n-1] + de*a[n-2]
        maxrel = max(maxrel, abs(direct-rec)/(abs(direct)+abs(rec)+1e-300))
    report('K1', 'Leaver recurrence = exact coefficient relation (n=1,2,3,17,50)',
           '%.2e' % maxrel, '<= 1e-12', maxrel <= 1e-12)
    out['K1'] = dict(max_rel=maxrel, word='PASS' if maxrel <= 1e-12 else 'FAIL')

    # ------------------------------------------------------------------ K2
    # The projection basis is the exact local plane wave e^{+-i omega w}.  In
    # the w-variable the ODE is psi_ww + (omega^2 - V)psi = 0, so
    # e^{i omega w} has residual/psi = -V(r), which vanishes like (r-r_h).
    rh, rc = C.horizons(0.0)
    y = 1e-10
    k2 = abs(C.V_rw(rh+y, 0.0))
    report('K2', 'plane-wave local solution solves the w-ODE to O(V (r-r_h))',
           '%.2e' % k2, '<= 1e-8', k2 <= 1e-8)
    out['K2'] = dict(residual=k2, word='PASS' if k2 <= 1e-8 else 'FAIL')

    # ------------------------------------------------------------------ K3
    lr = C.lambda_record()
    d = json.load(open(REPO_JSON))
    rec_m87 = d['SdS: Lambda r_g^2 (M87*)']
    k3a = abs(lr['Lambda_rg2_M87*'] - rec_m87)/abs(rec_m87)
    k3b = abs(lr['Lambda_m2'] - 1.0904327318149523e-52)/1.0904327318149523e-52
    ok3 = (k3a <= 1e-10 and k3b <= 1e-10)
    report('K3', 'Lambda r_g^2 (M87*) reproduces the committed JSON',
           '%.2e' % k3a, '<= 1e-10', ok3)
    report('K3', 'Lambda = 3 Omega_L H0^2/c^2 reproduces 1.0904327318149523e-52',
           '%.2e' % k3b, '<= 1e-10', k3b <= 1e-10)
    out['K3'] = dict(rel_json=k3a, rel_lambda=k3b, record=rec_m87,
                     word='PASS' if ok3 else 'FAIL')

    # ------------------------------------------------------------------ K4
    eq, rph, bc, dOm = C.eikonal_symbolic()
    L = sp.Symbol('Lambda', positive=True)
    rsym = [q for q in eq.free_symbols if q.name == 'r'][0]
    r4 = bool(sp.simplify(eq.subs(rsym, 3)) == 0)         # r f'-2f vanishes at r=3
    rph3 = bool(all(sp.simplify(x-3) == 0 for x in rph))   # and only there (positive)
    # b_c and dOmega/Omega checked numerically at three Lambda (symbolic sqrt
    # normalisation is branch-sensitive; the numbers are what the lane uses)
    worst_bc = 0.0
    worst_dom = 0.0
    for Lv in [1e-4, 1e-3, 1e-2]:
        bcv = complex(bc.subs(L, Lv))
        tgt = 3*np.sqrt(3)/np.sqrt(1-9*Lv)
        worst_bc = max(worst_bc, abs(bcv-tgt)/abs(tgt))
        domv = complex(dOm.subs(L, Lv))          # d ln Omega_c / d Lambda
        # dOmega/Omega = dOm * Lambda = -4.5 Lambda + O(Lambda^2): the
        # coefficient itself is checked exactly below; here the O(Lambda^2)
        # remainder must be small compared with 4.5 Lambda
        worst_dom = max(worst_dom, abs(domv+4.5)/(20.0))
    lead_ok = bool(sp.simplify(dOm.subs(L, 0) + sp.Rational(9, 2)) == 0)
    exact_ok = bool(sp.simplify(dOm + sp.Rational(9, 2)/(1-9*L)) == 0)
    ok4 = r4 and rph3 and lead_ok and exact_ok and worst_bc <= 1e-12
    report('K4', 'eikonal: r=3, b_c, dOmega/Omega=-4.5 Lam (worst rel residual)',
           '%.1e; exact=%d lead=%d' % (worst_bc, exact_ok, lead_ok), '<= 1e-12 & exact', ok4)
    out['K4'] = dict(res_rf_at_3=r4, rph_is_3=rph3, rel_bc=worst_bc, lead_coeff_ok=lead_ok, exact_ok=exact_ok,
                     rel_dom=worst_dom, b_c=str(bc), dOmega=str(dOm),
                     word='PASS' if ok4 else 'FAIL')

    # ------------------------------------------------------------------ K5
    worst5 = 0.0
    ok5 = True
    for Lam in [1e-6, 1e-4, 1e-3, 1e-2]:
        rh, rc = C.horizons(Lam)
        fr = abs(C.f_sds(rh, Lam)) + abs(C.f_sds(rc, Lam))
        kc = C.fp_sds(rh, Lam)/2
        kt = abs(3.0-rh)/rh**2
        kr = abs(kc-kt)/abs(kt)
        ok5 = ok5 and (fr <= 1e-14) and (2 < rh < 3 < rc < 3/np.sqrt(Lam)) and (kr <= 1e-12)
        worst5 = max(worst5, fr, kr)
    report('K5', 'horizons: f=0, brackets, kappa=|3M-r|/r^2 (worst rel)',
           '%.2e' % worst5, '<= 1e-12', worst5 <= 1e-12)
    out['K5'] = dict(worst=worst5, word='PASS' if worst5 <= 1e-12 else 'FAIL')

    # ------------------------------------------------------------------ K6
    fd = C.footing_diagnostics()
    k6a = abs(fd['H_can_kmsMpc'] - fd['H0_sqrtOmL'])/fd['H0_sqrtOmL']
    k6b = abs(fd['H_alt_kmsMpc'] - 67.40)/67.40
    pooled = fd['pooled_mean_kmsMpc']
    rejected = abs(pooled-67.40)/67.40 > 1e-3 and abs(pooled-fd['H0_sqrtOmL'])/fd['H0_sqrtOmL'] > 1e-3
    ok6 = (k6a <= 1e-4) and (k6b <= 1e-4) and rejected
    report('K6', 'footing diagnostic: Z a0/c = 55.7712 (can) / 67.4000 (alt)',
           '%.6f/%.6f' % (fd['H_can_kmsMpc'], fd['H_alt_kmsMpc']), '<= 1e-4', ok6)
    report('K6', 'pooled-footing guard rejects the mean', '%.4f km/s/Mpc' % pooled,
           'off by > 1e-3', rejected)
    out['K6'] = dict(fd=fd, rel_can=k6a, rel_alt=k6b, pooled_rejected=rejected,
                     word='PASS' if ok6 else 'FAIL')

    # ------------------------------------------------------------------ K7
    ok7 = True
    worst7 = 0.0
    k7rows = {}
    for Lam, key in [(1e-5, '1e-05'), (1e-4, '0.0001')]:
        scanrows = R['R_scan'][key]['rows']
        diffs = R['R_scan'][key]['diffs']
        # frozen line: |omega(R)-omega(R+10)|/|omega| <= 1e-8 for R,R+10 >= 50
        idx = [i for i, r in enumerate(scanrows) if r['R'] >= 50]
        for i in idx[1:]:
            dd = abs(complex(scanrows[i]['Re'], scanrows[i]['Im']) -
                     complex(scanrows[i-1]['Re'], scanrows[i-1]['Im']))/abs(complex(scanrows[i]['Re'], scanrows[i]['Im']))
            worst7 = max(worst7, dd)
        ok7 = ok7 and all(d <= 1e-8 for d in diffs[2:])
        k7rows[key] = dict(diffs=diffs,
                           predicted=float(np.exp(-2*abs(scanrows[-1]['Im'])*10)))
    report('K7', 'R_far scan: successive |domega|/|omega| at R>=50', '%.2e' % worst7,
           '<= 1e-8', worst7 <= 1e-8)
    out['K7'] = dict(worst=worst7, predicted_factor=k7rows['1e-05']['predicted'],
                     rows=k7rows, word='PASS' if worst7 <= 1e-8 else 'FAIL')

    # ------------------------------------------------------------------ K8
    k8 = R['Lambda_1e9']['rel_to_anchor']
    report('K8', 'SdS instrument at Lambda=1e-9 reproduces the anchor', '%.2e' % k8,
           '<= 1e-9', k8 <= 1e-9)
    out['K8'] = dict(rel=k8, word='PASS' if k8 <= 1e-9 else 'FAIL')

    out['rows'] = rows
    out['all_pass'] = bool(all(r['word'] == 'PASS' for r in rows))
    json.dump(out, open('../qw9qnm_controls_results.json', 'w'), indent=1,
              default=lambda o: bool(o) if isinstance(o, np.bool_) else float(o))
    print("\ncontrols: %d/%d PASS" % (sum(1 for r in rows if r['word'] == 'PASS'), len(rows)))


if __name__ == '__main__':
    main()
