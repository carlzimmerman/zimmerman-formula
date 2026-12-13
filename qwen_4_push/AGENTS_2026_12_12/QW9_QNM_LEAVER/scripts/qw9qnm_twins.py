"""QW9_QNM_LEAVER -- twins T1..T7 (each must FAIL on content).

A twin that PASSES means the frozen criteria were wrong; DEPARTURES.md says so.
Writes ../qw9qnm_twins_results.json.
"""
import json
import numpy as np

import qw9leaver_core as C

ANCHOR = 0.3736716843 - 0.0889623158j


def main():
    R = json.load(open('../QW9_QNM_LEAVER_results.json'))
    c1 = complex(*R['c1']['value'])
    om_a = complex(R['anchor']['Re'], R['anchor']['Im'])
    out = {}
    rows = []

    def report(tid, mutation, caught_by, value, caught):
        rows.append(dict(id=tid, mutation=mutation, caught_by=caught_by,
                         value=value, word='CAUGHT' if caught else 'PASSED (criteria wrong)'))
        print("[%s] %-52s %s" % (tid, mutation, 'CAUGHT' if caught else '*** PASSED ***'))

    FN16 = C.riccati_numeric(16)

    # ---------------------------------------------------------------- T1
    om, res, it = C.newton_s1(ANCHOR, 0.0, FN16, N=16, R=60.0, delta=1e-10,
                              rtol=1e-12, Vfun=C.V_vector)
    rel1 = abs(om-ANCHOR)/abs(ANCHOR)
    report('T1', 'axial potential mutated: -6M/r^3 dropped (vector)',
           'C1', '%.10f %+.10f i (rel %.2e)' % (om.real, om.imag, rel1),
           rel1 > 1e-4)
    out['T1'] = dict(Re=om.real, Im=om.imag, rel_to_anchor=rel1,
                     word='CAUGHT' if rel1 > 1e-4 else 'PASSED')

    # ---------------------------------------------------------------- T2
    def resid_flip(omx):
        return 1.0/C.resid_s1(omx, 0.0, FN16, N=16, R=60.0, delta=1e-10, rtol=1e-12)
    om2 = complex(ANCHOR)
    hist = []
    for it in range(40):
        F = resid_flip(om2)
        h = 1e-5
        d = (resid_flip(om2+h)-resid_flip(om2-h))/(2*h)
        st = F/d
        om2 -= st
        hist.append(abs(om2-ANCHOR)/abs(ANCHOR))
        if abs(st) < 1e-12*abs(om2):
            break
    rel2 = abs(om2-ANCHOR)/abs(ANCHOR)
    report('T2', 'horizon BC flipped to outgoing at r_h',
           'C1', '%.10f %+.10f i (rel %.2e, %d it)' % (om2.real, om2.imag, rel2, it),
           rel2 > 1e-4)
    out['T2'] = dict(Re=om2.real, Im=om2.imag, rel_to_anchor=rel2,
                     word='CAUGHT' if rel2 > 1e-4 else 'PASSED')

    # ---------------------------------------------------------------- T3
    claim = complex(-4.5, 0.0)
    d3 = abs(claim-c1)/abs(c1)
    report('T3', 'claim c1(ell=2) = -4.5 exactly (the eikonal value)',
           'C4', 'claim |c1|=4.5 vs measured |c1|=%.6f, rel diff %.3e' % (abs(c1), d3),
           d3 > 1e-3)
    out['T3'] = dict(claim=[-4.5, 0.0], measured=[c1.real, c1.imag],
                     rel_diff=d3, word='CAUGHT' if d3 > 1e-3 else 'PASSED')

    # ---------------------------------------------------------------- T4
    fd = C.footing_diagnostics()
    pooled = fd['pooled_mean_kmsMpc']
    rejects = (abs(pooled-67.40)/67.40 > 1e-3 and
               abs(pooled-fd['H0_sqrtOmL'])/fd['H0_sqrtOmL'] > 1e-3)
    report('T4', 'footings pooled (mean a0)', 'footing guard',
           'pooled %.4f km/s/Mpc rejected = %s' % (pooled, rejects), rejects)
    out['T4'] = dict(pooled_kmsMpc=pooled, rejected=rejects,
                     word='CAUGHT' if rejects else 'PASSED')

    # ---------------------------------------------------------------- T5
    ladder = [1e-3, 3e-4, 1e-4]
    proj = []
    omp = complex(ANCHOR)
    for Lam in ladder:
        omp, r, it = C.newton_projection(omp, Lam)
        proj.append(dict(Lambda=Lam, Re=omp.real, Im=omp.imag, residual=r))
        print("     projection instrument Lambda=%.0e  om=%.10f %+.10f i |F|=%.1e"
              % (Lam, omp.real, omp.imag, r))
    A = np.array([[1.0, p['Lambda']] for p in proj])
    yv = np.array([complex(p['Re'], p['Im']) for p in proj])
    coef, *_ = np.linalg.lstsq(A, yv, rcond=None)
    c3_proj = abs(coef[0]-om_a)/abs(om_a)
    c1_proj = coef[1]/coef[0]
    reject = c3_proj > 1e-2
    report('T5', 'coefficient from a solver that fails C3 (r_c projection)',
           'C3 / rule 6.2', 'intercept miss %.3e > 1e-2 : rejected = %s; its c1 = %.4f %+.4f i'
           % (c3_proj, reject, c1_proj.real, c1_proj.imag), reject)
    out['T5'] = dict(rows=proj, intercept_rel=c3_proj, c1=[c1_proj.real, c1_proj.imag],
                     word='CAUGHT' if reject else 'PASSED')

    # ---------------------------------------------------------------- T6
    Lam = 1e-3
    rh, rc = C.horizons(Lam)
    try:
        C.resid_s1(ANCHOR, Lam, FN16, N=16, R=rc*1.01, delta=1e-10, rtol=1e-12)
        guard = False
        msg = 'no error raised'
    except ValueError as e:
        guard = True
        msg = str(e)[:60]
    report('T6', 'R_far outside the static patch (R = 1.01 r_c)', 'guard',
           msg, guard)
    out['T6'] = dict(guard=guard, message=msg, word='CAUGHT' if guard else 'PASSED')

    # ---------------------------------------------------------------- T7
    st = R['ladder']['stress']
    A = np.array([[1.0, p['Lambda']] for p in st])
    yv = np.array([complex(p['Re'], p['Im']) for p in st])
    coef, *_ = np.linalg.lstsq(A, yv, rcond=None)
    c1_st = coef[1]/coef[0]
    d7 = abs(c1_st-c1)/abs(c1)
    report('T7', 'c1 fitted on the large-Lambda ladder only (3e-4, 1e-3)',
           'C4 stability', 'c1_stress = %.4f %+.4f i, rel diff %.2f' %
           (c1_st.real, c1_st.imag, d7), d7 > 0.5)
    out['T7'] = dict(c1=[c1_st.real, c1_st.imag], rel_diff=d7,
                     word='CAUGHT' if d7 > 0.5 else 'PASSED')

    out['rows'] = rows
    out['all_caught'] = all(r['word'] == 'CAUGHT' for r in rows)
    json.dump(out, open('../qw9qnm_twins_results.json', 'w'), indent=1,
              default=lambda o: bool(o) if isinstance(o, np.bool_) else float(o))
    print("\ntwins: %d/%d caught" % (sum(1 for r in rows if r['word'] == 'CAUGHT'), len(rows)))


if __name__ == '__main__':
    main()
