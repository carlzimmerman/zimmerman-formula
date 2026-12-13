#!/usr/bin/env python3
"""QW7_TWOFLUID_BOGOLIUBOV R5: the Milky Way with the two-fluid split (S).

Field: g = g_N + (1-f) g_ph + f g_qp, g_ph = g_exact - g_N (PSR1's exact AQUAL field on the McMillan 2017 baryons,
read-only, so f = 0 is the exact field identically), g_qp = the SIS of mass M_d,tot = M_ph(<80 kpc) truncated at
R_out = 80 kpc, entered by its own exact spherical force (DEPARTURES D6-D10).
f = min(1, (v_vir/v_c)^3), v_vir = the observed circular speed at 80 kpc from DESI DR2 III M(<80) (DW1).
Clauses (both footings): |K_z(R0, 1.1) - 66.4| <= 2.2 Msun/pc^2; V_c inside the LFL1 Form-B bands at all six radii.
Control C5: f = 0 gives the committed exact-field K_z 92.39 / 96.98; the committed M1 68.68 / 69.63 re-run.

Run from R35/:  nice -n 10 python3 -B scripts/r5_milkyway.py > r5_milkyway.out
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
"""
import json, math, os, sys, time
os.environ.setdefault('OMP_NUM_THREADS', '2')
sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
R35 = HERE.parent
AXI = R35.parent.parent / 'QW6_G16_AXI2D' / 'scripts'
sys.path.insert(0, str(AXI))
import axi2d_common as C     # read-only; imports PSR1's psr1_field / psr1_eval read-only
PF = C.PF

T0 = time.time()
VC_GRID = list(range(250, 381, 10))
VC_STAR = 250.0
KZ_DATUM, KZ_ERR = 66.4, 2.2
RADII = (8.122, 20, 30, 40, 50, 60)
R_OUT = 80.0
KZ_REC = {'canonical': 92.39435497433492, 'alt': 96.97702826596631}   # QW6_G16_AXI2D_results.json exact_field
M1_REC = {'canonical': 68.68, 'alt': 69.63}


def P(*a):
    print(*a, flush=True)


P('=' * 110)
P('QW7_TWOFLUID_BOGOLIUBOV  R5  Milky Way, two-fluid split (S): K_z(R0,1.1) and V_c in the LFL1 Form-B bands')
P('=' * 110)
P('field machinery: closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_field.py via '
  'qwen_4_push/AGENTS_2026_12_12/QW6_G16_AXI2D/scripts/axi2d_common.py (read-only)')
P('a0 canonical %r / alt %r m/s^2 ; R0 %.3f kpc ; z_ref %.1f kpc ; R_out %.0f kpc ; G %.5e kpc (km/s)^2/Msun'
  % (C.A0_SI['canonical'], C.A0_SI['alt'], C.R0, C.Z_REF, R_OUT, PF.G))

M80 = C.DESI['data']['M_lt80']['value'] * 1e11
VVIR = math.sqrt(PF.G * M80 / R_OUT)
P('v_vir = sqrt(G M(<80)/80 kpc), DESI DR2 III M(<80) = %.3e Msun (DW1 dw1_results.json) => v_vir = %.3f km/s'
  % (M80, VVIR))


def fnorm(vc):
    return min(1.0, (VVIR / vc) ** 3)


gr, rho, Mc, solN, solL_can, meta = C.solve_fields('canonical')
V = C.grid_volume(gr)
FN = C.Field(gr, solN['dPdR'], solN['dPdz'])
P('grid %d x %d cells (PSR1 level 2.0); solves done at %.1f s' % (gr.nR, gr.nz, time.time() - T0))

OUT = dict(meta=dict(lane='QW7_TWOFLUID_BOGOLIUBOV', regime='R5', criteria='FROZEN_CRITERIA.md (193658b5ff)',
                     vvir_km_s=VVIR, M80_desi=M80, R_out_kpc=R_OUT, vc_star=VC_STAR, vc_grid=VC_GRID),
           footings={})

for foot in ('canonical', 'alt'):
    P('\n' + '-' * 110)
    P('footing %s   a0 = %.16e m/s^2' % (foot, C.A0_SI[foot]))
    P('-' * 110)
    solL = solL_can if foot == 'canonical' else PF.solve(gr, Mc, a0=C.A0[foot])
    FE = C.Field(gr, solL['dPdR'], solL['dPdz'])
    # M_d,tot = M_ph(<80) from the algebraic law on the in-plane Newtonian g_bar (D8)
    gb = -FN.at(R_OUT, 0.0)[0] / PF.ACC                    # (km/s)^2/kpc, positive
    a0c = C.A0[foot]
    gl = 0.5 * gb + math.sqrt(0.25 * gb * gb + a0c * gb)
    Mdtot = (gl - gb) * R_OUT ** 2 / PF.G
    ge = -FE.at(R_OUT, 0.0)[0] / PF.ACC
    Mdtot_exact = (ge - gb) * R_OUT ** 2 / PF.G
    P('  g_bar(80,0) = %.5e (km/s)^2/kpc ; g_law = %.5e ; M_d,tot = M_ph(<80) = %.5e Msun '
      '[exact-field (|g_e|-|g_N|) r^2/G at (80,0): %.5e, printed only]' % (gb, gl, Mdtot, Mdtot_exact))
    v80e = C.vc_km_s(FE, R_OUT)
    P('  model V_c(80) at f = 0 (exact field) = %.2f km/s (printed only; v_vir uses the datum %.2f)' % (v80e, VVIR))

    # components at (R0, 1.1)
    r = math.hypot(C.R0, C.Z_REF)
    gqp = PF.G * Mdtot / (R_OUT * r) * PF.ACC                # m/s^2, radial, r < R_out
    kz_qp = C.kz_over_2pG(gqp * C.Z_REF / r)
    kz_e = C.kz_over_2pG(FE.kz(C.R0, C.Z_REF))
    kz_n = C.kz_over_2pG(FN.kz(C.R0, C.Z_REF))
    kz_ph = kz_e - kz_n

    def KZ(f):
        return kz_n + (1 - f) * kz_ph + f * kz_qp

    v2e = {R: C.vc_km_s(FE, R) ** 2 for R in RADII}
    v2n = {R: C.vc_km_s(FN, R) ** 2 for R in RADII}
    v2q = {R: PF.G * Mdtot / R_OUT for R in RADII}            # SIS: flat V^2 = G M_d,tot/R_out inside R_out

    def VC(f, R):
        return math.sqrt(v2n[R] + (1 - f) * (v2e[R] - v2n[R]) + f * v2q[R])

    band = C.LFL1_BANDS[foot]

    # C5
    c5a = abs(KZ(0.0) - KZ_REC[foot])
    rho_ph, _, _ = C.phantom_density(gr, rho, solL, solN)
    rho_c = C.smooth(gr, rho_ph, V)
    gRc, gzc = C.newton_field(gr, rho_c, V)
    FM1 = C.Field(gr, solN['dPdR'] + gRc, solN['dPdz'] + gzc)
    kz_m1 = C.kz_over_2pG(FM1.kz(C.R0, C.Z_REF))
    c5 = c5a < 1e-6 and abs(round(kz_m1, 2) - M1_REC[foot]) < 0.005 + 1e-9
    P('  C5: f = 0 K_z(R0,1.1) = %.5f vs committed exact field %.5f (|d| %.1e) ; committed M1 path re-run %.4f vs %.2f '
      '=> %s' % (KZ(0.0), KZ_REC[foot], c5a, kz_m1, M1_REC[foot], 'PASS' if c5 else 'FAIL'))
    P('  K_z(R0,1.1) parts [Msun/pc^2]: baryons (Newton) %.3f ; phantom (exact - Newton) %.3f ; SIS (f = 1, '
      'vertical force) %.3f' % (kz_n, kz_ph, kz_qp))

    # grade at v_c* and sensitivity
    def grade(f):
        kz = KZ(f)
        vcs = {R: VC(f, R) for R in RADII}
        ka = abs(kz - KZ_DATUM) <= KZ_ERR
        inb = {R: band[R][0] <= vcs[R] <= band[R][1] for R in RADII}
        return dict(f=f, kz=kz, kz_pass=bool(ka), vc={str(R): vcs[R] for R in RADII},
                    vc_in_band={str(R): bool(inb[R]) for R in RADII}, vc_pass=bool(all(inb.values())),
                    pass_=bool(ka and all(inb.values())))

    P('  %-5s %-7s %-9s %-6s %-52s %s' % ('v_c', 'f_norm', 'K_z', 'K_z?', 'V_c at 8.122/20/30/40/50/60 (in band: *)',
                                          'word'))
    sens = []
    for vc in VC_GRID:
        g = grade(fnorm(vc)); g['vc_kms'] = vc
        sens.append(g)
        vs = ' '.join('%6.1f%s' % (g['vc'][str(R)], '*' if g['vc_in_band'][str(R)] else ' ') for R in RADII)
        P('  %-5d %-7.4f %-9.3f %-6s %-52s %s' % (vc, g['f'], g['kz'], 'ok' if g['kz_pass'] else 'no', vs,
                                                 'PASS' if g['pass_'] else 'FAIL'))
    P('  bands [%s]: ' % foot + ' / '.join('%g: %.1f-%.1f' % (R, band[R][0], band[R][1]) for R in RADII))

    # §4 band diagnostic: f in [0,1]
    P('  §4 band (f in [0,1]):')
    f_kz = None
    if abs(kz_qp - kz_ph) > 0:
        # K_z linear in f: solve for the window where |K_z - 66.4| <= 2.2
        lo_f = (KZ_DATUM - KZ_ERR - kz_n - kz_ph) / (kz_qp - kz_ph)
        hi_f = (KZ_DATUM + KZ_ERR - kz_n - kz_ph) / (kz_qp - kz_ph)
        a, b = sorted((lo_f, hi_f))
        f_kz = (max(a, 0.0), min(b, 1.0)) if max(a, 0.0) <= min(b, 1.0) else None
    P('    K_z: f = 0 %.3f , f = 1 %.3f ; datum %.1f +- %.1f ; dark K_z needed %.3f-%.3f vs dark band %.3f-%.3f ; '
      'f window passing K_z: %s' % (KZ(0), KZ(1), KZ_DATUM, KZ_ERR, KZ_DATUM - KZ_ERR - kz_n, KZ_DATUM + KZ_ERR - kz_n,
                                    min(kz_ph, kz_qp), max(kz_ph, kz_qp),
                                    ('[%.4f, %.4f]' % f_kz) if f_kz else 'EMPTY'))
    fwin = {}
    for R in RADII:
        lo, hi = band[R]
        d0 = v2e[R] - v2n[R]; d1 = v2q[R]
        # V^2 = v2n + d0 + f (d1 - d0)
        if abs(d1 - d0) > 0:
            fa = (lo ** 2 - v2n[R] - d0) / (d1 - d0); fb = (hi ** 2 - v2n[R] - d0) / (d1 - d0)
            a, b = sorted((fa, fb))
            w = (max(a, 0.0), min(b, 1.0)) if max(a, 0.0) <= min(b, 1.0) else None
        else:
            w = (0.0, 1.0) if lo <= VC(0, R) <= hi else None
        fwin[R] = w
        Mn = R * v2n[R] / PF.G
        P('    V_c(%6.3f): f=0 %.2f, f=1 %.2f ; band %.1f-%.1f ; dark M_eq(<R) f=0 %.3e f=1 %.3e, needed %.3e-%.3e ; '
          'f window %s' % (R, VC(0, R), VC(1, R), lo, hi, R * d0 / PF.G, R * d1 / PF.G,
                           R * lo ** 2 / PF.G - Mn, R * hi ** 2 / PF.G - Mn,
                           ('[%.4f, %.4f]' % w) if w else 'EMPTY'))
    ws = [fwin[R] for R in RADII] + [f_kz]
    if all(w is not None for w in ws):
        jlo = max(w[0] for w in ws); jhi = min(w[1] for w in ws)
        joint = (jlo, jhi) if jlo <= jhi else None
    else:
        joint = None
    vwin = None
    if joint:
        # f = (v_vir/v_c)^3 <= 1 for v_c >= v_vir; v_c = v_vir f^(-1/3)
        vlo = VVIR * joint[1] ** (-1.0 / 3.0) if joint[1] > 0 else float('inf')
        vhi = VVIR * joint[0] ** (-1.0 / 3.0) if joint[0] > 0 else float('inf')
        vwin = (vlo, vhi)
    P('    joint f window (both clauses, all radii): %s ; corresponding v_c window: %s'
      % (('[%.4f, %.4f]' % joint) if joint else 'EMPTY', ('[%.1f, %.1f] km/s' % vwin) if vwin else 'none'))

    g250 = [s for s in sens if s['vc_kms'] == 250][0]
    word = 'PASS' if g250['pass_'] else 'FAIL'
    P('\n  R5 [%s] at v_c* = 250 (f_norm = %.4f): K_z = %.3f (|d| %.3f vs 2.2: %s) ; V_c in band at all six: %s '
      '=> %s' % (foot, g250['f'], g250['kz'], abs(g250['kz'] - KZ_DATUM), 'PASS' if g250['kz_pass'] else 'FAIL',
                 'PASS' if g250['vc_pass'] else 'FAIL', word))
    OUT['footings'][foot] = dict(
        Mdtot=Mdtot, Mdtot_exact_diag=Mdtot_exact, g_bar_80=gb, g_law_80=gl, vc80_exact=v80e,
        kz_parts=dict(baryon=kz_n, phantom=kz_ph, sis_f1=kz_qp),
        C5=dict(kz_f0=KZ(0.0), kz_rec=KZ_REC[foot], dev=c5a, m1_rerun=kz_m1, m1_rec=M1_REC[foot], pass_=bool(c5)),
        sens=sens, at_vc_star=g250, word_at_vc_star=word,
        band=dict(kz_f0=KZ(0), kz_f1=KZ(1), kz_f_window=f_kz,
                  vc_f0={str(R): VC(0, R) for R in RADII}, vc_f1={str(R): VC(1, R) for R in RADII},
                  vc_f_windows={str(R): fwin[R] for R in RADII}, joint_f_window=joint, joint_vc_window=vwin),
        lfl1_band={str(R): band[R] for R in RADII})

OUT['R5_word'] = 'PASS' if all(OUT['footings'][f]['word_at_vc_star'] == 'PASS' for f in ('canonical', 'alt')) else 'FAIL'
P('\nR5 WORD (both footings, both clauses, v_c* = 250): %s' % OUT['R5_word'])
OUT['meta']['seconds'] = time.time() - T0
(R35 / 'R5_results.json').write_text(json.dumps(OUT, indent=1, default=float))
P('run %.1f s' % (time.time() - T0))
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
