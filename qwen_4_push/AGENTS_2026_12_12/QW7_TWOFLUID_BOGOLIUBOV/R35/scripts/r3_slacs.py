#!/usr/bin/env python3
"""QW7_TWOFLUID_BOGOLIUBOV R3: SLACS f_DM(<R_E) with the two-fluid split (S) on the committed QW6_SLACS_SERSIC_IMF
estimator (frozen baryon family Sersic n = 2.5, Salpeter).

M_dark(<u) = (1-f) Q_sf(<u) + f X min(u/U_out, 1),  Q_sf = the committed capped law charge, X = the record cap,
U_out = 3.5 x_ta (record lens device, DEPARTURES D1), f = min(1, (v_vir/v_c)^3), v_vir = sqrt(G M_tot(<R_out)/R_out).
The aperture mass is linear in the profile: m_dark(f) = (1-f) m_sf + f m_qp; m_sf and m_bar are the committed
lens_fdm numbers (so f = 0 IS the committed estimator).

Run from R35/:  nice -n 10 python3 -B scripts/r3_slacs.py > r3_slacs.out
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
SSI = R35.parent.parent / 'QW6_SLACS_SERSIC_IMF' / 'scripts'
sys.path.insert(0, str(SSI))
import qw6ssi_common as K   # read-only

T0 = time.time()
A0_FULL = {'canonical': 9.360324825027975e-11, 'alt': 1.1312035414413022e-10}
VC_GRID = list(range(250, 381, 10))
VC_STAR = 250.0
BASE = {'canonical': 0.19932, 'alt': 0.22365}
BASE_CHAB = {'canonical': 0.27606, 'alt': 0.30478}
LINE_S, LINE_C = 0.28, 0.58
ALPHA = 1.75


def chab(fs):
    return 1.0 - (1.0 - fs) / ALPHA


def P(*a):
    print(*a, flush=True)


S, SHA = K.Q5.slacs_lenses()
N = len(S)
prof = K.make_profile('n2p5')
P('=' * 110)
P('QW7_TWOFLUID_BOGOLIUBOV  R3  SLACS f_DM(<R_E), two-fluid split (S), frozen family Sersic n = 2.5, Salpeter')
P('=' * 110)
P('data: real_research/data/slacs_auger2009_lenses.tsv sha256 %s N = %d' % (SHA, N))
P('estimator: qwen_4_push/AGENTS_2026_12_12/QW6_SLACS_SERSIC_IMF/scripts/qw6ssi_common.py (read-only, unchanged)')
for f in K.FOOTINGS:
    P('a0[%s] in the committed estimator = %.5e ; full footing value %.16e ; rel diff %.2e (D13)'
      % (f, K.A0[f], A0_FULL[f], K.A0[f] / A0_FULL[f] - 1))
P('lines: median f_S >= %.2f (Salpeter) AND f_C = 1-(1-f_S)/1.75 >= %.2f, both footings; v_c* = %.0f km/s'
  % (LINE_S, LINE_C, VC_STAR))

OUT = dict(meta=dict(lane='QW7_TWOFLUID_BOGOLIUBOV', regime='R3', criteria='FROZEN_CRITERIA.md (193658b5ff)',
                     n_lenses=N, sha256=SHA, profile='sersic n=2.5', imf='salpeter', vc_star=VC_STAR,
                     vc_grid=VC_GRID), footings={})


def lens_parts(d, foot, X, node_lm, node_z):
    """committed baseline + the SIS part for one lens; R_out from the record node (node_lm, node_z)."""
    rb = K.lens_fdm(d, foot, 'salpeter', prof, X)              # committed, unchanged
    a0 = K.A0[foot]
    Mb = 10.0 ** d['lMs']
    rM = math.sqrt(K.G_SI * Mb * K.MSUN / a0)
    Re_u = d['Re_V'] / (rM / K.KPC)
    uE = d['RE'] / (rM / K.KPC)
    p = K.Q5.node('c', foot, node_lm, node_z)[0]
    Rout = 3.5 * float(p['xta']) * float(p['rM'])               # metres
    U = Rout / rM
    Qqp = lambda u: X * np.minimum(np.asarray(u, float) / U, 1.0)
    Quqp = lambda u: np.where(np.asarray(u, float) < U, X / U, 0.0)
    mqp = K.m2d_dim(Quqp, uE, U, M_at_uR=float(Qqp(np.array([uE]))[0]), knots=(U,))
    mqp_an = (X / U) * (U - math.sqrt(U * U - uE * uE) + uE * math.acos(uE / U))
    mu_out = float(prof.mu(np.array([U]), Re_u)[0])
    Q_out = float(np.minimum(K.law_charge(prof, Re_u, np.array([U]))[0], X)[0])
    Mtot = Mb * (mu_out + Q_out)
    vvir = math.sqrt(K.G_SI * Mtot * K.MSUN / Rout) / 1e3
    return dict(name=d['name'], fDM0=rb['f_DM'], m_sf=rb['m_dark'], m_bar=rb['m_bar'], m_qp=mqp, m_qp_an=mqp_an,
                ucap=rb['umax'], U_out=U, R_out_kpc=Rout / K.KPC, uE=uE, R_E_kpc=d['RE'], Q_out=Q_out,
                mu_out=mu_out, X=X, vvir=vvir, node_lm=float(p.get('lm', node_lm)), xta=float(p['xta']))


def fdm(parts, f):
    md = (1 - f) * parts['m_sf'] + f * parts['m_qp']
    return md / (md + parts['m_bar'])


def fn(v, vc):
    return min(1.0, (v / vc) ** 3)


for foot in K.FOOTINGS:
    X = float(K.Q5.node('c', foot, 11.35)[0]['X'])
    P('\n' + '-' * 110)
    P('footing %s   X = %.6f (record cap, node 11.35, z 0.3)' % (foot, X))
    P('-' * 110)
    variants = {'primary(own logMs, z=0.3)': lambda d: (d['lMs'], 0.3),
                'node 11.35, z=0.3': lambda d: (11.35, 0.3),
                'own logMs, own z_l': lambda d: (d['lMs'], d['zl'])}
    FO = {}
    for vname, nf in variants.items():
        rows = [lens_parts(d, foot, X, *nf(d)) for d in S]
        f0 = float(np.median([r['fDM0'] for r in rows]))
        f0_split = float(np.median([fdm(r, 0.0) for r in rows]))
        dqp = max(abs(r['m_qp'] / r['m_qp_an'] - 1) for r in rows)
        capok = all(r['ucap'] < r['U_out'] and abs(r['Q_out'] - X) < 1e-9 for r in rows)
        vv = np.array([r['vvir'] for r in rows])
        sens = []
        for vc in VC_GRID:
            fs = [fn(r['vvir'], vc) for r in rows]
            med = float(np.median([fdm(r, f) for r, f in zip(rows, fs)]))
            sens.append(dict(vc=vc, f_norm_med=float(np.median(fs)), f_norm_min=float(min(fs)),
                             f_norm_max=float(max(fs)), med_S=med, med_C=chab(med),
                             pass_=bool(med >= LINE_S and chab(med) >= LINE_C)))
        band_lo = float(np.median([fdm(r, 0.0) for r in rows]))
        band_hi = float(np.median([fdm(r, 1.0) for r in rows]))
        fmax_lens = [max(fdm(r, 0.0), fdm(r, 1.0)) for r in rows]
        req = [LINE_S / (1 - LINE_S) * r['m_bar'] for r in rows]
        n_reach = int(sum(1 for r, q in zip(rows, req) if max(r['m_sf'], r['m_qp']) >= q))
        ratio_qp_sf = float(np.median([r['m_qp'] / r['m_sf'] for r in rows]))
        FO[vname] = dict(base_committed_med=f0, base_split_med=f0_split,
                         base_dev=max(abs(fdm(r, 0.0) - r['fDM0']) for r in rows),
                         sis_projection_check_maxrel=dqp, cap_inside_Rout=capok,
                         vvir=dict(med=float(np.median(vv)), min=float(vv.min()), max=float(vv.max())),
                         R_out_kpc_med=float(np.median([r['R_out_kpc'] for r in rows])),
                         U_out_med=float(np.median([r['U_out'] for r in rows])),
                         sens=sens, band=dict(f0=band_lo, f1=band_hi, f0_C=chab(band_lo), f1_C=chab(band_hi)),
                         med_lens_max_over_f=float(np.median(fmax_lens)), n_lenses_reach_0p28=n_reach,
                         m_qp_over_m_sf_med=ratio_qp_sf,
                         per_lens=[dict(name=r['name'], vvir=r['vvir'], R_out_kpc=r['R_out_kpc'], U_out=r['U_out'],
                                        uE=r['uE'], m_sf=r['m_sf'], m_qp=r['m_qp'], m_bar=r['m_bar'],
                                        fDM0=r['fDM0'], fDM1=fdm(r, 1.0),
                                        f_norm_250=fn(r['vvir'], 250.0),
                                        fDM_250=fdm(r, fn(r['vvir'], 250.0))) for r in rows])
        P('\n  [%s]  R_out median %.1f kpc (U_out median %.1f r_M); cap radius inside R_out for all lenses: %s'
          % (vname, FO[vname]['R_out_kpc_med'], FO[vname]['U_out_med'], capok))
        P('    v_vir (Salpeter M_tot at R_out): median %.2f, min %.2f, max %.2f km/s'
          % (FO[vname]['vvir']['med'], vv.min(), vv.max()))
        P('    CONTROL f = 0: committed lens_fdm median %.5f (record %.5f, |d| %.1e) ; split at f = 0 median %.5f ; '
          'max per-lens |d| %.1e' % (f0, BASE[foot], abs(f0 - BASE[foot]), f0_split, FO[vname]['base_dev']))
        P('    SIS projection vs analytic: max rel %.2e' % dqp)
        P('    %-6s %-24s %-10s %-10s %s' % ('v_c', 'f_norm med (min-max)', 'f_S med', 'f_C map', 'word'))
        for s in sens:
            P('    %-6d %.4f (%.4f-%.4f)     %-10.5f %-10.5f %s' % (s['vc'], s['f_norm_med'], s['f_norm_min'],
                                                                     s['f_norm_max'], s['med_S'], s['med_C'],
                                                                     'PASS' if s['pass_'] else 'FAIL'))
        P('    §4 band (all lenses at one f): median f_S at f=0 %.5f, at f=1 %.5f (Chabrier map %.5f / %.5f); '
          'line 0.28 / 0.58' % (band_lo, band_hi, chab(band_lo), chab(band_hi)))
        P('    per-lens best over f in [0,1]: median %.5f ; lenses whose band reaches f_S = 0.28: %d / %d ; '
          'median m_qp/m_sf %.4f' % (FO[vname]['med_lens_max_over_f'], n_reach, N, ratio_qp_sf))
    prim = FO['primary(own logMs, z=0.3)']
    s250 = [s for s in prim['sens'] if s['vc'] == 250][0]
    ctrl = abs(prim['base_committed_med'] - BASE[foot]) < 1e-5 and prim['base_dev'] < 1e-12
    word = 'PASS' if s250['pass_'] else 'FAIL'
    P('\n  R3 [%s] at v_c* = 250: median f_S = %.5f (line >= 0.28), f_C = %.5f (line >= 0.58); f_norm median %.4f'
      ' => %s ; f = 0 control %s' % (foot, s250['med_S'], s250['med_C'], s250['f_norm_med'], word,
                                    'PASS' if ctrl else 'FAIL'))
    OUT['footings'][foot] = dict(X=X, variants=FO, word_at_vc_star=word, at_vc_star=s250, control_f0=bool(ctrl),
                                 comparators=dict(base_S=BASE[foot], base_C=BASE_CHAB[foot], datum_S=0.310,
                                                  datum_C=0.605, identity=0.6057142857))

words = [OUT['footings'][f]['word_at_vc_star'] for f in K.FOOTINGS]
OUT['R3_word'] = 'PASS' if all(w == 'PASS' for w in words) else 'FAIL'
P('\nR3 WORD (both footings, v_c* = 250): %s' % OUT['R3_word'])
OUT['meta']['seconds'] = time.time() - T0
(R35 / 'R3_results.json').write_text(json.dumps(OUT, indent=1, default=float))
P('run %.1f s' % (time.time() - T0))
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
