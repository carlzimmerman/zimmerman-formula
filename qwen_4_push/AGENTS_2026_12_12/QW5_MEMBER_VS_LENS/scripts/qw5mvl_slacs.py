#!/usr/bin/env python3
"""QW5_MEMBER_VS_LENS  A4, A5, P1 - the SLACS Einstein-radius dark fraction, per cell and per IMF.

Takes the committed member to the record's frozen SLACS facts.  For every one of the 70 Auger+2009 lenses,
at that lens's own u_E = R_E/r_M(M_b, IMF) and its own stellar mass (Chabrier or Salpeter), the member's
projected dark fraction inside R_E is computed with the record's estimator
    f_DM(<R) = 1 - 1/B = M_2D,dark / (M_b + M_2D,dark),   point baryon, B = M_lens,2D/M_b,2D,
and compared with the frozen data medians (60.5% Chabrier, 31.0% Salpeter) and with the record's registered
prediction (SLX1: 25.2% / 28.0% Chabrier, 17.7% / 20.0% Salpeter).  A4 is the data-read control; A5 is the
mass port (the construction re-run at log10 M_b = 11.3, variant c, both footings); P1 is the comparison.

Writes QW5MVL_slacs.out and QW5MVL_slacs.json.

Run: python3 -B scripts/qw5mvl_slacs.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
"""
import json
import math
import resource
import sys
import time
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(HERE))
import qw5mvl_common as K  # noqa: E402

T0 = time.time()
LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


FROZEN_FPRED = {'canonical|Chabrier': 0.2522780581085972, 'canonical|Salpeter': 0.17734625829446565,
                'alt|Chabrier': 0.27984219463097515, 'alt|Salpeter': 0.1999284537977532}   # SLX1 5ae71b2c0d
FROZEN_FOBS = {'Chabrier': 0.605, 'Salpeter': 0.310}
IMFS = ('Chabrier', 'Salpeter')
LM = {'Chabrier': 'lMc', 'Salpeter': 'lMs'}

P('=' * 110)
P('QW5_MEMBER_VS_LENS  P1: the member\'s f_DM(<R_E) against the frozen SLACS facts')
P('=' * 110)
P('member: the committed profile of QW5_INNER_MATCH (0ee9ada7cc), six cells at log10 M_b = 10.75, z = 0.3;')
P('        the lensing mass is T = 1 + Q (THEORY.md); the baryon is a point mass M_b at the origin.')
P('estimator (SLX1 5ae71b2c0d): f_DM(<R_E) = 1 - 1/B, B = M_lens,2D(<R_E)/M_b,2D(<R_E), point baryon;')
P('        per lens at its own u_E = R_E/r_M(M_b, IMF) with its own stellar mass (the same IMF on both sides).')
P('data (SLX1 frozen): f_DM,obs = 60.5%% Chabrier (16-84 50.0-67.0), 31.0%% Salpeter (10.0-41.0), 70 lenses.')
P('record prediction (SLX1, de Vaucouleurs stars, cylinder): 25.2%% / 28.0%% Chabrier, 17.7%% / 20.0%% Salpeter.')
P('footings never pooled: canonical a0 = %.4e, alt a0 = %.4e m/s^2.' % (K.A0['canonical'], K.A0['alt']))
P('')

# ------------------------------------------------------------------ A4 the data read
S, sha = K.slacs_lenses()
P('-' * 110)
P('A4  data read (control): committed Auger+2009 SLACS table, frozen sha256, 70 lenses, the frozen medians')
ok_sha = (sha == K.SLACS_SHA)
P('    sha256 %s ; N = %d (frozen N = 70) -> %s' % ('MATCHES' if ok_sha else 'DIFFERS ' + sha, len(S),
                                                   'PASS' if (ok_sha and len(S) == 70) else 'FAIL'))
RE = np.array([d['RE'] for d in S])
off = np.array([math.log10(K.slacs_sigma_crit(d) * math.pi * (d['RE'] * K.KPC) ** 2 / K.MSUN) - d['lME'] for d in S])
ok_geo = bool(abs(np.median(off)) <= 0.01 and off.std() <= 0.01)
P('    M_E geometry (Sigma_crit pi R_E^2 vs the table Mass): median %+.4f dex, scatter %.4f dex -> %s'
  % (np.median(off), off.std(), 'PASS' if ok_geo else 'FAIL'))
Fc = np.array([d['Fc'] for d in S], float)
Fs = np.array([d['Fs'] for d in S], float)
fobs_c = float(np.median(1.0 - Fc))
fobs_s = float(np.median(1.0 - Fs))
ok_obs = bool(abs(fobs_c - FROZEN_FOBS['Chabrier']) <= 1e-3 and abs(fobs_s - FROZEN_FOBS['Salpeter']) <= 1e-3)
P('    f_DM,obs median: Chabrier %.4f (frozen %.3f) ; Salpeter %.4f (frozen %.3f) -> %s'
  % (fobs_c, FROZEN_FOBS['Chabrier'], fobs_s, FROZEN_FOBS['Salpeter'], 'PASS' if ok_obs else 'FAIL'))
P('    median R_E = %.4f kpc ; median V-band Re = %.4f kpc ; z_l = %.3f, z_s = %.3f (medians)'
  % (np.median(RE), np.median([d['Re_V'] for d in S]), np.median([d['zl'] for d in S]), np.median([d['zs'] for d in S])))
P('    A4 %s' % ('PASS' if (ok_sha and len(S) == 70 and ok_geo and ok_obs) else 'FAIL'))
P('')

# ------------------------------------------------------------------ A5 the mass port
P('-' * 110)
P('A5  mass port (diagnostic, gate: the construction completes at log10 M_b = 11.3, z = 0.3)')
A5 = {}
a5_ok = True
for f in K.FOOTINGS:
    try:
        m = K.build_member('c', f, log10Mb=11.3, z=0.3)
        q3 = float(m['c'][3] - 10 * m['c'][5] / m['eta'] ** 2)
        ok = bool(m['resid'] <= 1e-6 and abs(float(m['Q'](np.array([m['um']]))[0])
                                            - float(m['Q_rec'](np.array([m['um']]))[0])) <= 1e-9 * 35.0)
        a5_ok &= ok
        m6 = K.member_stored('c', f)
        P('    %-10s log10 M_b 11.3: grid node %.2f (z %.2f) ; x_ta %.4f ; eta %.4f ; solver residual %.1e ;'
          ' q3 = %.6f (10.75 cell %.6f) ; max|p| = %.2e -> %s'
          % (f, m['grid_lmg'], m['grid_z'], m['x_ta'], m['eta'], m['resid'], q3,
             float(m6['c'][3] - 10 * m6['c'][5] / m6['eta'] ** 2),
             float(abs((m['Q'](np.array([m['um']]))[0] - m['C'](np.array([m['um']]))[0]) / m['um'] ** 2)),
             'PASS' if ok else 'FAIL'))
        A5[f] = dict(ok=bool(ok), x_ta=m['x_ta'], eta=m['eta'], q3=q3, resid=m['resid'], grid_lmg=m['grid_lmg'],
                     grid_z=m['grid_z'])
    except Exception as e:
        a5_ok = False
        A5[f] = dict(ok=False, error=repr(e))
        P('    %-10s FAILED: %s' % (f, repr(e)))
P('    A5 %s' % ('PASS 2/2' if a5_ok else 'OPEN / FAIL'))
P('    A5 cluster leg (log10 M_b = 13.9, the frozen criterion): NOT EVALUABLE as frozen - the committed RGK1')
P('       node grid ends at LMG = 13.0 and the compensated table at 11.3, so the record supplies no cluster')
P('       charge.  The nearest in-grid node (12.9, z = 0.1) is attempted below as the diagnostic:')
for f in K.FOOTINGS:
    try:
        mc = K.build_member('c', f, log10Mb=12.9, z=0.1)
        okc = bool(mc['resid'] <= 1e-6)
        A5[f + '|12.9'] = dict(attempted=True, resid=mc['resid'], x_ta=mc['x_ta'], eta=mc['eta'],
                               gate_pass=okc, grid_lmg=mc['grid_lmg'], grid_z=mc['grid_z'],
                               q3=float(mc['c'][3] - 10 * mc['c'][5] / mc['eta'] ** 2))
        P('       %-10s log10 M_b = 12.9: solver residual %.2e (frozen gate 1e-6) -> %s ; x_ta %.3f ; eta %.3f ;'
          ' q3 %.5f' % (f, mc['resid'], 'PASS' if okc else 'FAIL (the cluster-mass member is OPEN)', mc['x_ta'],
                        mc['eta'], float(mc['c'][3] - 10 * mc['c'][5] / mc['eta'] ** 2)))
    except Exception as e:
        A5[f + '|12.9'] = dict(attempted=True, error=repr(e))
        P('       %-10s log10 M_b = 12.9: construction FAILED (%s) -> the cluster-mass member is OPEN' % (f, repr(e)))
P('')

# ------------------------------------------------------------------ P1
P('-' * 110)
P('P1  the member\'s f_DM(<R_E): per cell, per IMF, per footing (member profile at each lens\'s own u_E)')
P('    classification (frozen): MATCH iff |f_pred - f_obs| <= 0.05 ; GAP iff > 0.05 and f_pred >= f_obs/10 ;')
P('    FAIL iff f_pred < f_obs/10.  The record-side column is the SAME estimator applied to the record\'s')
P('    own inner charge Mph (point baryon), for the estimator-systematic comparison with SLX1.')
P1 = {}
for f in K.FOOTINGS:
    m6 = K.member_stored('c', f)
    prof_law = K.law_profile(f)
    mport = None
    if a5_ok:
        try:
            mport = K.build_member('c', f, log10Mb=11.3, z=0.3)
        except Exception:
            mport = None
    # tables of m2d for the interpolation (the u_E range is narrow; validated below)
    def tab(prof, lo=0.03, hi=0.9, n=40, ngl=64):
        us = np.geomspace(lo, hi, n)
        ms = np.array([K.m2d_dim(prof, u, ngl=ngl) for u in us])
        return us, ms

    for imf in IMFS:
        uE = np.array([d['RE'] * K.KPC / K.r_M(10 ** d[LM[imf]], f) for d in S])
        lo, hi = float(uE.min()) * 0.9, float(uE.max()) * 1.1
        for label, prof in (('member', m6), ('record', prof_law)):
            us, ms = tab(prof, max(1e-4, lo), hi)
            fv = np.exp(np.interp(np.log(uE), np.log(us), np.log(ms)))
            fv = fv / (1.0 + fv)
            # interpolation validation at three mid points
            chk = 0.0
            for u in (0.5 * (us[5] + us[6]), 0.5 * (us[20] + us[21]), 0.5 * (us[35] + us[36])):
                mm = K.m2d_dim(prof, u, ngl=64)
                chk = max(chk, abs(np.exp(np.interp(np.log(u), np.log(us), np.log(ms))) / mm - 1.0))
            if label == 'member':
                P('    %-10s %-9s interpolant validation: max |m2d_interp/m2d_direct - 1| = %.2e' % (f, imf, chk))
            med = float(np.median(fv))
            lo84, hi84 = float(np.percentile(fv, 16)), float(np.percentile(fv, 84))
            obs = FROZEN_FOBS[imf]
            gap = med - obs
            if abs(gap) <= 0.05:
                word = 'MATCH'
            elif med < obs / 10.0:
                word = 'FAIL'
            else:
                word = 'GAP'
            if label == 'member':
                P('    %-10s %-9s member f_DM(<R_E): %.6f  (16-84 %.6f-%.6f) | data %.3f | gap %+.4f | f/obs %.4f -> %s'
                  % (f, imf, med, lo84, hi84, obs, gap, med / obs if obs else float('nan'), word))
                P('               u_E range %.4f - %.4f (median %.4f) ; |f_pred - obs| = %.4f (threshold 0.05)'
                  % (uE.min(), uE.max(), float(np.median(uE)), abs(gap)))
                P1[f'{f}|{imf}'] = dict(member_median=med, member_16=lo84, member_84=hi84, obs=obs, gap=gap,
                                        f_over_obs=med / obs if obs else None, word=word,
                                        u_E_min=float(uE.min()), u_E_max=float(uE.max()),
                                        u_E_median=float(np.median(uE)),
                                        fpred_record_SLX1=FROZEN_FPRED[f'{f}|{imf}'],
                                        interp_check=float(chk))
            else:
                P('               record-side (same point-baryon estimator, charge = Mph): %.6f  (16-84 %.6f-%.6f)'
                  ' ; member/record = %.4f'
                  % (med, lo84, hi84, P1[f'{f}|{imf}']['member_median'] / med if med else float('nan')))
                P1[f'{f}|{imf}'].update(record_same_estimator=med, record_16=lo84, record_84=hi84,
                                        member_over_record=P1[f'{f}|{imf}']['member_median'] / med if med else None)
        if mport is not None:
            us, ms = tab(mport, max(1e-4, lo), hi)
            fv = np.exp(np.interp(np.log(uE), np.log(us), np.log(ms)))
            fv = fv / (1.0 + fv)
            medP = float(np.median(fv))
            P('               port to log10 M_b = 11.3 (variant c): member f_DM(<R_E) = %.6f ; member(11.3)/member(10.75) = %.4f'
              % (medP, medP / P1[f'{f}|{imf}']['member_median']))
            P1[f'{f}|{imf}'].update(port_11p3_median=medP,
                                    port_ratio=medP / P1[f'{f}|{imf}']['member_median'])
P('')

# ------------------------------------------------------------------ per-lens sample
P('-' * 110)
P('P1  per-lens sample (first 10 lenses, canonical, Chabrier): R_E, M_b, u_E, member f_DM, data f_DM')
P('    %-12s %-8s %-12s %-9s %-12s %-10s' % ('lens', 'R_E [kpc]', 'M_b [Msun]', 'u_E', 'f_member', 'f_obs'))
m6 = K.member_stored('c', 'canonical')
for d in S[:10]:
    Mb = 10 ** d['lMc']
    u = d['RE'] * K.KPC / K.r_M(Mb, 'canonical')
    fm = K.m2d_dim(m6, u) / (1 + K.m2d_dim(m6, u))
    P('    %-12s %-8.3f %-12.4e %-9.4f %-12.6f %-10.3f' % (d['name'], d['RE'], Mb, u, fm, 1 - d['Fc']))
P('')

rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
rss_mb = rss / (1024.0 * 1024.0) if sys.platform == 'darwin' else rss / 1024.0
P('=' * 110)
P('SUMMARY  A4 %s ; A5 %s ; P1 words: %s'
  % ('PASS' if (ok_sha and len(S) == 70 and ok_geo and ok_obs) else 'FAIL', 'PASS' if a5_ok else 'OPEN',
     ' '.join('%s->%s' % (k, v['word']) for k, v in P1.items() if 'word' in v)))
P('run %.1f s ; peak RSS %.1f MB' % (time.time() - T0, rss_mb))
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')

OUT = dict(lane='QW5_MEMBER_VS_LENS', part='slacs', wave='2026-12-12',
           data=dict(sha256=sha, sha_ok=bool(ok_sha), N=len(S), frozen='real_research/data/slacs_auger2009_lenses.tsv',
                     medians=dict(RE_kpc=float(np.median(RE)), ReV_kpc=float(np.median([d['Re_V'] for d in S])),
                                  zl=float(np.median([d['zl'] for d in S])), zs=float(np.median([d['zs'] for d in S])),
                                  f_obs_Chabrier=fobs_c, f_obs_Salpeter=fobs_s),
                     ME_geometry=dict(median_dex=float(np.median(off)), scatter_dex=float(off.std())),
                     A4_pass=bool(ok_sha and len(S) == 70 and ok_geo and ok_obs)),
           A5=A5, A5_pass=bool(a5_ok), P1=P1,
           frozen_fpred_SLX1=FROZEN_FPRED, frozen_fobs=FROZEN_FOBS,
           per_lens=[dict(name=d['name'], RE_kpc=float(d['RE']), zl=float(d['zl']), zs=float(d['zs']),
                          lMc=float(d['lMc']), lMs=float(d['lMs']), Fc=float(d['Fc']), Fs=float(d['Fs']))
                     for d in S],
           seconds=round(time.time() - T0, 2), peak_rss_MB=round(rss_mb, 2),
           note='Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.')
(LANE / 'QW5MVL_slacs.json').write_text(json.dumps(OUT, indent=1, default=float) + '\n')
(LANE / 'QW5MVL_SLACS.out').write_text('\n'.join(LOG) + '\n')
print('written QW5MVL_slacs.json and QW5MVL_SLACS.out')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
