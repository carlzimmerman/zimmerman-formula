#!/usr/bin/env python3
"""RPC1 DR3 rehearsal (FROZEN_CRITERIA section 6). NON-SCORING: code path only,
evidence for nothing. El-Badry, Rix & Heintz (2021) pairs, two gaia_source DR3
solutions per pair, frozen window 25-100 pc, 1-4 arcsec, 50-400 AU."""
import json, os
import numpy as np
from astropy.io import fits
import rpc1_common as C
import rpc1_analyse as A

PATH = os.path.join(C.ROOT, 'real_research', 'data', 'widebinaries', 'all_columns_catalog.fits.gz')
cols = ['ra1', 'dec1', 'parallax1', 'parallax2', 'parallax_error1', 'parallax_error2', 'pmra1', 'pmra2',
        'pmdec1', 'pmdec2', 'pmra_error1', 'pmra_error2', 'pmdec_error1', 'pmdec_error2', 'ruwe1', 'ruwe2',
        'ipd_frac_multi_peak1', 'ipd_frac_multi_peak2', 'phot_g_mean_mag1', 'phot_g_mean_mag2',
        'pairdistance', 'R_chance_align', 'dr2_radial_velocity1', 'dr2_radial_velocity2',
        'dr2_radial_velocity_error1', 'dr2_radial_velocity_error2']
with fits.open(PATH, memmap=True) as h:
    d = h[1].data
    pre = np.array(d['parallax1'], 'f8') > 9.0
    D = {k: np.array(d[k], 'f8')[pre] for k in cols}
print('El-Badry rows with parallax1 > 9 mas:', int(pre.sum()))

aN, dN = np.radians(192.85948), np.radians(27.12825)
ra, dec = np.radians(D['ra1']), np.radians(D['dec1'])
b = np.degrees(np.arcsin(np.sin(dec) * np.sin(dN) + np.cos(dec) * np.cos(dN) * np.cos(ra - aN)))
w1, w2 = D['parallax_error1'] ** -2, D['parallax_error2'] ** -2
plx = (w1 * D['parallax1'] + w2 * D['parallax2']) / (w1 + w2)
d1, d2 = 1000 / D['parallax1'], 1000 / D['parallax2']
sdd = np.hypot(1000 * D['parallax_error1'] / D['parallax1'] ** 2, 1000 * D['parallax_error2'] / D['parallax2'] ** 2)
theta = D['pairdistance'] * 3600
dmu_ra, dmu_de = D['pmra2'] - D['pmra1'], D['pmdec2'] - D['pmdec1']
dpm = np.hypot(dmu_ra, dmu_de)
e_ra, e_de = np.hypot(D['pmra_error1'], D['pmra_error2']), np.hypot(D['pmdec_error1'], D['pmdec_error2'])
s_dpm = np.sqrt((dmu_ra * e_ra) ** 2 + (dmu_de * e_de) ** 2) / np.maximum(dpm, 1e-9)
vt, Mt, s_au, dist, vc = C.vtilde_registered(plx, theta, D['phot_g_mean_mag1'], D['phot_g_mean_mag2'], dpm)
s_vt = np.sqrt((4.74047 * s_dpm * dist / 1000 / vc) ** 2 + (0.5 * vt * sdd / dist) ** 2)
erv = np.hypot(D['dr2_radial_velocity_error1'], D['dr2_radial_velocity_error2'])
both = np.isfinite(D['dr2_radial_velocity1']) & np.isfinite(D['dr2_radial_velocity2'])
rv_bad = both & (np.abs(D['dr2_radial_velocity1'] - D['dr2_radial_velocity2']) > np.maximum(3 * erv, 3 * vc))

cuts = [
    ('distance 25-100 pc', (dist >= C.D_MIN_PC) & (dist < C.D_MAX_PC)),
    ('theta 1-4 arcsec', (theta >= C.TH_MIN) & (theta < C.TH_MAX)),
    ('s 50-400 AU', (s_au >= C.S_MIN_AU) & (s_au < C.S_MAX_AU)),
    ('|b|>15', np.abs(b) > C.B_MIN),
    ('G<17 both', (D['phot_g_mean_mag1'] < C.G_MAX) & (D['phot_g_mean_mag2'] < C.G_MAX)),
    ('plx S/N>=40 both', (D['parallax1'] / D['parallax_error1'] >= 40) & (D['parallax2'] / D['parallax_error2'] >= 40)),
    ('plx consistency', np.abs(d1 - d2) < np.minimum(4 * sdd, 8)),
    ('mass range', (Mt > C.M_LO) & (Mt < C.M_HI)),
    ('R_chance<0.01', D['R_chance_align'] < 0.01),
    ('RV screen', ~rv_bad),
    ('vtilde error', s_vt <= 0.1 * np.maximum(1, vt / 2)),
]
keep = np.ones(len(vt), bool); flow = []
for name, m in cuts:
    keep &= m; flow.append((name, int(keep.sum()))); print(f"  {name:22s} {keep.sum():7d}")
ruwe = (D['ruwe1'] < 1.4) & (D['ruwe2'] < 1.4)
ipd = (D['ipd_frac_multi_peak1'] <= 2) & (D['ipd_frac_multi_peak2'] <= 2)

res = {'flow': flow, 'rows': {}}
twin_ok = json.load(open(os.path.join(C.HERE, 'rpc1_twin.json')))['twin_ok']
print('\nDR3 REHEARSAL -- NON-SCORING, CODE PATH ONLY, EVIDENCE FOR NOTHING')
for tag, m in (('DR3 RUWE<1.4 both (as printed)', keep & ruwe), ('DR3 no RUWE cut', keep),
               ('DR3 RUWE<1.4 + ipd<=2 both', keep & ruwe & ipd)):
    r = A.score(vt[m], 0.0, twin_ok); res['rows'][tag] = r; print(A.fmt(tag, r))
m = keep & ruwe
r2 = A.score(1.2 * vt[m], 0.0, twin_ok); res['rows']['T2 twin: DR3 v x 1.2'] = r2; print(A.fmt('T2 twin: DR3 v x 1.2', r2))
t2_ok = abs(r2['gamma_th'] / res['rows']['DR3 RUWE<1.4 both (as printed)']['gamma_th'] - 1.2) < 1e-3
print('T2', 'PASSES' if t2_ok else 'FAILS', '(both gammas scale by 1.2)')
res['t2_ok'] = bool(t2_ok)
yb = A.ybins(vt[m], Mt[m], s_au[m]); A.print_ybins(yb); res['ybins'] = yb
json.dump(res, open(os.path.join(C.HERE, 'rpc1_dr3_rehearsal.json'), 'w'), indent=1, default=float)
