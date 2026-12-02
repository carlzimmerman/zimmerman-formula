#!/usr/bin/env python3
"""RPC1 DR4 run (FROZEN_CRITERIA sections 2-5): cut flow, the twin re-run at the
DR4 primary N, primary and secondary labels, variants and y bins (both footings)."""
import json, os, subprocess, sys
import numpy as np
from astropy.table import Table
import rpc1_common as C
import rpc1_analyse as A

t = Table.read(os.path.join(C.HERE, 'data', 'rpc1_dr4_pairs.fits'))
def col(name, fill=np.nan):
    c = t[name]
    a = np.array(c.filled(fill) if hasattr(c, 'filled') else c, dtype='f8')
    return a
stype = np.array([str(x).strip() for x in t['solution_type']])
plx, eplx = col('parallax'), col('parallax_error')
theta = col('separation') / 1000.0
g1, g2, b = col('g_mag1'), col('g_mag2'), col('b_gal')
pmra_d, pmde_d = col('pmra_diff'), col('pmdec_diff')
epra, epde = col('pmra_diff_error'), col('pmdec_diff_error')
jit, eff = col('astrometric_jitter'), col('efficiency')
np1, np2 = col('npairs1', 1.0), col('npairs2', 1.0)
rv1, rv2, erv1, erv2 = col('rv1'), col('rv2'), col('erv1'), col('erv2')

print('rows returned:', len(t))
print('solution types:', {k: int(v) for k, v in zip(*np.unique(stype, return_counts=True))})
fixed = stype == C.FIXED
diverse = np.isin(stype, C.DIVERSE)
good = np.isin(stype, C.GOOD_TYPES)
dpm = np.where(fixed, 0.0, np.hypot(pmra_d, pmde_d))
s_dpm = np.sqrt((pmra_d * epra) ** 2 + (pmde_d * epde) ** 2) / np.maximum(dpm, 1e-9)
vt, Mt, s_au, dist, vc = C.vtilde_registered(plx, theta, g1, g2, dpm)
s_vt = np.sqrt((4.74047 * s_dpm * dist / 1000 / vc) ** 2 + (0.5 * vt * eplx / plx) ** 2)
erv = np.hypot(erv1, erv2)
both = np.isfinite(rv1) & np.isfinite(rv2)
rv_bad = both & (np.abs(rv1 - rv2) > np.maximum(3 * erv, 3 * vc))
with np.errstate(invalid='ignore'):
    K = {
        'distance 25-100 pc': (dist >= C.D_MIN_PC) & (dist < C.D_MAX_PC),
        'theta 1-4 arcsec': (theta >= C.TH_MIN) & (theta < C.TH_MAX),
        's 50-400 AU': (s_au >= C.S_MIN_AU) & (s_au < C.S_MAX_AU),
        '|b|>15': np.abs(b) > C.B_MIN,
        'G<17 both': (g1 < C.G_MAX) & (g2 < C.G_MAX),
        'plx S/N>=40': plx / eplx >= C.PLX_SN_MIN,
        'mass range': (Mt > C.M_LO) & (Mt < C.M_HI),
        'jitter<0.5 & eff>=0.05': (jit < C.JITTER_MAX) & (eff >= C.EFF_MIN),
        'no third source <4"': (np1 <= 1) & (np2 <= 1),
        'RV screen': ~rv_bad,
        'Diverse removed': ~diverse,
    }
    vterr_ok = fixed | (s_vt <= 0.1 * np.maximum(1, vt / 2))


def select(over=None, drop=(), extra=None, vterr=True, fixed_in=True):
    k = dict(K); k.update(over or {})
    m = np.ones(len(t), bool)
    for name, mm in k.items():
        if name not in drop:
            m &= mm
    if extra is not None:
        m &= extra
    ff = float(np.mean(fixed[m])) if m.sum() else 0.0
    if not fixed_in:
        m &= ~fixed
    if vterr:
        m &= vterr_ok
    return m, ff


flow, m = [], np.ones(len(t), bool)
for name, mm in K.items():
    m &= mm; flow.append((name, int(m.sum())))
fixed_frac = float(np.mean(fixed[m])) if m.sum() else 0.0
m &= vterr_ok; flow.append(('vtilde error (not Fixed)', int(m.sum())))
for name, n in flow:
    print(f'  {name:26s} {n:7d}')
print(f'  Fixed share of the otherwise-selected pairs: {fixed_frac:.4f} (limit {C.FIXED_FRAC_MAX})')
prim, _ = select()
N = int(np.sum(np.isfinite(vt[prim]) & (vt[prim] < C.VTCAP)))

# twin at the DR4 primary N (criteria section 5)
subprocess.run([sys.executable, '-B', os.path.join(C.HERE, 'rpc1_twin.py'), '--n', str(max(N, 50)),
                '--out', 'rpc1_twin_dr4N.json'], check=True, cwd=C.HERE)
twin_ok = json.load(open(os.path.join(C.HERE, 'rpc1_twin_dr4N.json')))['twin_ok']
print('twin at DR4 N =', N, ':', 'PASSES' if twin_ok else 'FAILS')

res = dict(flow=flow, fixed_frac=fixed_frac, N_primary=N, twin_ok_at_N=bool(twin_ok), rows={},
           solution_types={k: int(v) for k, v in zip(*np.unique(stype, return_counts=True))})
print('\nDR4 PRIMARY (headline = primary label)')
r = A.score(vt[prim], fixed_frac, twin_ok); res['rows']['PRIMARY'] = r; print(A.fmt('PRIMARY', r))
print('\nVariants (information only, no label weight)')
var = {
    'V1 theta 0.4-1.0 arcsec': select(over={'theta 1-4 arcsec': (theta >= C.TH_MIN_VAR) & (theta < C.TH_MIN)}),
    'V2 Fixed excluded': select(fixed_in=False),
    'V3 Linear only': select(extra=(stype == 'ResolvedPairLinear')),
    'V4a s 50-150 AU': select(extra=(s_au < 150)),
    'V4b s 150-400 AU': select(extra=(s_au >= 150)),
    'V5 d < 50 pc': select(extra=(dist < 50)),
    'V6 multiplicity screen off': select(drop=('no third source <4"',)),
    'V7 Diverse included': select(drop=('Diverse removed',)),
}
for tag, (mm, ff) in var.items():
    if mm.sum() < C.N_MIN:
        print(f'{tag:34s} N={mm.sum()} (< {C.N_MIN}, not scored)'); continue
    r = A.score(vt[mm], ff, twin_ok); res['rows'][tag] = r; print(A.fmt(tag, r))
yb = A.ybins(vt[prim], Mt[prim], s_au[prim]); A.print_ybins(yb); res['ybins'] = yb
json.dump(res, open(os.path.join(C.HERE, 'rpc1_dr4_result.json'), 'w'), indent=1, default=float)
