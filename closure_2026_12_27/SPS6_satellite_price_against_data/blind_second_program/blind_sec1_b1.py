"""SPS6 blind: Section 1 (A1, A2) and Section 2 B1. Usage:
python3 -I blind_sec1_b1.py dwarf_mw.csv dwarf_m31.csv OUTPREFIX [--priceoff]
Writes OUTPREFIX_sec1.txt, OUTPREFIX_b1.txt, OUTPREFIX_b1.json (or *_priceoff_* with the flag)."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from blind_common import *

mw_path, m31_path, pref = sys.argv[1], sys.argv[2], sys.argv[3]
PRICEOFF = '--priceoff' in sys.argv
tag = '_priceoff' if PRICEOFF else ''
rng = np.random.default_rng(20261227)
NDRAW = 1000


def stellar_mass(MV):
    return 2.0 * 10 ** (-0.4 * (MV - 4.83))


def base(row):
    MV = fnum(row['M_V'])
    Rp = fnum(row['rhalf_sph_physical']) / 1000.0   # kpc, projected
    sig = fnum(row['vlos_sigma'])
    sig_ul = fnum(row['vlos_sigma_ul'])
    Ms = stellar_mass(MV)
    r12 = 4.0 / 3.0 * Rp
    if np.isfinite(sig) and sig > 0:
        M12 = 3 * sig ** 2 * r12 / G
        sstar = min(1.0, 0.5 * Ms / M12)
        Qown = 9.0 / (4 * np.pi * (G * 1e3) * (r12 * 1e3) ** 2 * sig)  # Msun pc^-3 (km/s)^-3
    else:
        M12, sstar, Qown = np.nan, 1.0, np.nan
    return dict(key=row['key'], MV=MV, Ms=Ms, Rp=Rp, r12=r12, sig=sig, sig_ul=sig_ul,
                M12=M12, sstar=sstar, Qown=Qown)


# ---------- samples ----------
mw_rows, m31_rows = load(mw_path), load(m31_path)
sample = {'mw': [], 'm31': []}
log = []
for row in mw_rows:
    k = row['key']
    need = [fnum(row[c]) for c in ['distance', 'vlos_systemic', 'pmra', 'pmdec', 'M_V', 'rhalf_sph_physical']]
    if row['confirmed_galaxy'] != '1':
        log.append('mw %s: not a confirmed galaxy' % k); continue
    if k in EXCLUDE:
        log.append('mw %s: left out by name' % k); continue
    if not all(np.isfinite(need)):
        log.append('mw %s: missing distance/vlos/pm/M_V/rhalf' % k); continue
    pos, vel = galactocentric(fnum(row['ra']), fnum(row['dec']), need[0], need[1], need[2], need[3])
    r = np.linalg.norm(pos[0])
    if r > 300:
        log.append('mw %s: Galactocentric r = %.1f > 300 kpc' % (k, r)); continue
    b = base(row); b.update(row=row, r=r, pos=pos[0], vel=vel[0], gc_lvdb=fnum(row['distance_gc']))
    sample['mw'].append(b)

n31 = unit_icrs(M31_RA, M31_DEC)
vg31 = v_gsr(M31_RA, M31_DEC, M31_VH)
for row in m31_rows:
    k = row['key']
    need = [fnum(row[c]) for c in ['distance', 'vlos_systemic', 'M_V', 'rhalf_sph_physical', 'distance_m31']]
    if row['confirmed_galaxy'] != '1':
        log.append('m31 %s: not a confirmed galaxy' % k); continue
    if k in EXCLUDE:
        log.append('m31 %s: left out by name' % k); continue
    if not all(np.isfinite(need)):
        log.append('m31 %s: missing distance/vlos/M_V/rhalf/distance_m31' % k); continue
    if need[4] > 300:
        log.append('m31 %s: distance_m31 = %.1f > 300 kpc' % (k, need[4])); continue
    b = base(row)
    ra, dec = fnum(row['ra']), fnum(row['dec'])
    theta = np.arccos(np.clip(unit_icrs(ra, dec) @ n31, -1, 1))
    vgs = v_gsr(ra, dec, need[1])
    dv = vgs - vg31 * np.cos(theta)
    err = mean_err(row, 'vlos_systemic')
    if not np.isfinite(err):
        err = 0.0
    v = max(0.0, abs(dv) - 57.0 * np.sin(theta) - 2 * err)
    b.update(row=row, r=need[4], theta=theta, Rproj=M31_D * np.sin(theta), vgsr=vgs,
             vgsr_lvdb=fnum(row['velocity_gsr']), dv=dv, v=v, err=err)
    sample['m31'].append(b)

# ---------- Section 1 ----------
out = []
P = out.append
P('SPS6 blind second program, Section 1 (A1, A2)%s' % (' [PRICE OFF run: Section 1 is unchanged]' if PRICEOFF else ''))
P('Sample log:'); [P('  ' + s) for s in log]
P('MW check, my Galactocentric r vs LVDB distance_gc (kpc):')
for s in sample['mw']:
    P('  %-18s mine %7.2f  lvdb %7.2f' % (s['key'], s['r'], s['gc_lvdb']))
P('M31 check, my v_GSR vs LVDB velocity_gsr; M31 v_GSR = %.2f; M31 self theta = %.3g, dv = %.3g' % (
    vg31, np.arccos(np.clip(n31 @ n31, -1, 1)), vg31 - vg31 * np.cos(0.0)))
for s in sample['m31']:
    P('  %-18s mine %8.2f lvdb %8.2f  theta %.3f deg  Rproj %.1f  dv %.1f  v_kind %.1f' % (
        s['key'], s['vgsr'], s['vgsr_lvdb'], np.degrees(s['theta']), s['Rproj'], s['dv'], s['v']))

A1 = {}   # A1[host][version][footing][mbrow] = {key: (deq, pass)}
for host in ['mw', 'm31']:
    A1[host] = {}
    for ver in VERSIONS:
        A1[host][ver] = {}
        for fo in FOOTINGS:
            A1[host][ver][fo] = {}
            for mr in ['low', 'nom', 'high']:
                d = {}
                for s in sample[host]:
                    g = g_host_pi(s['r'], MB[host][mr], A0[fo], ver)
                    deq = np.sqrt(G * s['Ms'] / g)
                    d[s['key']] = (deq, bool(deq >= s['r12']))
                A1[host][ver][fo][mr] = d

P('')
P('A1 table: per satellite, r (kpc), M_* (Msun), r_1/2 3D (pc), d_eq (pc) at M_b nominal, pass flag; columns a1 | a3 eps .01 | .1 | 1')
for host in ['mw', 'm31']:
    for fo in FOOTINGS:
        P('-- host %s, footing %s' % (host, fo))
        for s in sample[host]:
            cells = []
            for ver in VERSIONS:
                deq, ok = A1[host][ver][fo]['nom'][s['key']]
                cells.append('%8.1f%s' % (deq * 1e3, '*' if ok else ' '))
            P('  %-18s r %6.1f Ms %9.3g r12 %7.1f | %s' % (s['key'], s['r'], s['Ms'], s['r12'] * 1e3, ' '.join(cells)))
P('(* = passes A1, d_eq >= r_1/2)')
P('')
P('A1 pass lists per host, version, footing, M_b row:')
for host in ['mw', 'm31']:
    for ver in VERSIONS:
        for fo in FOOTINGS:
            for mr in ['low', 'nom', 'high']:
                ks = [k for k, (dq, ok) in A1[host][ver][fo][mr].items() if ok]
                P('  %-4s %-10s %-9s Mb=%-4s n=%2d: %s' % (host, ver, fo, mr, len(ks), ', '.join(ks)))

# A2
rsp = 300.0
v2 = G * 1e12 / rsp
rho = v2 / (4 * np.pi * G * rsp ** 2)      # Msun/kpc^3
sig = np.sqrt(v2 / 2)
Qlo = (rho / 1e9) / sig ** 3
P('')
P('A2: Q_lo = %.4g Msun pc^-3 (km/s)^-3 (rho(r_sp) = %.4g Msun/pc^3, sigma = %.2f km/s)' % (Qlo, rho / 1e9, sig))
P('Q_own per satellite (Msun pc^-3 (km/s)^-3), sigma (km/s), s_*:')
for host in ['mw', 'm31']:
    for s in sample[host]:
        P('  %-4s %-18s sigma %6s Q_own %10.4g  Q_own/Q_lo %10.4g  s_* %.4g' % (
            host, s['key'], ('%.2f' % s['sig']) if np.isfinite(s['sig']) else ('<%.1f' % s['sig_ul'] if np.isfinite(s['sig_ul']) else 'none'),
            s['Qown'], s['Qown'] / Qlo, s['sstar']))
P('L range letting any satellite be stirred (L from 10 pc up to the largest d_eq among A1 passers, M_b nominal):')
for host in ['mw', 'm31']:
    for ver in VERSIONS:
        for fo in FOOTINGS:
            dq = [dq for k, (dq, ok) in A1[host][ver][fo]['nom'].items() if ok]
            if dq:
                P('  %-4s %-10s %-9s L in [10 pc, %.1f pc] (passers %d)' % (host, ver, fo, max(dq) * 1e3, len(dq)))
            else:
                P('  %-4s %-10s %-9s none: DOES NOT BITE' % (host, ver, fo))
open(pref + tag + '_sec1.txt', 'w').write('\n'.join(out) + '\n')

# ---------- B1 ----------
out = []
P = out.append
P('SPS6 blind second program, B1%s' % (' PRICE OFF (s_* f -> 1)' if PRICEOFF else ''))
# MW draws: fixed per satellite, shared across versions/footings
draws = {}
for s in sample['mw']:
    row = s['row']
    cols = ['distance', 'vlos_systemic', 'pmra', 'pmdec']
    mu = [fnum(row[c]) for c in cols]
    er = [mean_err(row, c) for c in cols]
    er = [0.0 if not np.isfinite(e) else e for e in er]
    X = [m + e * rng.standard_normal(NDRAW) for m, e in zip(mu, er)]
    X[0] = np.clip(X[0], 1.0, None)
    pos, vel = galactocentric(fnum(row['ra']), fnum(row['dec']), *X)
    r = np.linalg.norm(pos, axis=1)
    vr = np.sum(pos * vel, 1) / r
    vt = np.linalg.norm(np.cross(pos, vel), axis=1) / r
    draws[s['key']] = (r, vr, vt)

res = {}
for host in ['mw', 'm31']:
    for ver in VERSIONS:
        for fo in FOOTINGS:
            passers = [s for s in sample[host] if A1[host][ver][fo]['nom'][s['key']][1]]
            for mr in ['high', 'nom']:
                pt = {}
                apo = {}
                for s in passers:
                    c = 1.0 if PRICEOFF else s['sstar'] * 1.0
                    hst = Host(MB[host][mr], A0[fo], c)
                    if host == 'mw':
                        r, vr, vt = draws[s['key']]
                        tr = hst.transient(r, vr, vt)
                        pt[s['key']] = float(np.mean(tr))
                        r0 = s['r']
                        vr0 = np.dot(s['pos'], s['vel']) / r0
                        vt0 = np.linalg.norm(np.cross(s['pos'], s['vel'])) / r0
                        apo[s['key']] = float(hst.apocentre(r0, vr0, vt0))
                    else:
                        r0 = max(s['Rproj'], 1e-3)
                        tr = hst.transient(np.array([r0]), np.array([0.0]), np.array([s['v']]))
                        pt[s['key']] = float(tr[0])
                        apo[s['key']] = float(hst.apocentre(r0, 0.0, s['v']))
                N = len(pt)
                U = sum(pt.values())
                n95 = sum(1 for p in pt.values() if p >= 0.95)
                if N < 3:
                    word = 'CANNOT TELL'
                elif U >= 0.5 * N and n95 >= 3:
                    word = 'EXCLUDED'
                elif U >= 0.25 * N or n95 >= 2:
                    word = 'STRAINED'
                else:
                    word = 'ALLOWED'
                res['%s|%s|%s|%s' % (host, ver, fo, mr)] = dict(N=N, U=U, n95=n95, word=word, p=pt, apo=apo)
                P('== host %s  version %s  footing %s  M_b %s (%.3g): N = %d, U = %.3f, n(p>=0.95) = %d, U/N = %.3f -> %s' % (
                    host, ver, fo, mr, MB[host][mr], N, U, n95, U / N if N else np.nan, word))
                for k in pt:
                    sst = [s for s in passers if s['key'] == k][0]['sstar']
                    P('     %-18s s_* %.3g  p_tr %.3f  apocentre(nominal) %s kpc' % (
                        k, sst, pt[k], 'inf' if not np.isfinite(apo[k]) else '%.1f' % apo[k]))
open(pref + tag + '_b1.txt', 'w').write('\n'.join(out) + '\n')
json.dump(res, open(pref + tag + '_b1.json', 'w'), indent=1)

# pass list for B2 (MW, measured spread, A1 pass at nominal), per version/footing
b2 = {}
for ver in VERSIONS:
    for fo in FOOTINGS:
        b2['%s|%s' % (ver, fo)] = [dict(key=s['key'], Ms=s['Ms'], Rp=s['Rp'], r12=s['r12'], sig=s['sig'],
                                         M12=s['M12'], sstar=s['sstar'], pos=list(s['pos']), vel=list(s['vel']),
                                         deq=A1['mw'][ver][fo]['nom'][s['key']][0])
                                    for s in sample['mw'] if A1['mw'][ver][fo]['nom'][s['key']][1] and np.isfinite(s['sig'])]
if not PRICEOFF:
    json.dump(b2, open(pref + '_b2_input.json', 'w'), indent=1)
print('done', tag)
