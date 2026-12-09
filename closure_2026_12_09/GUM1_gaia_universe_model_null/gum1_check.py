#!/usr/bin/env python3
"""GUM1 independent check of the probe's key finding (criteria section 4, gate E1): do the two components of a
simulated wide binary carry orbital motion in their proper motions? Reads one probe sample (at most 2000 rows of the
simulated star catalogue, true values) given on the command line; links A and B rows of two-member systems by the
extended identifier; prints the sky relative velocity and the radial-velocity difference in units of the circular speed
sqrt(G M_tot / s) at the projected separation. No estimator is run. kappa = 1/2 and 5.41 FITTED. Adopts nothing.
  nice -n 15 python3 -I -B gum1_check.py <sample.csv>  ->  stdout (kept as gum1_check.out)"""
import sys, csv, math, statistics as st
rows = list(csv.DictReader(open(sys.argv[1])))
sysd = {}
for r in rows:
    e = r['source_extended_id'].strip()
    suf = e[-1] if e[-1] in 'ABCDE+' else ''
    sysd.setdefault(e[:-1] if suf else e, {})[suf] = r
G, Msun, pc, AU = 6.674e-11, 1.989e30, 3.0857e16, 1.496e11
out = []
for k, d in sysd.items():
    if 'A' in d and 'B' in d and len([s for s in d if s in 'ABCDE']) == 2:
        a, b = d['A'], d['B']
        dist = 0.5 * (float(a['barycentric_distance']) + float(b['barycentric_distance']))
        ra1, de1, ra2, de2 = [math.radians(float(x)) for x in (a['ra'], a['dec'], b['ra'], b['dec'])]
        s_au = math.hypot((ra1 - ra2) * math.cos(0.5 * (de1 + de2)), de1 - de2) * dist * pc / AU
        dpm = math.hypot(float(a['pmra']) - float(b['pmra']), float(a['pmdec']) - float(b['pmdec']))
        vc = math.sqrt(G * (float(a['mass']) + float(b['mass'])) * Msun / (s_au * AU)) / 1000.0
        out.append((s_au, 4.74047 * dpm * dist / 1000.0 / vc,
                    abs(float(a['radial_velocity']) - float(b['radial_velocity'])) / vc, dpm))
print('rows read:', len(rows), '; linked A-B pairs in two-member systems:', len(out))
for lo, hi in ((0, 2000), (2000, 30000), (30000, 1e9)):
    sel = [o for o in out if lo <= o[0] < hi]
    if sel:
        print(f'  projected separation {lo:g}-{hi:g} AU: n = {len(sel)}; sky relative velocity / v_c median '
              f'{st.median(o[1] for o in sel):.4f}, max {max(o[1] for o in sel):.4f}; |dRV| / v_c median '
              f'{st.median(o[2] for o in sel):.3f}; relative proper motion median {st.median(o[3] for o in sel):.5f} mas/yr')
print('A Newtonian pair seen in projection gives a sky relative velocity of roughly 0.5 to 0.8 v_c.')
