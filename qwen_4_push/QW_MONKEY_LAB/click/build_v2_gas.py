"""Monkey v2 gas-fraction column (fg = M_gas / M_b, linear, 0..1), from the record's own data only.
SPARC: rotmod at the outermost radius, fg = Vgas|Vgas| / (Vgas|Vgas| + 0.5 Vdisk^2 + 0.7 Vbul^2) (SPARC's standard
3.6-micron mass-to-light ratios 0.5 / 0.7). HUD-G10c: fg = 1.33 M_HI / M_b with HIW1's central convention (he 1.33,
hi 1.0, H0 70; M_b is the row's Mb_tot, same convention). SLACS: early-type lenses, gas-poor, fg = 0 (stated, not
measured). WB-G2: stars, fg = 0. X-COP, G13a, KiDS-ISO, KiDS-G11a: no per-row gas fraction in the record -> one
family value 0.5, FLAGGED; a family-constant value carries no information past the family-mean bar."""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
SP = os.path.join(REPO, 'real_research', 'data', 'sparc_data')
LEIS = os.path.join(REPO, 'real_research', 'data', 'alfalfa_huds_leisman2017.tsv')

def sparc_fg(name):
    rows = [l.split() for l in open(os.path.join(SP, name + '_rotmod.dat')) if not l.startswith('#') and l.strip()]
    _, _, _, vg, vd, vb = (float(x) for x in rows[-1][:6])
    g = vg * abs(vg); s = 0.5 * vd * vd + 0.7 * vb * vb
    return min(1.0, max(0.0, g / (g + s)))

L = [l.rstrip('\n').split('\t') for l in open(LEIS) if not l.startswith('#') and l.strip()]
h = [x.strip() for x in L[0]]
MHI = {'AGC ' + r['AGC']: 10 ** float(r['logMHI']) for r in (dict(zip(h, [x.strip() for x in q])) for q in L[3:])
       if r['AGC'].isdigit()}
FIXED = {'SLACS': 0.0, 'WB-G2': 0.0, 'X-COP': 0.5, 'G13a': 0.5, 'KiDS-ISO': 0.5, 'KiDS-G11a': 0.5}
out = {}; flag = {}
for fn in ('data_mmr1.json', 'data_g2_g10c.json'):
    d = json.load(open(os.path.join(HERE, fn)))
    for foot in ('canonical', 'alt'):
        col = out.setdefault(foot, [])
        for r in d[foot]:
            s = r['set']
            if s == 'SPARC': v = sparc_fg(r['name']); fl = 'measured'
            elif s == 'HUD-G10c': v = min(1.0, 1.33 * MHI[r['name']] / r['Mb_tot']); fl = 'measured'
            else: v = FIXED[s]; fl = 'stated' if s in ('SLACS', 'WB-G2') else 'FLAGGED-family-constant'
            col.append(v); flag[s] = fl
json.dump(dict(fg=out, flags=flag, doc=__doc__), open(os.path.join(HERE, 'data_v2_gas.json'), 'w'), indent=0)
import statistics as st
for s in flag: print(s, flag[s])
c = out['canonical']; print('n', len(c), 'min', round(min(c), 3), 'max', round(max(c), 3))
