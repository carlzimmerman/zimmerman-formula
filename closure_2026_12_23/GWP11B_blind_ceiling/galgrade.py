"""GWP11B galaxies: counts of section 3. python3 galgrade.py -> galaxies.out"""
import glob, os, re, statistics as st
from collections import OrderedDict
E = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '_external_data', 'gwp11b'); R = OrderedDict()
for fn in sorted(glob.glob(E + '/gal_*.txt')):
    for s in open(fn):
        t, f, m, sc, tl, h, o = s.rstrip('\n').split('|'); R.setdefault((t, f, float(m), sc, float(tl)), []).append(dict(re.findall(r'(\S+?)=(\S+)', o)) if o.startswith('RUN') else None)
out = open('galaxies.out', 'w')
def say(x): print(x); out.write(x + '\n')
say('tag footing mass s_c tau | runs on the law of n | worst miss (log10 pull over law) and radius | largest miss inside R/2 | largest mean s at a read radius (km/s) | share of calm charge (sum m f) inside R, last 1 Gyr, smallest | mean radius inside which charge is free, kpc, smallest median largest | share thrown at least once inside R, median | largest y/s_c^2 inside R, last 1 Gyr | by Gyr 1..13: smallest calm share inside R, largest y/s_c^2 | not paid over asked, median')
for k in sorted(R):
    v = R[k]; g = [d for d in v if d]; w = max(g, key=lambda d: abs(float(d['worst']))); inn = max((abs(float(x)) for d in g for x in d['lm'].split(',')[:-1]))
    say(f"{k[0]:10s} {k[1]:9s} {k[2]:.0e} {k[3]} {k[4]:g} | {sum(d['OK'] == '1' for d in g)} of {len(v)} | {float(w['worst']):+.3f} at {w['at']} kpc (R {w['R']}) | {inn:.3f} | {max(float(d['smax']) for d in g):.0f} | {min(float(d['calm']) for d in g):.3f} | {min(float(d['rfree']) for d in g):.1f} {st.median(float(d['rfree']) for d in g):.1f} {max(float(d['rfree']) for d in g):.1f} | {st.median(float(d['thrin']) for d in g):.3f} | {max(float(d['ymax']) for d in g):.2f} | " + ' '.join(f'{min(float(d["hist"].split(",")[i].split(":")[1]) for d in g):.2f}' for i in range(len(g[0]['hist'].split(',')))) + ' ; ' + ' '.join(f'{max(float(d["hist"].split(",")[i].split(":")[2]) for d in g):.1f}' for i in range(len(g[0]['hist'].split(',')))) + f" | {st.median(float(d['unpaid'])/max(1,float(d['unpaid'])+float(d['frompool'])+float(d['fromown'])) for d in g):.2f} | OK by history {''.join(d['OK'] if d else 'x' for d in v)}, worst by history " + ' '.join(f"{float(d['worst']):+.2f}" for d in g))
