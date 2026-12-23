"""GWP4B galaxies: counts of section 3. python3 galgrade.py -> galaxies.out"""
import glob, os, re
from collections import OrderedDict
E = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '_external_data', 'gwp4b'); R = OrderedDict()
for fn in sorted(glob.glob(E + '/gal_*.txt')):
    for s in open(fn):
        t, f, m, sc, tl, h, o = s.rstrip('\n').split('|'); R.setdefault((t, f, float(m), sc, float(tl)), []).append(dict(re.findall(r'(\S+?)=(\S+)', o)) if o.startswith('RUN') else None)
out = open('galaxies.out', 'w')
def say(x): print(x); out.write(x + '\n')
say('tag footing mass s_c tau | runs on the law of n | worst miss (log10 pull over law) and radius | largest miss inside R/2 | largest mean s at a read radius (km/s) | largest share of cold matter inside R with s > s_c, last 1 Gyr | T3')
for k in sorted(R):
    v = R[k]; g = [d for d in v if d]; w = max(g, key=lambda d: abs(float(d['worst']))); inn = max((abs(float(x)) for d in g for x in d['lm'].split(',')[:-1]))
    say(f"{k[0]:10s} {k[1]:9s} {k[2]:.0e} {k[3]} {k[4]:g} | {sum(d['OK'] == '1' for d in g)} of {len(v)} | {float(w['worst']):+.3f} at {w['at']} kpc (R {w['R']}) | {inn:.3f} | {max(float(d['smax']) for d in g):.0f} | {max(float(d['off']) for d in g):.4f} | T3 {sum(float(d['M3']) > 0 for d in g)} of {len(v)}, smallest M {min(float(d['M3']) for d in g):.4f}, largest y/s_c^2 {max(float(d['Y3']) for d in g):.2f}, largest q/s_c^2 {max(float(d['X3']) for d in g):.4f} | largest share with M <= 0 in the halo at t = 1, 2, ... Gyr " + ' '.join(f'{max(float(d["band"].split(",")[i].split(":")[1]) for d in g):.2f}' for i in range(len(g[0]['band'].split(',')))))
