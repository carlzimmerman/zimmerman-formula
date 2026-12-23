"""GWP4B, no vote: clusters in time, coarse, OWN. Share of cold mass inside 1000 kpc with M <= 0. python3 band.py -> band.out"""
from model import *
out = open('band.out', 'w')
def say(x): print(x, flush=True); out.write(x + '\n')
t = np.arange(1, 12.1, 1.); say('t in Gyr: share of cold mass inside 1000 kpc with M <= 0 / largest y over s_c^2 there | s at 100 kpc, km/s')
for f in A0:
    for q in KIND:
        n = int(age(KIND[q][0])); o = cluster(q, f, 2., .35, .4, n=8000, no=2000, eta=.1, ts=t[:n], sc=SET['own'](f)); b = call.band
        say(f'{f} {q}: ' + ', '.join(f'{t[i]:.0f}: {b[i, 0]:.2f} / {b[i, 2]:.1f}' for i in range(len(b))) + ' | ' + ' '.join(f'{x:.0f}' for x in o[5][:, 1]))
