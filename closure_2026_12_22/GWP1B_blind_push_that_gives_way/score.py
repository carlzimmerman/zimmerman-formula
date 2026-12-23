"""GWP1B clusters: words. python3 score.py RES -> clusters_RES.out. Statistic of TCL2B's score.py (its functions copied here; importing it would overwrite its output)."""
import os, sys, zlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'TCL1_threshold_clock_in_clusters', 'blind'))
import tcl1b as T
from tcl1b import acc, XC, CL, FOOT, FLOOR, NDRAW
from model import Klaw, RAD, A0, KIND
from grid import name
src = open(os.path.join(HERE, '..', 'TCL2B_blind_growing_cluster', 'score.py')).read()
exec(src[src.index('trim = lambda'):src.index("ORDER = {")])      # one(), real(), stat(), unchanged
res = sys.argv[1]; OUT = open(os.path.join(HERE, f'clusters_{res}.out'), 'w'); EE = [.4, .25, .6]
def say(s=''): print(s); OUT.write(s + '\n')
def load(kind, foot, sc, tau, j, e, tag=''):
    fn = name(res, kind, 'canonical' if sc == 0 else foot, sc, tau, j, e, tag)
    if not os.path.exists(fn): return None
    d = np.load(fn); f = A0['canonical'] / A0[foot] if sc == 0 else 1.; return d['K'] * f, d['b'] * f, d['S'], d
def kr(kind, foot, sc, tau, j, e, r, tag=''):
    x = load(kind, foot, sc, tau, j, e, tag); i = int(np.argmin(np.abs(RAD - r))); return float(np.log(max((x[0] / Klaw(x[1])).mean(0)[i], 1e-3)))
def C(foot, sc, tau, j, e, r, tag='', **kw): v = stat(foot, kr('XCOP', foot, sc, tau, j, e, r, tag), kr('CLASH', foot, sc, tau, j, e, r, tag), r, **kw); return v[1:4]
def word(foot, sc, tau, j, r=100., tag='', **kw):
    if any(load(k, foot, sc, tau, j, e, tag) is None for k in KIND for e in EE): return 'not run', {}
    c = {e: (C(foot, sc, tau, j, e, r, tag, **kw), C(foot, sc, tau, j, e, 300., tag, **kw)) for e in EE}
    ok = {e: abs(a[0]) < 3 and abs(b[0]) < 3 and abs(a[1]) < 3 and abs(a[2]) < 3 for e, (a, b) in c.items()}
    return ('FITS' if ok[.4] and (ok[.25] or ok[.6]) else 'SHUT' if all(abs(a[0]) >= 5 for a, _ in c.values()) else 'CANNOT TELL'), c
ROWS = [(f'{r:.0f} kpc', dict(r=r)) for r in (50., 150., 200.)] + [('masses 20% lower', dict(mtot=.8)), ('stars x2', dict(mstar=2.)), ('common 0.3', dict(common=.3))]
def show(foot, sc, tau, j, tag=''):
    w, c = word(foot, sc, tau, j, tag=tag); lab = 'CONTROL' if sc == 0 else f's_c {sc:g} tau {tau:g}'
    if w == 'not run': return
    say(f'{foot} {lab} j {j}{tag}: {w} | ' + ' | '.join(f'e {e}: C100 {a[0]:+.2f} (X-COP alone {a[1]:+.2f}, CLASH {a[2]:+.2f}) C300 {b[0]:+.2f}' for e, (a, b) in c.items()))
    if j == .35 or sc: say('      rows: ' + '; '.join(f'{n} {word(foot, sc, tau, j, tag=tag, **kw)[0]} ({", ".join(f"{a[0]:+.1f}/{b[0]:+.1f}" for a, b in word(foot, sc, tau, j, tag=tag, **kw)[1].values())})' for n, kw in ROWS))
say('C = (real minus run) in errors: plus too light, minus too heavy. Row pairs: C at the named radius (else 100 kpc) / C at 300 kpc, for e 0.4, 0.25, 0.6')
for foot in A0:
    say(f'\n==== {foot} ====')
    for j in (.35, .2): show(foot, 0., 0., j)
    for sc in (1e9, 1e-3, 150., 250., 350., 500.):
        for tau in (2., 4.):
            for j in (.35, .2): show(foot, sc, tau, j)
            for tag in ('_line', '_L1'): show(foot, sc, tau, .35, tag)
say('\nPRINTED: k_run (ln K/K_law) at 50 100 150 200 300 500 700 1000 kpc | mean s, km/s, same radii')
for foot in A0:
    for sc, tau in [(0., 0.)] + [(s, t) for s in (1e9, 1e-3, 150., 250., 350., 500.) for t in (2., 4.)]:
        for j in (.35, .2):
            for e in EE:
                for k in KIND:
                    x = load(k, foot, sc, tau, j, e)
                    if x: say(f'  {foot} s_c {sc:g} tau {tau:g} j {j} e {e} {k}: ' + ' '.join(f'{v:.2f}' for v in np.log(np.maximum((x[0] / Klaw(x[1])).mean(0), 1e-3))) + ' | ' + ' '.join(f'{v:.0f}' for v in x[2].mean(0)))
OUT.close()
