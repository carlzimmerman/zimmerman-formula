"""GWP11B clusters: words. python3 score.py -> clusters.out. Changed from GWP1B's score.py: names of runs, a row counts only if the control fits on it. Statistic of TCL2B's score.py (its functions copied here; importing it would overwrite its output)."""
import os, sys, zlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', '..', 'closure_2026_12_22', 'TCL1_threshold_clock_in_clusters', 'blind'))
import tcl1b as T
from tcl1b import acc, XC, CL, FOOT, FLOOR, NDRAW
from model import Klaw, RAD, A0, KIND
from grid import name
src = open(os.path.join(HERE, '..', '..', 'closure_2026_12_22', 'TCL2B_blind_growing_cluster', 'score.py')).read()
exec(src[src.index('trim = lambda'):src.index("ORDER = {")])      # one(), real(), stat(), unchanged
EE = [.4, .25, .6]
def load(res, v, kind, foot, e):
    fn = name(res, kind, foot, e, v)
    if not os.path.exists(fn): return None
    d = np.load(fn); f = A0['canonical'] / A0[foot] if v.startswith('ctrl') else 1.; return d['K'] * f, d['b'] * f, d['S'], d
def kr(res, v, kind, foot, e, r):
    x = load(res, v, kind, foot, e); i = int(np.argmin(np.abs(RAD - r))); return float(np.log(max((x[0] / Klaw(x[1])).mean(0)[i], 1e-3)))
def CC(res, v, foot, e, r, **kw): return stat(foot, kr(res, v, 'XCOP', foot, e, r), kr(res, v, 'CLASH', foot, e, r), r, **kw)[1:4]
def hist(res, v, foot, r=100., **kw):
    return {e: (CC(res, v, foot, e, r, **kw), CC(res, v, foot, e, 300., **kw)) for e in EE if all(load(res, v, k, foot, e) is not None for k in KIND)}
def word(c):
    ok = {e: abs(a[0]) < 3 and abs(b[0]) < 3 and abs(a[1]) < 3 and abs(a[2]) < 3 for e, (a, b) in c.items()}
    if ok.get(.4) and (ok.get(.25) or ok.get(.6)): return 'FITS'
    if len(c) < 3: return f'{sum(ok.values())} of {len(c)} histories fit'
    return 'SHUT' if all(a[0] >= 5 for a, _ in c.values()) else 'SHUT if the sign is dropped' if all(abs(a[0]) >= 5 for a, _ in c.values()) else 'CANNOT TELL'
ROWS = [(f'{r:.0f} kpc', dict(r=r)) for r in (50., 150., 200.)] + [('masses 20% lower', dict(mtot=.8)), ('stars x2', dict(mstar=2.)), ('common 0.3', dict(common=.3))]
line = lambda c: ' | '.join(f'e {e}: C100 {a[0]:+.2f} (X-COP alone {a[1]:+.2f}, CLASH alone {a[2]:+.2f}) C300 {b[0]:+.2f}' for e, (a, b) in c.items())
if __name__ == '__main__':
    from grid import VARS
    OUT = open(os.path.join(HERE, 'clusters.out'), 'w')
    def say(x=''): print(x); OUT.write(x + '\n')
    say('C = (real minus run) in errors: plus too light, minus too heavy. Row triples: C at the named radius (else 100 kpc) / C at 300 kpc, histories 0.4, 0.25, 0.6')
    say('f 20,000 + 4,000 shells; t twice that; c 8,000 + 2,000, m 30,000 + 6,000, no vote')
    for foot in A0:
        say(f'\n==== {foot} ====')
        for res in 'fmtc':
            for v in VARS:
                c = hist(res, v, foot)
                if not c: continue
                say(f'{res} {v:10s} {word(c)} | {line(c)}')
                if v in ('own', 'ctrl') and len(c) > 1:
                    for n, kw in ROWS:
                        h = hist(res, v, foot, **kw); k = hist(res, 'ctrl', foot, **kw)
                        say(f"      row {n:17s} {word(h):12s} control {word(k) if k else 'not run'} | " + ', '.join(f'{a[0]:+.2f}/{b[0]:+.2f} (alone {a[1]:+.2f}, {a[2]:+.2f})' for a, b in h.values()))
    say('\nPRINTED: ln K/K_law at 50 100 150 200 300 500 700 1000 kpc | mean s, km/s, same radii')
    for res in 'fc':
        for foot in A0:
            for v in VARS:
                for e in EE:
                    for k in KIND:
                        x = load(res, v, k, foot, e)
                        if x: say(f'  {res} {v} {foot} e {e} {k}: ' + ' '.join(f'{q:.2f}' for q in np.log(np.maximum((x[0] / Klaw(x[1])).mean(0), 1e-3))) + ' | ' + ' '.join(f'{q:.0f}' for q in x[2].mean(0)) + (f' | free inside {x[3]["eng"][:, 11].mean():.0f} kpc, calm share inside 300 kpc {x[3]["eng"][:, 5].mean():.3f}, thrown there {x[3]["eng"][-1, 6]:.2f}' if v != 'ctrl' else ''))
    OUT.close()
