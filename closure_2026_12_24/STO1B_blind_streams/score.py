"""STO1B, GWP14B's file without its main part; imported by word.py. From GWP9B's score.py. Statistic of TCL2B's score.py (its functions copied here; importing it would overwrite its output)."""
import os, sys, zlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', '..', 'closure_2026_12_22', 'TCL1_threshold_clock_in_clusters', 'blind'))
import tcl1b as T
from tcl1b import acc, XC, CL, FOOT, FLOOR, NDRAW
from model import Klaw, RAD, A0, KIND
from grid import name
src = open(os.path.join(HERE, '..', '..', 'closure_2026_12_22', 'TCL2B_blind_growing_cluster', 'score.py')).read()
exec(src[src.index('trim = lambda'):src.index("ORDER = {")])      # one(), real(), stat(), unchanged
EE = [.4, .25, .6, .33, .5, .3, .55]
def load(v, kind, foot, e):
    fn = name(kind, foot, e, v)
    if not os.path.exists(fn): return None
    d = np.load(fn); f = A0['canonical'] / A0[foot] if v.startswith('ctrl') else 1.; return d['K'] * f, d['b'] * f, d['eng'][-1], d
def kr(v, kind, foot, e, r):
    x = load(v, kind, foot, e); i = int(np.argmin(np.abs(RAD - r))); return float(np.log(max((x[0] / Klaw(x[1])).mean(0)[i], 1e-3)))
def CC(v, foot, e, r, **kw): return stat(foot, kr(v, 'XCOP', foot, e, r), kr(v, 'CLASH', foot, e, r), r, **kw)[1:4]
def hist(v, foot, r=100., **kw):
    return {e: (CC(v, foot, e, r, **kw), CC(v, foot, e, 300., **kw)) for e in EE if all(load(v, k, foot, e) is not None for k in KIND)}
def word(c):
    ok = {e: abs(a[0]) < 3 and abs(b[0]) < 3 and abs(a[1]) < 3 and abs(a[2]) < 3 for e, (a, b) in c.items()}
    if ok.get(.4) and (ok.get(.25) or ok.get(.6)): return 'FITS'
    if len(c) < 3: return f'{sum(ok.values())} of {len(c)} histories fit'
    return 'SHUT' if all(a[0] >= 5 for a, _ in c.values()) else 'SHUT if the sign is dropped' if all(abs(a[0]) >= 5 for a, _ in c.values()) else 'CANNOT TELL'
def four(v, foot, c):
    """GWP14's line at 0.33, 0.5, 0.3, 0.55: each of the four numbers inside 3 errors, or no more than 0.5 farther off than the ordinary halos at that history. Returns {history: (does, by 3 errors alone, the numbers that needed the second way or missed)}"""
    z = {}; o = hist('ctrl', foot)
    for e in (.33, .5, .3, .55):
        if e not in c or e not in o: continue
        L = [('100', c[e][0][0], o[e][0][0]), ('X-COP alone', c[e][0][1], o[e][0][1]), ('CLASH alone', c[e][0][2], o[e][0][2]), ('300', c[e][1][0], o[e][1][0])]
        z[e] = all(abs(a) < 3 or abs(a) <= abs(b) + .5 for _, a, b in L), all(abs(a) < 3 for _, a, _ in L), [f'{n} {a:+.2f} (ordinary {b:+.2f})' for n, a, b in L if abs(a) >= 3]
    return z
def word14(v, foot, c):
    w = word({e: c[e] for e in (.4, .25, .6) if e in c}); z = four(v, foot, c)
    if w == 'FITS' and len(z) == 4 and not all(x[0] for x in z.values()): return 'CANNOT TELL (' + ', '.join(str(e) for e, x in z.items() if not x[0]) + ' misses)'
    return w if len(z) == 4 or w != 'FITS' else 'FITS (three histories)'
