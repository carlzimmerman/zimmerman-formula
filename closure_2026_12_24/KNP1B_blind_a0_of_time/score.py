"""GWP14B clusters: words. python3 score.py -> clusters.out. From GWP9B's score.py. Statistic of TCL2B's score.py (its functions copied here; importing it would overwrite its output)."""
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
ROWS = [(f'{r:.0f} kpc', dict(r=r)) for r in (50., 150., 200.)] + [('masses 20% lower', dict(mtot=.8)), ('stars x2', dict(mstar=2.)), ('common 0.3', dict(common=.3))]
line = lambda c: ' | '.join(f'e {e}: C100 {a[0]:+.2f} (X-COP alone {a[1]:+.2f}, CLASH alone {a[2]:+.2f}) C300 {b[0]:+.2f}' for e, (a, b) in c.items())
def Cany(v, foot, e, r):
    """C at any radius; where the CLASH table does not reach (700, 1000 kpc) X-COP alone, same errors. Also how many X-COP, CLASH clusters"""
    nc = sum(one('C', n, r, FOOT[foot]) is not None for n in CL)
    if nc: return CC(v, foot, e, r)[0]
    t = np.array([x for x in (one('X', n, r, FOOT[foot]) for n in XC) if x is not None]); N = len(t)
    return (t[:, 0].mean() - kr(v, 'XCOP', foot, e, r)) / np.hypot(np.sqrt((t[:, 1] ** 2).sum()) / N, .2 * t[:, 2].mean())
def word13(c):
    """GWP1's grade at 0.4, 0.25, 0.6; FITS only if 0.33 and 0.5 fit as well (each number inside 3 errors at 100 and 300 kpc)"""
    w = word({e: c[e] for e in (.4, .25, .6) if e in c})
    if w == 'FITS' and not all(e in c and abs(c[e][0][0]) < 3 and abs(c[e][1][0]) < 3 and abs(c[e][0][1]) < 3 and abs(c[e][0][2]) < 3 for e in (.33, .5)): return 'CANNOT TELL (0.33 or 0.5 misses)' if .5 in c else 'FITS (three histories)'
    return w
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
if __name__ == '__main__':
    from grid import VARS
    OUT = open(os.path.join(HERE, 'clusters.out'), 'w')
    def say(x=''): print(x); OUT.write(x + '\n')
    say('clusters with data at 50 100 150 200 300 500 700 1000 kpc: X-COP ' + ' '.join(str(sum(one('X', n, r, FOOT['canonical']) is not None for n in XC)) for r in RAD) + '; CLASH ' + ' '.join(str(sum(one('C', n, r, FOOT['canonical']) is not None for n in CL)) for r in RAD) + '; at 700 and 1000 kpc X-COP alone')
    say('C = (real minus run) in errors: plus too light, minus too heavy. Row pairs: C at the named radius (else 100 kpc) / C at 300 kpc, histories 0.4, 0.25, 0.6, 0.33, 0.5, 0.3, 0.55')
    for foot in A0:
        say(f'\n==== {foot} ====')
        for v in VARS:
            c = hist(v, foot)
            if not c: continue
            say(f"{v:6s} {word14(v, foot, c)}; by GWP13's rule {word13(c)} | {line(c)}"); z = four(v, foot, c)
            if z: say("      the four more histories: " + '; '.join(f"{e} {'as well' if x[0] else 'MISSES'}{'' if x[1] else ', past 3 errors: ' + ', '.join(x[2])}" for e, x in z.items()))
            al = {e: [Cany(v, foot, e, r) for r in RAD] for e in c}; say('      C at ' + ' '.join(f'{r:.0f}' for r in RAD) + ' kpc: ' + ' | '.join(f'e {e}: ' + ' '.join(f'{q:+.1f}' for q in x) for e, x in al.items()) + f' | largest {max(abs(q) for x in al.values() for q in x):.2f}, inside 3 at every radius: {all(abs(q) < 3 for x in al.values() for q in x)}')
            if len(c) > 1:
                for n, kw in ROWS:
                    h = hist(v, foot, **kw); say(f"      row {n:17s} {word(h):12s} | " + ', '.join(f'{a[0]:+.2f}/{b[0]:+.2f} (alone {a[1]:+.2f}, {a[2]:+.2f})' for a, b in h.values()))
    say('\nln K/K_law at 50 100 150 200 300 500 700 1000 kpc | free share inside 300 kpc, inside 1000 kpc, of all that has turned | meetings: soft, breaking, between unequal shells, breaking on a free one | cold mass inside 1000 kpc over 5.41 x ordinary mass there')
    for foot in A0:
        for v in VARS:
            for e in EE:
                for k in KIND:
                    x = load(v, k, foot, e)
                    if x: say(f'  {foot} {v} e {e} {k}: ' + ' '.join(f'{q:.2f}' for q in np.log(np.maximum((x[0] / Klaw(x[1])).mean(0), 1e-3))) + f' | {1 - x[2][5]:.3f} {1 - x[2][6]:.3f} {x[2][7]:.3f} | ' + ' '.join(f'{q:.0f}' for q in x[3]['led'][2:6]) + f' | {(x[0] / x[1]).mean(0)[-1] / 5.41:.2f}')
    OUT.close()
