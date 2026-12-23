"""TCL2 blind: runs all cases, one small file each in _external_data/tcl2b/. python3 grid.py [set ...]
sets: main (180), ctrl (18), eps (0.001), twice (twice shells), half (half step), y13 (y0 0.13, e 0.4), sab (D0 = 10)"""
import os, sys
from multiprocessing import Pool
from model import *
NS = dict(n=20000, no=4000, eta=.05)
TAU, JJ, EE = [.5, 1., 2., 4., 0.], [.05, .2, .35], [.25, .4, .6]
def name(s, kind, foot, tau, j, e): return os.path.join(EXT, f'{s}_{kind}_{foot}_{tau}_{j}_{e}.npz')
OPT = dict(main={}, ctrl=dict(push=0), eps=dict(eps=.001), twice=dict(n=40000, no=8000), half=dict(eta=.025), y13=dict(y0=.13), sab=dict(d0const=10.))
def cases(s):
    feet = ['canonical'] if s == 'ctrl' else list(A0)          # a run without push knows no a0; rescaled when read
    return [(s, k, f, t, j, e) for f in feet for t in ([0.] if s in ('ctrl', 'sab') else TAU)
            for e in ([.4] if s in ('y13', 'sab') else EE) for j in JJ for k in KIND]
def one(c):
    fn = name(*c)
    if os.path.exists(fn): return
    s, kind, foot, tau, j, e = c; o = cluster(kind, foot, tau, j, e, **{**NS, **OPT[s]})
    np.savez(fn, K=o[0], b=o[1], mb=o[2], st=o[4])
if __name__ == '__main__':
    todo = [c for s in (sys.argv[1:] or ['main', 'ctrl', 'sab', 'y13', 'eps', 'twice', 'half']) for c in cases(s)]
    with Pool(5) as p:
        for i, _ in enumerate(p.imap_unordered(one, todo, 1)): pass
    print('done', len(todo))
