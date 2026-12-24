"""PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
PA23 any list of runs: python3 one_more.py PROCS gal,TAG,foot,mass,history cl,TAG,kind,foot,growth ... (fields split by |)"""
import sys
from multiprocessing import Pool
from run import one
if __name__ == '__main__':
    J = []
    if sys.argv[2] == 'vote2':
        T, F = sys.argv[3], ('canonical', 'alt'); K = ('XCOP', 'CLASH'); V = (0, 1, 5, 7, 10, 11)
        J += [('gal', T, f, '3e11', i) for i in V + (2, 4, 6, 8) for f in F] + [('cl', T, k, f, e) for e in (.4, .25, .6) for f in F for k in K]
        J += [('grp', T, s, f, e) for e in (.4, .25) for f in F for s in (1, 2)] + [('cl', T, k, f, e) for e in (.33, .5, .3) for f in F for k in K]
        J += [('gal', T, f, m, i) for m in ('1e11', '1e9', '1e10') for f in F for i in V]
    for a in [] if J else sys.argv[2:]:
        x = a.split('|'); x[-1] = int(x[-1]) if x[0] == 'gal' else float(x[-1])
        if x[0] == 'grp': x[2] = int(x[2])
        J.append(tuple(x))
    with Pool(int(sys.argv[1])) as p:
        for _ in p.imap_unordered(one, J, 1): pass
