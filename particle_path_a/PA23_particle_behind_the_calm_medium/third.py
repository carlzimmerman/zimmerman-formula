"""PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
PA23 looks after the second vote's groups were read: is there one stripping speed for big galaxies, groups and clusters? python3 third.py PROCS TAG..."""
import sys
from multiprocessing import Pool
from run import one
if __name__ == '__main__':
    J = [j for T in sys.argv[2:] for j in [('gal', T, 'canonical', '3e11', 7), ('gal', T, 'canonical', '3e11', 11), ('grp', T, 1, 'canonical', .4), ('grp', T, 2, 'canonical', .4), ('grp', T, 1, 'canonical', .25), ('grp', T, 2, 'canonical', .25)]]
    with Pool(int(sys.argv[1])) as p:
        for _ in p.imap_unordered(one, J, 1): pass
