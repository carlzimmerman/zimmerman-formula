"""HOP4: grows every halo of the vote and the rows. python3 hop4_halos.py PROCS. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import sys
from multiprocessing.pool import ThreadPool
from hop4_build import halo, SET
J = [(f, m, h) for f in SET for m, hs in (('1e11', (1,)), ('5e10', (1, 7, 4, 10)), ('2.5e10', (4, 10)), ('7.5e10', (4, 10)), ('5e9', (4, 10)), ('2.5e9', (4, 10)), ('7.5e9', (4, 10)), ('1.5e11', (4, 10)), ('2.25e11', (4, 10))) for h in hs]
if __name__ == '__main__':
    with ThreadPool(int(sys.argv[1])) as p: p.map(lambda j: halo(*j), J, chunksize=1)
    print('halos', len(J))
