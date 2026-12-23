"""GWP9B, beyond the task: is the clusters' word firm? canonical seeds, shells; alt at history 0.25 with half the step and third to fifth seeds"""
import os, grid
grid.VARS.update({f'seed{i}': dict(seed=i) for i in (3, 4, 5)}); import numpy as np
os.nice(5)
def k100(o): return np.log((o[0] / grid.Klaw(o[1])).mean(0))[1]
def job(j):
    if j[0] == 'file': grid.one(j[1]); return
    f, sd, eta = j; print(f'XCOP e 0.25 {f} seed {sd} step {eta}: ln K/K_law at 100 kpc %.2f' % k100(grid.cluster('XCOP', f, 2., .35, .25, n=20000, no=4000, eta=eta, sc=grid.SET['own'](f), seed=sd)), flush=True)
if __name__ == '__main__':
    J = [('file', ('m', k, 'canonical', e, 'own')) for e in (.25, .4) for k in ('XCOP', 'CLASH')] + [('file', ('f', k, 'canonical', .25, 'seed2')) for k in ('XCOP', 'CLASH')]
    J += [('alt', 1, .025), ('canonical', 1, .025)] + [(f, sd, .05) for sd in (3, 4, 5) for f in ('alt', 'canonical')] + [('file', ('t', 'XCOP', 'canonical', .25, 'own')), ('file', ('t', 'CLASH', 'canonical', .25, 'own'))]
    with grid.Pool(3) as p: list(p.imap_unordered(job, J, 1))
