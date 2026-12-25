"""Addendum 1: the controls with half the room, and clusters on Newton beside dwarfs at twice the law. No real speed enters a chance."""
import numpy as np
from concurrent.futures import ProcessPoolExecutor
import nlg1_lib as L
C, _ = L.clusters(); D = L.dwarfs(); B = C+D
M, r, R, dw = L.arrays(B); e = L.errs(B); HALF = tuple(x/2 for x in L.ROOM)
def one(a):
    law, a0, what, seed, cls, half = a
    rg = np.random.default_rng(seed); nu = None if law == 'newton' else L.nus()[law]
    Mt = np.exp(M+np.log(10)*0.15*rg.standard_normal(len(M))); rt = np.exp(r+np.log(10)*0.05*rg.standard_normal(len(M)))
    y = np.log(L.speed(Mt, rt, np.exp(R), nu, a0))
    if what == 'tripled': y = y+np.log(3)*dw
    if what == 'mixed': y = np.where(dw, y+np.log(2), np.log(L.speed(Mt, rt, np.exp(R), None, 0)))
    y = y+e*rg.standard_normal(len(M))
    t, c, s, p, m = L.chance(y, e, L.bound(M, r, R, cls, HALF if half else L.ROOM), dw, 1000, seed+7, stop=5)
    return what, cls, half, t, p
if __name__ == '__main__':
    laws = [(l, a) for l in ('simple', 'standard', 'rar') for a in (0.6e-10, 1.2e-10, 2.4e-10)]; jobs = []; sd = 9000
    for cls in (1, 2):
        for l, a in laws+[('newton', 0.)]:
            for k in range(30): sd += 1; jobs.append((l, a, 'true', sd, cls, True))
        for l, a in laws:
            for k in range(2):
                sd += 1; jobs.append((l, a, 'tripled', sd, cls, True))
                for h in (True, False): jobs.append((l, a, 'mixed', sd, cls, h))
    with ProcessPoolExecutor(5) as ex: res = list(ex.map(one, jobs, chunksize=2))
    for cls in (1, 2):
        for h in (False, True):
            for w in ('true', 'tripled', 'mixed'):
                p = np.array([x[4] for x in res if x[:3] == (w, cls, h)])
                if len(p): print('class %d %s room %-8s: %3d sets, below 0.001 in %d, below 0.01 in %d, middle T %.1f' % (cls, 'half' if h else 'full', w, len(p), (p < .001).sum(), (p < .01).sum(), np.median([x[3] for x in res if x[:3] == (w, cls, h)])))
