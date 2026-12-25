"""Controls 1 to 3 of NLG1. Uses masses, sizes, distances and errors of the real bodies; no real speed enters a chance."""
import sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
import nlg1_lib as L
C, miss = L.clusters(); D = L.dwarfs(); B = C+D
M, r, R, dw = L.arrays(B); e = L.errs(B)
def one(a):
    law, a0, fac, seed, cls = a
    rg = np.random.default_rng(seed)
    nu = None if law == 'newton' else L.nus()[law]
    Mt = np.exp(M+np.log(10)*0.15*rg.standard_normal(len(M))); rt = np.exp(r+np.log(10)*0.05*rg.standard_normal(len(M)))
    y = np.log(L.speed(Mt, rt, np.exp(R), nu, a0))+np.log(fac)*dw+e*rg.standard_normal(len(M))
    t, c, s, p, m = L.chance(y, e, L.bound(M, r, R, cls), dw, 1000, seed+7, stop=5)
    return law, a0, fac, cls, t, p
if __name__ == '__main__':
    print('clusters %d, dwarfs %d; clusters with speeds but no table row: %s' % (len(C), len(D), miss))
    # 3: is the class what it is said to be?
    rg = np.random.default_rng(3); n = 100000; worst = {}
    for nm, nu in L.nus().items():
        k = n//5; v = [10**rg.uniform(2, 7, (2, k)), 10**rg.uniform(0, 3.3, (2, k)), 10**rg.uniform(0.5, 2.6, (2, k))]
        a0 = 10**rg.uniform(-10.5, -9.3); S = []
        for q in range(2):
            S.append(np.concatenate([np.log(L.speed(v[0][q][i:i+2000], v[1][q][i:i+2000], v[2][q][i:i+2000], nu, a0)) for i in range(0, k, 2000)]))
        f = lambda x: np.maximum(x, 0)
        for i, j in ((0, 1), (1, 0)):
            b = 0.5*(f(np.log(v[0][i]/v[0][j]))+f(np.log(v[1][j]/v[1][i]))+f(np.log(v[2][i]/v[2][j])))
            worst[nm] = max(worst.get(nm, -9), float((S[i]-S[j]-b).max()))
    print('control 3, largest breach of the class 1 rule in ln S (must be <= 0.001):', {k: round(v, 5) for k, v in worst.items()})
    jobs = []; sd = 100
    laws = [(l, a) for l in ('simple', 'standard', 'rar') for a in (0.6e-10, 1.2e-10, 2.4e-10)]+[('newton', 0.)]
    for cls in (1, 2):
        for l, a in laws:
            for k in range(33 if l != 'newton' else 30): sd += 1; jobs.append((l, a, 1., sd, cls))
        for l, a in laws:
            for k in range(3): sd += 1; jobs.append((l, a, 3., sd, cls))
    with ProcessPoolExecutor(4) as ex: res = list(ex.map(one, jobs, chunksize=4))
    for cls in (1, 2):
        p = np.array([x[5] for x in res if x[3] == cls and x[2] == 1.]); q = np.array([x[5] for x in res if x[3] == cls and x[2] == 3.])
        print('class %d: true laws %d sets, chance below 0.001 in %d, below 0.01 in %d, below 0.05 in %d | dwarfs tripled: below 0.001 in %d of %d'
              % (cls, len(p), (p < .001).sum(), (p < .01).sum(), (p < .05).sum(), (q < .001).sum(), len(q)))
        for l, a in laws:
            t = [x[4] for x in res if x[3] == cls and x[2] == 1. and x[:2] == (l, a)]; u = [x[4] for x in res if x[3] == cls and x[2] == 3. and x[:2] == (l, a)]
            print('   %-9s a0 %.1e  T true: middle %.1f largest %.1f | tripled: %s' % (l, a, np.median(t), max(t), np.round(u, 1)))
