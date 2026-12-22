import numpy as np, time, b_law as L
from b_nfw import *
def main():
    r0, r2 = L.light(4); R = np.array([3., 10., 30., 100.])
    for law in 'QA':
        a, b = L.solve(r0, 0*r2, 3., law); S = L.project(a, b, R); print('K2 round galaxy', law, 'A/DS', np.abs(S[2]/S[1]).max())
    # K3 elliptical NFW through the projection code
    M = 1e12; rr, rs, rhos = pars(M, .5); eps = .2
    n0 = rhos/((L.x*100/rs)*(1+L.x*100/rs)**2)
    p = L.project(n0, -L.d(n0)*eps, np.array([.4, .8, 1.5])); t = T(np.array([40, 80, 150.]), M, .5)
    print('K3 NFW input 0.2 returned', p[2]*100/1e6/4/t, ' inner integral dropped:', -p[3]*100/1e6/4/t)
    Q = 4*np.pi*L.cum(r2*L.x**5)[-1]/5              # potential quadrupole: phi = -Q/x^3 per unit ang. form
    Qn = L.light(4)
    for eta in (1e-3,):
        for law in 'QA':
            a, b = L.solve(r0, r2, eta, law); e = b-r2; e0 = a-r0; rel = e/e0; i = [np.searchsorted(L.x, v) for v in (300, 3000)]
            print('K4', law, 'rel x r^2/Q', (rel*L.x**2/Q)[i], ' slope', np.log(rel[i[1]]/rel[i[0]])/np.log(10))
            for mut in ('slope', 'sign'):
                if law == 'A' and mut == 'sign': continue
                a, b = L.solve(r0, r2, eta, law, mut=mut); e = b-r2; rel = e/(a-r0); print('   MUTATION', mut, (rel*L.x**2/Q)[i], np.log(abs(rel[i[1]]/rel[i[0]]))/np.log(10))
    # K5: Newtonian limit of the solver returns the light's own part
    a, b = L.solve(r0, r2, 1e12, 'A'); print('K5 eta huge: A/A_direct', L.project(a, b, R)[2]/L.project(r0, r2, R)[2])
    # direct sum of an elliptical exponential disc with hard numbers: moment
    v = {}
    for n in (1600, 3200, 6400):
        L.grid(n); r0, r2 = L.light(4)
        for law in 'QA': a, b = L.solve(r0, r2, 3., law); v[n, law] = L.project(a, b, np.array([8., 15., 30.]))[2]
    for law in 'QA': print('K6 grid', law, v[1600, law]/v[6400, law]-1, v[3200, law]/v[6400, law]-1)
t0 = time.time(); main(); print('time', time.time()-t0)
