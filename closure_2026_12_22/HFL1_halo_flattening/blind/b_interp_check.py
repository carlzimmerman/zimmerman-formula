import sys; sys.argv = ['x']+sys.argv[1:]+['/dev/null']
import numpy as np, b_law as L, b_predict as P
for law in 'QA':
    for M, Rc, R in ((3e10, 2.1, 70.), (1.3e11, 6., 150.), (2.4e11, 15., 65.)):
        a, d = P.ev(P.table(4, law), M, Rc, P.A0['canonical'], np.array([R])); r0, r2 = L.light(4)
        p = L.project(*L.solve(r0, r2, P.GMK*M/Rc**2/P.A0['canonical'], law), np.array([R/Rc])); u = M/Rc**2/1e6
        print(law, 'table/direct A %.4f DeltaSigma %.4f' % (a[0]/(p[2][0]*u), d[0]/(p[1][0]*u)))
Q, W, E, e2 = P.shapes('red'); print('red: <eps^2>^.5 %.3f, <eps x eps/(1-eps^2)...>/<eps^2> %.3f' % (e2**.5, (W*E).sum()/e2)); Q, W, E, e2 = P.shapes('blue'); print('blue rms eps %.3f' % e2**.5)
