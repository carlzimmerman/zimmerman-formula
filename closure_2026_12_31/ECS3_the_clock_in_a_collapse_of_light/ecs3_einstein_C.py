"""
ECS3 L1, case C: the metric of light falling straight in, m = lambda v, in the same one-chart form (x = ln r, y = v/r):
V = f y^2 - 2y, Q = 1 - f y, A = f = 1 - 2 lambda y.  Its curvature from finite differences against the one term it should have, 2 lambda/r^2 dv^2.
"""
from ecs3_einstein import curvature, g_one, TH
import numpy as np

if __name__ == '__main__':
    worst = 0.0; W = lambda y, lam: (y*y*(1-2*lam*y)-2*y, 1-y*(1-2*lam*y), 1-2*lam*y)
    print('ECS3 L1, case C: Einstein tensor of the metric against light falling straight in, m = lambda v')
    for lam in (1/32., 1/20.):
        for y in (0.05, 0.3, 1.0, 1.0518, 2.0, 2.343, 5.0, 13.0, 16.0, 20.3):
            h = min(0.02, 0.1*y); G = curvature(g_one, {j: W(y+j*h, lam) for j in range(-4, 5)}, 0.3, h)
            T = np.zeros((4, 4)); T[0, 0], T[0, 1], T[1, 0], T[1, 1] = 2*lam*y*y, 2*lam*y, 2*lam*y, 2*lam
            sc = np.max(np.abs(T)); res = np.max(np.abs(G-T))/sc; worst = max(worst, res)
            print('   lambda 1/%.0f  v/r %7.4f   G_xx %+.5e  G_xy %+.5e  G_yy %+.5e  G_th %+.1e   largest miss %.1e' % (1/lam, y, G[0, 0], G[0, 1], G[1, 1], G[2, 2], res))
    print('largest miss %.2e   line 1e-5: %s' % (worst, 'HOLDS' if worst < 1e-5 else 'MISSED'))
