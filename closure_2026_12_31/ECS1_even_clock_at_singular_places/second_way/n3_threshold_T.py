"""n=3: the finite T at which the meeting ends, i.e. T_p(b) as b falls to the threshold b_f=31.3264396 (two zero-K cones at p merge; approach like 1/ln)."""
import numpy as np
from scipy.optimize import least_squares
from arc import *
u = (np.sqrt(13)-3)/2; b2 = .75*(1+u)/(u**(2/3)*(1-u)); bf = b2*32**(2/3)
print('b_f = %.10f'%bf)
xs = np.array([20, 30, 45, 60, 80, 100, 130])
def row(b, rtol=1e-12): 
    cl = Cloud(3, b); return np.array([regular(cl, 10.0**-k*cl.ts0, rtol=rtol, hmax=0.1)['T']+cl.ts0 for k in xs])
t = row(bf); print('b=b_f: T at 1-tc/ts=1e-%s: %s'%(list(xs), ' '.join('%.6f'%q for q in t)))
L = xs*np.log(10)
for s in (slice(0, 5), slice(2, 7)):
    f = lambda p: p[0]-p[1]/(L[s]+p[2])-t[s]; q = least_squares(f, [60., 3., 0.], xtol=1e-15, ftol=1e-15); print('   fit T_f - K/(ln(1/x)+c) on points %s: T_f=%.6f K=%.4f c=%.3f, worst residual %.1e'%(list(xs[s]), q.x[0], q.x[1], q.x[2], np.abs(f(q.x)).max()))
for d in (1e-3, 3e-3, 1e-2, 3e-2, 0.1):
    t = row(bf+d); print('b=b_f+%-6g T_p = %.5f (at 1e-100: %.5f)'%(d, t[-1], t[-2]))
for d in (0.003, 0.01, 0.03):
    t = row(bf-d); print('b=b_f-%-6g T at 1e-%s: %s'%(d, list(xs), ' '.join('%.4f'%q for q in t)))
