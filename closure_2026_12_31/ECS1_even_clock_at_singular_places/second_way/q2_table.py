"""Q2/Q6 final table (arc-length way) with the size of each number's movement when tolerance, starting radius and centre time change."""
import numpy as np
from arc import *
from q2_limits import limit, surf, S
from local_n3 import roots
print('%-10s %-14s %-16s %-16s %-14s %-12s'%('n,b', 'ts(0)', 'T at meeting', 'C', 'centre lapse', 'R_b'))
for n in (1, 2, 3):
    for b in (10., 30., 100., 1000.):
        cl = Cloud(n, b)
        L = limit(cl, 1e-12)
        if L is not None:
            L2 = limit(cl, 1e-10, step=0.04); s1 = surf(cl, 10**(L+1e-10)*cl.ts0)
            print('%d,%-6g NOT reached: t_c/ts(0) -> %.10f, i.e. 1 - %.8e (other tolerance: %.1e relative), t_c -> %.8f, C->C_max, R_b -> %.6f'%(n, b, 1-10**L, 10**L, 10**(L2-L)-1, (1-10**L)*cl.ts0, s1[0])); continue
        k = 60. if n == 3 else 16.
        q = regular(cl, 10.0**-k*cl.ts0, rtol=1e-13, hmax=0.05); q2 = regular(cl, 10.0**-(k-2)*cl.ts0, eps=1e-4, rtol=1e-11, hmax=0.1)
        if n < 3:
            # centre lapse: limit tau->0 (corrections tau^(2/n-2/3)) from a sequence
            ks = np.arange(8, 17, 2.); N = [regular(cl, 10.0**-x*cl.ts0, rtol=1e-13, hmax=0.05)['Nc'] for x in ks]
            A = N[:]; 
            r = (N[-1]-N[-2])/(N[-2]-N[-3]) if abs(N[-2]-N[-3]) > 1e-13 else 0.0
            Nl = N[-1]+(N[-1]-N[-2])*r/(1-r) if 0 < r < 1 else N[-1]
            ns = '%.8f (+-%.0e)'%(Nl, abs(Nl-N[-1])+1e-10)
        else:
            N = [regular(cl, 10.0**-x*cl.ts0, rtol=1e-13, hmax=0.05)['Nc'] for x in (6, 12, 40, 60)]
            p = np.log(N[3]/N[2])/np.log(1e-20); ns = '-> 0 as (1-tc/ts)^%.5f; %.4f at 1e-6, %.4f at 1e-12'%(p, N[0], N[1])
        print('%d,%-6g %-14.8f %-16.9f %-16.10f %s  R_b=%.7f  [moves: T %.0e C %.0e]'%(n, b, cl.ts0, q['T']+cl.ts0, q['C'], ns, q['Rb'], abs(q['T']-q2['T']), abs(q['C']-q2['C'])))
print('Q6: 2m/R along the slice whose centre is 1e-k ts(0) before p')
for n, b, k in ((1, 100., 40), (2, 100., 40), (3, 100., 40), (3, 1000., 40), (3, 40., 60)):
    cl = Cloud(n, b); q = regular(cl, 10.0**-k*cl.ts0, rtol=1e-12, hmax=0.05, maxout=200000); o = q['out']
    rc = (10.0**-k*cl.ts0/(cl.ts0*cl.c))**(1/n)
    vals = []
    for r in (1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 0.1, 1.0):
        i = np.searchsorted(o[:, 4], r*b); i = min(i, len(o)-1); vals.append('%.6g'%(o[i, 5]**2))
    ex = ''
    if n == 3:
        w = roots(np.sqrt(b)/32**(1/3))['P1']; ex = ' closed form at p: %.9f'%((4/3)*(1-w**3)/(1+w**3))
    else: ex = ' leading form F0 c^(-2/3) r^(2-2n/3): at r/b=1e-6 %.6g'%(cl.F0*cl.c**(-2/3)*(1e-6*b)**(2-2*n/3))
    print('  n=%d b=%g  2m/R at r/b=1e-10,1e-8,1e-6,1e-4,1e-2,0.1,1:'%(n, b), ' '.join(vals), ex)
