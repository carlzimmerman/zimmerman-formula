"""Q2 first scan (arc-length way): centre time -> singular moment, for n=1,2,3 and several b"""
import numpy as np, sys
from arc import *
for n in (1, 2, 3):
    for b in (10., 30., 100., 1000.):
        cl = Cloud(n, b)
        print('n=%d b=%g  ts0=%.8f ts(b)=%.6f xi=%s'%(n, b, cl.ts0, cl.tsb, '%.4f'%(-2*(0.5*cl.a/b**3*0+ (cl.c/cl.F0**1.5))) if n == 3 else '-'))
        for k in (0.5, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14):
            q = regular(cl, 10.0**-k*cl.ts0, rtol=1e-12, hmax=0.1)
            if 'C' not in q:
                y = q['y']; print('   1-tc/ts 1e-%g  code %s  ended at del=%.4e R=%.4e chi=%.3f r=%.4e'%(k, q['code'], y[0], np.exp(y[1]), y[2], q['r'])); continue
            print('   1-tc/ts 1e-%-4g T %.8f C %.9f Rb %.6f E_b %.5f Nc %.6e dCdT %.5e %s %s'%(k, q['T']+cl.ts0, q['C'], q['Rb'], q['E'], q.get('Nc', np.nan), q.get('dCdT', np.nan), q['code'] if q['code'] != 1 else '', 'throat' if q.get('throat') else ''))
