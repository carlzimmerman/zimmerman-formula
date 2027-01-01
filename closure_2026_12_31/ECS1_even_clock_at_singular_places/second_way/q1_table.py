"""Q1 sample table in absolute T (t=0 zero, T = T' + ts(0)), two starts and two tolerances."""
import numpy as np
from arc import *
cl = Cloud(0, 10.); tl = 0.88843949971
print('even ball b=10: ts(0)=%.9f'%cl.ts0)
print(' tc/ts(0)        T            C           smallest/limiting vacuum R_b   centre lapse      largest change under other start+tolerance (T, C, Nc rel)')
for x in (0.0001, 0.25, 0.5, 0.7, 0.8, 0.85, 0.88, 0.888, 0.8884, 0.88843, 0.888439, 0.8884394, 0.88843949):
    a = regular(cl, (1-x)*cl.ts0, eps=1e-5, rtol=1e-13, hmax=0.05); c = regular(cl, (1-x)*cl.ts0, eps=1e-3, rtol=1e-10, hmax=0.1)
    C = a['C']
    # throat of the vacuum slice with this C (only reached if the surface lies inside it)
    print(' %.8f  %13.8f  %.10f  %.8f  %.8e   %.0e %.0e %.0e'%(x, a['T']+cl.ts0, C, a['Rb'], a['Nc'], abs(a['T']-c['T']), abs(C-c['C']), abs(a['Nc']/c['Nc']-1)))
