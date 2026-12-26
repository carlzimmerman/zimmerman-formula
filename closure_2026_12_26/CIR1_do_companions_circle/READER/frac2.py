# written by an independent reader of the page (26 December 2026); only the folder names were changed when it was copied here
import os as _o; _L = _o.path.dirname(_o.path.dirname(_o.path.abspath(__file__))); _X = _o.path.join(_o.path.dirname(_o.path.dirname(_L)), '_external_data') + '/'
import numpy as np
z=np.load(_X + 'cir1/bgs.npz'); m,zz,d,M=z['m'],z['z'],z['desi'],z['Mr']
print('all z<.22: above 11: %.3f; Mr percentiles for m>11:'%(1-d[(m>11)&(zz<.22)].mean()), np.percentile(M[m>11],[5,50,95]))
for zr in ((.01,.15),(.01,.2),(0,.22),(.01,.1),(.065,.15),(.01,.12)):
    k=(zz>zr[0])&(zz<zr[1])
    print(zr,' '.join('m>%g %.3f'%(a,1-d[k&(m>a)].mean()) for a in (10.6,10.7,10.8,10.9,11,11.1,11.2,11.3)),'|',' '.join('Mr<%g %.3f'%(a,1-d[k&(M<a)].mean()) for a in (-20,-20.5,-21,-21.5,-22,-22.5)))
