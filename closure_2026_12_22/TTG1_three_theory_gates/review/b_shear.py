#!/usr/bin/env python3
"""b_shear.py -- reviewer B, PART 2.  How far can the word EXCLUDED (raw KiDS-Legacy shear) be pushed?  The lane's own functions (imported, nothing written in its folder), with the softening choices taken together, not one by one.
python3 -B b_shear.py -> stdout only"""
import os, sys, time
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'..')); sys.dont_write_bytecode=True
import numpy as np, ttg1_shear as S
one=np.ones_like(S.KK); t0=time.time()
def d(R,**k):
    a,b=S.fit(R,**k),S.fit(one,**k); return a['chi2']-b['chi2'],a['sigma8']
for f in S.FEET:
    R=S.mine(f)
    for nm,sc in (('half the extra',0.5),('a quarter of the extra',0.25),('a tenth of the extra',0.1)):
        Q=1+(R-1)*sc; o=[]
        for lab,k in (('tied',{}),('large scales only',dict(keep=S.keepL)),('free amplitude',dict(free=True)),('free amplitude and large scales only',dict(free=True,keep=S.keepL))):
            x,s=d(Q,**k); o.append(f'{lab} {x:+.1f} (sigma8 {s:.3f})')
        print(f'[{f}] {nm}: '+', '.join(o)+f'   [{time.time()-t0:.0f}s]',flush=True)
